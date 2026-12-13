#!/usr/bin/env python3
"""Rule-based curated gene models for every core OAF locus in the four T. solium assemblies,
and comparison with the existing WBPS19 (TsM_*) and GenBank (TSMEX_*) gene models.

Model choice per locus (annotation-independent; no T. solium gene model is used as a query):
  1. a T. solium cDNA-derived UniProt seed (TSOL18, TSOL16A/B, TSO45 variants, Tso31a-d) that aligns
     at this locus with identity >= 0.95 and query coverage >= 0.90 (longest such alignment), else
  2. the miniprot representative (highest alignment score among all family queries).
Exon coordinates are those of the miniprot spliced alignment. The CDS is re-extracted from the
genome and translated; frameshifts (miniprot), internal stops, start/stop presence, canonical
GT-AG introns and contig-edge position are recorded.
Annotation comparison (same strand, CDS overlap):
  correct                  identical CDS exon chain
  correct_introns_diff_ends identical introns, different start and/or stop
  wrong_exon_boundaries    overlapping single gene, different intron chain
  merged_with_neighbour    the annotated gene also overlaps another curated core/oncA/generic locus
  split                    the curated model overlaps >= 2 annotated genes
  missing                  no annotated CDS overlaps on the same strand
Outputs: data/antigen_family/curation/tsol_models.tsv, tsol_curated.{gff3,cds.fna,faa}
"""
import collections, re, subprocess, gzip
from pathlib import Path
import pandas as pd
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
GS = ROOT / "data/antigen_family/genome_search"; LO = ROOT / "data/antigen_family/loci"
O = ROOT / "data/antigen_family/curation"; O.mkdir(parents=True, exist_ok=True)
TS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
TSOL_CDNA = {"O96346": "TSOL18", "Q867R3": "TSOL16A", "Q868Z6": "TSOL16B", "Q9BH49": "TSO45-1A", "Q9BKD5": "TSO45-1B",
             "Q9BKD7": "TSO45-4B", "Q9BKD3": "TSO45-4(gene record AF267124)", "Q9BKD8": "TSO45-5A", "Q9BKD9": "TSO45-3A",
             "Q9BKE0": "TSO45-2A", "Q9BKD6": "TSO45-5B", "Q8MUF7": "TSO45W-A12", "Q08EV8": "Tso31a",
             "Q08EV7": "Tso31b", "Q08EV6": "Tso31c", "Q08EV5": "Tso31d"}
for a in ["Q8MUG3", "Q8MUG4", "Q8MUG5", "Q8MUG6", "Q8MUH0", "Q8MUH1", "Q8MUH2"]:
    TSOL_CDNA[a] = "TSO45-B(China)"
for a in ["Q8MUG7", "Q8MUG8", "Q8MUG9", "Q8MUH3", "Q8MUH4", "Q8MUH5", "Q8MUH6"]:
    TSOL_CDNA[a] = "TSO45-A(China)"


def fasta_dict(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def genome(tag):
    return fasta_dict(ROOT / f"data/antigen_family/genomes_tsol/{tag}.fa")


def rc(s):
    return str(Seq(s).reverse_complement())


def parse_mp(p):
    alns, cur, paf, sta = [], None, None, None
    for l in open(p):
        if l.startswith("##PAF"):
            paf = l.rstrip("\n").split("\t"); continue
        if l.startswith("##STA"):
            sta = l.rstrip("\n").split("\t")[1]; continue
        if l.startswith("#"):
            continue
        x = l.rstrip("\n").split("\t")
        a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
        if x[2] == "mRNA":
            q, qs, qe = a["Target"].split()
            tags = {t.split(":")[0]: t.split(":")[-1] for t in paf[12:] if t.count(":") >= 2}
            cur = dict(contig=x[0], start=int(x[3]), end=int(x[4]), strand=x[6], query=q, qlen=int(paf[2]), qs=int(qs),
                       qe=int(qe), identity=float(a.get("Identity", 0)), frameshift=int(a.get("Frameshift", 0)),
                       stopcodon=int(a.get("StopCodon", 0)), AS=int(tags.get("AS", 0)), cds=[], has_stop=False)
            alns.append(cur)
        elif x[2] == "CDS":
            cur["cds"].append((int(x[3]), int(x[4])))
        elif x[2] == "stop_codon":
            cur["has_stop"] = True
    for a in alns:
        a["cds"].sort(); a["qcov"] = (a["qe"] - a["qs"] + 1) / a["qlen"]
    return alns


def ovl(a, b):
    return sum(max(0, min(e1, e2) - max(s1, s2) + 1) for s1, e1 in a for s2, e2 in b)


def introns(cds):
    return [(cds[i][1] + 1, cds[i + 1][0] - 1) for i in range(len(cds) - 1)]


def annot_models(tag):
    """gene_id -> dict(contig, strand, cds list)"""
    if tag == "tsol_wbps":
        f = ROOT / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
        pat = re.compile(r"Parent=transcript:([^;]+)")
    elif tag == "tsol_mex":
        f = next((ROOT / "data/annotation/raw/ncbi/GCA_001870725.1").glob("*genomic.gff.gz"))
        pat = re.compile(r"locus_tag=([^;]+)")
    else:
        return None
    g = collections.defaultdict(lambda: dict(cds=[]))
    with gzip.open(f, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            x = l.rstrip("\n").split("\t")
            if len(x) < 9 or x[2] != "CDS":
                continue
            m = pat.search(x[8])
            if not m:
                continue
            gid = m.group(1)
            g[gid].update(contig=x[0], strand=x[6]); g[gid]["cds"].append((int(x[3]), int(x[4])))
    for v in g.values():
        v["cds"] = sorted(set(v["cds"]))
    idx = collections.defaultdict(list)
    for k, v in g.items():
        idx[(v["contig"], v["strand"])].append((k, v["cds"]))
    return idx


def classify(model_cds, contig, strand, idx, other_loci):
    if idx is None:
        return "no_annotation_for_assembly", ""
    hits = [(k, c) for k, c in idx.get((contig, strand), []) if ovl(c, model_cds) > 0]
    if not hits:
        anti = [k for k, c in idx.get((contig, "-" if strand == "+" else "+"), []) if ovl(c, model_cds) > 0]
        return ("missing" + ("(antisense_gene:" + ",".join(anti) + ")" if anti else "")), ""
    if len(hits) >= 2:
        return "split", ",".join(k for k, _ in hits)
    k, c = hits[0]
    if any(ovl(c, oc) > 0 for oc in other_loci):
        return "merged_with_neighbour", k
    if c == model_cds:
        return "correct", k
    if introns(c) == introns(model_cds) and len(c) == len(model_cds):
        return "correct_introns_diff_ends", k
    return "wrong_exon_boundaries", k


def main():
    L = pd.read_csv(LO / "all_loci.tsv", sep="\t")
    rows, gff, cds_fa, prot_fa = [], [], {}, {}
    for tag in TS:
        G = genome(tag)
        alns = parse_mp(GS / f"{tag}.miniprot.gff")
        idx = annot_models(tag)
        sub = L[(L.tag == tag)]
        core = sub[sub["class"].isin(["core"])]
        others_all = sub[sub["class"].isin(["core", "oncA_like", "generic_FnIII", "core_fragment"])]
        for r in core.itertuples():
            rep_cds = [tuple(map(int, e.split("-"))) for e in r.exons.split(",")]
            rlen = sum(e - s + 1 for s, e in rep_cds)
            here = [a for a in alns if a["contig"] == r.contig and a["strand"] == r.strand and
                    ovl(a["cds"], rep_cds) >= 0.5 * min(rlen, sum(e - s + 1 for s, e in a["cds"]))]
            cd = [a for a in here if a["query"].split("|")[0] in TSOL_CDNA and a["identity"] >= 0.95 and a["qcov"] >= 0.9]
            if cd:
                m = max(cd, key=lambda a: (a["qlen"] * a["qcov"], a["identity"]))
                basis = f"T. solium cDNA {TSOL_CDNA[m['query'].split('|')[0]]} ({m['query'].split('|')[0]})"
            else:
                m = max(here, key=lambda a: a["AS"])
                basis = "miniprot best family query"
            cds = [list(x) for x in m["cds"]]
            ctg = G[r.contig]
            ext = []
            # rule-based end completion (only when miniprot stopped short): extend the first exon
            # upstream to the nearest in-frame ATG (<= 60 codons, no intervening stop) and the last
            # exon downstream to the first in-frame stop (<= 100 codons).
            def cod(i, strand):  # codon starting at 1-based i on + (or ending at i on -)
                return ctg[i - 1:i + 2].upper() if strand == "+" else rc(ctg[i - 3:i]).upper()
            STOPS = {"TAA", "TAG", "TGA"}
            if r.strand == "+":
                if cod(cds[0][0], "+") != "ATG":
                    i = cds[0][0] - 3
                    for _ in range(60):
                        if i < 1 or cod(i, "+") in STOPS: break
                        if cod(i, "+") == "ATG": cds[0][0] = i; ext.append("start_extended"); break
                        i -= 3
                if not m["has_stop"]:
                    i = cds[-1][1] + 1
                    for _ in range(100):
                        if i + 2 > len(ctg): break
                        if cod(i, "+") in STOPS: cds[-1][1] = i + 2; ext.append("stop_extended"); break
                        i += 3
            else:
                if cod(cds[-1][1], "-") != "ATG":
                    i = cds[-1][1] + 3
                    for _ in range(60):
                        if i > len(ctg) or cod(i, "-") in STOPS: break
                        if cod(i, "-") == "ATG": cds[-1][1] = i; ext.append("start_extended"); break
                        i += 3
                if not m["has_stop"]:
                    i = cds[0][0] - 1
                    for _ in range(100):
                        if i - 2 < 1: break
                        if cod(i, "-") in STOPS: cds[0][0] = i - 2; ext.append("stop_extended"); break
                        i -= 3
            cds = [tuple(x) for x in cds]
            seq = "".join(G[r.contig][s - 1:e] for s, e in cds)
            if r.strand == "-":
                seq = rc(seq)
            stop_in = m["has_stop"] or "stop_extended" in ext
            prot = str(Seq(seq[: len(seq) - len(seq) % 3]).translate())
            internal = prot.rstrip("*").count("*")
            starts_m = prot.startswith("M")
            def site(i0, i1):
                if r.strand == "+":
                    return ctg[i0 - 1:i0 + 1].upper() + "-" + ctg[i1 - 2:i1].upper()
                return rc(ctg[i1 - 2:i1]).upper() + "-" + rc(ctg[i0 - 1:i0 + 1]).upper()
            sites = [site(a, b) for a, b in introns(cds)]
            canonical = all(s in ("GT-AG", "GC-AG") for s in sites)
            orf_ok = starts_m and stop_in and internal == 0 and m["frameshift"] == 0 and len(seq) % 3 == 0
            edge = r.contig_edge
            if orf_ok and m["qcov"] >= 0.8:
                status = "complete"
            elif edge:
                status = "partial_contig_edge"
            elif m["frameshift"] > 0 or internal > 0:
                status = "disrupted"
            else:
                status = "incomplete_alignment"
            if basis.startswith("T. solium cDNA") and status == "complete":
                tier = "curated_cDNA_supported"
            elif status == "complete":
                tier = "complete_ORF_homology_model"
            else:
                tier = "partial_or_unresolved"
            pseudo = (m["frameshift"] > 0 or internal > 0)
            other_cds = [[tuple(map(int, e.split("-"))) for e in o.exons.split(",")] for o in others_all.itertuples()
                         if o.locus != r.locus and o.contig == r.contig and isinstance(o.exons, str)]
            cls, gid = classify(cds, r.contig, r.strand, idx, other_cds)
            ann_cds = ""
            if idx is not None and gid and "," not in gid:
                ann_cds = ",".join(f"{s}-{e}" for s, e in dict(idx[(r.contig, r.strand)])[gid])
            mid = f"{r.locus}"
            rows.append(dict(locus=r.locus, assembly=tag, contig=r.contig, contig_len=r.contig_len, start=cds[0][0],
                             end=cds[-1][1], strand=r.strand, n_exons=len(cds), exons=",".join(f"{s}-{e}" for s, e in cds),
                             intron_sites=",".join(sites), canonical_splice=canonical, model_basis=basis,
                             model_query=m["query"], model_identity=m["identity"], model_qcov=round(m["qcov"], 3),
                             frameshifts=m["frameshift"], internal_stops=internal, starts_with_M=starts_m, has_stop=stop_in,
                             contig_edge=edge, end_completion=";".join(ext), completeness=status, model_tier=tier, pseudogene_evidence=pseudo,
                             protein_len=len(prot.rstrip("*")), protein=prot.rstrip("*"),
                             existing_model=gid, existing_model_cds=ann_cds, existing_model_class=cls,
                             subfamily_bestseed=r.subfamily, best_core_hit=r.best_core_hit, best_core_bits=r.best_core_bits,
                             core_minus_background_bits=r.core_minus_background_bits))
            cds_fa[mid] = seq; prot_fa[mid] = prot.rstrip("*")
            gid_ = mid.replace(":", "_")
            gff.append(f"{r.contig}\tOAF_curation\tgene\t{cds[0][0]}\t{cds[-1][1]}\t.\t{r.strand}\t.\tID={gid_};Name={gid_};assembly={tag};completeness={status};pseudogene_evidence={str(pseudo).lower()};basis={basis.replace(';', ',')}")
            gff.append(f"{r.contig}\tOAF_curation\tmRNA\t{cds[0][0]}\t{cds[-1][1]}\t.\t{r.strand}\t.\tID={gid_}.t1;Parent={gid_}")
            ph = 0
            order = cds if r.strand == "+" else cds[::-1]
            for s, e in order:
                gff.append(f"{r.contig}\tOAF_curation\tCDS\t{s}\t{e}\t.\t{r.strand}\t{ph}\tID={gid_}.cds;Parent={gid_}.t1")
                ph = (3 - ((e - s + 1 - ph) % 3)) % 3
    df = pd.DataFrame(rows)
    # two loci can resolve to the same model (overlapping partial alignments): keep the first
    df = df.drop_duplicates(["assembly", "contig", "strand", "exons"]).reset_index(drop=True)
    keep = set(df.locus)
    gff = [g for g in gff if any(f"ID={k.replace(':', '_')}" in g or f"Parent={k.replace(':', '_')}" in g for k in keep)]
    cds_fa = {k: v for k, v in cds_fa.items() if k in keep}; prot_fa = {k: v for k, v in prot_fa.items() if k in keep}
    df.to_csv(O / "tsol_models.tsv", sep="\t", index=False)
    with open(O / "tsol_curated.gff3", "w") as f:
        f.write("##gff-version 3\n# OAF core family loci, T. solium assemblies (contig names as in each assembly)\n" + "\n".join(gff) + "\n")
    for name, d in [("tsol_curated.cds.fna", cds_fa), ("tsol_curated.faa", prot_fa)]:
        with open(O / name, "w") as f:
            for k, s in d.items():
                f.write(f">{k}\n{s}\n")
    print(df.groupby(["assembly", "completeness"]).size().unstack(fill_value=0)); print(df.groupby(["assembly", "model_tier"]).size().unstack(fill_value=0))
    print(df.groupby(["assembly", "existing_model_class"]).size().unstack(fill_value=0).T)


if __name__ == "__main__":
    main()
