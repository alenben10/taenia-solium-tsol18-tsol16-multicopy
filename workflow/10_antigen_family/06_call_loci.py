#!/usr/bin/env python3
"""Call OAF family loci in every genome from (a) miniprot alignments and (b) six-frame ORF
HMM hits (05_genome_search.sh), then classify each locus with the same tests used for the
proteomes (subfamily HMM E-value + reciprocal-best-hit to family vs generic FnIII).

Locus construction (per genome, per contig and strand):
  * miniprot alignments with query coverage >= 0.3 are ranked by AS score; greedy selection
    keeps an alignment as a locus representative if its CDS overlaps no accepted
    representative by >= 30 % of the shorter CDS; the others are attached to the representative
    they overlap most (their queries are recorded as supporting queries).
  * ORF HMM hits (OAF_FN3 or subfamily HMM, domain i-Evalue <= 1e-3) are mapped back to the genome;
    hits overlapping a locus are recorded as ORF support; the rest are merged (gap <= 2 kb,
    same strand) into ORF-only loci (exon fragments / pseudogene remnants / undetectable by
    miniprot).
  * contig-edge flag: CDS within 100 bp of a contig end, or alignment not reaching query ends
    while the missing part would extend beyond the contig end.
Classification of locus protein (miniprot translation; ORF translation for ORF-only loci):
  family  = best subfamily HMM E <= INC_E  and RBH best hit = family seed
  generic = RBH best hit = generic FnIII background
  weak    = otherwise (reported, not counted)
Outputs: data/antigen_family/loci/<tag>.loci.tsv, all_loci.tsv, locus proteins FASTA.
"""
import collections, re, subprocess, sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
GS = ROOT / "data/antigen_family/genome_search"
S = ROOT / "data/antigen_family/search"
O = ROOT / "data/antigen_family/loci"; O.mkdir(parents=True, exist_ok=True)
CPU = "4"
INC_E = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-5
TAGS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun", "tsag", "tasi", "tmul", "htae", "emul", "egra",
        "hmic", "mcor", "ssol"]
import os
if os.environ.get("TAGS"):
    TAGS = os.environ["TAGS"].split()


def sh(c):
    subprocess.run(c, shell=True, check=True, executable="/bin/bash")


def fai(tag):
    g = ROOT / f"data/antigen_family/genomes_tsol/{tag}.fa"
    if not g.exists():
        g = ROOT / f"data/antigen_family/genomes/{tag}.fa"
    if not Path(str(g) + ".fai").exists():
        sh(f"samtools faidx {g} 2>/dev/null || ${{ADHESOME_CONDA_BASE:-$(conda info --base)}}/envs/adhesome-antigen/bin/samtools faidx {g}")
    return g, {l.split()[0]: int(l.split()[1]) for l in open(str(g) + ".fai")}


def parse_miniprot(p):
    alns, cur, paf, sta = [], None, None, None
    for l in open(p):
        if l.startswith("##PAF"):
            paf = l.rstrip("\n").split("\t"); continue
        if l.startswith("##STA"):
            sta = l.rstrip("\n").split("\t")[1]; continue
        if l.startswith("#"):
            continue
        x = l.rstrip("\n").split("\t")
        if len(x) < 9:
            continue
        a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
        if x[2] == "mRNA":
            q, qs, qe = a["Target"].split()
            tags = {t.split(":")[0]: t.split(":")[-1] for t in paf[12:] if t.count(":") >= 2}
            cur = dict(contig=x[0], start=int(x[3]), end=int(x[4]), strand=x[6], query=q, qlen=int(paf[2]),
                       qs=int(qs), qe=int(qe), identity=float(a.get("Identity", 0)), positive=float(a.get("Positive", 0)),
                       frameshift=int(a.get("Frameshift", 0)), stopcodon=int(a.get("StopCodon", 0)),
                       AS=int(tags.get("AS", 0)), cds=[], protein=sta, mid=a["ID"])
            alns.append(cur)
        elif x[2] == "CDS" and cur is not None:
            cur["cds"].append((int(x[3]), int(x[4])))
        elif x[2] == "stop_codon" and cur is not None:
            cur["has_stop"] = True
    for a in alns:
        a["cds"].sort()
        a["qcov"] = (a["qe"] - a["qs"] + 1) / a["qlen"]
        a["cds_len"] = sum(e - s + 1 for s, e in a["cds"])
        a["max_intron"] = max([a["cds"][i + 1][0] - a["cds"][i][1] - 1 for i in range(len(a["cds"]) - 1)] or [0])
    return alns


def ovl(a, b):
    """bp overlap between two CDS lists"""
    n = 0
    for s1, e1 in a:
        for s2, e2 in b:
            n += max(0, min(e1, e2) - max(s1, s2) + 1)
    return n


def parse_orfs(tag):
    hdr = {}
    for l in open(GS / f"{tag}.orf.hits.headers"):
        x = l.split()
        m = re.search(r"source=(\S+) coords=(\d+)\.\.(\d+) length=(\d+) frame=(\d+)", l)
        hdr[x[0]] = (m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(5)))
    rows = []
    for l in open(GS / f"{tag}.orf.domtbl"):
        if l.startswith("#"):
            continue
        x = l.split()
        orf, q, iE, dbits, ef, et = x[0], x[3], float(x[12]), float(x[13]), int(x[19]), int(x[20])
        ctg, c1, c2, fr = hdr[orf]
        if c1 <= c2:  # forward: aa i -> nt c1 + 3(i-1)
            gs, ge, strand = c1 + 3 * (ef - 1), c1 + 3 * et - 1, "+"
        else:
            gs, ge, strand = c1 - 3 * et + 1, c1 - 3 * (ef - 1), "-"
        rows.append(dict(orf=orf, query=q, iE=iE, dbits=dbits, contig=ctg, gstart=gs, gend=ge, strand=strand,
                         env_from=ef, env_to=et))
    return pd.DataFrame(rows)


def read_fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def main():
    allrows = []
    prots = {}
    for tag in TAGS:
        if not (GS / f"{tag}.miniprot.gff").exists():
            print("missing", tag); continue
        g, clen = fai(tag)
        alns = [a for a in parse_miniprot(GS / f"{tag}.miniprot.gff") if a["qcov"] >= 0.3]
        alns.sort(key=lambda a: -a["AS"])
        reps = []
        for a in alns:
            hit = None
            for r in reps:
                if r["contig"] == a["contig"] and r["strand"] == a["strand"]:
                    o = ovl(r["cds"], a["cds"])
                    if o >= 0.3 * min(r["cds_len"], a["cds_len"]):
                        hit = r if hit is None or o > ovl(hit["cds"], a["cds"]) else hit
            if hit is None:
                a["support"] = [a]; reps.append(a)
            else:
                hit["support"].append(a)
        orf = parse_orfs(tag)
        orf = orf[orf.iE <= 1e-3]
        orf_used = set()
        loci = []
        for i, r in enumerate(sorted(reps, key=lambda r: (r["contig"], r["start"]))):
            o = orf[(orf.contig == r["contig"]) & (orf.strand == r["strand"]) & (orf.gend >= r["start"]) & (orf.gstart <= r["end"])]
            orf_used.update(o.index)
            qs = collections.Counter(s["query"] for s in r["support"])
            edge = r["cds"][0][0] <= 100 or clen[r["contig"]] - r["cds"][-1][1] <= 100
            # missing query part that would fall off the contig end
            miss5, miss3 = r["qs"] - 1, r["qlen"] - r["qe"]
            if r["strand"] == "+":
                off = (miss5 * 3 > r["start"] - 1) or (miss3 * 3 > clen[r["contig"]] - r["end"])
            else:
                off = (miss5 * 3 > clen[r["contig"]] - r["end"]) or (miss3 * 3 > r["start"] - 1)
            lid = f"{tag}:L{len(loci) + 1:03d}"
            loci.append(dict(locus=lid, tag=tag, source="miniprot", contig=r["contig"], contig_len=clen[r["contig"]],
                             start=r["start"], end=r["end"], strand=r["strand"], n_exons=len(r["cds"]),
                             exons=",".join(f"{s}-{e}" for s, e in r["cds"]), cds_len=r["cds_len"],
                             best_query=r["query"], best_query_len=r["qlen"], q_from=r["qs"], q_to=r["qe"],
                             qcov=round(r["qcov"], 3), identity=r["identity"], positive=r["positive"], AS=r["AS"],
                             frameshift=r["frameshift"], stopcodon=r["stopcodon"], has_stop=r.get("has_stop", False),
                             max_intron=r["max_intron"], n_support_alns=len(r["support"]),
                             support_queries=";".join(f"{k}" for k, v in qs.most_common(8)),
                             contig_edge=bool(edge or off), orf_hits=len(o),
                             orf_best_iE=o.iE.min() if len(o) else float("nan")))
            prots[lid] = (r["protein"] or "").replace("*", "X").rstrip("X")
        # ORF-only loci
        rest = orf[~orf.index.isin(orf_used)].sort_values(["contig", "strand", "gstart"])
        grp = []
        for x in rest.itertuples():
            if grp and grp[-1][-1].contig == x.contig and grp[-1][-1].strand == x.strand and x.gstart - max(y.gend for y in grp[-1]) <= 2000:
                grp[-1].append(x)
            else:
                grp.append([x])
        orfseq = read_fasta(GS / f"{tag}.orf.hits.faa")
        for gg in grp:
            best = min(gg, key=lambda y: y.iE)
            lid = f"{tag}:O{len(loci) + 1:03d}"
            s, e = min(y.gstart for y in gg), max(y.gend for y in gg)
            loci.append(dict(locus=lid, tag=tag, source="orf_only", contig=best.contig, contig_len=clen[best.contig],
                             start=s, end=e, strand=best.strand, n_exons=len(set(y.orf for y in gg)),
                             exons=",".join(sorted(set(f"{y.gstart}-{y.gend}" for y in gg))),
                             best_query=best.query, orf_hits=len(gg), orf_best_iE=best.iE,
                             contig_edge=s <= 100 or clen[best.contig] - e <= 100))
            # protein = concatenated ORF envelopes (+-10 aa) of distinct ORFs
            seqs = []
            for orf_id in dict.fromkeys(y.orf for y in sorted(gg, key=lambda y: y.gstart * (1 if best.strand == "+" else -1))):
                ys = [y for y in gg if y.orf == orf_id]
                a0, a1 = min(y.env_from for y in ys), max(y.env_to for y in ys)
                sq = orfseq[orf_id]
                seqs.append(sq[max(0, a0 - 11):a1 + 10])
            prots[lid] = "".join(seqs)
        df = pd.DataFrame(loci)
        allrows.append(df)
        print(tag, "miniprot loci:", (df.source == "miniprot").sum(), "orf-only:", (df.source == "orf_only").sum())
    L = pd.concat(allrows, ignore_index=True)
    with open(O / "locus_proteins.faa", "w") as f:
        for k, s in prots.items():
            if len(s) >= 20:
                f.write(f">{k}\n{s}\n")
    # classification
    sh(f"hmmscan --cpu {CPU} -E 10 --domE 10 --noali -o /dev/null --tblout {O}/loci_vs_OAF.tbl {S}/OAF_all.hmm {O}/locus_proteins.faa"
       if (S / "OAF_all.hmm.h3m").exists() else
       f"hmmpress -f {S}/OAF_all.hmm > /dev/null && hmmscan --cpu {CPU} -E 10 --domE 10 --noali -o /dev/null --tblout {O}/loci_vs_OAF.tbl {S}/OAF_all.hmm {O}/locus_proteins.faa")
    best = {}
    fn3 = {}
    for l in open(O / "loci_vs_OAF.tbl"):
        if l.startswith("#"):
            continue
        x = l.split()
        h, q, E, b = x[0], x[2], float(x[4]), float(x[5])
        if h == "OAF_FN3":
            fn3[q] = (E, b)
        elif q not in best or b > best[q][1]:
            best[q] = (h, b, E)
    sh(f"phmmer --cpu {CPU} --noali -E 1 --tblout {O}/loci_rbh.tbl -o /dev/null {O}/locus_proteins.faa {S}/rbh_ref.fa")
    rb = {}
    for l in open(O / "loci_rbh.tbl"):
        if l.startswith("#"):
            continue
        x = l.split()
        t, q, b = x[0], x[2], float(x[5])
        rb.setdefault(q, []).append((b, t))
    CORE = ["OAF18", "OAF16", "OAF45W", "OAF31", "OAF95", "OAFhtB"]
    rows = []
    for lid in L.locus:
        h = sorted(rb.get(lid, []), reverse=True)
        core = [x for x in h if x[1].startswith("FAM|") and x[1].split("|")[1] in CORE]
        onca = [x for x in h if x[1].startswith("FAM|OAFhtA")]
        bg = [x for x in h if x[1].startswith("BG|")]
        bs = best.get(lid, ("", float("nan"), float("nan")))
        rows.append(dict(locus=lid, protein_len=len(prots.get(lid, "")), best_subfamily_hmm=bs[0], best_subfamily_bits=bs[1],
                         best_subfamily_E=bs[2], fn3dom_E=fn3.get(lid, (float("nan"),))[0],
                         best_core_hit=core[0][1] if core else "", best_core_bits=core[0][0] if core else 0.0,
                         best_oncA_bits=onca[0][0] if onca else 0.0,
                         best_background_hit=bg[0][1] if bg else "", best_background_bits=bg[0][0] if bg else 0.0))
    C = pd.DataFrame(rows)
    L = L.merge(C, on="locus", how="left")
    hmm_ok = (L.best_subfamily_E <= INC_E) | (L.fn3dom_E <= INC_E)
    L["core_minus_background_bits"] = L.best_core_bits - L.best_background_bits
    L["class"] = "weak"
    L.loc[hmm_ok & (L.best_background_bits >= L[["best_core_bits", "best_oncA_bits"]].max(axis=1)), "class"] = "generic_FnIII"
    L.loc[hmm_ok & (L.best_oncA_bits > L.best_background_bits) & (L.best_oncA_bits >= L.best_core_bits), "class"] = "oncA_like"
    # core: same rule as for proteomes (subfamily HMM E <= INC_E and closer to core seeds than to
    # generic FnIII), plus a margin of >= 5 bits (the smallest margin among proteome members) and
    # >= 30 bits to a core seed (short partial translations otherwise pass on noise).
    core_ok = (L.best_core_bits > L.best_oncA_bits) & (L.core_minus_background_bits >= 5) & (L.best_core_bits >= 30)
    L.loc[(L.best_subfamily_E <= INC_E) & core_ok & (L.source == "miniprot"), "class"] = "core"
    L.loc[hmm_ok & core_ok & (L.source == "orf_only"), "class"] = "core_fragment"
    L.loc[hmm_ok & ~core_ok & (L["class"] == "weak") & (L.best_core_bits > L.best_background_bits), "class"] = "weak_core_like"
    # subfamily label of a core locus = subfamily of the best core seed hit
    L["subfamily"] = [h.split("|")[1] if c in ("core", "core_fragment") and h else "" for h, c in zip(L.best_core_hit, L["class"])]
    L.to_csv(O / "all_loci.tsv", sep="\t", index=False)
    keep = set(L[L["class"].isin(["core", "core_fragment"]) & ~L.tag.str.startswith("tsol")].locus)
    with open(O / "core_loci_nontsol.faa", "w") as f:  # input for 09_protein_features.py
        for k, s_ in prots.items():
            if k in keep and len(s_) >= 20:
                f.write(f">{k}\n{s_}\n")
    print(L.groupby(["tag", "source", "class"]).size().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main()
