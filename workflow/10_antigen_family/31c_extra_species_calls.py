#!/usr/bin/env python3
"""Phase 2b item 1: FINAL family calls on the extra species with the frozen classifier
(22_classify_units.py, unmodified; rule: r1_family_rule.tsv, docs/r1_membership.md).

(a) Proteomes: T. crassiceps (GCA_023375655.1), H. diminuta (GCA_056153285.1 and WBPS19 PRJEB30942),
    H. nana (WBPS19 PRJEB508) -> gene classes (same columns as family_union_genes.tsv).
(b) Genomes (dcan, mexp, tpis, thyd, tcra, hdim, hnan): loci built from the raw r1 genome search
    (31_genome_search_r1.sh) with the locus rule of 06_call_loci.py:
      * miniprot alignments with query coverage >= 0.3, ranked by AS; greedy: an alignment whose CDS overlaps an
        accepted representative (same contig and strand) by >= 30 % of the shorter CDS joins it, otherwise it
        becomes a new locus; locus protein = representative translation ('*' -> X);
      * six-frame ORF domain hits (OAF per-type / oncA / OAF_FN3 models; NOT Pfam fn3) >= 26 bits: 06 used
        i-E <= 1e-3 at the per-genome default Z; in the production ORF searches those hits have >= 25.8-27.1
        domain bits (tsol_wbps, tsag, tmul, emul, htae), so 26 bits reproduces the 06 criterion at fixed Z
        that overlap no miniprot locus are merged per contig and strand when <= 2 kb apart into ORF-only loci;
        locus protein = concatenation of the ORF domain envelopes +-10 aa (06_call_loci.py);
      * locus proteins (>= 20 aa) are classified with 22_classify_units.py exactly as 25_apply_rule.py does for
        the 13 original genomes (loci_<tag>.faa).
    Arrays: loci of a class on the same contig within 50 kb of each other (single linkage, any strand).
    D. caninum: loci on the 659 T. multiceps-derived contigs (31b/37b list) are flagged; primary counts exclude them.
Outputs (results/antigen_family/): extra_species_family_calls.tsv, extra_species_family_counts.tsv,
    nontaeniid_OAF_like_candidates_extra_species.tsv; work: data/antigen_family/genome_search_r1/phase2b/classified/
Run:  nice -n 10 python3 -I workflow/10_antigen_family/31c_extra_species_calls.py [--cpu 1]
"""
import argparse, collections, importlib, importlib.util, os, re, subprocess, sys, tempfile
from pathlib import Path

import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, RES = C.ROOT, C.RES
spec = importlib.util.spec_from_file_location("cls22", Path(__file__).resolve().parent / "22_classify_units.py")
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
G = ROOT / "data/antigen_family/genome_search_r1"
W = G / "phase2b"; CL = W / "classified"; CL.mkdir(parents=True, exist_ok=True)
SPECIES = {"tcra": ("Taenia crassiceps", "Taeniidae (Cyclophyllidea)", True), "tpis": ("Taenia pisiformis", "Taeniidae (Cyclophyllidea)", True),
           "thyd": ("Taenia hydatigena", "Taeniidae (Cyclophyllidea)", True),
           "dcan": ("Dipylidium caninum", "Dipylidiidae (Cyclophyllidea)", False),
           "mexp": ("Moniezia expansa", "Anoplocephalidae (Cyclophyllidea)", False),
           "hdim": ("Hymenolepis diminuta", "Hymenolepididae (Cyclophyllidea)", False),
           "hdim_wbps": ("Hymenolepis diminuta", "Hymenolepididae (Cyclophyllidea)", False),
           "hnan": ("Hymenolepis nana", "Hymenolepididae (Cyclophyllidea)", False),
           "tsag": ("Taenia saginata", "Taeniidae (Cyclophyllidea)", True), "emul": ("Echinococcus multilocularis", "Taeniidae (Cyclophyllidea)", True)}
PROT_TAGS = ["tcra", "hdim", "hdim_wbps", "hnan"]
GENOME_TAGS = ["dcan", "mexp", "tpis", "thyd", "tcra", "hdim", "hnan"]
CONTROL_TAGS = ["tsag", "emul"]  # positive control: same locus builder + classifier vs locus_membership_r1.tsv
ORF_MIN_BITS = 26  # = bit-score equivalent of 06's i-E <= 1e-3 (min domain bits of such hits: 25.8-27.1 in tsol_wbps/tsag/tmul/emul/htae)
FAMILY = ["OAF_member", "OAF_oncA_mixed", "oncA_like", "family_associated_noFnIII", "FnIII_ambiguous"]
ARRAY_GAP = 50000


def contig_lengths(tag):
    f = ROOT / f"data/antigen_family/genomes_r1/{tag}/{tag}.fa.fai"
    if not f.exists():
        f = ROOT / f"data/antigen_family/genomes/{tag}.fa.fai"
    return {l.split()[0]: int(l.split()[1]) for l in open(f)}


def build_loci(tag):
    mp = pd.read_csv(G / f"{tag}.miniprot_raw.tsv", sep="\t")
    prot = {k.split("|")[1]: v for k, v in C.read_fasta(G / f"{tag}.miniprot_proteins.faa").items()}
    clen = contig_lengths(tag)
    mp = mp[mp.qcov >= 0.3].copy()
    mp["cds"] = [[tuple(map(int, e.split("-"))) for e in str(x).split(",")] for x in mp.exons]
    mp["cds_len"] = [sum(b - a + 1 for a, b in c) for c in mp.cds]
    mp = mp.sort_values(["AS", "aln_id"], ascending=[False, True], kind="mergesort")
    reps = []

    def ovl(a, b):
        return sum(max(0, min(e1, e2) - max(s1, s2) + 1) for s1, e1 in a for s2, e2 in b)
    for r in mp.itertuples():
        best, bo = None, 0
        for x in reps:
            if x["contig"] == r.contig and x["strand"] == r.strand:
                o = ovl(x["cds"], r.cds)
                if o >= 0.3 * min(x["cds_len"], r.cds_len) and o > bo:
                    best, bo = x, o
        if best is None:
            reps.append(dict(contig=r.contig, strand=r.strand, start=r.start, end=r.end, cds=r.cds, cds_len=r.cds_len, aln_id=r.aln_id,
                             query=r.query, qcov=r.qcov, identity=r.identity, AS=r.AS, n_support=1, qs=r.q_from, qe=r.q_to, qlen=r.qlen,
                             frameshift=r.frameshift, stopcodon=r.stopcodon))
        else:
            best["n_support"] += 1
    od = pd.read_csv(G / f"{tag}.orf_domains_raw.tsv", sep="\t")
    od = od[(od.model != "fn3") & (od.dom_bits >= ORF_MIN_BITS)]
    orfseq = C.read_fasta(G / f"{tag}.orf.hits.faa")
    loci, prots, used = [], {}, set()
    for r in sorted(reps, key=lambda r: (r["contig"], r["start"])):
        o = od[(od.contig == r["contig"]) & (od.strand == r["strand"]) & (od.g_to >= r["start"]) & (od.g_from <= r["end"])]
        used.update(o.index)
        edge = r["cds"][0][0] <= 100 or clen[r["contig"]] - r["cds"][-1][1] <= 100
        m5, m3 = r["qs"] - 1, r["qlen"] - r["qe"]
        off = ((m5 * 3 > r["start"] - 1) or (m3 * 3 > clen[r["contig"]] - r["end"])) if r["strand"] == "+" else \
              ((m5 * 3 > clen[r["contig"]] - r["end"]) or (m3 * 3 > r["start"] - 1))
        lid = f"{tag}:L{len(loci) + 1:03d}"
        loci.append(dict(locus=lid, tag=tag, source="miniprot", contig=r["contig"], contig_len=clen[r["contig"]], start=r["start"],
                         end=r["end"], strand=r["strand"], n_exons=len(r["cds"]), best_query=r["query"], qcov=r["qcov"],
                         identity_to_query=r["identity"], AS=r["AS"], frameshift=r["frameshift"], stopcodon=r["stopcodon"],
                         n_support_alns=r["n_support"], orf_hits=len(o), contig_edge=bool(edge or off)))
        prots[lid] = prot.get(r["aln_id"], "").replace("*", "X").rstrip("X")
    rest = od[~od.index.isin(used)].sort_values(["contig", "strand", "g_from"])
    grp = []
    for x in rest.itertuples():
        if grp and grp[-1][-1].contig == x.contig and grp[-1][-1].strand == x.strand and x.g_from - max(y.g_to for y in grp[-1]) <= 2000:
            grp[-1].append(x)
        else:
            grp.append([x])
    for gg in grp:
        best = max(gg, key=lambda y: y.dom_bits)
        s, e = min(y.g_from for y in gg), max(y.g_to for y in gg)
        lid = f"{tag}:O{len(loci) + 1:03d}"
        loci.append(dict(locus=lid, tag=tag, source="orf_only", contig=best.contig, contig_len=clen[best.contig], start=s, end=e,
                         strand=best.strand, n_exons=len(set(y.orf_id for y in gg)), best_query=best.model, orf_hits=len(gg),
                         contig_edge=s <= 100 or clen[best.contig] - e <= 100))
        seqs = []
        for oid in dict.fromkeys(y.orf_id for y in sorted(gg, key=lambda y: y.g_from * (1 if best.strand == "+" else -1))):
            ys = [y for y in gg if y.orf_id == oid]
            a0, a1 = min(y.env_from for y in ys), max(y.env_to for y in ys)
            seqs.append(orfseq[oid][max(0, a0 - 11):a1 + 10])
        prots[lid] = "".join(seqs)
    return pd.DataFrame(loci), prots


def arrays(df, cls_mask):
    """single-linkage arrays of loci (any strand) on a contig: a locus joins the current array if it starts
    <= ARRAY_GAP bp after the end of the previous locus; returns (array id per locus, list of array sizes)"""
    aid, sizes = {}, []
    x = df[cls_mask].sort_values(["contig", "start", "end"])
    for ctg, g in x.groupby("contig", sort=True):
        cur, last_end, k = [], None, 0
        for r in g.itertuples():
            if cur and r.start - last_end > ARRAY_GAP:
                sizes.append(len(cur)); cur = []; k += 1
            cur.append(r.locus)
            last_end = r.end if last_end is None or not cur[:-1] else max(last_end, r.end)
            aid[r.locus] = f"{ctg}#{k + 1}"
        if cur:
            sizes.append(len(cur))
    return aid, sizes


def sigpep(seqs):
    """EMBOSS sigcleave (von Heijne) top site per sequence: (cleavage after, score) if score >= 3.5 and site 14-40"""
    env_ = _ap.env_prefix("adhesome-antigen")
    ev = dict(os.environ, EMBOSS_ACDROOT=f"{env_}/share/EMBOSS/acd/", EMBOSS_DATA=f"{env_}/share/EMBOSS/data/")
    out = {}
    with tempfile.TemporaryDirectory() as td:
        for k, v in seqs.items():
            tf = Path(td) / "q.fa"; tf.write_text(f">q\n{v}\n")
            r = subprocess.run(["nice", "-n", "10", f"{env_}/bin/_sigcleave", "-auto", "-sequence", str(tf), "-minweight", "3.5",
                                "-outfile", "stdout", "-rformat2", "excel"], env=ev, stdin=subprocess.DEVNULL, capture_output=True, text=True)
            best = None
            for l in r.stdout.splitlines():
                x = l.split("\t")
                if len(x) > 3 and x[0] == "q":
                    e, sc = int(x[2]), float(x[3])
                    if 14 <= e <= 40 and (best is None or sc > best[1]):
                        best = (e, sc)
            out[k] = f"cleave_after_{best[0]}:score_{best[1]:.1f}" if best else "none"
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cpu", default="1"); a = ap.parse_args()
    bad = set((ROOT / "data/antigen_family/r1_recall/bridging/dcan_excluded_contigs.txt").read_text().split())
    calls, counts, unitrows = [], [], []
    # ---------------- (a) proteomes ----------------
    for t in PROT_TAGS:
        sp, fam, taen = SPECIES[t]
        out = CL / f"{t}.proteome"
        if not Path(str(out) + ".proteins.tsv").exists():
            print("classify proteome", t, flush=True)
            K.classify(W / f"{t}.proteome.faa", t, out, a.cpu, sp)
        P = pd.read_csv(str(out) + ".proteins.tsv", sep="\t")
        U = pd.read_csv(str(out) + ".units.tsv", sep="\t")
        n_genes = int(P.n_proteins_in_input.iloc[0]) if len(P) else len(C.read_fasta(W / f"{t}.proteome.faa"))
        P["level"] = "proteome"; P["species"] = sp; P["family_order"] = fam
        P["tag"] = t  # NCBI / WBPS protein ids carry no '<tag>|' prefix
        calls.append(P[P.family_class.isin(FAMILY)])
        unitrows.append(U.assign(level="proteome", source_tag=t))
        vc = P.family_class.value_counts()
        oaf = P[P.family_class.isin(["OAF_member", "OAF_oncA_mixed"])]
        onc = P[P.family_class.isin(["oncA_like", "OAF_oncA_mixed"])]
        row = dict(tag=t, species=sp, family_order=fam, level="proteome", assembly_or_annotation=t, genes_or_loci_searched=n_genes,
                   OAF_total=len(oaf), OAF_canonical_small_antigen=int(oaf.canonical_small_antigen.astype(bool).sum()),
                   OAF_with_generic_FnIII_units=int((oaf.n_generic_units > 0).sum()), OAF_oncA_mixed=int(vc.get("OAF_oncA_mixed", 0)),
                   oncA_like_total=len(onc), oncA_only=int(vc.get("oncA_like", 0)),
                   family_associated_noFnIII=int(vc.get("family_associated_noFnIII", 0)), FnIII_ambiguous=int(vc.get("FnIII_ambiguous", 0)),
                   generic_FnIII=int(vc.get("generic_FnIII", 0)))
        for k in ["OAF_total", "OAF_canonical_small_antigen", "oncA_like_total", "family_associated_noFnIII", "FnIII_ambiguous"]:
            row[f"{k}_per_10k_genes"] = round(1e4 * row[k] / n_genes, 2)
        fu = U[U.unit_class.isin(["OAF", "oncA_like"])]
        row.update(n_family_units=len(fu), n_family_units_complete=int((fu.unit_coverage >= 0.7).sum()))
        counts.append(row)
    # ---------------- (b) genomes ----------------
    for t in GENOME_TAGS + CONTROL_TAGS:
        sp, fam, taen = SPECIES[t]
        L, prots = build_loci(t)
        L["on_contaminant_contig"] = L.contig.isin(bad) if t == "dcan" else False
        fa = CL / f"loci_{t}.faa"
        C.write_fasta({k: v for k, v in prots.items() if len(v) >= 20}, fa)
        out = CL / f"loci_{t}"
        if not Path(str(out) + ".proteins.tsv").exists():
            print("classify loci", t, len(L), flush=True)
            K.classify(fa, t, out, a.cpu, sp)
        P = pd.read_csv(str(out) + ".proteins.tsv", sep="\t").rename(columns={"protein": "locus"})
        U = pd.read_csv(str(out) + ".units.tsv", sep="\t")
        L = L.merge(P.drop(columns=["tag", "gene_id"]), on="locus", how="left")
        L["family_class"] = L.family_class.fillna("none")
        L["length"] = L.locus.map(lambda k: len(prots.get(k, "")))
        for cname, mask in (("OAF", L.family_class.isin(["OAF_member", "OAF_oncA_mixed"])), ("oncA", L.family_class.isin(["oncA_like", "OAF_oncA_mixed"]))):
            aid, _ = arrays(L[~L.on_contaminant_contig], mask[~L.on_contaminant_contig])
            L[f"{cname}_array"] = L.locus.map(aid)
        L["level"] = "genome"; L["species"] = sp; L["family_order"] = fam
        L.to_csv(CL / f"loci_{t}.loci.tsv", sep="\t", index=False, na_rep="NA")
        if t in CONTROL_TAGS:
            ref = pd.read_csv(RES / "locus_membership_r1.tsv", sep="\t"); ref = ref[ref.tag == t]
            for lab_, sub, src in (("r1_locus_builder_31c", L, "this script"), ("locus_membership_r1", ref, "06 + 25 (production)")):
                counts.append(dict(tag=t, species=sp, family_order=fam, level="genome_positive_control", assembly_or_annotation=lab_,
                                   genes_or_loci_searched=len(sub), n_loci_miniprot=int((sub.source == "miniprot").sum()),
                                   n_loci_orf_only=int((sub.source == "orf_only").sum()),
                                   OAF_total=int(sub.family_class.isin(["OAF_member", "OAF_oncA_mixed"]).sum()),
                                   oncA_like_total=int(sub.family_class.isin(["oncA_like", "OAF_oncA_mixed"]).sum()),
                                   FnIII_ambiguous=int((sub.family_class == "FnIII_ambiguous").sum()), generic_FnIII=int((sub.family_class == "generic_FnIII").sum())))
            continue
        calls.append(L[L.family_class.isin(FAMILY)])
        unitrows.append(U.assign(level="genome", source_tag=t).merge(L[["locus", "on_contaminant_contig"]], left_on="protein", right_on="locus", how="left"))
        for variant, sub in ([("primary_excluding_contaminant_contigs", L[~L.on_contaminant_contig]), ("all_contigs", L)] if t == "dcan"
                             else [("all_contigs", L)]):
            oaf = sub[sub.family_class.isin(["OAF_member", "OAF_oncA_mixed"])]
            onc = sub[sub.family_class.isin(["oncA_like", "OAF_oncA_mixed"])]
            vc = sub.family_class.value_counts()
            ao, so = arrays(sub, sub.family_class.isin(["OAF_member", "OAF_oncA_mixed"]))
            an, sn = arrays(sub, sub.family_class.isin(["oncA_like", "OAF_oncA_mixed"]))
            fu = U[U.unit_class.isin(["OAF", "oncA_like"]) & U.protein.isin(sub.locus)]
            counts.append(dict(tag=t, species=sp, family_order=fam, level="genome", assembly_or_annotation=variant,
                               genes_or_loci_searched=len(sub), n_loci_miniprot=int((sub.source == "miniprot").sum()),
                               n_loci_orf_only=int((sub.source == "orf_only").sum()),
                               OAF_total=len(oaf), OAF_canonical_small_antigen=int(oaf.canonical_small_antigen.astype(bool).sum()),
                               OAF_with_generic_FnIII_units=int((oaf.n_generic_units > 0).sum()), OAF_oncA_mixed=int(vc.get("OAF_oncA_mixed", 0)),
                               OAF_complete_alignment_loci=int(((oaf.source == "miniprot") & (oaf.qcov >= 0.9) & (oaf.frameshift == 0) & (oaf.stopcodon == 0)).sum()),
                               OAF_orf_only_loci=int((oaf.source == "orf_only").sum()),
                               oncA_like_total=len(onc), oncA_only=int(vc.get("oncA_like", 0)),
                               family_associated_noFnIII=int(vc.get("family_associated_noFnIII", 0)), FnIII_ambiguous=int(vc.get("FnIII_ambiguous", 0)),
                               generic_FnIII=int(vc.get("generic_FnIII", 0)),
                               OAF_n_arrays_ge2=sum(1 for x in so if x >= 2), OAF_loci_in_arrays=sum(x for x in so if x >= 2), OAF_largest_array=max(so) if so else 0,
                               oncA_n_arrays_ge2=sum(1 for x in sn if x >= 2), oncA_loci_in_arrays=sum(x for x in sn if x >= 2), oncA_largest_array=max(sn) if sn else 0,
                               n_family_units=len(fu), n_family_units_complete=int((fu.unit_coverage >= 0.7).sum())))
    Cl = pd.concat(calls, ignore_index=True)
    first = ["level", "tag", "species", "family_order", "locus", "protein", "gene_id", "source", "contig", "start", "end", "strand",
             "on_contaminant_contig", "length", "family_class"]
    Cl = Cl[[c for c in first if c in Cl] + [c for c in Cl.columns if c not in first]]
    Cl.to_csv(RES / "extra_species_family_calls.tsv", sep="\t", index=False, na_rep="NA")
    Ct = pd.DataFrame(counts)
    Ct.to_csv(RES / "extra_species_family_counts.tsv", sep="\t", index=False, na_rep="NA")
    # ---------------- non-taeniid OAF-like candidates (do not call, do not hide) ----------------
    Ua = pd.concat(unitrows, ignore_index=True)
    nt = Ua[~Ua.source_tag.isin(["tcra", "tpis", "thyd"])]
    cand = nt[(nt.top_class == "OAF") | (nt.class_OAF_bits >= 20)].copy()
    seqs = {}
    for t in PROT_TAGS:
        seqs.update(C.read_fasta(W / f"{t}.proteome.faa"))
    for t in GENOME_TAGS:
        seqs.update(C.read_fasta(CL / f"loci_{t}.faa"))
    cand["protein_len"] = cand.protein.map(lambda k: len(seqs.get(k, "")))
    cand["signal_peptide_like_Nterm"] = cand.protein.map(sigpep({k: seqs[k] for k in cand.protein.unique() if k in seqs}))
    cand["unit_complete"] = cand.unit_coverage >= 0.7
    keep = ["level", "source_tag", "protein", "on_contaminant_contig", "protein_len", "unit_id", "unit_start", "unit_end", "unit_len",
            "unit_complete", "unit_coverage", "best_detector", "best_detector_bits", "class_OAF_bits", "class_oncA_like_bits",
            "class_generic_FnIII_bits", "best_OAF_ref", "best_generic_FnIII_ref", "top_class", "unit_class", "margin", "signal_peptide_like_Nterm"]
    cand = cand[[c for c in keep if c in cand]].sort_values(["class_OAF_bits"], ascending=False)
    gl = pd.concat([pd.read_csv(CL / f"loci_{t}.loci.tsv", sep="\t") for t in GENOME_TAGS], ignore_index=True)
    cand = cand.merge(gl[["locus", "contig", "start", "end", "strand", "source"]], left_on="protein", right_on="locus", how="left").drop(columns="locus")
    cand.to_csv(RES / "nontaeniid_OAF_like_candidates_extra_species.tsv", sep="\t", index=False, na_rep="NA")
    pd.set_option("display.width", 250)
    print(Ct.to_string())
    print(cand.head(20).to_string())


if __name__ == "__main__":
    main()
