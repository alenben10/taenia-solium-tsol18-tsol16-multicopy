#!/usr/bin/env python3
"""C1 (round 1): genome-wide per-gene annotation table for T. solium (WBPS19, 12,356 tsol_wbps genes).

One row per gene of data/proteomes/tsol_wbps.longest_isoform.faa. Columns (data dictionary in
README.md, section "Round-1 genome-wide screens"):
  structure   protein_length, starts_with_met, contig/start/end/strand, contig_gene_rank (order of the gene
              on its contig among all WBPS19 'gene' features), n_exons, exonic_bp, repeatmasker/dust overlap
  domains     Pfam 39 GA (results/domains/tsol_wbps.pfam.tsv): architecture (domains ordered by env_from),
              accessions, clans; te_pfam_domains / te_related (rule: te_pfam_accessions.tsv, screenlib)
  composition residues with frequency >= 0.15, Cys fraction, Ser+Thr fraction
  topology    DeepSig SP, PredGPI score, uniform TM count + topology class by the module-08 uniform rule
              (functions imported verbatim from workflow/08_adhesome/40_topology_classify.py), and
              secreted_or_surface_pred (secreted | gpi | sp_tm | tm_no_sp | none | unknown_nterm)
  orthology   root orthogroup (hog_N0/og), Taeniidae-level HOG (N7, OrthoFinder
              Phylogenetic_Hierarchical_Orthogroups/N7.tsv) with per-species N7 copy numbers, root copy numbers,
              phyletic classes and support, host similarity, best host hit, module-09 expansion flags
  membership  oaf_member / oncA_like (frozen membership via workflow/lib/family_membership.py, --membership), oaf_canonical_member
              (--reconciliation), adhesome_permissive / strict / primary family (--adhesome-master, fallback
              module-08 table), host_interface_family (--panel-membership; empty until agent A's table exists),
              pfam_host_interface_hint (reviewer-named Pfam families, from the Pfam table)
  expression  salmon TPM and NumReads in each of the 2 egg libraries, max / median TPM over the 31 cyst
              libraries, n cyst libraries >= 2 TPM, stage means (results/expression/gene_stage_summary.tsv),
              expression_reliability_flag (master table, adhesome genes only), salmon identical-gene collapse

Output: results/orthology/tsol_gene_annotation_genomewide.tsv (+ .run.json with input md5s, versions).
Run:    python workflow/09_orthology/20_gene_annotation_table.py [--membership current|round0]
"""
import argparse
import bisect
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import screenlib as sl  # noqa: E402

OUT = sl.RES / "tsol_gene_annotation_genomewide.tsv"
TAG = "tsol_wbps"


def overlap_frac(exons, iv_by_contig, contig):
    """fraction of exonic bp covered by intervals (merged per contig)"""
    iv = iv_by_contig.get(contig)
    tot = sum(b - a + 1 for a, b in exons)
    if not iv or tot == 0:
        return 0.0
    starts = iv["s"]
    cov = 0
    for a, b in exons:
        i = max(0, bisect.bisect_right(starts, a) - 1)
        while i < len(starts) and starts[i] <= b:
            s, e = starts[i], iv["e"][i]
            cov += max(0, min(b, e) - max(a, s) + 1)
            i += 1
    return cov / tot


TE_REPEAT_CLASS = re.compile(r"repeat_class=(LTR|LINE|SINE|DNA|RC|Retroposon)")


def gff_intervals(source, feature, attr_regex=None):
    d = defaultdict(list)
    import gzip
    with gzip.open(sl.WBPS_GFF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) > 8 and f[1] == source and f[2] == feature and (attr_regex is None or attr_regex.search(f[8])):
                d[f[0]].append((int(f[3]), int(f[4])))
    out = {}
    for c, v in d.items():
        m = sl.merge_intervals(v)
        out[c] = {"s": [a for a, _ in m], "e": [b for _, b in m]}
    return out


def composition(seq):
    n = len(seq) or 1
    c = Counter(seq)
    hi = sorted(((k, v / n) for k, v in c.items() if v / n >= 0.15), key=lambda x: -x[1])
    return (",".join(f"{k}{v:.2f}" for k, v in hi), round(c.get("C", 0) / n, 4),
            round((c.get("S", 0) + c.get("T", 0)) / n, 4))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--membership", default=sl.DEFAULT_MEMBERSHIP, choices=sl.MEMBERSHIP_VERSIONS)
    ap.add_argument("--reconciliation", default=str(sl.DEFAULT_RECON))
    ap.add_argument("--adhesome-master", default=str(sl.DEFAULT_MASTER))
    ap.add_argument("--panel-membership", default=str(sl.DEFAULT_PANEL))
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args()
    t0 = time.time()

    prot = sl.proteome(TAG)
    genes = sorted(prot)
    d = pd.DataFrame({"gene_id": genes})
    d["protein_length"] = [len(prot[g][1]) for g in genes]
    d["starts_with_met"] = [int(prot[g][1][:1] == "M") for g in genes]

    # ---------------- structure (GFF3)
    models = sl.wbps_gene_models()
    order = pd.DataFrame([(g, m["contig"], m["start"], m["end"]) for g, m in models.items()],
                         columns=["g", "c", "s", "e"]).sort_values(["c", "s", "e", "g"])
    order["rank"] = order.groupby("c").cumcount()
    rank = dict(zip(order.g, order["rank"]))
    rm = gff_intervals("repeatmasker", "repeat_region")
    rmte = gff_intervals("repeatmasker", "repeat_region", TE_REPEAT_CLASS)   # classified TE repeats only
    du = gff_intervals("dust", "low_complexity_region")
    cols = defaultdict(list)
    for g in genes:
        m = models.get(g)
        if m is None:
            for k in ("contig", "start", "end", "strand", "contig_gene_rank", "n_exons", "exonic_bp",
                      "repeatmasker_exon_overlap_frac", "repeatmasker_te_class_exon_overlap_frac",
                      "dust_lowcomplexity_exon_overlap_frac"):
                cols[k].append(np.nan)
            continue
        ex = sl.merge_intervals(m["exons"]) if m["exons"] else [(m["start"], m["end"])]
        cols["contig"].append(m["contig"])
        cols["start"].append(m["start"])
        cols["end"].append(m["end"])
        cols["strand"].append(m["strand"])
        cols["contig_gene_rank"].append(rank[g])
        cols["n_exons"].append(len(ex))
        cols["exonic_bp"].append(sum(b - a + 1 for a, b in ex))
        cols["repeatmasker_exon_overlap_frac"].append(round(overlap_frac(ex, rm, m["contig"]), 4))
        cols["repeatmasker_te_class_exon_overlap_frac"].append(round(overlap_frac(ex, rmte, m["contig"]), 4))
        cols["dust_lowcomplexity_exon_overlap_frac"].append(round(overlap_frac(ex, du, m["contig"]), 4))
    for k, v in cols.items():
        d[k] = v

    # ---------------- Pfam + TE
    pf = pd.read_csv(sl.REPO / f"results/domains/{TAG}.pfam.tsv", sep="\t", dtype={"gene_id": str})
    pf = pf.sort_values(["gene_id", "env_from", "env_to"])
    te_flag, te_ctx, te_tab = sl.load_te_accessions()
    te_name = dict(zip(te_tab.pfam_acc, te_tab.pfam_name))
    arch = pf.groupby("gene_id").pfam_name.apply(lambda x: "-".join(x))
    accs = pf.groupby("gene_id").pfam_acc.apply(lambda x: ";".join(dict.fromkeys(x)))
    clans = pf[pf.clan_acc.notna()].groupby("gene_id").apply(
        lambda x: ";".join(dict.fromkeys(f"{a}:{b}" for a, b in zip(x.clan_acc, x.clan_name))), include_groups=False)
    d["pfam_architecture"] = d.gene_id.map(arch).fillna("")
    d["pfam_accessions"] = d.gene_id.map(accs).fillna("")
    d["pfam_clans"] = d.gene_id.map(clans).fillna("")
    d["n_pfam_domains"] = d.gene_id.map(pf.groupby("gene_id").size()).fillna(0).astype(int)
    accset = {g: set(x.split(";")) if x else set() for g, x in zip(d.gene_id, d.pfam_accessions)}
    d["te_pfam_domains"] = [";".join(sorted(te_name[x] for x in accset[g] if x in te_flag)) for g in d.gene_id]
    d["te_related"] = [int(sl.te_flag_gene(accset[g], te_flag, te_ctx)) for g in d.gene_id]
    d["pfam_host_interface_hint"] = [";".join(v for k, v in sl.PFAM_HOST_INTERFACE_HINT.items() if k in accset[g])
                                     for g in d.gene_id]
    comp = [composition(prot[g][1]) for g in genes]
    d["composition_ge15pct"] = [c[0] for c in comp]
    d["frac_cys"] = [c[1] for c in comp]
    d["frac_ser_thr"] = [c[2] for c in comp]

    # ---------------- topology (module-08 uniform rule)
    rules = sl.load_module08_rules()
    ds, gp = sl.read_deepsig(TAG), sl.read_predgpi(TAG)
    tp = defaultdict(list)
    for g in genes:
        sid, seq = prot[g]
        sp_u, gpi_u, segs, tcl = sl.uniform_topology(seq, ds.get(sid), gp.get(sid), rules)
        tp["sp_deepsig"].append("yes" if sid in ds else "no")
        tp["sp_deepsig_end"].append(ds.get(sid, np.nan))
        tp["sp_uniform"].append(sp_u)
        tp["predgpi_score"].append(gp.get(sid, np.nan))
        tp["gpi_uniform"].append("yes" if gpi_u else "no")
        tp["n_tm_uniform"].append(len(segs))
        tp["tm_segments_uniform"].append(";".join(f"{x}-{y}" for x, y, _ in segs))
        tp["topology_class_uniform"].append(tcl)
        tp["secreted_or_surface_pred"].append(sl.secreted_or_surface_pred(sp_u, tcl))
    for k, v in tp.items():
        d[k] = v
    d["secretory_sp"] = d.secreted_or_surface_pred.isin(sl.SECRETORY).astype(int)

    # ---------------- orthology
    go = pd.read_csv(sl.RES / "tsol_gene_orthology.tsv", sep="\t", dtype=str, keep_default_na=False)
    keep = ["gene_id", "hog_N0", "og", "hog_Taeniidae", "hog_Taenia", "hog_Cestoda"] + \
           [f"n_{s}" for s in sl.SPECIES] + \
           ["n_species", "phyletic_class", "phyletic_support", "phyletic_class_blast", "phyletic_class_robust",
            "missing_expected_species", "host_similarity_class", "host_best_hit", "host_rbh", "rbh_any_host",
            "expansion_flag", "expansion_artefact_check", "hsap_orthologues", "sscr_orthologues"]
    go = go[keep].rename(columns={f"n_{s}": f"root_n_{s}" for s in sl.SPECIES})
    d = d.merge(go, on="gene_id", how="left")
    n7 = pd.read_csv(sl.OF_DIR / "Phylogenetic_Hierarchical_Orthogroups/N7.tsv", sep="\t", dtype=str)
    n7 = n7.rename(columns={c: c.replace(".fa", "") for c in n7.columns})
    g2n7, n7cnt = {}, {}
    for r in n7.itertuples(index=False):
        rr = r._asdict()
        cnt = {}
        for s in sl.TAENIIDAE:
            ids = sl.split_ids(rr.get(s))
            cnt[s] = len(ids)
            if s == TAG:
                for x in ids:
                    g2n7[x.split("|", 1)[1]] = rr["HOG"]
        n7cnt[rr["HOG"]] = cnt
    d["hog_N7_Taeniidae"] = d.gene_id.map(g2n7).fillna("")
    for s in sl.TAENIIDAE:
        d[f"n7_n_{s}"] = [n7cnt[h][s] if h else 0 for h in d.hog_N7_Taeniidae]
    d["n7_total_taeniid"] = d[[f"n7_n_{s}" for s in sl.TAENIIDAE]].sum(axis=1)
    mism = (d.hog_N7_Taeniidae != d.hog_Taeniidae.fillna("")).sum()
    assert mism == 0, f"N7 HOG vs module-09 hog_Taeniidae mismatches: {mism}"
    d = d.drop(columns=["hog_Taeniidae"])

    # ---------------- membership (INPUT tables)
    oaf = sl.load_membership(a.membership, "OAF", [TAG])
    onc = sl.load_membership(a.membership, "oncA_like", [TAG])
    d["oaf_member"] = [int((TAG, g) in oaf) for g in d.gene_id]
    d["oncA_like"] = [int((TAG, g) in onc) for g in d.gene_id]
    fc = sl.membership_class(a.membership)
    d["antigen_family_class"] = [fc.get((TAG, g), "") for g in d.gene_id]   # r1: OAF_member|OAF_oncA_mixed|oncA_like
    rp = Path(a.reconciliation)
    if rp.exists():
        rc = pd.read_csv(rp, sep="\t", dtype=str)
        if "canonical_member" in rc.columns:      # round-0 layout of module 11's reconciliation table
            cm = dict(zip(rc.gene_id, rc.canonical_member.map({"True": 1, "False": 0})))
        else:                                      # round-1 layout: OAF unit-bearing = OAF_only + OAF_oncA_mixed
            cm = dict(zip(rc.gene_id, rc.count_class.isin(["OAF_only", "OAF_oncA_mixed"]).astype(int)))
        d["oaf_canonical_member"] = d.gene_id.map(cm).fillna(0).astype(int)
    else:
        d["oaf_canonical_member"] = np.nan
    mp = Path(a.adhesome_master)
    if mp.exists():
        ms = pd.read_csv(mp, sep="\t", dtype=str, keep_default_na=False)
        ms = ms[ms.gene_id.isin(set(genes))].drop_duplicates("gene_id")
        src = "master"
        perm = dict(zip(ms.gene_id, ms.in_permissive))
        strict = dict(zip(ms.gene_id, ms.in_strict))
        pfam_ = dict(zip(ms.gene_id, ms.primary_family))
        acl = dict(zip(ms.gene_id, ms.architecture_class))
        erf = dict(zip(ms.gene_id, ms.expression_reliability_flag))
    else:
        ms = pd.read_csv(sl.DEFAULT_M08, sep="\t", dtype=str, keep_default_na=False)
        ms = ms[ms.species_tag == TAG]
        src = "module08"
        perm = dict(zip(ms.gene_id, ms.in_permissive))
        strict = dict(zip(ms.gene_id, ms.in_strict))
        pfam_ = dict(zip(ms.gene_id, ms.primary_family))
        acl = dict(zip(ms.gene_id, ms.architecture_class))
        erf = {}
    d["adhesome_permissive"] = d.gene_id.map(perm).replace("", "0").fillna("0").astype(int)
    d["adhesome_strict"] = d.gene_id.map(strict).replace("", "0").fillna("0").astype(int)
    d["adhesome_primary_family"] = d.gene_id.map(pfam_).fillna("")
    d.loc[d.adhesome_permissive == 0, "adhesome_primary_family"] = ""
    d["adhesome_architecture_class"] = d.gene_id.map(acl).fillna("")
    d.loc[d.adhesome_permissive == 0, "adhesome_architecture_class"] = ""
    d["adhesome_source"] = src
    panel = sl.load_panel(a.panel_membership)
    if panel is not None:
        pt = panel[panel.tag == TAG].groupby("gene_id").panel_family.apply(lambda x: ";".join(sorted(set(x))))
        d["host_interface_family"] = d.gene_id.map(pt).fillna("")
    else:
        d["host_interface_family"] = ""

    # ---------------- expression
    tpm = pd.read_csv(sl.REPO / "results/expression/salmon_gene_tpm.tsv", sep="\t", index_col=0)
    cnt = pd.read_csv(sl.REPO / "results/expression/salmon_gene_counts.tsv", sep="\t", index_col=0)
    cyst = [c for c in tpm.columns if c not in sl.EGG_LIBS]
    samples = pd.read_csv(sl.REPO / "manifests/rnaseq_samples.tsv", sep="\t", dtype=str)
    assert len(cyst) == 31 and set(cyst) <= set(samples.run), "expected 31 cyst libraries"
    tpm, cnt = tpm.reindex(genes), cnt.reindex(genes)
    for lib in sl.EGG_LIBS:
        d[f"egg_TPM_{lib}"] = tpm[lib].values
    for lib in sl.EGG_LIBS:
        d[f"egg_NumReads_{lib}"] = cnt[lib].values
    d["egg_mean_TPM"] = tpm[sl.EGG_LIBS].mean(axis=1).values
    d["cyst_max_TPM"] = tpm[cyst].max(axis=1).values
    d["cyst_median_TPM"] = tpm[cyst].median(axis=1).values
    d["cyst_n_libs_TPM_ge2"] = pd.array((tpm[cyst] >= 2).sum(axis=1).values, dtype="Int64")
    d.loc[tpm[cyst].isna().all(axis=1).values, "cyst_n_libs_TPM_ge2"] = pd.NA
    stg = pd.read_csv(sl.REPO / "results/expression/gene_stage_summary.tsv", sep="\t", index_col=0)
    mcols = [c for c in stg.columns if c.startswith("mean_TPM__")]
    stg = stg.reindex(genes)
    for c in mcols:
        d[c] = stg[c].values
    cyst_stage = [c for c in mcols if c != "mean_TPM__egg"]
    d["cyst_max_stage_mean_TPM"] = stg[cyst_stage].max(axis=1).values
    allna = stg[cyst_stage].isna().all(axis=1)
    mx = stg[cyst_stage].fillna(-1).idxmax(axis=1).str.replace("mean_TPM__", "")
    d["cyst_max_stage"] = mx.where(~allna, "").values
    d["salmon_identical_genes_collapsed_here"] = stg["identical_sequence_genes_collapsed_here"].fillna("").values
    col = pd.read_csv(sl.REPO / "results/expression/salmon_collapsed_identical_genes.tsv", sep="\t", dtype=str)
    d["salmon_collapsed_onto"] = d.gene_id.map(dict(zip(col.collapsed_identical_gene_id,
                                                        col.retained_gene_id))).fillna("")
    d["expression_reliability_flag"] = d.gene_id.map(erf).fillna("")

    d = d.sort_values("gene_id").reset_index(drop=True)
    assert len(d) == 12356 and d.gene_id.is_unique, len(d)
    sl.write_tsv(d, a.out)
    run = dict(script="workflow/09_orthology/20_gene_annotation_table.py", output=str(Path(a.out).name),
               n_genes=len(d), versions=sl.tool_versions(),
               adhesome_source=src, panel_membership_present=panel is not None,
               inputs=sl.membership_inputs_record(membership=a.membership,
                                                  reconciliation=a.reconciliation,
                                                  adhesome_master=a.adhesome_master,
                                                  panel_membership=a.panel_membership,
                                                  te_pfam_accessions=sl.TE_TABLE,
                                                  pfam=sl.REPO / f"results/domains/{TAG}.pfam.tsv",
                                                  tsol_gene_orthology=sl.RES / "tsol_gene_orthology.tsv",
                                                  salmon_tpm=sl.REPO / "results/expression/salmon_gene_tpm.tsv",
                                                  salmon_counts=sl.REPO / "results/expression/salmon_gene_counts.tsv"))
    sl.write_json(run, Path(a.out).with_suffix(".run.json"))
    print(f"wrote {a.out}: {len(d)} genes, {d.shape[1]} columns; secretory {d.secretory_sp.sum()}, "
          f"TE-related {d.te_related.sum()}, OAF {d.oaf_member.sum()}, oncA-like {d.oncA_like.sum()}; "
          f"{time.time() - t0:.0f} s",
          file=sys.stderr)


if __name__ == "__main__":
    main()
