#!/usr/bin/env python3
"""Gene-family expansions (CAFE5 + explicit rules + artefact checks) and the final per-gene
T. solium orthology table (task 2).

SCOPE (revision round 1, R3-38 / R1-07): CAFE5 flags only NOMINATE orthogroups for the manual artefact
checks below; no CAFE-based expansion call is reported as a result. CAFE was NOT re-run in round 1.
What was actually run (read from run_cafe()):
  * CAFE 5.1.0 (env adhesome-ortho), base birth-death model: ONE global lambda for all families and branches,
    Poisson root-frequency prior (-p), ONE global error model (-e; epsilon estimated once for all species
    although metazoa_odb12 completeness is 56-86 %), 8 threads (-c 8), a SINGLE run without a fixed seed
    (CAFE's optimiser is stochastic; no replicate runs, lambda 0.00408, epsilon 0.0598 in
    data/orthology/cafe/base/Base_results.txt).
  * Input: root-level (N0) HOG copy numbers of the 11 flatworm gene sets WITHOUT M. lignano and without the
    hosts. Tree: OrthoFinder species tree pruned to those 11, rooted on S. mediterranea, made ultrametric by
    MEAN-PATH-LENGTH dating in this script (node age = mean distance to its tips, root = 100 relative units;
    an ad hoc relative scale, not a dated tree). OrthoFinder's make_ultrametric was NOT used.
  * Families tested (5,894): present in S. mediterranea or S. mansoni AND in >= 1 cestode (i.e. plausibly
    present at the root, as CAFE assumes) and < 100 copies in every species (6 larger families listed but
    untested). Lineage-specific families (absent at the root) -- INCLUDING the oncosphere-antigen family and
    the oncA-like group -- were NOT tested and cannot be tested by this model.
  * Family p-values are UNCORRECTED over the 5,894 families (1,407 with p < 0.05; about 295 would be
    expected at p < 0.05 if no family had changed size), branch p-values likewise.

Expansion nomination (columns expansion_flag / expansion_detail / expansion_artefact_check of
results/orthology/expansions.tsv and tsol_gene_orthology.tsv; a nomination for manual checking, not a call)
  * expansion_flag 'Tsolium': CAFE family p < 0.05 AND the T. solium terminal branch has a
    significant (branch p < 0.05) increase of >= 3 copies (CAFE also calls +1/+2 changes on
    the short terminal branches significant; these are not reported as expansions).
    'taeniid_lineage': CAFE family p < 0.05, a significant increase (branch p < 0.05) on at least
    one internal branch between the Taeniidae stem and T. solium (Taeniidae stem,
    Hydatigera+Taenia, Taenia stem), net gain >= 3 copies along those branches, and mean
    taeniid copy number >= 2x the mean of H. microstoma, M. corti, S. mansoni, S. mediterranea.
    'lineage_specific_multicopy': HOG not testable by CAFE because it is cestode-or-younger
    (absent at the root), with >= 4 T. solium copies.
  * Artefact check (all 'Tsolium' HOGs and the top lineage-specific multicopy HOGs):
    lengths of T. solium members vs the median of the other flatworm members, genomic
    adjacency (WBPS19 GFF3 gene order), and whether adjacent members cover complementary
    (non-overlapping) parts of a reference orthologue (DIAMOND blastp) - the signature of
    one gene split into several models.
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from ete4 import Tree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orthlib import (CLASS_ORDER, CESTODA, OF_DIR, REF_FLATWORMS, REPO, RES, SPECIES, TAENIIDAE, read_fasta,
                     tsol_gene_order)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

CAFE_SPECIES = [s for s in SPECIES if s not in ("hsap", "sscr", "mlig")]
CAFE_DIR = REPO / "data/orthology/cafe"
CAFE_BIN = _ap.env_tool("cafe5", "adhesome-ortho")
LINEAGE = ["Tsolium_specific", "Taenia_specific", "taeniid_specific", "cestode_specific"]


def split_genes(x):
    return [y.strip() for y in str(x).split(",") if y.strip() and str(x) != "nan"]


# ----------------------------------------------------------------- CAFE
def run_cafe(hog):
    CAFE_DIR.mkdir(parents=True, exist_ok=True)
    t = Tree(open(RES / "species_tree_inferred.nwk").read().strip(), parser=1)
    t.prune(CAFE_SPECIES, preserve_branch_length=True)
    t.set_outgroup(t["smed"])
    for n in t.traverse():
        if not n.is_leaf:
            n.name = ""
        if n.dist is None or n.dist <= 0:
            n.dist = 1e-3
    raw = CAFE_DIR / "species_tree_flatworms11.nwk"
    open(raw, "w").write(t.write(parser=5) + "\n")
    um = CAFE_DIR / "species_tree_flatworms11.ultrametric.nwk"
    # Mean-path-length (MPL) ultrametrisation (Britton et al. 2002): node age = mean distance
    # to its descendant tips, scaled so the root is 100 (relative units, not Myr).
    # (OrthoFinder's make_ultrametric only stretched terminal branches here, which would put
    #  almost all time on the tips.)
    age = {}
    for n in t.traverse("postorder"):
        if n.is_leaf:
            age[n] = 0.0
        else:
            tips = list(n.leaves())
            age[n] = float(np.mean([t.get_distance(n, x) for x in tips]))
    for n in t.traverse("preorder"):   # enforce parent older than child
        if n.up is not None and age[n] >= age[n.up]:
            age[n] = age[n.up] * 0.99
    scale = 100.0 / age[t.root]
    for n in t.traverse():
        if n.up is not None:
            n.dist = round((age[n.up] - age[n]) * scale, 4)
    open(um, "w").write(t.write(parser=5) + "\n")
    cols = [f"n_{s}" for s in CAFE_SPECIES]
    h = hog[~hog.HOG.str.startswith("unassigned")].copy()
    root = ((h.n_smed > 0) | (h.n_sman > 0)) & (h[[f"n_{s}" for s in CESTODA]].sum(axis=1) > 0)
    big = h[cols].max(axis=1) >= 100
    fam = h[root & ~big]
    tab = fam[["HOG"] + cols].copy()
    tab.insert(0, "Desc", "na")
    tab.columns = ["Desc", "Family ID"] + CAFE_SPECIES
    tab.to_csv(CAFE_DIR / "cafe_input.tsv", sep="\t", index=False)
    h[root & big][["HOG"] + cols].to_csv(CAFE_DIR / "large_families_untested.tsv", sep="\t", index=False)
    out = CAFE_DIR / "base"
    if not (out / "Base_family_results.txt").exists():
        if out.exists():
            shutil.rmtree(out)
        with open(CAFE_DIR / "cafe.log", "w") as log:
            subprocess.run(["nice", "-n", "10", CAFE_BIN, "-i", str(CAFE_DIR / "cafe_input.tsv"),
                            "-t", str(um), "-o", str(out), "-p", "-e", "-c", "8"],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
    return out, len(fam), int((root & big).sum())


def parse_cafe(out):
    fr = pd.read_csv(out / "Base_family_results.txt", sep="\t")
    fr.columns = [c.strip().lstrip("#") for c in fr.columns]
    fr = fr.rename(columns={fr.columns[0]: "HOG", fr.columns[1]: "cafe_family_p"})
    bp = pd.read_csv(out / "Base_branch_probabilities.tab", sep="\t")
    bp = bp.rename(columns={bp.columns[0]: "HOG"}).set_index("HOG")
    ch = pd.read_csv(out / "Base_change.tab", sep="\t")
    ch = ch.rename(columns={ch.columns[0]: "HOG"}).set_index("HOG")
    # node labels: tips 'tsol_wbps<k>', internal '<k>'; find the path tsol -> Taeniidae stem
    asr = open(out / "Base_asr.tre").read()
    tree_line = [l for l in asr.splitlines() if l.strip().startswith("TREE")][0]
    nwk = tree_line.split("=", 1)[1].strip()
    import re
    nwk_clean = re.sub(r"\*?_\d+(?=[:,);])", "", nwk)  # drop "_count" annotations
    t = Tree(nwk_clean, parser=1)
    tip = next(c for c in bp.columns if c.startswith("tsol_wbps"))
    path_nodes = []
    node = t[next(lf.name for lf in t.leaves() if lf.name.startswith("tsol_wbps"))]
    while node.up is not None:
        node = node.up
        leaves = {re.sub(r"<\d+>", "", x.name) for x in node.leaves()}
        if leaves <= set(TAENIIDAE):
            path_nodes.append(node.name)
    path_cols = [c for c in bp.columns if c in path_nodes]
    return fr, bp, ch, tip, path_cols


# ----------------------------------------------------------------- artefact check
def artefact_check(hogs, n0, lengths, order, seqs, tmp):
    """returns DataFrame HOG -> metrics + verdict"""
    pos = order.set_index("gene_id")
    rows = []
    for h in hogs:
        r = n0.loc[h]
        ts = [g.split("|", 1)[1] for g in split_genes(r.get("tsol_wbps"))]
        others = []
        for s in SPECIES:
            if s in ("tsol_wbps", "mlig", "hsap", "sscr"):
                continue
            others += split_genes(r.get(s))
        tl = [lengths["tsol_wbps|" + g] for g in ts]
        ol = [lengths[g] for g in others]
        med_o = float(np.median(ol)) if ol else np.nan
        short = [L < 0.5 * med_o for L in tl] if ol else [False] * len(tl)
        # adjacency
        p = pos.reindex(ts)
        adj_pairs = []
        for i in range(len(ts)):
            for j in range(i + 1, len(ts)):
                a, b = p.iloc[i], p.iloc[j]
                if isinstance(a.contig, str) and a.contig == b.contig and abs(a["rank"] - b["rank"]) <= 2:
                    adj_pairs.append((ts[i], ts[j]))
        contigs = p.contig.nunique()
        # complementarity vs a typical non-T. solium taeniid (else any flatworm) member
        ref = None
        pref = [g for g in others if g.split("|")[0] in TAENIIDAE] or others
        if pref:
            ref = min(pref, key=lambda g: abs(lengths[g] - med_o))
        compl = 0
        if ref and adj_pairs:
            q = tmp / "q.fa"
            with open(q, "w") as fh:
                for g in ts:
                    fh.write(f">{g}\n{seqs['tsol_wbps|' + g]}\n")
            with open(tmp / "r.fa", "w") as fh:
                fh.write(f">ref\n{seqs[ref]}\n")
            subprocess.run(["diamond", "makedb", "--in", str(tmp / "r.fa"), "-d", str(tmp / "r"), "--quiet"],
                           check=True)
            res = subprocess.run(["diamond", "blastp", "-q", str(q), "-d", str(tmp / "r"), "--quiet",
                                  "--very-sensitive", "-e", "1e-3", "-p", "1", "--outfmt", "6", "qseqid",
                                  "sstart", "send"], check=True, capture_output=True, text=True).stdout
            iv = {}
            for line in res.splitlines():
                qn, s0, s1 = line.split("\t")
                lo, hi = sorted((int(s0), int(s1)))
                if qn not in iv or (hi - lo) > (iv[qn][1] - iv[qn][0]):
                    iv[qn] = (lo, hi)
            for a, b in adj_pairs:
                if a in iv and b in iv:
                    ov = max(0, min(iv[a][1], iv[b][1]) - max(iv[a][0], iv[b][0]))
                    m = min(iv[a][1] - iv[a][0], iv[b][1] - iv[b][0])
                    if m > 0 and ov / m < 0.2:
                        compl += 1
        frac_short = float(np.mean(short)) if short else 0.0
        if compl >= 1 and frac_short >= 0.5:
            verdict = "likely_split_gene_model_artefact"
        elif compl >= 1:
            verdict = "partly_fragmented_models"
        elif frac_short >= 0.5:
            verdict = "mostly_short_models_check"
        elif adj_pairs:
            verdict = "tandem_cluster_full_length"
        else:
            verdict = "dispersed_full_length"
        rows.append({"HOG": h, "tsol_copies": len(ts), "tsol_median_len": float(np.median(tl)) if tl else np.nan,
                     "other_flatworm_median_len": med_o, "frac_tsol_short_lt50pct": round(frac_short, 2),
                     "n_contigs": int(contigs), "n_adjacent_pairs": len(adj_pairs),
                     "n_complementary_adjacent_pairs": compl, "reference_member": ref or "",
                     "artefact_verdict": verdict})
    return pd.DataFrame(rows)


def main():
    core = pd.read_csv(REPO / "data/orthology/tsol_orthology_core.tsv", sep="\t", keep_default_na=False)
    hog = pd.read_csv(RES / "hog_counts.tsv", sep="\t", keep_default_na=False)
    for s in SPECIES:
        hog[f"n_{s}"] = hog[f"n_{s}"].astype(int)
    idmap = pd.read_csv(REPO / "data/orthology/id_map.tsv", sep="\t", dtype=str, keep_default_na=False)
    lengths = dict(zip(idmap.of_id, idmap.length.astype(int)))
    sym = dict(zip(idmap.of_id, idmap.host_gene_symbol))
    acc = dict(zip(idmap.of_id, idmap.protein_id))
    # ---------- CAFE ----------
    out, n_tested, n_big = run_cafe(hog)
    fr, bp, ch, tip, path_cols = parse_cafe(out)
    print("CAFE tested", n_tested, "large untested", n_big, "tip", tip, "path", path_cols, file=sys.stderr)
    fr = fr.set_index("HOG")
    e = pd.DataFrame(index=hog.HOG)
    e["cafe_tested"] = e.index.isin(fr.index)
    e["cafe_family_p"] = fr.cafe_family_p.reindex(e.index)
    e["tsol_branch_p"] = bp[tip].reindex(e.index) if tip in bp.columns else np.nan
    e["tsol_branch_change"] = ch[tip].reindex(e.index) if tip in ch.columns else np.nan
    e["taeniid_path_min_p_increase"] = np.nan
    if path_cols:
        pp = bp[path_cols].reindex(e.index)
        cc = ch[path_cols].reindex(e.index)
        pinc = pp.where(cc > 0)
        e["taeniid_path_min_p_increase"] = pinc.min(axis=1)
        e["taeniid_path_change"] = cc.sum(axis=1)
    hog_i = hog.set_index("HOG")
    ref_mean = hog_i[[f"n_{s}" for s in REF_FLATWORMS]].mean(axis=1)
    tae_mean = hog_i[[f"n_{s}" for s in TAENIIDAE]].mean(axis=1)
    e["tsol_copies"] = hog_i.n_tsol_wbps
    e["taeniid_mean_copies"] = tae_mean.round(2)
    e["ref_flatworm_mean_copies"] = ref_mean.round(2)
    sig = e.cafe_family_p < 0.05
    flag = pd.Series("", index=e.index)
    # CAFE flags tiny (+1) changes on the short terminal branches as significant, so a minimum
    # gain is required in addition to significance:
    f1 = sig & (e.tsol_branch_p < 0.05) & (e.tsol_branch_change >= 3)
    f2 = sig & (e.taeniid_path_min_p_increase < 0.05) & (e.taeniid_path_change >= 3) & \
        (e.taeniid_mean_copies >= 2 * e.ref_flatworm_mean_copies.clip(lower=0.5))
    f3 = ~e.cafe_tested & hog_i.phyletic_class.isin(LINEAGE) & (e.tsol_copies >= 4)
    flag[f1] = "Tsolium"
    flag[f2] = np.where(flag[f2] == "", "taeniid_lineage", flag[f2] + ";taeniid_lineage")
    flag[f3] = "lineage_specific_multicopy"
    e["expansion_flag"] = flag
    # ---------- artefact checks ----------
    n0 = pd.read_csv(OF_DIR / "Orthogroups/Orthogroups.tsv", sep="\t", dtype=str)  # root HOGs (OF3)
    n0 = n0.rename(columns={c: c.replace(".fa", "") for c in n0.columns}).set_index("Orthogroup")
    seqs = {}
    for s in SPECIES:
        if s in ("mlig", "hsap", "sscr"):
            continue
        for n, q in read_fasta(REPO / f"data/orthology/of_input/{s}.fa"):
            seqs[n] = q
    order = tsol_gene_order()
    to_check = list(e.index[f1 | f2]) + list(e[f3].sort_values("tsol_copies", ascending=False).index[:40])
    to_check = [h for h in dict.fromkeys(to_check) if h in n0.index]
    with tempfile.TemporaryDirectory(dir=REPO / "data/orthology") as tmp:
        ac = artefact_check(to_check, n0, lengths, order, seqs, Path(tmp))
    ex = e[e.expansion_flag != ""].join(hog_i[["phyletic_class"] + [f"n_{s}" for s in SPECIES]])
    ex = ex.join(ac.set_index("HOG").drop(columns=["tsol_copies"]), how="left")
    # describe each expanded HOG: commonest Pfam domains and host best hits of its T. solium members
    pf = pd.read_csv(REPO / "results/domains/tsol_wbps.pfam.tsv", sep="\t", usecols=["gene_id", "pfam_name"])
    pfg = pf.groupby("gene_id").pfam_name.apply(lambda x: set(x))
    hs0 = pd.read_csv(RES / "tsol_host_similarity.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
    members = core.groupby("hog_N0").gene_id.apply(list)
    desc_p, desc_h = {}, {}
    for h in ex.index:
        gs = members.get(h, [])
        cnt = pd.Series([d for g in gs for d in pfg.get(g, set())]).value_counts()
        desc_p[h] = ";".join(f"{k}({v})" for k, v in cnt.head(4).items())
        hh = pd.Series([hs0.loc[g, "host_best_hit_symbol"] for g in gs if g in hs0.index and hs0.loc[g, "host_best_hit_symbol"]])
        desc_h[h] = ";".join(f"{k}({v})" for k, v in hh.value_counts().head(3).items())
    ex.insert(1, "tsol_member_pfam_domains", pd.Series(desc_p))
    ex.insert(2, "tsol_member_host_best_hits", pd.Series(desc_h))
    ex.insert(3, "tsol_genes", pd.Series({h: ";".join(members.get(h, [])) for h in ex.index}))
    ex = ex.sort_values(["expansion_flag", "tsol_copies"], ascending=[True, False])
    ex.index.name = "HOG"
    ex.to_csv(RES / "expansions.tsv", sep="\t")
    # ---------- orthologues in hosts ----------
    orth = {h: ({}, {}) for h in ("hsap", "sscr")}
    d = pd.read_csv(OF_DIR / "Orthologs/tsol_wbps.tsv.gz", sep="\t", dtype=str)
    d = d[d.Species.isin(["hsap", "sscr"])]
    for h_, tg, hg in zip(d.Species, d["tsol_wbps"], d["Orthologs"]):
        m, typ = orth[h_]
        tl, hl = split_genes(tg), split_genes(hg)
        t_ = ("1" if len(tl) == 1 else "many") + ":" + ("1" if len(hl) == 1 else "many")
        for x in tl:
            m[x] = ";".join(f"{acc[y]}:{sym[y]}" if sym.get(y) else acc[y] for y in hl)
            typ[x] = t_
    # ---------- assemble ----------
    g = core.copy()
    g.insert(1, "protein_length", g.gene_id.map(lambda x: lengths["tsol_wbps|" + x]))
    cw = pd.read_csv(REPO / "data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv", sep="\t", dtype=str)
    cwm = cw.groupby("tsol_wbps_gene").apply(
        lambda x: ";".join(f"{a}({b})" for a, b in zip(x.tsol_gb_gene, x.status)), include_groups=False)
    g.insert(2, "tsol_gb_genes", g.gene_id.map(cwm).fillna(""))
    ee = e.reindex(g.hog_N0)
    for c in ("expansion_flag", "cafe_family_p", "tsol_branch_p", "tsol_branch_change",
              "taeniid_path_min_p_increase", "ref_flatworm_mean_copies", "taeniid_mean_copies"):
        g[c] = ee[c].values
    av = ac.set_index("HOG").artefact_verdict if len(ac) else pd.Series(dtype=str)
    g["expansion_artefact_check"] = g.hog_N0.map(av).fillna("")
    for h in ("hsap", "sscr"):
        m, typ = orth[h]
        g[f"{h}_orthologues"] = g.gene_id.map(lambda x: m.get("tsol_wbps|" + x, ""))
        g[f"{h}_orthology_type"] = g.gene_id.map(lambda x: typ.get("tsol_wbps|" + x, ""))
    # orthogroup-independent presence (07b) and the robust (older of the two) class
    bp_ = pd.read_csv(REPO / "data/orthology/tsol_blast_presence.tsv", sep="\t")
    g = g.merge(bp_[["gene_id", "phyletic_class_blast", "n_species_blast_hit"]], on="gene_id", how="left")
    rank = {c: i for i, c in enumerate(CLASS_ORDER)}
    g.insert(g.columns.get_loc("phyletic_support") + 1, "phyletic_class_robust",
             [max(a, b, key=rank.get) for a, b in zip(g.phyletic_class, g.phyletic_class_blast)])
    hs = pd.read_csv(RES / "tsol_host_similarity.tsv", sep="\t", keep_default_na=False)
    hs["host_best_hit"] = np.where(hs.best_host != "", hs.best_host + ":" + hs.host_best_hit_acc.astype(str) +
                                   ":" + hs.host_best_hit_symbol.astype(str), "")
    g = g.merge(hs[["gene_id", "host_similarity_class", "host_best_hit", "host_rbh", "rbh_any_host"]],
                on="gene_id", how="left")
    g.to_csv(RES / "tsol_gene_orthology.tsv", sep="\t", index=False)
    print(g.expansion_flag.value_counts(), file=sys.stderr)
    print(ac.artefact_verdict.value_counts() if len(ac) else "no checks", file=sys.stderr)


if __name__ == "__main__":
    main()
