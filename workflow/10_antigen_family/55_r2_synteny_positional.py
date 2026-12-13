#!/usr/bin/env python3
"""Round-2 revision (referee points S1-28, S1-11): synteny counts under the module's own evidence rule, and the
positional test of absence in the outgroup.  Tabulation of EXISTING results only - no search, no alignment, no
tree; nothing existing is modified.  Method, column definitions and results: docs/r2_synteny_phylogeny.md.

Task 1 (S1-28) - positional evidence per synteny group.
  Only rows of results/antigen_family/synteny_groups.tsv with evidence_strength in {reference, strong, moderate}
  are positional evidence (42_synteny.py: reference = the T. multiceps array itself; strong / moderate = >= 5 /
  3-4 anchors shared with the T. multiceps array; inherited, projection_only, block_edge_only, unplaced are not).
  Locus classes of a row are read from its `types` column: OAF-class = 18K, 16K, 45W, Tso31, EG95, oncB,
  OAF_divergent (OAF and OAF_oncA_mixed loci carry their named_type_call there); oncA-like = oncA_like;
  noFnIII = noFnIII (counts for neither).  Cross-check with the class columns of synteny_arrays.tsv
  (n_class_OAF + n_class_OAF_oncA_mixed; n_class_oncA_like + n_class_OAF_oncA_mixed, as 42 counted them).
Task 2 (S1-11) - the bracketed outgroup intervals of the array positions shared between taeniid genera/species.
  For SG001, SG023, SG129 (hmic, mcor; egra/emul of the SG001 T. multiceps array) the interval of
  synteny_outgroup_intervals.tsv is RE-DERIVED: anchor orthogroups of the source arrays (synteny_anchors.tsv) ->
  target genes of the same orthogroup (data/orthology/gene2hog.tsv; anchor orthogroups recomputed from
  Orthogroups.GeneCount.tsv: <= 2 copies in each of 9 cestodes, present in >= 4; family genes excluded) ->
  largest same-contig cluster (gap <= 1 Mb) -> interval between the innermost left and right anchors (same
  algorithm as 42_synteny.py); genes inside from the raw WBPS19 GFF3 (not the cache); their DeepSig signal
  peptides, Pfam domains (GA-filtered results/domains/<tag>.pfam.tsv), units in fn3_units.tsv, all_loci of any
  class, genome-wide six-frame ORF hits (05_genome_search), mentions in any other results/antigen_family table,
  structure predictions (results/structure, set context_hmic_interval).  The interval-restricted six-frame
  search of 44 is NOT re-run (no new searches): its hits are read from data/antigen_family/synteny/
  interval_contents.tsv.
  Generalisation over all synteny groups, M. corti bracketed intervals and the positions of the six
  sub-threshold M. corti genes; tidy data for figure H.
Outputs (results/antigen_family/): r2_synteny_groups_positional.tsv, r2_synteny_key_numbers.tsv,
  r2_synteny_positional_absence.tsv, r2_synteny_interval_genes.tsv, r2_synteny_outgroup_summary.tsv,
  r2_synteny_mcorti_gene_positions.tsv, figH_positional_absence_data.tsv;
  intermediates data/antigen_family/r2/synteny/ (group_rows_classified.tsv, rederived_anchor_hits.tsv,
  rederived_intervals.tsv).
Run (repository root, env adhesome): nice -n 10 python3 -I workflow/10_antigen_family/55_r2_synteny_positional.py
"""
import collections, gzip, re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"
AF = ROOT / "data/antigen_family"
OUT = AF / "r2/synteny"
WBPS = ROOT / "data/annotation/raw/wbps"
GFF = {"hmic": WBPS / "hymenolepis_microstoma.PRJEB124/hymenolepis_microstoma.PRJEB124.WBPS19.annotations.gff3.gz",
       "mcor": WBPS / "mesocestoides_corti.PRJEB510/mesocestoides_corti.PRJEB510.WBPS19.annotations.gff3.gz",
       "egra": WBPS / "echinococcus_granulosus.PRJNA754835/echinococcus_granulosus.PRJNA754835.WBPS19.annotations.gff3.gz",
       "emul": WBPS / "echinococcus_multilocularis.PRJEB122/echinococcus_multilocularis.PRJEB122.WBPS19.annotations.gff3.gz",
       "tmul": WBPS / "taenia_multiceps.PRJNA307624/taenia_multiceps.PRJNA307624.WBPS19.annotations.gff3.gz"}
SPECIES = {"hmic": "Hymenolepis microstoma", "mcor": "Mesocestoides corti", "egra": "Echinococcus granulosus",
           "emul": "Echinococcus multilocularis", "tmul": "Taenia multiceps"}
GENUS = {"tsol_wbps": "Taenia", "tsol_mex": "Taenia", "tsol_hua": "Taenia", "tsol_pun": "Taenia", "tsag": "Taenia",
         "tasi": "Taenia", "tmul": "Taenia", "htae": "Hydatigera", "egra": "Echinococcus", "emul": "Echinococcus"}
GENERA = ["Taenia", "Echinococcus", "Hydatigera"]
OF_SPECIES = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "egra", "emul", "hmic", "mcor"]
POSITIONAL = {"reference", "strong", "moderate"}
OAF_TYPES = {"18K", "16K", "45W", "Tso31", "EG95", "oncB", "OAF_divergent"}
ONCA_TYPES = {"oncA_like"}
POSITIONS = ["SG001", "SG023", "SG129"]
MCU6 = ["MCU_013283", "MCU_000941", "MCU_014664", "MCU_005639", "MCU_013220", "MCU_005641"]
CLUSTER_GAP = 1_000_000
FN3_RE = re.compile(r"fn3|fibronectin", re.I)


def tsv(p, **k):
    return pd.read_csv(p, sep="\t", **k)


def parse_types(s):
    out = {}
    if isinstance(s, str) and s not in ("", "NA"):
        for x in s.split(";"):
            k, v = x.rsplit(":", 1)
            out[k] = out.get(k, 0) + int(v)
    return out


# ------------------------------------------------------------------ annotation helpers (independent of 49_r1_lib)
def gff_genes(tag):
    """protein-coding genes and max CDS-exon count per gene from the raw WBPS19 GFF3."""
    genes, par, ncds = [], {}, collections.Counter()
    with gzip.open(GFF[tag], "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            x = l.rstrip("\n").split("\t")
            if len(x) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
            if x[2] == "gene":
                genes.append((a["ID"].replace("gene:", ""), x[0], int(x[3]), int(x[4]), x[6],
                              a.get("biotype", "protein_coding")))
            elif x[2] == "mRNA":
                par[a["ID"]] = a.get("Parent", "").replace("gene:", "")
            elif x[2] == "CDS":
                ncds[a.get("Parent")] += 1
    best = collections.defaultdict(int)
    for t, n in ncds.items():
        g = par.get(t)
        if g:
            best[g] = max(best[g], n)
    df = pd.DataFrame(genes, columns=["gene_id", "contig", "start", "end", "strand", "biotype"])
    df["n_cds_exons"] = df.gene_id.map(best).fillna(0).astype(int)
    return df


def deepsig_sp(tag):
    sp = set()
    p = ROOT / f"data/topology/deepsig/{tag}.deepsig.gff3"
    for l in open(p):
        x = l.split("\t")
        if len(x) > 2 and x[2] == "Signal peptide":
            sp.add(x[0].split("|")[1])
    return sp


def protein_lengths(tag):
    gm = tsv(ROOT / f"data/proteomes/{tag}.gene_map.tsv")
    gm = gm[gm.selected == 1]
    return dict(zip(gm.gene_id, gm.protein_length))


def pfam(tag):
    pf = tsv(ROOT / f"results/domains/{tag}.pfam.tsv", usecols=["gene_id", "pfam_name", "clan_acc", "domain_score"])
    dom = pf.groupby("gene_id").apply(lambda d: ",".join(f"{n}({s})" for n, s in zip(d.pfam_name, d.domain_score)),
                                      include_groups=False).to_dict()
    fn3 = set(pf[pf.pfam_name.str.contains(FN3_RE)].gene_id)
    eset = set(pf[pf.clan_acc == "CL0159"].gene_id)
    return dom, fn3, eset


def orf_hits(tag):
    hdr = {}
    for l in open(AF / f"genome_search/{tag}.orf.hits.headers"):
        m = re.match(r"(\S+) source=(\S+) coords=(\d+)\.\.(\d+)", l)
        if m:
            hdr[m.group(1)] = (m.group(2), int(m.group(3)), int(m.group(4)))
    rows = []
    for l in open(AF / f"genome_search/{tag}.orf.domtbl"):
        if l.startswith("#"):
            continue
        x = l.split()
        c, a_, b_ = hdr[x[0]]
        rows.append((c, min(a_, b_), max(a_, b_), x[0], x[3], float(x[13])))
    return pd.DataFrame(rows, columns=["contig", "start", "end", "orf", "hmm", "score"])


# ------------------------------------------------------------------ Task 1
def task1(groups, arrays):
    g = groups[groups.synteny_group.str.startswith("SG")].copy()
    acls = arrays.set_index("array_id")
    rows, flat = [], []
    for sg, d in g.groupby("synteny_group", sort=True):
        rec = dict(synteny_group=sg, ref_interval=d.ref_interval.iloc[0], group_types=d.group_types.iloc[0],
                   n_assemblies=len(d))
        per = {k: collections.defaultdict(list) for k in ["pos_oaf", "pos_onc", "all_oaf", "all_onc", "rows"]}
        maxsh = collections.defaultdict(int); maxsh_pos = collections.defaultdict(int)
        n_cls_mismatch = 0
        for r in d.itertuples():
            gen = GENUS[r.tag]
            ty = parse_types(r.types)
            has_oaf = any(ty.get(t, 0) for t in OAF_TYPES)
            has_onc = any(ty.get(t, 0) for t in ONCA_TYPES)
            ids = r.array_ids.split(";")
            c_oaf = int(sum(acls.loc[i, "n_class_OAF"] + acls.loc[i, "n_class_OAF_oncA_mixed"] for i in ids))
            c_onc = int(sum(acls.loc[i, "n_class_oncA_like"] + acls.loc[i, "n_class_OAF_oncA_mixed"] for i in ids))
            c_mix = int(sum(acls.loc[i, "n_class_OAF_oncA_mixed"] for i in ids))
            if (c_oaf > 0) != has_oaf or (c_onc > 0) != (has_onc or c_mix > 0):
                n_cls_mismatch += 1
            pos = r.evidence_strength in POSITIONAL
            lab = f"{r.tag}({r.evidence_strength};{r.max_shared_anchors_with_ref_array})"
            per["rows"][gen].append(f"{r.tag}:{r.evidence_strength}:{r.max_shared_anchors_with_ref_array}:{r.types}")
            maxsh[gen] = max(maxsh[gen], int(r.max_shared_anchors_with_ref_array))
            if pos:
                maxsh_pos[gen] = max(maxsh_pos[gen], int(r.max_shared_anchors_with_ref_array))
            if has_oaf:
                per["all_oaf"][gen].append(lab)
                if pos:
                    per["pos_oaf"][gen].append(lab)
            if has_onc:
                per["all_onc"][gen].append(lab)
                if pos:
                    per["pos_onc"][gen].append(lab)
            flat.append(dict(synteny_group=sg, tag=r.tag, genus=gen, evidence_strength=r.evidence_strength,
                             positional=pos, shared_anchors=int(r.max_shared_anchors_with_ref_array),
                             types=r.types, oaf_class=has_oaf, onca_like=has_onc, n_mixed_loci=c_mix))
        for gen in GENERA:
            rec[f"{gen}_positional_OAF"] = ";".join(per["pos_oaf"][gen]) or "none"
            rec[f"{gen}_positional_oncA_like"] = ";".join(per["pos_onc"][gen]) or "none"
            rec[f"{gen}_all_rows"] = " | ".join(per["rows"][gen]) or "none"
            rec[f"{gen}_max_shared_anchors_all_rows"] = maxsh[gen] if per["rows"][gen] else "NA"
            rec[f"{gen}_max_shared_anchors_positional_rows"] = maxsh_pos[gen] if gen in maxsh_pos else "NA"
        gp = [x for x in GENERA if per["pos_oaf"][x]]
        ga = [x for x in GENERA if per["all_oaf"][x]]
        gpo = [x for x in GENERA if per["pos_onc"][x]]
        gao = [x for x in GENERA if per["all_onc"][x]]
        rec.update(genera_positional_OAF=";".join(gp) or "none", n_genera_positional_OAF=len(gp),
                   genera_OAF_all_rows=";".join(ga) or "none", n_genera_OAF_all_rows=len(ga),
                   genera_with_OAF_42=d.genera_with_OAF.iloc[0],
                   n_genera_OAF_42=0 if d.genera_with_OAF.iloc[0] == "none" else len(d.genera_with_OAF.iloc[0].split(";")),
                   genera_positional_oncA_like=";".join(gpo) or "none", n_genera_positional_oncA_like=len(gpo),
                   genera_oncA_like_all_rows=";".join(gao) or "none", n_genera_oncA_like_all_rows=len(gao),
                   genera_with_oncA_like_42=d.genera_with_oncA_like.iloc[0],
                   n_genera_oncA_like_42=0 if d.genera_with_oncA_like.iloc[0] == "none" else len(d.genera_with_oncA_like.iloc[0].split(";")),
                   has_reference_row=bool((d.evidence_strength == "reference").any()),
                   taenia_species_positional_OAF=";".join(sorted({SPN[t] for t in d[d.evidence_strength.isin(POSITIONAL)].tag
                                                                   if GENUS[t] == "Taenia" and any(parse_types(x).get(y, 0) for x in d[d.tag == t].types for y in OAF_TYPES)})) or "none",
                   hydatigera_rows_evidence=";".join(d[d.tag == "htae"].evidence_strength) or "no_row",
                   hydatigera_only_inherited=bool(len(d[d.tag == "htae"])) and bool((d[d.tag == "htae"].evidence_strength == "inherited").all()),
                   hydatigera_positional=bool((d[(d.tag == "htae")].evidence_strength.isin(POSITIONAL)).any()),
                   block_edge_only_rows=";".join(d[d.evidence_strength == "block_edge_only"].tag) or "none",
                   n_rows_types_vs_class_mismatch=n_cls_mismatch)
        rows.append(rec)
    return pd.DataFrame(rows), pd.DataFrame(flat)


SPN = {"tsol_wbps": "T. solium", "tsol_mex": "T. solium", "tsol_hua": "T. solium", "tsol_pun": "T. solium",
       "tsag": "T. saginata", "tasi": "T. asiatica", "tmul": "T. multiceps", "htae": "H. taeniaeformis",
       "egra": "E. granulosus", "emul": "E. multilocularis"}


# ------------------------------------------------------------------ Task 2: re-derivation of intervals
def anchor_ogs():
    gc = tsv(ROOT / "data/orthology/orthofinder/run/Results_ultrasens/Orthogroups/Orthogroups.GeneCount.tsv",
             index_col=0)[OF_SPECIES]
    ok = gc[(gc <= 2).all(axis=1) & ((gc >= 1).sum(axis=1) >= 4)]
    return set(ok.index)


def project(anchors_src, tgenes):
    """Same algorithm as 42_synteny.py (projection of one array's anchors into one target)."""
    hits = []
    for r in anchors_src.itertuples():
        for g in tgenes.get(r.orthogroup, []):
            hits.append((g, r.side, int(r.rank), r.orthogroup))
    if not hits:
        return None, []
    best = None
    for c in sorted(set(h[0][1] for h in hits)):
        hh = sorted([h for h in hits if h[0][1] == c], key=lambda h: h[0][2])
        cur = [hh[0]]
        for h in hh[1:]:
            if h[0][2] - cur[-1][0][3] > CLUSTER_GAP:
                if best is None or len(cur) > len(best):
                    best = cur
                cur = [h]
            else:
                cur.append(h)
        if best is None or len(cur) > len(best):
            best = cur
    nl = len({h[3] for h in best if h[1] == "left"}); nr = len({h[3] for h in best if h[1] == "right"})
    ncl = len({h[3] for h in best})
    res = dict(contig=best[0][0][1], n_cluster=ncl, n_left=nl, n_right=nr, status="one_sided_or_other")
    if nl and nr:
        il = min((h for h in best if h[1] == "left"), key=lambda h: h[2])[0]
        ir = min((h for h in best if h[1] == "right"), key=lambda h: h[2])[0]
        res.update(start=min(il[3], ir[3]), end=max(il[2], ir[2]), status="bracketed",
                   innermost_left=il[0], innermost_right=ir[0])
    return res, best


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    groups = tsv(RES / "synteny_groups.tsv", keep_default_na=False, na_values=[""])
    arrays = tsv(RES / "synteny_arrays.tsv", keep_default_na=False, na_values=[""])
    anchors = tsv(RES / "synteny_anchors.tsv")
    og_iv = tsv(RES / "synteny_outgroup_intervals.tsv")
    icont = tsv(AF / "synteny/interval_contents.tsv")
    all_loci = tsv(AF / "loci/all_loci.tsv", usecols=["locus", "tag", "contig", "start", "end"], dtype={"contig": str})
    lm = tsv(RES / "locus_membership_r1.tsv", usecols=["locus", "family_class"])
    all_loci = all_loci.merge(lm, on="locus", how="left")
    alo = tsv(AF / "synteny/array_loci.tsv")

    # ---------------- Task 1
    pos, flat = task1(groups, arrays)
    pos.to_csv(RES / "r2_synteny_groups_positional.tsv", sep="\t", index=False, na_rep="NA")
    flat.to_csv(OUT / "group_rows_classified.tsv", sep="\t", index=False)
    key = []

    def K(name, value, definition, source):
        key.append(dict(name=name, value=value, definition=definition, source_file=source))
    s1 = "results/antigen_family/r2_synteny_groups_positional.tsv"
    K("synteny_groups_placed", len(pos), "synteny groups placed on T. multiceps coordinates (SGnnn)", s1)
    for col, nm, d in [("n_genera_positional_OAF", "synteny_groups_OAF_in_ge2_genera_positional",
                        "groups with OAF-class loci in rows with evidence reference/strong/moderate in >= 2 genera"),
                       ("n_genera_OAF_all_rows", "synteny_groups_OAF_in_ge2_genera_all_rows",
                        "old definition: genera with OAF-class loci counted over all rows (types column)"),
                       ("n_genera_OAF_42", "synteny_groups_OAF_in_ge2_genera_42column",
                        "old definition as published: genera_with_OAF column of synteny_groups.tsv (class columns, all rows)"),
                       ("n_genera_positional_oncA_like", "synteny_groups_oncA_like_in_ge2_genera_positional",
                        "groups with oncA-like loci in positional rows of >= 2 genera"),
                       ("n_genera_oncA_like_all_rows", "synteny_groups_oncA_like_in_ge2_genera_all_rows",
                        "old definition (types column, all rows)"),
                       ("n_genera_oncA_like_42", "synteny_groups_oncA_like_in_ge2_genera_42column",
                        "old definition as published: genera_with_oncA_like column (OAF_oncA_mixed counted as oncA-like)")]:
        sel = pos[pos[col] >= 2]
        K(nm, len(sel), d + ": " + ";".join(sel.synteny_group), s1)
    both = pos[(pos.n_genera_positional_OAF >= 2) & (pos.n_genera_positional_oncA_like >= 2)]
    K("synteny_groups_OAF_and_oncA_like_in_ge2_genera_positional", len(both), "both conditions", s1)
    K("synteny_groups_with_positional_OAF_ge1_genus", int((pos.n_genera_positional_OAF >= 1).sum()),
      "groups with >= 1 positional row carrying OAF-class loci", s1)
    K("synteny_groups_with_positional_oncA_like_ge1_genus", int((pos.n_genera_positional_oncA_like >= 1).sum()),
      "groups with >= 1 positional row carrying oncA-like loci", s1)
    K("synteny_groups_without_reference_row", int((~pos.has_reference_row).sum()),
      "groups without a T. multiceps array (no row can be strong/moderate: evidence is defined relative to the T. multiceps array)", s1)
    K("synteny_groups_hydatigera_positional", int(pos.hydatigera_positional.sum()),
      "groups in which any H. taeniaeformis row is reference/strong/moderate (all 149 groups)", s1)
    K("synteny_groups_with_hydatigera_row", int((pos.hydatigera_rows_evidence != "no_row").sum()),
      "groups with any H. taeniaeformis row; evidence: " + ";".join(f"{k}:{v}" for k, v in flat[flat.tag == "htae"].evidence_strength.value_counts().items()), s1)
    K("synteny_groups_echinococcus_positional_OAF", int(pos.Echinococcus_positional_OAF.ne("none").sum()),
      "groups with a positional Echinococcus row carrying OAF-class loci: " + ";".join(pos[pos.Echinococcus_positional_OAF.ne("none")].synteny_group), s1)
    K("group_rows_types_vs_class_mismatch", int(pos.n_rows_types_vs_class_mismatch.sum()),
      "rows where OAF / oncA-like presence from the types column differs from the class columns of synteny_arrays.tsv (OAF_oncA_mixed counted in both)", s1)
    sg1 = pos.set_index("synteny_group").loc["SG001"]
    K("SG001_taenia_species_positional", sg1.taenia_species_positional_OAF,
      "Taenia species with a positional row in SG001 (45W/Tso31 array): " + sg1.Taenia_positional_OAF, s1)

    # ---------------- Task 2a: re-derived intervals of the three positions
    aog = anchor_ogs()
    g2h = tsv(ROOT / "data/orthology/gene2hog.tsv")
    g2h["tag"] = g2h.of_id.str.split("|").str[0]; g2h["gene_id"] = g2h.of_id.str.split("|", n=1).str[1]
    g2o = {t: dict(zip(d.gene_id, d.hog_N0)) for t, d in g2h.groupby("tag")}
    fam = collections.defaultdict(set)
    for f in ["proteome_family_members.tsv", "proteome_oncA_like.tsv"]:
        m = tsv(RES / f, usecols=["tag", "gene_id"])
        for r in m.itertuples():
            fam[r.tag].add(r.gene_id)
    C = {}
    for t in ["hmic", "mcor", "egra", "emul"]:
        G = gff_genes(t)
        G = G[G.biotype == "protein_coding"].copy()
        lo = all_loci[all_loci.tag == t]
        famg = set(fam[t])
        for c, gg in G.groupby("contig"):
            ll = lo[lo.contig == c]
            if len(ll):
                for r in gg.itertuples():
                    if ((ll.start <= r.end) & (ll.end >= r.start)).any():
                        famg.add(r.gene_id)
        G["og"] = G.gene_id.map(g2o.get(t, {}))
        G["is_anchor"] = G.og.isin(aog) & ~G.gene_id.isin(famg)
        og_pos = collections.defaultdict(list)
        for r in G[G.is_anchor].itertuples():
            og_pos[r.og].append((r.gene_id, r.contig, int(r.start), int(r.end)))
        dom, fn3p, eset = pfam(t)
        C[t] = dict(G=G, og_pos=og_pos, sp=deepsig_sp(t), plen=protein_lengths(t), dom=dom, fn3p=fn3p, eset=eset,
                    orf=orf_hits(t), loci=lo, fam=famg)
    units = tsv(RES / "fn3_units.tsv", usecols=["unit_id", "protein", "tag", "unit_len", "best_detector", "best_detector_bits"])
    units["gene_id"] = units.protein.str.split("|").str[1]
    unit_genes = {t: d.groupby("gene_id").apply(lambda x: ",".join(f"{u.split('/')[-1]}:{b}:{bb}" for u, b, bb in zip(x.unit_id, x.best_detector, x.best_detector_bits)), include_groups=False).to_dict()
                  for t, d in units.groupby("tag")}
    # structure tables (read-only)
    st = tsv(ROOT / "results/structure/structure_set.tsv", usecols=["model_id", "protein", "set", "stratum", "seg_len"])
    mq = tsv(ROOT / "results/structure/model_quality.tsv", usecols=["model_id", "mean_plddt_envelope", "confident"])
    us = tsv(ROOT / "results/structure/unit_structure_scores.tsv", usecols=["model_id", "outcome"])
    st = st[st.set == "context_hmic_interval"].merge(mq, on="model_id", how="left").merge(us, on="model_id", how="left")
    st["gene_id"] = st.protein.str.split("|").str[1]
    st_by_gene = st.set_index("gene_id")
    # every results/antigen_family table: which ones mention a gene id (for the interval genes)
    excl_prefix = ("synteny_", "figG_", "figH_", "r2_synteny_")
    tables = sorted(p for p in RES.glob("*.tsv") if not p.name.startswith(excl_prefix))
    tables += sorted(RES.glob("superseded_round0/*.tsv"))
    tab_text = {p: p.read_text() for p in tables}
    # blast_presence_bitscore_rethreshold.tsv = genome-wide best BLAST hit of EVERY T. solium WBPS gene in each
    # species (presence calls), not a family or candidate table; its mentions are listed separately, with the
    # T. solium query genes, which are checked against the family tables.
    NOT_FAMILY = {"blast_presence_bitscore_rethreshold.tsv"}
    bp = tsv(RES / "blast_presence_bitscore_rethreshold.tsv", usecols=["gene_id", "target_species", "best_hit", "best_bits"])
    bp["hit_gene"] = bp.best_hit.astype(str).str.split("|").str[1]
    fam_tsol = set()
    for f in ["proteome_family_members.tsv", "proteome_oncA_like.tsv"]:
        m = tsv(RES / f, usecols=["tag", "gene_id"])
        fam_tsol |= set(m[m.tag == "tsol_wbps"].gene_id)
    fu = tsv(RES / "family_union_genes.tsv", usecols=["gene_id", "tag", "family_class"])
    fam_tsol |= set(fu[(fu.tag == "tsol_wbps") & fu.family_class.isin(["OAF_member", "OAF_oncA_mixed", "oncA_like",
                                                                         "family_associated_noFnIII"])].gene_id)

    req = []
    for sg in POSITIONS:
        d = arrays[(arrays.synteny_group == sg)]
        src = list(d[d.tag == "tmul"].array_id)
        for t in ["hmic", "mcor"]:
            req.append((sg, sg, "requested", src, t))
    req.append(("SG001", "tmul:A001", "requested", ["tmul:A001"], "egra"))
    req.append(("SG001", "tmul:A001", "requested", ["tmul:A001"], "emul"))
    req.append(("SG129", "tmul:A104", "additional", ["tmul:A104"], "egra"))
    req.append(("SG129", "tmul:A104", "additional", ["tmul:A104"], "emul"))

    hit_rows, iv_rows, gene_rows, abs_rows, fig_rows = [], [], [], [], []
    for sg, query, kind, src, t in req:
        Ct = C[t]
        # re-derived projection: best of the source arrays (most anchors, then status) as in 44
        cands = []
        for a_ in src:
            res, best = project(anchors[anchors.array_id == a_], Ct["og_pos"])
            if res:
                cands.append((res["n_cluster"], 0 if res["status"] == "bracketed" else 1, a_, res, best))
        cands.sort(key=lambda x: (-x[0], x[1]))
        n_, _, a_best, res, best = cands[0]
        for h in best:
            hit_rows.append(dict(group=sg, query=query, target=t, source_array=a_best, target_gene=h[0][0],
                                 contig=h[0][1], start=h[0][2], end=h[0][3], query_side=h[1], query_rank=h[2],
                                 orthogroup=h[3]))
        tab = og_iv[(og_iv["query"] == query) & (og_iv.target == t)].iloc[0]
        rd = dict(group=sg, query=query, target=t, source_array_rederived=a_best, status_rederived=res["status"],
                  contig=res["contig"], start=res.get("start", "NA"), end=res.get("end", "NA"),
                  n_cluster=res["n_cluster"], n_left=res["n_left"], n_right=res["n_right"],
                  table_status=tab.interval_status, table_interval=tab.interval, table_n_anchors=tab.n_anchors,
                  table_anchors_left_right=tab.anchors_left_right)
        same_anchors = (res["contig"] == str(tab.interval).split(":")[0] and res["n_cluster"] == tab.n_anchors and
                        f"{res['n_left']}/{res['n_right']}" == tab.anchors_left_right)
        if res["status"] == "bracketed" or tab.interval_status == "bracketed":
            rd["agrees_with_table"] = (same_anchors and res["status"] == tab.interval_status and
                                       f"{res['contig']}:{res.get('start')}-{res.get('end')}" == tab.interval)
        else:   # one-sided intervals are not re-derived (only contig, anchor cluster size and sides are compared)
            rd["agrees_with_table"] = same_anchors
        iv_rows.append(rd)
        # taeniid side
        gpos = pos.set_index("synteny_group").loc[sg]
        sa = arrays[arrays.array_id.isin(src)]
        an_src = anchors[anchors.array_id.isin(src)]
        base = dict(group=sg, row_kind=kind, query=query, target=t, target_species=SPECIES[t],
                    taeniid_genera_positional_OAF=gpos.genera_positional_OAF,
                    taeniid_positional_rows=" | ".join(x for x in [gpos.Taenia_positional_OAF, gpos.Echinococcus_positional_OAF, gpos.Hydatigera_positional_OAF] if x != "none"),
                    reference_arrays=";".join(src), reference_span=";".join(f"{r.contig}:{r.start}-{r.end}" for r in sa.itertuples()),
                    n_loci_reference=int(sa.n_loci.sum()),
                    n_OAF_class_loci_reference=int((sa.n_class_OAF + sa.n_class_OAF_oncA_mixed).sum()),
                    reference_types=";".join(f"{k}:{v}" for k, v in sorted(collections.Counter({k: int(sa[f'n_{k}'].sum()) for k in ['18K','16K','45W','Tso31','EG95','oncB','OAF_divergent','oncA_like','noFnIII'] if sa[f'n_{k}'].sum()}).items())),
                    n_anchors_reference_left_right_inside="/".join(str(int((an_src.side == s).sum())) for s in ["left", "right", "inside"]),
                    interval_status=tab.interval_status, interval=tab.interval, interval_len=tab.interval_len,
                    n_anchors=tab.n_anchors, anchors_left_right=tab.anchors_left_right,
                    interval_rederived_agrees=rd["agrees_with_table"])
        if res["status"] != "bracketed" or tab.interval_status not in ("bracketed", "one_sided"):
            abs_rows.append(dict(base, verdict=f"no interval tested ({tab.interval_status}; {tab.n_anchors} anchors, {tab.anchors_left_right}): position not testable in this assembly"))
            continue
        c, s0, e0 = res["contig"], int(res["start"]), int(res["end"])
        G = Ct["G"]; gi = G[(G.contig == c) & (G.end >= s0) & (G.start <= e0)].sort_values("start")
        anchor_ids = {h[0][0] for h in best}
        lo = Ct["loci"]; lo = lo[(lo.contig == c) & (lo.end >= s0) & (lo.start <= e0)]
        orf = Ct["orf"]; orf = orf[(orf.contig == c) & (orf.end >= s0) & (orf.start <= e0)]
        ic = icont[(icont["query"] == query) & (icont.target == t) & (icont.kind == "interval_6frame_hmm")]
        best6 = float(ic.dom_score.max()) if len(ic) else 0.0
        n6 = int((ic.dom_score >= 10).sum())
        tab_genes = set(str(tab.genes).split(";")) - {"none", "nan"}
        good = [(r.start, r.end) for r in ic.itertuples() if r.dom_score >= 10] + [(r.start, r.end) for r in orf.itertuples() if r.score >= 10]
        cnt = collections.Counter()
        for r in gi.itertuples():
            gid = r.gene_id
            pl = Ct["plen"].get(gid, 0); spp = gid in Ct["sp"]; d_ = Ct["dom"].get(gid, "")
            u = unit_genes.get(t, {}).get(gid, "")
            hit10 = any(a <= r.end and b >= r.start for a, b in good)
            fn3sig = gid in Ct["fn3p"] or bool(u) or hit10
            cand = spp and 0 < pl <= 300 and 0 < r.n_cds_exons <= 4 and (gid in Ct["fn3p"] or hit10)
            ment_all = [p.name for p, txt in tab_text.items() if re.search(rf"(?<![A-Za-z0-9_]){re.escape(gid)}(?![0-9])", txt)]
            ment = [m_ for m_ in ment_all if m_ not in NOT_FAMILY]
            bq = bp[bp.hit_gene == gid]
            bq_fam = sorted(set(bq.gene_id) & fam_tsol)
            ss = st_by_gene.loc[gid] if gid in st_by_gene.index else None
            gene_rows.append(dict(group=sg, query=query, target=t, interval=f"{c}:{s0}-{e0}", gene_id=gid,
                                  start=r.start, end=r.end, strand=r.strand,
                                  position=("bracketing_anchor" if gid in (res.get("innermost_left"), res.get("innermost_right")) else
                                            "anchor_inside" if gid in anchor_ids else
                                            "overlaps_boundary" if (r.start < s0 or r.end > e0) else "inside"),
                                  protein_length=pl, n_cds_exons=r.n_cds_exons, signal_peptide=spp,
                                  pfam=d_ or "none", pfam_fn3=gid in Ct["fn3p"], pfam_Eset_clan_CL0159=gid in Ct["eset"],
                                  fn3_units=u or "none", overlaps_hit_ge10bits=hit10, fnIII_like_signal=fn3sig,
                                  candidate_rule=cand, no_pfam=not d_, no_pfam_le250aa=(not d_) and 0 < pl <= 250,
                                  in_table_gene_list=gid in tab_genes,
                                  structure_model=ss.model_id if ss is not None else "NA",
                                  structure_mean_plddt=ss.mean_plddt_envelope if ss is not None else "NA",
                                  structure_outcome=ss.outcome if ss is not None else "NA",
                                  family_or_candidate_tables_mentioning=";".join(ment) or "none",
                                  n_tsol_genes_with_this_best_blast_hit=len(bq),
                                  tsol_family_genes_with_this_best_blast_hit=";".join(bq_fam) or "none"))
            cnt["genes"] += 1; cnt["sp"] += spp; cnt["fn3u"] += bool(u); cnt["pf3"] += gid in Ct["fn3p"]
            cnt["eset"] += gid in Ct["eset"]; cnt["sig"] += fn3sig; cnt["cand"] += cand
            cnt["nopf"] += not d_; cnt["nopf250"] += (not d_) and 0 < pl <= 250
            cnt["inside"] += gid not in anchor_ids and r.start >= s0 and r.end <= e0
            cnt["anch"] += gid in anchor_ids
            cnt["ment"] += bool(ment); cnt["bqfam"] += bool(bq_fam)
        rg = set(gi.gene_id)
        sset = st[st.gene_id.isin(rg)]
        is_h = t == "hmic"
        n_pred = len(sset); n_conf = int((sset.mean_plddt_envelope >= 70).sum()); n_oaf = int((sset.outcome == "OAF-like").sum())
        sig_genes = [x["gene_id"] for x in gene_rows if x["query"] == query and x["target"] == t and x["fnIII_like_signal"]]
        verdict = (f"bracketed by {res['n_left']}+{res['n_right']} anchors; {cnt['genes']} genes, "
                   f"{len(lo)} family loci of any class, {cnt['cand']} candidates, "
                   f"{cnt['sig']} genes with an FnIII-like signal{(' (' + ','.join(sig_genes) + ')') if sig_genes else ''}, "
                   f"best interval six-frame hit {best6} bits, {len(orf)} genome-wide ORF hits")
        if is_h:
            verdict += (f"; {cnt['nopf250']} Pfam-less genes <= 250 aa, {n_pred} predicted, {n_conf} with pLDDT >= 70, "
                        f"{n_oaf} OAF-like: structure excludes nothing")
        abs_rows.append(dict(base, contig=c, start=s0, end=e0, length_bp=e0 - s0 + 1,
                             n_anchors_left=res["n_left"], n_anchors_right=res["n_right"],
                             n_genes_overlapping=cnt["genes"], n_genes_table=int(tab.n_genes),
                             gene_list_agrees_with_table=rg == tab_genes,
                             n_genes_strictly_inside_non_anchor=cnt["inside"], n_anchor_genes_in_interval=cnt["anch"],
                             n_genes_signal_peptide=cnt["sp"], n_genes_signal_peptide_table=int(tab.n_genes_with_signal_peptide),
                             n_genes_with_fn3_unit=cnt["fn3u"], n_genes_pfam_fn3=cnt["pf3"],
                             n_genes_pfam_Eset_clan=cnt["eset"], n_genes_fnIII_like_signal=cnt["sig"],
                             n_family_loci_any_class=len(lo), family_loci=";".join(f"{r.locus}({r.family_class})" for r in lo.itertuples()) or "none",
                             n_genome_orf_hits=len(orf), best_genome_orf_bits=float(orf.score.max()) if len(orf) else 0.0,
                             n_interval_6frame_hits=len(ic), n_interval_6frame_hits_ge10bits=n6,
                             best_interval_6frame_bits=best6,
                             best_interval_6frame_hit=tab.interval_6frame_best,
                             n_candidates=cnt["cand"], n_candidates_table=int(tab.n_candidates),
                             n_genes_mentioned_in_family_or_candidate_tables=cnt["ment"],
                             n_genes_best_blast_hit_of_tsol_family_gene=cnt["bqfam"],
                             n_genes_no_pfam=cnt["nopf"], n_genes_no_pfam_le250aa=cnt["nopf250"],
                             structure_n_predicted=n_pred if is_h else "NA",
                             structure_n_plddt_ge70=n_conf if is_h else "NA",
                             structure_n_OAF_like=n_oaf if is_h else "NA",
                             verdict=verdict))
        # figure H data (hmic panels only)
        if t == "hmic":
            fig_rows += figure_rows(sg, src, a_best, arrays, anchors, alo, best, gi, Ct, c, s0, e0, anchor_ids,
                                    gene_rows, query)
    pd.DataFrame(hit_rows).to_csv(OUT / "rederived_anchor_hits.tsv", sep="\t", index=False)
    pd.DataFrame(iv_rows).to_csv(OUT / "rederived_intervals.tsv", sep="\t", index=False, na_rep="NA")
    gr = pd.DataFrame(gene_rows)
    gr.to_csv(RES / "r2_synteny_interval_genes.tsv", sep="\t", index=False, na_rep="NA")
    ab = pd.DataFrame(abs_rows)
    ab.to_csv(RES / "r2_synteny_positional_absence.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(fig_rows).to_csv(RES / "figH_positional_absence_data.tsv", sep="\t", index=False, na_rep="NA")

    # ---------------- Task 2b: generalisation over all groups
    summ = generalise(pos, og_iv, icont, C, key)
    summ.to_csv(RES / "r2_synteny_outgroup_summary.tsv", sep="\t", index=False, na_rep="NA")
    mc = mcorti_positions(og_iv, C, key)
    mc.to_csv(RES / "r2_synteny_mcorti_gene_positions.tsv", sep="\t", index=False, na_rep="NA")
    h = ab[(ab.target == "hmic")]
    for r in h.itertuples():
        I = lambda v: int(float(v))
        K(f"{r.group}_hmic_interval", f"{r.interval} ({I(r.length_bp)} bp; {I(r.n_anchors_left)}+{I(r.n_anchors_right)} anchors; "
          f"{I(r.n_genes_overlapping)} genes; SP {I(r.n_genes_signal_peptide)}; FnIII-signal genes {I(r.n_genes_fnIII_like_signal)}; "
          f"family loci {I(r.n_family_loci_any_class)}; genome ORF hits {I(r.n_genome_orf_hits)}; best 6-frame {r.best_interval_6frame_bits} bits; "
          f"candidates {I(r.n_candidates)}; Pfam-less <=250 aa {I(r.n_genes_no_pfam_le250aa)}; structures {I(r.structure_n_predicted)} "
          f"predicted / {I(r.structure_n_plddt_ge70)} pLDDT>=70 / {I(r.structure_n_OAF_like)} OAF-like)",
          "re-derived bracketed H. microstoma interval of the position", "results/antigen_family/r2_synteny_positional_absence.tsv")
    K("hmic_intervals_rederived_agree", f"{int(ab.interval_rederived_agrees.sum())}/{len(ab)}",
      "requested/additional rows whose re-derived interval (status, coordinates, anchors) equals synteny_outgroup_intervals.tsv",
      "data/antigen_family/r2/synteny/rederived_intervals.tsv")
    K("hmic_interval_genes_rederived_agree", f"{int(ab.gene_list_agrees_with_table.fillna(False).astype(bool).sum())}/{int(ab.gene_list_agrees_with_table.notna().sum())}",
      "rows with an interval whose re-derived gene list (raw GFF3) equals the genes column of synteny_outgroup_intervals.tsv",
      "results/antigen_family/r2_synteny_positional_absence.tsv")
    pd.DataFrame(key).to_csv(RES / "r2_synteny_key_numbers.tsv", sep="\t", index=False)
    print(pd.DataFrame(key).to_string())


def figure_rows(sg, src, a_best, arrays, anchors, alo, best, gi, Ct, c, s0, e0, anchor_ids, gene_rows, query):
    """Tidy rows for figure H: one panel per position; tracks taeniid reference (T. multiceps) and H. microstoma."""
    rows = []
    sa = arrays[arrays.array_id.isin(src)]
    an = anchors[anchors.array_id == a_best]
    hits = {}
    for h in best:
        hits.setdefault(h[3], []).append(h[0])
    tc = sa.contig.iloc[0]
    for r in an.itertuples():
        rows.append(dict(panel=sg, track="taeniid_reference", tag="tmul", contig=tc, feature="anchor", id=r.gene,
                         orthogroup=r.orthogroup, start=r.start, end=r.end, strand=r.strand, side=r.side, rank=r.rank,
                         label=f"{r.side}{r.rank}", matched_in_outgroup=r.orthogroup in hits, flag="NA"))
    for r in alo[alo.array_id.isin(src)].itertuples():
        rows.append(dict(panel=sg, track="taeniid_reference", tag="tmul", contig=r.contig, feature="family_locus",
                         id=r.locus, orthogroup="NA", start=r.start, end=r.end, strand=r.strand, side="NA", rank="NA",
                         label=f"{r._7}:{r.named_type}", matched_in_outgroup="NA", flag="NA"))
    for r in sa.itertuples():
        rows.append(dict(panel=sg, track="taeniid_reference", tag="tmul", contig=r.contig, feature="array",
                         id=r.array_id, orthogroup="NA", start=r.start, end=r.end, strand="NA", side="NA", rank="NA",
                         label=f"{r.n_loci} loci", matched_in_outgroup="NA", flag="NA"))
    side_of = {r.orthogroup: (r.side, r.rank) for r in an.itertuples()}
    for og, gl in hits.items():
        for g in gl:
            if g[1] != c:
                continue
            rows.append(dict(panel=sg, track="hmic", tag="hmic", contig=c, feature="anchor", id=g[0], orthogroup=og,
                             start=g[2], end=g[3], strand="NA", side=side_of[og][0], rank=side_of[og][1],
                             label=f"{side_of[og][0]}{side_of[og][1]}", matched_in_outgroup=True, flag="NA"))
    for x in gene_rows:
        if x["query"] == query and x["target"] == "hmic" and x["gene_id"] not in anchor_ids:
            fl = ("fnIII_like_signal" if x["fnIII_like_signal"] else "signal_peptide" if x["signal_peptide"] else
                  "no_pfam_le250aa" if x["no_pfam_le250aa"] else "other")
            rows.append(dict(panel=sg, track="hmic", tag="hmic", contig=c, feature="interval_gene", id=x["gene_id"],
                             orthogroup="NA", start=x["start"], end=x["end"], strand=x["strand"], side="NA", rank="NA",
                             label=x["pfam"], matched_in_outgroup="NA", flag=fl))
    rows.append(dict(panel=sg, track="hmic", tag="hmic", contig=c, feature="interval", id=f"{c}:{s0}-{e0}",
                     orthogroup="NA", start=s0, end=e0, strand="NA", side="NA", rank="NA", label="bracketed interval",
                     matched_in_outgroup="NA", flag="NA"))
    # windows and kb coordinates (each track relative to its own window start; hmic flipped if inverted)
    df = pd.DataFrame(rows)
    for trk in ["taeniid_reference", "hmic"]:
        m = df.track == trk
        w0 = df[m & df.feature.isin(["anchor", "array", "interval"])].start.min()
        df.loc[m, "win_start"] = w0
        df.loc[m, "win_end"] = df[m & df.feature.isin(["anchor", "array", "interval"])].end.max()
    ref = df[(df.track == "taeniid_reference") & (df.feature == "anchor")].groupby("orthogroup").start.min()
    hm = df[(df.track == "hmic") & (df.feature == "anchor")].groupby("orthogroup").start.min()
    common = [o for o in hm.index if o in ref.index]
    flip = False
    if len(common) >= 2:
        import numpy as np
        x = ref.loc[common].astype(float).values; y = hm.loc[common].astype(float).values
        flip = float(np.corrcoef(x, y)[0, 1]) < 0
    m = df.track == "hmic"
    df["flipped"] = False
    df.loc[m, "flipped"] = flip
    df["x_start_kb"] = (df.start - df.win_start) / 1000
    df["x_end_kb"] = (df.end - df.win_start) / 1000
    if flip:
        L_ = (df.loc[m, "win_end"] - df.loc[m, "win_start"]) / 1000
        a_ = L_ - df.loc[m, "x_end_kb"]; b_ = L_ - df.loc[m, "x_start_kb"]
        df.loc[m, "x_start_kb"] = a_; df.loc[m, "x_end_kb"] = b_
    return df.to_dict("records")


def generalise(pos, og_iv, icont, C, key):
    grp = og_iv[og_iv.query_kind == "synteny_group"].copy()
    p = pos.set_index("synteny_group")
    grp["n_genera_pos_oaf"] = grp["query"].map(p.n_genera_positional_OAF)
    grp["n_genera_pos_onc"] = grp["query"].map(p.n_genera_positional_oncA_like)
    six = icont[icont.kind == "interval_6frame_hmm"].groupby(["query", "target"]).dom_score.max()
    grp["best6"] = [six.get((q, t), 0.0) for q, t in zip(grp["query"], grp.target)]
    scopes = [("all_placed_groups", grp),
              ("groups_positional_OAF_ge1_genus", grp[grp.n_genera_pos_oaf >= 1]),
              ("groups_positional_OAF_ge2_genera", grp[grp.n_genera_pos_oaf >= 2]),
              ("groups_positional_oncA_like_ge1_genus", grp[grp.n_genera_pos_onc >= 1]),
              ("groups_no_positional_OAF", grp[grp.n_genera_pos_oaf == 0]),
              ("named_array_queries", og_iv[(og_iv.query_kind == "named_array") & og_iv.target.isin(["hmic", "mcor"])].assign(best6=0.0))]
    rows = []
    for name, d in scopes:
        for t in ["hmic", "mcor"]:
            x = d[d.target == t]
            if name == "named_array_queries":
                six_n = icont[icont.kind == "interval_6frame_hmm"].groupby(["query", "target"]).dom_score.max()
                x = x.assign(best6=[six_n.get((q, tt), 0.0) for q, tt in zip(x["query"], x.target)])
            st = x.interval_status.fillna("NA")
            br = x[st == "bracketed"]
            found = x[st.isin(["bracketed", "one_sided"])]
            dist = br.drop_duplicates("interval")
            rows.append(dict(scope=name, target=t, n_queries=len(x),
                             n_interval_found=len(found), n_bracketed=len(br), n_one_sided=int((st == "one_sided").sum()),
                             n_beyond_contig_end=int(st.str.contains("beyond_contig_end").sum()),
                             n_below_k_or_single_anchor=int((st.str.contains("below_k") | st.str.contains("single_anchor")).sum() - (st.str.contains("beyond_contig_end") & st.str.contains("below_k")).sum()),
                             n_not_found=int((st == "not_found").sum()),
                             n_distinct_bracketed_intervals=len(dist),
                             bracketed_with_candidate=int((br.n_candidates.fillna(0) > 0).sum()),
                             bracketed_with_family_locus_any_class=int((br.n_all_loci_any_class.fillna(0) > 0).sum()),
                             bracketed_with_genome_orf_hit=int((br.n_genome_orf_hits.fillna(0) > 0).sum()),
                             bracketed_with_6frame_hit_ge10=int((br.n_interval_6frame_hits_ge10bits.fillna(0) > 0).sum()),
                             bracketed_with_6frame_hit_gt11=int((br.best6 > 11).sum()),
                             bracketed_with_fnIII_domain_gene=int((br.fnIII_domain_genes.fillna("none") != "none").sum()),
                             distinct_bracketed_with_6frame_hit_ge10=int((dist.n_interval_6frame_hits_ge10bits.fillna(0) > 0).sum()),
                             distinct_bracketed_with_fnIII_domain_gene=int((dist.fnIII_domain_genes.fillna("none") != "none").sum()),
                             max_6frame_bits_bracketed=float(br.best6.max()) if len(br) else "NA",
                             fnIII_domain_genes_in_bracketed=";".join(sorted({g for v in dist.fnIII_domain_genes.fillna("none") for g in str(v).split(";") if g != "none"})) or "none",
                             n_signal_peptide_genes_bracketed_distinct=int(dist.n_genes_with_signal_peptide.fillna(0).sum()),
                             found_with_candidate=int((found.n_candidates.fillna(0) > 0).sum()),
                             found_with_family_locus_any_class=int((found.n_all_loci_any_class.fillna(0) > 0).sum()),
                             found_with_6frame_hit_ge10=int((found.n_interval_6frame_hits_ge10bits.fillna(0) > 0).sum()),
                             bracketed_queries=";".join(br["query"]) if len(br) <= 80 else f"{len(br)} queries",
                             bracketed_with_family_locus=";".join(f"{q}:{l}" for q, l in zip(br[br.n_all_loci_any_class.fillna(0) > 0]["query"], br[br.n_all_loci_any_class.fillna(0) > 0].all_loci)) or "none",
                             bracketed_with_6frame_ge10=";".join(f"{q}:{b}" for q, b in zip(br[br.n_interval_6frame_hits_ge10bits.fillna(0) > 0]["query"], br[br.n_interval_6frame_hits_ge10bits.fillna(0) > 0].interval_6frame_best)) or "none"))
    s = pd.DataFrame(rows)
    src = "results/antigen_family/r2_synteny_outgroup_summary.tsv"
    for r in s.itertuples():
        if r.scope in ("all_placed_groups", "groups_positional_OAF_ge1_genus", "named_array_queries"):
            key.append(dict(name=f"outgroup_{r.scope}_{r.target}",
                            value=f"queries {r.n_queries}; found {r.n_interval_found} (bracketed {r.n_bracketed}, distinct {r.n_distinct_bracketed_intervals}; one-sided {r.n_one_sided}); beyond contig end {r.n_beyond_contig_end}; below k/single {r.n_below_k_or_single_anchor}; not found {r.n_not_found}; bracketed with candidate {r.bracketed_with_candidate}, family locus {r.bracketed_with_family_locus_any_class}, 6-frame >= 10 bits {r.bracketed_with_6frame_hit_ge10}; found with 6-frame >= 10 bits {r.found_with_6frame_hit_ge10}",
                            definition="synteny_outgroup_intervals.tsv rows of this scope and target", source_file=src))
    return s


def mcorti_positions(og_iv, C, key):
    G = C["mcor"]["G"].set_index("gene_id")
    fg = tsv(RES / "synteny_outgroup_fn3_genes.tsv")
    mi = og_iv[og_iv.target == "mcor"].copy()
    an = C["mcor"]["G"]
    rows = []
    for g in MCU6 + ["MCU_013284"]:
        r = G.loc[g]
        same = mi[mi.interval.fillna("NA").str.split(":").str[0] == r.contig]
        ov = []
        for x in same.itertuples():
            try:
                a_, b_ = map(int, x.interval.split(":")[1].split("-"))
            except Exception:
                continue
            ov.append(f"{x.query}:{x.interval_status}:{x.interval}:dist{max(0, a_ - r.end, r.start - b_)}")
        n_anch_contig = int(((an.contig == r.contig) & an.is_anchor).sum())
        f = fg[fg.gene == g].iloc[0]
        cls = ("no anchor gene on its scaffold: position untestable" if n_anch_contig == 0 else
               f"maps via {f.tmul_n_anchors} anchor(s) to T. multiceps {f.tmul_position} ({f.tmul_anchor_sides}), "
               f"E. granulosus {f.egra_position} ({f.egra_n_anchors} anchors); synteny groups within 200 kb: {f.tmul_synteny_groups_within_200kb}; "
               f"E. granulosus family arrays within 200 kb: {f.egra_arrays_within_200kb}")
        rows.append(dict(gene=g, in_six_subthreshold=g in MCU6, contig=r.contig, start=r.start, end=r.end,
                         contig_len=f.contig_len, n_anchor_genes_on_contig=n_anch_contig,
                         mcor_intervals_on_same_contig=";".join(ov) or "none",
                         tmul_position=f.tmul_position, tmul_n_anchors=f.tmul_n_anchors,
                         tmul_synteny_groups_within_200kb=f.tmul_synteny_groups_within_200kb,
                         egra_position=f.egra_position, egra_n_anchors=f.egra_n_anchors,
                         egra_arrays_within_200kb=f.egra_arrays_within_200kb, position_class=cls))
    df = pd.DataFrame(rows)
    six = df[df.in_six_subthreshold]
    key.append(dict(name="mcorti_six_subthreshold_without_anchor",
                    value=f"{int((six.n_anchor_genes_on_contig == 0).sum())}/6: " + ";".join(six[six.n_anchor_genes_on_contig == 0].gene),
                    definition="sub-threshold M. corti genes on a scaffold/contig without any anchor gene",
                    source_file="results/antigen_family/r2_synteny_mcorti_gene_positions.tsv"))
    key.append(dict(name="mcorti_six_subthreshold_in_any_interval",
                    value=int((six.mcor_intervals_on_same_contig != "none").sum()),
                    definition="sub-threshold M. corti genes on the same scaffold as any M. corti synteny interval (found or predicted)",
                    source_file="results/antigen_family/r2_synteny_mcorti_gene_positions.tsv"))
    return df


if __name__ == "__main__":
    main()
