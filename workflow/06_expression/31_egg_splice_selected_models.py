#!/usr/bin/env python3
"""Final integration (review S-006): egg splice evidence of every family unit counted on its SELECTED gene model.

Rule (written and hashed before any count was produced): workflow/06_expression/docs/r2_egg_splice_rule.md
(sha256 + time in r2_egg_splice_rule.md.sha256; later departures in its DEVIATIONS section).

Per unit (95 rows of results/integrated/gene_models/r2_model_evidence_classes.tsv) and egg library:
  (a) unique spliced fragments on the CODING introns of the selected model (consecutive exons on one WBPS19 contig);
  (b) on UTR introns of the same transcript: annotated UTR introns of a round-2 model, plus junctions inside the
      2-kb 5' / 3' UTR windows (truncated at the next same-strand gene), canonical on the gene strand, >= 2 unique
      fragments in >= 1 library of the splice-evidence set, one per overlapping set;
  (c) every other egg junction inside the gene span (listed, never classed).
Classes: rna_levels() of 17_egg_evidence_classes.py (taken from its source), S and K from egg_spliced_threshold.tsv /
egg_spliced_support_ladder.tsv (not re-tuned): egg_rna_evidence_selected_model on (a)+(b) distinct fragments,
class_coding_introns_only on (a); egg_evidence_class_selected_model = combine() of step 17 with the spliced flag on
(a)+(b) and the WBPS19 gene's exon-coverage flags unchanged (WBPS19 gene units; module 14 reads it).

Inputs (read-only caches): data/rnaseq/egg_calibration/egg_rep{1,2}.junction_fragments.tsv.gz (step 10),
results/expression/splice_evidence/{junctions_genomewide.tsv.gz,libraries.tsv}, data/rnaseq/egg_calibration/
reference/contigs.tsv, results/expression/{egg_evidence_genes,egg_evidence_family_loci,egg_spliced_threshold,
egg_spliced_support_ladder}.tsv, results/integrated/gene_models/{r2_model_evidence_classes.tsv,
intermediate/models_all.tsv,intermediate/r2_model_catalogue.tsv}, config/frozen (family membership loader).
Outputs (results/expression/): r2_egg_splice_selected_models.tsv (unit x library), r2_egg_splice_selected_models_
introns.tsv (junction rows), r2_egg_splice_selected_models_classes.tsv (unit rows, old vs new), r2_egg_splice_
selected_models_summary.tsv (tallies, background check), r2_egg_splice_key_numbers.tsv (canonical keys),
fig_egg_evidence_selected_models_data.tsv (figure data); APPENDED columns (removed and re-appended on every run, so a
re-run is byte-identical; every pre-existing column keeps its meaning) in gene_stage_summary.tsv and
egg_evidence_family_loci.tsv; APPENDED rows (scales egg_rna_evidence_selected_model*) in egg_family_evidence_by_class.tsv.
Usage: python3 -I -B workflow/06_expression/31_egg_splice_selected_models.py      (one thread, ~1 min, no BAM read)
"""
import ast
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RES = ROOT / "results/expression"
GM = ROOT / "results/integrated/gene_models"
CAL = ROOT / "data/rnaseq/egg_calibration"
SE = RES / "splice_evidence"
RULE = HERE / "docs/r2_egg_splice_rule.md"
sys.path.insert(0, str(ROOT / "workflow/lib"))
import family_membership as fmem  # noqa: E402  (frozen membership; the only membership source)

EGG = {"egg_rep1": "SRR14668032", "egg_rep2": "SRR14668033"}
SUF = {"egg_rep1": "rep1", "egg_rep2": "rep2"}
WINDOW = 2000                      # R4.1, fixed in the rule
MIN_SUPPORT = 2                    # R4.3: >= 2 unique fragments in >= 1 library of the splice-evidence set
CANONICAL = {"+": {"GT-AG", "GC-AG", "AT-AC"}, "-": {"CT-AC", "CT-GC", "GT-AT"}}   # dinuc_fwd read on the + strand
SCALE_NEW = "egg_rna_evidence_selected_model"
SCALE_CODING = "egg_rna_evidence_selected_model_coding_introns_only"
APPEND_STAGE = ["egg_splice_selected_model", "egg_spliced_selected_coding_unique_rep1", "egg_spliced_selected_coding_unique_rep2",
                "egg_spliced_selected_utr_unique_rep1", "egg_spliced_selected_utr_unique_rep2",
                "egg_spliced_selected_coding_plus_utr_unique_rep1", "egg_spliced_selected_coding_plus_utr_unique_rep2",
                "egg_rna_evidence_selected_model", "egg_rna_evidence_selected_model_coding_introns_only"]
APPEND_LOCI = ["selected_model_unit_id", "selected_model_of_unit", "egg_rna_evidence_selected_model_of_unit",
               "egg_rna_evidence_selected_model_coding_introns_only_of_unit", "egg_spliced_selected_coding_plus_utr_unique_rep1_of_unit",
               "egg_spliced_selected_coding_plus_utr_unique_rep2_of_unit"]


# ------------------------------------------------------------------------------------------------ rule functions of step 17
def step17_functions():
    """rna_levels / combine and the constants they use, compiled from the source of 17_egg_evidence_classes.py (the
    script itself reads results/ at import time and is not imported; same approach as tests/test_egg_class_rules_r2.py)."""
    src = (HERE / "17_egg_evidence_classes.py").read_text()
    keep = [n for n in ast.parse(src).body if (isinstance(n, ast.FunctionDef) and n.name in ("rna_levels", "combine")) or
            (isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id in ("RNA_DEF", "RNA_ORDER", "CLASS_DEF", "EVIDENCE_ORDER")
                                               for t in n.targets))]
    ns = {"np": np, "pd": pd}
    exec(compile(ast.Module(body=keep, type_ignores=[]), "17_egg_evidence_classes.py", "exec"), ns)
    return ns


# ------------------------------------------------------------------------------------------------ models
def wbps(contig):
    return str(contig).startswith("pathogen_TSM_")


def model_structure(mid, MA, CAT):
    """transcript-ordered exons [(contig, start, end, strand, cds_part)] plus start / stop facts of one selected model.
    cds_part = (cds_start, cds_end) in genome coordinates of the coding part of the exon (None = UTR-only exon)."""
    if mid.startswith("r2:"):
        c = CAT.loc[mid]
        ex = []
        for part in str(c.exons).split(";"):
            ctg, rest = part.rsplit(":", 1)
            span, st = rest[:-3], rest[-2]
            a, b = map(int, span.split("-"))
            ex.append([ctg, a, b, st])
        need = int(c.cds_length)
        out = []
        for ctg, a, b, st in ex:
            L = b - a + 1
            if need <= 0:
                out.append((ctg, a, b, st, None))
            elif need >= L:
                out.append((ctg, a, b, st, (a, b))); need -= L
            else:
                out.append((ctg, a, b, st, (a, a + need - 1) if st == "+" else (b - need + 1, b))); need = 0
        has_start = str(c.starts_with_met) == "True"
        has_stop = str(c.stop_codon_found) == "True"
        return out, has_start, has_stop, 0
    m = MA.loc[mid]
    iv = sorted(tuple(map(int, x.split("-"))) for x in str(m.cds_exons).split(","))
    if m.strand == "-":
        iv = iv[::-1]
    out = [(m.contig, a, b, m.strand, (a, b)) for a, b in iv]
    return out, str(m.has_start_met) == "True", str(m.has_stop) == "True", 3 if str(m.stop_after_cds) == "True" else 0


def introns_of(ex):
    """(contig, s, e, strand, kind) for consecutive exons; kind coding / utr_annotated / not_scorable."""
    out, not_scorable = [], 0
    for x, y in zip(ex[:-1], ex[1:]):
        if x[0] != y[0] or x[3] != y[3] or not wbps(x[0]):
            not_scorable += 1
            continue
        s, e = (x[2] + 1, y[1] - 1) if x[3] == "+" else (y[2] + 1, x[1] - 1)
        kind = "coding" if (x[4] is not None and y[4] is not None) else "utr_annotated"
        out.append((x[0], s, e, x[3], kind))
    return out, not_scorable


def cds_ends(ex, has_start, has_stop, stop_extra):
    """genome position of the start codon's first base and of the last CDS base (stop included), when on WBPS19."""
    cds = [x for x in ex if x[4] is not None]
    f, l = cds[0], cds[-1]
    start = (f[0], f[4][0] if f[3] == "+" else f[4][1], f[3]) if has_start and wbps(f[0]) else None
    stop = None
    if has_stop and wbps(l[0]):
        stop = (l[0], (l[4][1] + stop_extra) if l[3] == "+" else (l[4][0] - stop_extra), l[3])
    return start, stop


# ------------------------------------------------------------------------------------------------ data
def load_egg_junctions():
    out = {}
    for lab in EGG:
        J = pd.read_csv(CAL / f"{lab}.junction_fragments.tsv.gz", sep="\t")
        J = J[J.unique == 1]
        out[lab] = {k: set(v) for k, v in J.groupby(["contig", "intron_start", "intron_end"]).frag}
    return out


def load_genomewide(lib_tab):
    cols = ["library", "contig", "intron_start", "intron_end", "strand", "xs_plus", "xs_minus", "dinuc_fwd", "fragments_unique"]
    JG = pd.read_csv(SE / "junctions_genomewide.tsv.gz", sep="\t", usecols=cols, dtype={"library": "category", "contig": "category"})
    L = lib_tab.set_index("library")
    use = set(L.index[~((L.stage_group == "egg") & (L.depth == "first_10M_pairs"))])     # 10 M egg subsets excluded
    JG = JG[JG.library.isin(use)]
    agg = JG.groupby(["contig", "intron_start", "intron_end"], observed=True).agg(
        support_max_one_library=("fragments_unique", "max"), pooled_unique=("fragments_unique", "sum"),
        xs_plus=("xs_plus", "sum"), xs_minus=("xs_minus", "sum"), dinuc_fwd=("dinuc_fwd", "first")).reset_index()
    agg["strand_call"] = np.where(agg.xs_plus > agg.xs_minus, "+", np.where(agg.xs_minus > agg.xs_plus, "-", "."))
    agg["contig"] = agg.contig.astype(str)
    G = {(r.contig, int(r.intron_start), int(r.intron_end)): r for r in agg.itertuples(index=False)}
    stage = L.stage_group.to_dict()
    cy = JG[JG.library.map(lambda x: stage.get(x) != "egg")].copy()
    cy["stage_group"] = cy.library.map(stage).astype(str)
    cy["contig"] = cy.contig.astype(str)
    cyst = {k: d.groupby("stage_group").fragments_unique.sum().to_dict() for k, d in cy.groupby(["contig", "intron_start", "intron_end"])}
    return G, cyst, sorted(set(cy.stage_group))


def qualifies(k, strand, G):
    """R4.2 + R4.3 for a junction key; returns (ok, reason, row)."""
    r = G.get(k)
    if r is None:
        return False, "utr_window_below_support", None
    if r.dinuc_fwd not in CANONICAL[strand] or r.strand_call != strand:
        return False, "utr_window_not_gene_strand_or_noncanonical", r
    if r.support_max_one_library < MIN_SUPPORT:
        return False, "utr_window_below_support", r
    return True, "", r


# ------------------------------------------------------------------------------------------------ main
def main():
    F = step17_functions()
    S = int(pd.read_csv(RES / "egg_spliced_threshold.tsv", sep="\t").S_chosen.max())
    lad = pd.read_csv(RES / "egg_spliced_support_ladder.tsv", sep="\t")
    K = int(lad.k[lad.chosen_K.astype(str) == "True"].iloc[0])
    U = pd.read_csv(GM / "r2_model_evidence_classes.tsv", sep="\t", dtype=str, keep_default_na=False)
    # locus rows carry gene_id "NA" in the source table: no WBPS19 gene (written as "", as in the member table)
    U["gene_id"] = np.where((U.row_type == "gene") & ~U.gene_id.isin(["", "NA"]), U.gene_id, "")
    MA = pd.read_csv(GM / "intermediate/models_all.tsv", sep="\t", dtype=str, keep_default_na=False).drop_duplicates("model_id").set_index("model_id")
    CAT = pd.read_csv(GM / "intermediate/r2_model_catalogue.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("model_id")
    EG = pd.read_csv(RES / "egg_evidence_genes.tsv", sep="\t", low_memory=False)
    EGi = EG.set_index("gene_id")
    EFL = pd.read_csv(RES / "egg_evidence_family_loci.tsv", sep="\t", keep_default_na=False, dtype=str)
    lib_tab = pd.read_csv(SE / "libraries.tsv", sep="\t", dtype=str)
    EJ = load_egg_junctions()
    G, CY, stages = load_genomewide(lib_tab)
    g_by_ctg = {}
    for k in G:
        g_by_ctg.setdefault(k[0], []).append(k)
    rule_sha = hashlib.sha256(RULE.read_bytes()).hexdigest()
    fixed = Path(str(RULE) + ".sha256").read_text().split()
    rule_sha = f"{rule_sha} (as fixed before counting: {fixed[0]}, {fixed[3]})"

    # ---- structures of all selected models (needed for window truncation by other units)
    ST = {}
    for r in U.itertuples():
        ex, hs, hp, xtra = model_structure(r.r2_model, MA, CAT)
        ST[r.unit_id] = dict(ex=ex, has_start=hs, has_stop=hp, extra=xtra)
    cds_span = {}       # unit -> {contig: (strand, lo, hi)} of the CDS on each WBPS19 contig
    for u, d in ST.items():
        sp = {}
        for ctg, a, b, st, cp in d["ex"]:
            if cp is None or not wbps(ctg):
                continue
            lo, hi = sp.get(ctg, (st, 10 ** 12, -1))[1:]
            sp[ctg] = (st, min(lo, cp[0]), max(hi, cp[1]))
        cds_span[u] = sp
    genes_by_ctg = {c: d for c, d in EG[["gene_id", "contig", "start", "end", "strand"]].groupby("contig")}
    ctg_len = pd.read_csv(CAL / "reference/contigs.tsv", sep="\t").set_index("contig").length.astype(int).to_dict()

    def window(u, own_genes, ctg, strand, lo_hi, side):
        """[w0, w1] of a UTR window (or None), truncated at the nearest same-strand blocker (R4.1)."""
        lo, hi = cds_span[u][ctg][1], cds_span[u][ctg][2]
        a, b = max(1, lo_hi[0]), min(ctg_len.get(ctg, lo_hi[1]), lo_hi[1])      # a window cannot leave the contig
        blockers = []
        g = genes_by_ctg.get(ctg)
        if g is not None:
            g = g[(g.strand == strand) & ~g.gene_id.isin(own_genes) & ~((g.start <= hi) & (g.end >= lo))]
            blockers += list(zip(g.start.astype(int), g.end.astype(int)))
        for v, sp in cds_span.items():
            if v == u or ctg not in sp or sp[ctg][0] != strand:
                continue
            s2, e2 = sp[ctg][1], sp[ctg][2]
            if s2 <= hi and e2 >= lo:          # overlaps this model's CDS span (same gene / joined model): not a blocker
                continue
            blockers.append((s2, e2))
        if side == "up":    # window to the left of lo (coordinates < lo)
            for s2, e2 in blockers:
                if e2 >= a and s2 <= b:
                    a = max(a, e2 + 1)
        else:
            for s2, e2 in blockers:
                if s2 <= b and e2 >= a:
                    b = min(b, s2 - 1)
        return (a, b) if a <= b else None

    unit_rows, lib_rows, intron_rows, fig_rows = [], [], [], []
    win_total_bp = 0
    for r in U.itertuples():
        u, d = r.unit_id, ST[r.unit_id]
        ex = d["ex"]
        ins, n_ns = introns_of(ex)
        start, stop = cds_ends(ex, d["has_start"], d["has_stop"], d["extra"])
        own = {r.gene_id} if r.gene_id else set()
        cat = {}                                   # junction key -> (category, reason)
        for ctg, s, e, st, kind in ins:
            cat[(ctg, s, e)] = ("coding", "") if kind == "coding" else ("utr_annotated", "annotated UTR intron of the round-2 model")
        # UTR windows
        wins = []
        if stop is not None:
            ctg, p, st = stop
            w = window(u, own, ctg, st, (p + 1, p + WINDOW) if st == "+" else (p - WINDOW, p - 1), "down" if st == "+" else "up")
            if w:
                wins.append((ctg, st, "3p", w))
        if start is not None:
            ctg, p, st = start
            w = window(u, own, ctg, st, (p - WINDOW, p - 1) if st == "+" else (p + 1, p + WINDOW), "up" if st == "+" else "down")
            if w:
                wins.append((ctg, st, "5p", w))
        win_total_bp += sum(w[3][1] - w[3][0] + 1 for w in wins)
        # candidates inside windows: union of keys of the genome-wide table and the egg tables
        cand_keys = set()
        keys_all = set()
        for lab in EGG:
            keys_all |= {k for k in EJ[lab] if k[0] in {c for c, *_ in wins} or k[0] in cds_span[u]}
        for ctg, st, side, (w0, w1) in wins:
            for k in g_by_ctg.get(ctg, ()):
                if w0 <= k[1] and k[2] <= w1:
                    cand_keys.add((k, st, side))
            for k in keys_all:
                if k[0] == ctg and w0 <= k[1] and k[2] <= w1:
                    cand_keys.add((k, st, side))
        qual = []
        for k, st, side in sorted(cand_keys):
            if k in cat:
                continue
            ok, why, row = qualifies(k, st, G)
            if ok:
                qual.append((k, side, int(row.pooled_unique)))
            else:
                cat.setdefault(k, ("other", why))
        # R4.4 one intron per overlapping set (highest pooled; ties smaller start, then end)
        qual.sort(key=lambda x: (-x[2], x[0][1], x[0][2]))
        chosen = []
        for k, side, pu in qual:
            if any(k[0] == c[0] and k[1] <= c[2] and c[1] <= k[2] for c, _ in chosen):
                cat[k] = ("other", "alternative_utr_junction")
            else:
                chosen.append((k, side)); cat[k] = (f"utr_{side}", "")
        # (c) every other egg junction inside the gene span
        span = {}
        for ctg, (st, lo, hi) in cds_span[u].items():
            span[ctg] = [lo, hi]
        for ctg, st, side, (w0, w1) in wins:
            span[ctg] = [min(span[ctg][0], w0), max(span[ctg][1], w1)]
        for k in sorted(keys_all):
            if k in cat or k[0] not in span:
                continue
            if span[k[0]][0] <= k[1] and k[2] <= span[k[0]][1]:
                cat[k] = ("other", "inside_coding_span_not_model_intron" if
                          (cds_span[u][k[0]][1] <= k[1] and k[2] <= cds_span[u][k[0]][2]) else "crosses_cds_boundary_or_window_edge")
        # ---- counting
        sets = {lab: {"coding": set(), "utr": set(), "other": set()} for lab in EGG}
        per_intron_coding = {lab: 0 for lab in EGG}
        for k, (c, why) in sorted(cat.items()):
            grp = "coding" if c == "coding" else ("utr" if c.startswith("utr") else "other")
            e = {lab: EJ[lab].get(k, set()) for lab in EGG}
            if grp == "other" and not (e["egg_rep1"] or e["egg_rep2"]):
                continue
            for lab in EGG:
                sets[lab][grp] |= e[lab]
                if grp == "coding":
                    per_intron_coding[lab] += len(e[lab])
            g = G.get(k)
            cy = CY.get(k, {})
            intron_rows.append(dict(unit_id=u, row_type=r.row_type, gene_id=r.gene_id, locus_ids=r.locus_ids, selected_model=r.r2_model,
                                    category=c, reason=why or ("coding intron of the selected model" if c == "coding" else
                                                              "UTR intron (R4)" if c.startswith("utr_") else ""),
                                    contig=k[0], intron_start=k[1], intron_end=k[2], intron_length=k[2] - k[1] + 1,
                                    dinuc_fwd=g.dinuc_fwd if g is not None else "NA", strand_call=g.strand_call if g is not None else "NA",
                                    support_max_one_library=int(g.support_max_one_library) if g is not None else 0,
                                    pooled_unique_splice_evidence_set=int(g.pooled_unique) if g is not None else 0,
                                    distance_from_cds_end_bp=utr_distance(c, k, start, stop),
                                    egg_rep1_unique=len(e["egg_rep1"]), egg_rep2_unique=len(e["egg_rep2"]),
                                    **{f"cyst__{sg}": int(cy.get(sg, 0)) for sg in stages}))
        n_cod = sum(1 for v in cat.values() if v[0] == "coding")
        n_utr = sum(1 for v in cat.values() if v[0].startswith("utr"))
        cnt = {lab: {g_: len(v) for g_, v in sets[lab].items()} for lab in EGG}
        ab = {lab: len(sets[lab]["coding"] | sets[lab]["utr"]) for lab in EGG}
        for lab in EGG:
            lib_rows.append(dict(unit_id=u, row_type=r.row_type, gene_id=r.gene_id, locus_ids=r.locus_ids, family_class=r.family_class,
                                 library=lab, run=EGG[lab], selected_model=r.r2_model, fragment_flag=r.fragment_flag,
                                 n_coding_introns_scorable=n_cod, n_introns_not_scorable=n_ns, n_utr_introns=n_utr,
                                 frag_coding_introns=cnt[lab]["coding"], frag_utr_introns=cnt[lab]["utr"], frag_coding_plus_utr=ab[lab],
                                 frag_other_junctions=cnt[lab]["other"],
                                 n_other_junctions=sum(1 for k, v in cat.items() if v[0] == "other" and EJ[lab].get(k)),
                                 coding_introns_per_intron_sum=per_intron_coding[lab],
                                 wbps19_introns_spliced_unique=(int(EGi.loc[r.gene_id, f"spliced_frag_unique_{SUF[lab]}"])
                                                                if r.gene_id in EGi.index else np.nan)))
        # ---- classes
        assess = (str(EGi.loc[r.gene_id, "assessable"]) == "assessable") if r.gene_id in EGi.index else True
        multi = n_cod > 0
        mn_ab, mx_ab = min(ab.values()), max(ab.values())
        mn_a, mx_a = min(cnt[l]["coding"] for l in EGG), max(cnt[l]["coding"] for l in EGG)
        new = str(F["rna_levels"]([assess], [multi], [mn_ab], [mx_ab], S, K)[0])
        cod = str(F["rna_levels"]([assess], [multi], [mn_a], [mx_a], S, K)[0])
        old = str(EGi.loc[r.gene_id, "egg_rna_evidence"]) if r.gene_id in EGi.index else "not_measured_no_WBPS_gene"
        lm = EFL[EFL.locus.isin(r.locus_ids.split(";")) & EFL.model_type.isin(["curated", "locus_model"])] if r.locus_ids else EFL.iloc[0:0]
        old_locus = ";".join(f"{x.locus}|{x.model_type}:{x.egg_rna_evidence}" for x in lm.itertuples()) or "NA"
        # coverage scale (module 14): combine() with the spliced flag on (a)+(b), coverage flags of the WBPS19 gene
        if r.gene_id in EGi.index:
            gx = EGi.loc[r.gene_id]
            row = {"assess": gx.assessable, "n_exons": int(gx.n_exons)}
            for lab in EGG:
                s_ = SUF[lab]
                row[f"spliced_{s_}"] = ab[lab] >= S
                row[f"above_background_{s_}"] = str(gx[f"above_background_{s_}"]) == "True"
                row[f"coverage_not_local_{s_}"] = str(gx[f"coverage_not_local_{s_}"]) == "True"
            cls_cov = F["combine"](pd.DataFrame([row]), assess_col="assess")[0]
            old_cov = str(gx.egg_evidence_class)
        else:
            cls_cov, old_cov = "not_measured_no_WBPS_gene", "not_measured_no_WBPS_gene"
        model_wbps = f"WBPS:{r.gene_id}" if r.gene_id else ""
        utr_txt = ";".join(f"{v[0].split('_')[1]}:{k[1]}-{k[2]}:{len(EJ['egg_rep1'].get(k, ()))}/{len(EJ['egg_rep2'].get(k, ()))}"
                           for k, v in sorted(cat.items()) if v[0].startswith("utr"))
        oth_txt = ";".join(f"{k[1]}-{k[2]}:{len(EJ['egg_rep1'].get(k, ()))}/{len(EJ['egg_rep2'].get(k, ()))}:{v[1]}"
                           for k, v in sorted(cat.items()) if v[0] == "other" and (EJ['egg_rep1'].get(k) or EJ['egg_rep2'].get(k)))
        unit_rows.append(dict(
            unit_id=u, row_type=r.row_type, gene_id=r.gene_id, locus_ids=r.locus_ids, family_class=r.family_class,
            selected_model=r.r2_model, model_source=(MA.loc[r.r2_model].model_source if r.r2_model in MA.index else "NA"),
            selected_differs_from_wbps19=("not_applicable_no_WBPS_gene" if not r.gene_id else str(r.r2_model != model_wbps)),
            fragment_flag=r.fragment_flag, gene_group_id=getattr(r, "gene_group_id", ""), assessable=assess, splicing_assessable=multi,
            n_coding_introns_scorable=n_cod, n_introns_not_scorable=n_ns, n_utr_introns=n_utr,
            utr_windows=";".join(f"{side}:{ctg}:{w0}-{w1}" for ctg, st, side, (w0, w1) in wins) or "none",
            egg_spliced_coding_unique_rep1=cnt["egg_rep1"]["coding"], egg_spliced_coding_unique_rep2=cnt["egg_rep2"]["coding"],
            egg_spliced_utr_unique_rep1=cnt["egg_rep1"]["utr"], egg_spliced_utr_unique_rep2=cnt["egg_rep2"]["utr"],
            egg_spliced_coding_plus_utr_unique_rep1=ab["egg_rep1"], egg_spliced_coding_plus_utr_unique_rep2=ab["egg_rep2"],
            egg_spliced_other_unique_rep1=cnt["egg_rep1"]["other"], egg_spliced_other_unique_rep2=cnt["egg_rep2"]["other"],
            coding_introns_per_intron_sum_rep1=per_intron_coding["egg_rep1"], coding_introns_per_intron_sum_rep2=per_intron_coding["egg_rep2"],
            utr_introns=utr_txt or "none", other_junctions_with_egg_reads=oth_txt or "none",
            egg_spliced_wbps19_introns_rep1=(int(EGi.loc[r.gene_id, "spliced_frag_unique_rep1"]) if r.gene_id in EGi.index else np.nan),
            egg_spliced_wbps19_introns_rep2=(int(EGi.loc[r.gene_id, "spliced_frag_unique_rep2"]) if r.gene_id in EGi.index else np.nan),
            egg_rna_evidence_wbps19_introns=old, egg_rna_evidence_locus_models_step17=old_locus,
            egg_rna_evidence_selected_model=new, class_coding_introns_only=cod,
            egg_evidence_class_wbps19_introns=old_cov, egg_evidence_class_selected_model=cls_cov,
            **{f"cyst_coding__{sg}": sum(CY.get(k, {}).get(sg, 0) for k, v in cat.items() if v[0] == "coding") for sg in stages},
            **{f"cyst_utr__{sg}": sum(CY.get(k, {}).get(sg, 0) for k, v in cat.items() if v[0].startswith("utr")) for sg in stages}))

    T = pd.DataFrame(unit_rows)
    for c in ("egg_spliced_wbps19_introns_rep1", "egg_spliced_wbps19_introns_rep2"):
        T[c] = T[c].astype("Int64")
    # ---- shared evidence (R6, last point): units whose scored (a)/(b) introns overlap
    I = pd.DataFrame(intron_rows)
    sc = I[I.category != "other"]
    by_key = sc.groupby(["contig", "intron_start", "intron_end"]).unit_id.agg(lambda v: sorted(set(v)))
    share = {u: set() for u in T.unit_id}
    for us in by_key:
        for x in us:
            share[x] |= set(us) - {x}
    T["shared_evidence_units"] = [";".join(sorted(share[u])) or "none" for u in T.unit_id]
    parent = {u: u for u in T.unit_id}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for u, s_ in share.items():
        for v in s_:
            a_, b_ = find(u), find(v)
            if a_ != b_:
                parent[max(a_, b_)] = min(a_, b_)
    T["evidence_group"] = [find(u) for u in T.unit_id]
    T["class_changed"] = [("not_comparable_no_WBPS_gene" if o == "not_measured_no_WBPS_gene" else str(o != n))
                          for o, n in zip(T.egg_rna_evidence_wbps19_introns, T.egg_rna_evidence_selected_model)]
    T["change_reason"] = [reason(x) for x in T.itertuples()]
    # membership of the frozen sets
    gs = fmem.gene_sets("tsol_wbps")
    T["in_OAF_42"] = T.gene_id.isin(gs["OAF"])
    T["in_oncA_like_18"] = T.gene_id.isin(gs["oncA_like"])
    T["rule_sha256"] = rule_sha
    T.to_csv(RES / "r2_egg_splice_selected_models_classes.tsv", sep="\t", index=False)
    LR = pd.DataFrame(lib_rows)
    LR["wbps19_introns_spliced_unique"] = LR.wbps19_introns_spliced_unique.astype("Int64")
    LR.to_csv(RES / "r2_egg_splice_selected_models.tsv", sep="\t", index=False)
    I.to_csv(RES / "r2_egg_splice_selected_models_introns.tsv", sep="\t", index=False)
    # ---- background check (R8)
    bg = background_check(G, EJ, EG, win_total_bp)
    summary(T, gs, bg, S, K, rule_sha)
    key_numbers(T, I, bg)
    figure_data(T)
    propagate(T, EFL)
    print(T.groupby(["egg_rna_evidence_wbps19_introns", "egg_rna_evidence_selected_model"]).size().to_string())


def utr_distance(c, k, start, stop):
    """descriptive: bp between the stop codon (utr_3p) or the start codon (utr_5p) and the nearer end of the junction."""
    if c == "utr_3p" and stop is not None:
        return k[1] - stop[1] - 1 if stop[2] == "+" else stop[1] - k[2] - 1
    if c == "utr_5p" and start is not None:
        return start[1] - k[2] - 1 if start[2] == "+" else k[1] - start[1] - 1
    return "NA"


def reason(x):
    o, n, c = x.egg_rna_evidence_wbps19_introns, x.egg_rna_evidence_selected_model, x.class_coding_introns_only
    parts = []
    if x.selected_differs_from_wbps19 == "True":
        parts.append(f"selected model {x.selected_model} differs from the WBPS19 model "
                     f"(WBPS19 introns {x.egg_spliced_wbps19_introns_rep1:.0f}/{x.egg_spliced_wbps19_introns_rep2:.0f}; "
                     f"coding introns of the selected model {x.egg_spliced_coding_unique_rep1}/{x.egg_spliced_coding_unique_rep2})")
    if x.utr_introns != "none":
        parts.append(f"UTR introns counted: {x.utr_introns}")
    if x.shared_evidence_units != "none":
        parts.append(f"fragments shared with {x.shared_evidence_units} (same gene through a joined model)")
    if o == "not_measured_no_WBPS_gene":
        return "gene-less locus: first class on its selected model; " + ("; ".join(parts) or "no spliced egg fragment")
    if o == n:
        return "unchanged" + (" (" + "; ".join(parts) + ")" if parts else "")
    return f"{o} -> {n}: " + ("; ".join(parts) or "see counts") + f"; coding introns only: {c}"


def background_check(G, EJ, EG, win_total_bp):
    """R8: density of qualifying egg junctions in WBPS19 space >= 2 kb from every gene, times the window length."""
    ctg = pd.read_csv(CAL / "reference/contigs.tsv", sep="\t")
    ctg = ctg[ctg.contig_class == "nuclear"]
    ln = dict(zip(ctg.contig, ctg.length))
    spans = {}
    for r in EG[["contig", "start", "end"]].itertuples(index=False):
        spans.setdefault(r.contig, []).append((max(1, r.start - 2000), r.end + 2000))
    merged = {}
    for c, v in spans.items():
        v.sort(); m = [list(v[0])]
        for a, b in v[1:]:
            if a <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], b)
            else:
                m.append([a, b])
        merged[c] = m
    inter_bp = sum(L - sum(min(b, L) - a + 1 for a, b in merged.get(c, []) if a <= L) for c, L in ln.items())
    keys = set(EJ["egg_rep1"]) | set(EJ["egg_rep2"])
    n = 0
    for k in keys:
        if k[0] not in ln:
            continue
        if any(a <= k[2] and k[1] <= b for a, b in merged.get(k[0], [])):
            continue
        r = G.get(k)
        if r is None or r.strand_call not in ("+", "-") or r.dinuc_fwd not in CANONICAL[r.strand_call] or r.support_max_one_library < MIN_SUPPORT:
            continue
        n += 1
    dens = n / inter_bp if inter_bp else np.nan
    return dict(intergenic_bp_ge2kb_from_genes=int(inter_bp), qualifying_egg_junctions_intergenic=n,
                density_per_Mb=round(dens * 1e6, 4), utr_window_bp_total=int(win_total_bp),
                expected_spurious_utr_introns=round(dens * win_total_bp, 3))


def summary(T, gs, bg, S, K, sha):
    rows = []
    sets = [("all_95_units", np.ones(len(T), bool)), ("WBPS_genes_60", (T.row_type == "gene").values),
            ("OAF_42_annotated_gene_models", T.in_OAF_42.values), ("oncA_like_18", T.in_oncA_like_18.values),
            ("gene_less_loci_35", (T.row_type != "gene").values)]
    levels = ["spliced_replicated_strong", "spliced_replicated", "spliced_one_library", "no_spliced_read_multiexon",
              "not_assessable_single_exon", "not_assessable", "not_measured_no_WBPS_gene"]
    for name, m in sets:
        d = T[m]
        for col, lab in (("egg_rna_evidence_wbps19_introns", "old_wbps19_introns"), ("egg_rna_evidence_selected_model", "new_selected_model_coding_plus_utr"),
                         ("class_coding_introns_only", "new_selected_model_coding_only")):
            for lev in levels:
                x = d[d[col] == lev]
                if lev == "not_measured_no_WBPS_gene" and not len(x):
                    continue
                rows.append(dict(unit_set=name, n_units=len(d), scale=lab, level=lev, n_units_at_level=len(x),
                                 n_distinct_genes_at_level=x.evidence_group.nunique(), units=",".join(x.unit_id)))
    for k, v in bg.items():
        rows.append(dict(unit_set="background_check_R8", n_units=len(T), scale="background", level=k, n_units_at_level=v,
                         n_distinct_genes_at_level=np.nan, units=""))
    rows.append(dict(unit_set="parameters", n_units=len(T), scale="parameters", level=f"S={S};K={K};window={WINDOW};min_support={MIN_SUPPORT}",
                     n_units_at_level=np.nan, n_distinct_genes_at_level=np.nan, units=f"rule_sha256={sha}"))
    pd.DataFrame(rows).to_csv(RES / "r2_egg_splice_selected_models_summary.tsv", sep="\t", index=False)


def key_numbers(T, I, bg):
    """canonical keys for printed numbers (TSOL18 composition, TSOL16A, class counts)."""
    rows = []

    def add(k, v, d):
        rows.append(dict(key=k, value=v, definition=d, source="results/expression/r2_egg_splice_selected_models*.tsv"))
    t = T.set_index("unit_id")
    for u, nm in (("TsM_000390400", "tsol18"), ("TsM_000130200", "tsol16a")):
        if u not in t.index:
            continue
        x = t.loc[u]
        for s_ in ("rep1", "rep2"):
            add(f"egg_{nm}_coding_introns_unique_{s_}", int(x[f"egg_spliced_coding_unique_{s_}"]), f"{u}: distinct unique spliced fragments on the coding introns of {x.selected_model}")
            add(f"egg_{nm}_utr_introns_unique_{s_}", int(x[f"egg_spliced_utr_unique_{s_}"]), f"{u}: distinct unique fragments on its UTR introns ({x.utr_introns})")
            add(f"egg_{nm}_coding_plus_utr_unique_{s_}", int(x[f"egg_spliced_coding_plus_utr_unique_{s_}"]), f"{u}: distinct unique fragments on coding + UTR introns (class basis)")
            add(f"egg_{nm}_coding_introns_per_intron_sum_{s_}", int(x[f"coding_introns_per_intron_sum_{s_}"]), f"{u}: sum over coding introns of per-intron unique fragments")
            add(f"egg_{nm}_wbps19_introns_unique_{s_}", int(x[f"egg_spliced_wbps19_introns_{s_}"]), f"{u}: unique spliced fragments on the WBPS19 introns (old headline basis)")
        add(f"egg_{nm}_class_selected_model", x.egg_rna_evidence_selected_model, "class on coding + UTR introns of the selected model")
        add(f"egg_{nm}_class_coding_introns_only", x.class_coding_introns_only, "class on coding introns only")
        add(f"egg_{nm}_class_wbps19_introns", x.egg_rna_evidence_wbps19_introns, "old class (WBPS19 introns)")
        for r in I[(I.unit_id == u) & (I.egg_rep1_unique + I.egg_rep2_unique > 0)].itertuples():
            add(f"egg_{nm}_junction_{r.intron_start}_{r.intron_end}_unique_rep1_rep2", f"{r.egg_rep1_unique}/{r.egg_rep2_unique}",
                f"{u}: {r.category} ({r.reason})")
    for name, m in (("oaf42", T.in_OAF_42), ("units95", pd.Series(True, index=T.index))):
        d = T[m.values]
        for col, lab in (("egg_rna_evidence_wbps19_introns", "old"), ("egg_rna_evidence_selected_model", "new"), ("class_coding_introns_only", "new_coding_only")):
            for lev, n in d[col].value_counts().sort_index().items():
                add(f"egg_class_{name}_{lab}_{lev}", int(n), f"units of {name} at {lev} ({col})")
    for k, v in bg.items():
        add(f"egg_utr_background_{k}", v, "R8 background check")
    pd.DataFrame(rows).to_csv(RES / "r2_egg_splice_key_numbers.tsv", sep="\t", index=False)


def figure_data(T):
    cols = ["unit_id", "row_type", "gene_id", "locus_ids", "family_class", "in_OAF_42", "in_oncA_like_18", "selected_model", "fragment_flag",
            "splicing_assessable", "egg_spliced_wbps19_introns_rep1", "egg_spliced_wbps19_introns_rep2",
            "egg_spliced_coding_unique_rep1", "egg_spliced_coding_unique_rep2", "egg_spliced_utr_unique_rep1", "egg_spliced_utr_unique_rep2",
            "egg_spliced_coding_plus_utr_unique_rep1", "egg_spliced_coding_plus_utr_unique_rep2", "egg_rna_evidence_wbps19_introns",
            "egg_rna_evidence_selected_model", "class_coding_introns_only", "shared_evidence_units", "utr_introns"]
    T[cols].to_csv(RES / "fig_egg_evidence_selected_models_data.tsv", sep="\t", index=False)


def propagate(T, EFL):
    """APPEND (drop + re-append) the selected-model columns to gene_stage_summary.tsv and egg_evidence_family_loci.tsv,
    and rows to egg_family_evidence_by_class.tsv; existing columns / rows are rewritten unchanged."""
    t = T[T.row_type == "gene"].set_index("gene_id")
    gs = pd.read_csv(RES / "gene_stage_summary.tsv", sep="\t", dtype=str, keep_default_na=False)
    gs = gs[[c for c in gs.columns if c not in APPEND_STAGE]]
    src = {"egg_splice_selected_model": "selected_model",
           "egg_spliced_selected_coding_unique_rep1": "egg_spliced_coding_unique_rep1", "egg_spliced_selected_coding_unique_rep2": "egg_spliced_coding_unique_rep2",
           "egg_spliced_selected_utr_unique_rep1": "egg_spliced_utr_unique_rep1", "egg_spliced_selected_utr_unique_rep2": "egg_spliced_utr_unique_rep2",
           "egg_spliced_selected_coding_plus_utr_unique_rep1": "egg_spliced_coding_plus_utr_unique_rep1",
           "egg_spliced_selected_coding_plus_utr_unique_rep2": "egg_spliced_coding_plus_utr_unique_rep2",
           "egg_rna_evidence_selected_model": "egg_rna_evidence_selected_model",
           "egg_rna_evidence_selected_model_coding_introns_only": "class_coding_introns_only"}
    for c in APPEND_STAGE:
        gs[c] = gs.gene_id.map(t[src[c]].astype(str)).fillna("not_family_unit")
    gs.to_csv(RES / "gene_stage_summary.tsv", sep="\t", index=False)
    # egg_evidence_family_loci.tsv: unit of each row = the unit whose gene is the row's WBPS model, else whose locus_ids
    # contain the row's locus
    lo = pd.read_csv(RES / "egg_evidence_family_loci.tsv", sep="\t", dtype=str, keep_default_na=False)
    lo = lo[[c for c in lo.columns if c not in APPEND_LOCI]]
    by_gene = dict(zip(T.gene_id[T.gene_id != ""], T.unit_id[T.gene_id != ""]))
    by_locus = {}
    for r in T.itertuples():
        for l in str(r.locus_ids).split(";"):
            if l:
                by_locus.setdefault(l, []).append(r.unit_id)
    unit = []
    for r in lo.itertuples():
        if r.model_type == "wbps" and r.model in by_gene:
            unit.append(by_gene[r.model])
        elif r.locus in by_gene:
            unit.append(by_gene[r.locus])
        elif r.locus in by_locus:
            unit.append(";".join(sorted(by_locus[r.locus])))
        else:
            unit.append("not_a_member_table_unit")
    ti = T.set_index("unit_id")

    def f(us, col):
        if us == "not_a_member_table_unit":
            return "not_a_member_table_unit"
        return ";".join(str(ti.loc[x, col]) for x in us.split(";"))
    lo["selected_model_unit_id"] = unit
    lo["selected_model_of_unit"] = [f(u, "selected_model") for u in unit]
    lo["egg_rna_evidence_selected_model_of_unit"] = [f(u, "egg_rna_evidence_selected_model") for u in unit]
    lo["egg_rna_evidence_selected_model_coding_introns_only_of_unit"] = [f(u, "class_coding_introns_only") for u in unit]
    lo["egg_spliced_selected_coding_plus_utr_unique_rep1_of_unit"] = [f(u, "egg_spliced_coding_plus_utr_unique_rep1") for u in unit]
    lo["egg_spliced_selected_coding_plus_utr_unique_rep2_of_unit"] = [f(u, "egg_spliced_coding_plus_utr_unique_rep2") for u in unit]
    lo.to_csv(RES / "egg_evidence_family_loci.tsv", sep="\t", index=False)
    # egg_family_evidence_by_class.tsv: rows of the two new scales (gene sets by WBPS19 gene id; unit sets by unit)
    fb = pd.read_csv(RES / "egg_family_evidence_by_class.tsv", sep="\t", dtype=str, keep_default_na=False)
    fb = fb[~fb.scale.isin([SCALE_NEW, SCALE_CODING])]
    levels = ["spliced_replicated_strong", "spliced_replicated", "spliced_one_library", "no_spliced_read_multiexon",
              "not_assessable_single_exon", "not_assessable"]
    add = []
    old = fb[fb.unit == "WBPS_gene"][["membership", "gene_set", "n_in_set", "ids"]]
    for (mem, nm, n_in), d in old.groupby(["membership", "gene_set", "n_in_set"], sort=False):
        ids = sorted({x for v in d.ids for x in str(v).split(",") if x})
        for scale, col in ((SCALE_NEW, "egg_rna_evidence_selected_model"), (SCALE_CODING, "class_coding_introns_only")):
            for lev in levels:
                m = [g for g in ids if g in t.index and t.loc[g, col] == lev]
                add.append(dict(unit="WBPS_gene", membership=mem, gene_set=nm, n_in_set=n_in, scale=scale, level=lev, n=len(m), ids=",".join(m)))
            miss = [g for g in ids if g not in t.index]
            if miss:
                add.append(dict(unit="WBPS_gene", membership=mem, gene_set=nm, n_in_set=n_in, scale=scale, level="not_a_member_table_unit",
                                n=len(miss), ids=",".join(miss)))
    for nm, m in (("member_table_units_95", np.ones(len(T), bool)), ("member_table_gene_less_loci_35", (T.row_type != "gene").values)):
        d = T[m]
        for scale, col in ((SCALE_NEW, "egg_rna_evidence_selected_model"), (SCALE_CODING, "class_coding_introns_only")):
            for lev in levels:
                x = d[d[col] == lev]
                add.append(dict(unit="member_table_unit", membership="current", gene_set=nm, n_in_set=str(len(d)), scale=scale, level=lev,
                                n=len(x), ids=",".join(x.unit_id)))
    fb = pd.concat([fb, pd.DataFrame(add).astype(str)], ignore_index=True)
    fb.to_csv(RES / "egg_family_evidence_by_class.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
