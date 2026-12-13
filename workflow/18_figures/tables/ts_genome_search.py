"""ts_genome_search - Genome-wide translated search: one row per assembly, with its validation.

Core input: key_numbers_r2_loci (results/loci_next/r2_key_numbers.tsv; name, value, definition), with per-assembly keys
<p>_genome_size_bp, <p>_n_contigs, <p>_loci_fixed_rule, <p>_loci_clean, <p>_loci_hc_v1, <p>_domain_confirmed_set,
<p>_positive_controls_found and the sensitivity keys <p>_hc_bits_v0 / _bits_v2 / _evalue_v0 / _evalue_v2, where
<p> = wbps, mex, hua, pun for the four T. solium assemblies (WBPS19, GCA_001870725.1, GCA_002082475.1,
GCA_002221735.1). Recall on annotated genes: wbps_family_recall_any_hc_v1 (WBPS19 only).
The table is PENDING while (a) any assembly lacks its keys (the production search runs to completion on all four
assemblies) or (b) the producer's .lock file sits beside the key table. Boundary accuracy and the negative-control
bound come from the regenerated validation (loci_validation, being regenerated): their columns read 'not assessed'
until the validation keys (<p>_boundary_*, negctrl_*) exist.
Not printed by design: per-family locus counts, presence or absence of loci between assemblies, loci without a gene
model (novel loci) - the negative control has not been reported.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, NS, figio, fx  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_genome_search"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
PREFIX = {"tsol_wbps": "wbps", "tsol_mex": "mex", "tsol_hua": "hua", "tsol_pun": "pun"}
CORE = ["genome_size_bp", "n_contigs", "loci_fixed_rule", "loci_clean", "loci_hc_v1", "domain_confirmed_set",
        "positive_controls_found"]
RULES = [("hc_v1", "bit-score rule, support rule v1 (production)"), ("hc_bits_v0", "bit-score rule, support rule v0"),
         ("hc_bits_v2", "bit-score rule, support rule v2"), ("hc_evalue_v0", "E-value anchor rule, support rule v0"),
         ("hc_evalue_v2", "E-value anchor rule, support rule v2")]
COLS = ["assembly", "rule", "size_mb", "contigs", "loci", "clean", "hc", "adhesion_set", "controls", "recall",
        "boundary", "negctrl"]
LABELS = {"assembly": "Assembly", "rule": "Locus rule", "size_mb": "Assembly size (Mb)", "contigs": "Contigs (n)",
          "loci": "Loci (n)", "clean": "Clean loci (n)", "hc": "High-confidence loci (n)",
          "adhesion_set": "Loci with an adhesion-type domain (n)", "controls": "Positive controls found (n)",
          "recall": "Recall on annotated adhesion-domain genes", "boundary": "Boundary accuracy",
          "negctrl": "Negative-control bound (loci per Gb)"}


def main():
    p = figio.path("key_numbers_r2_loci")
    k = figio.load("key_numbers_r2_loci")
    if Path(str(p) + ".lock").exists():
        raise figio.PendingInput("key_numbers_r2_loci", f"{figio.rel(p)}.lock exists: the producer is still writing")
    kv = dict(zip(k["name"].astype(str), k["value"]))
    missing = [f"{PREFIX[t]}_{c}" for t in B.sem.ASSEMBLY_ORDER for c in CORE if f"{PREFIX[t]}_{c}" not in kv]
    if missing:
        asm = sorted({B.assembly_label(t) for t in B.sem.ASSEMBLY_ORDER
                      if any(m.startswith(PREFIX[t] + "_") for m in missing)})
        raise figio.PendingInput("key_numbers_r2_loci", f"search not finished for {', '.join(asm)} "
                                                        f"({len(missing)} keys missing, e.g. {missing[0]})")

    def val(key, cast=int):
        return cast(float(kv[key])) if key in kv else NS

    rows = []
    for t in B.sem.ASSEMBLY_ORDER:
        pre = PREFIX[t]
        for rk, rlab in RULES:
            prod = rk == "hc_v1"
            hc_key = f"{pre}_loci_hc_v1" if prod else f"{pre}_{rk}"
            rec = (fx(float(kv["wbps_family_recall_any_hc_v1"]), 3) if (prod and t == "tsol_wbps" and
                                                                     "wbps_family_recall_any_hc_v1" in kv)
                   else (NA if t != "tsol_wbps" else NS))
            bnd = f"{pre}_boundary_exact_frac"
            neg = "negctrl_hc_loci_per_gb_upper95"
            rows.append(dict(
                assembly=B.assembly_label(t), rule=rlab,
                size_mb=fx(val(f"{pre}_genome_size_bp", float) / 1e6, 1) if prod else NA,
                contigs=val(f"{pre}_n_contigs") if prod else NA,
                loci=val(f"{pre}_loci_fixed_rule") if prod else NA,
                clean=val(f"{pre}_loci_clean") if prod else NA,
                hc=val(hc_key), adhesion_set=val(f"{pre}_domain_confirmed_set") if prod else NA,
                controls=val(f"{pre}_positive_controls_found") if prod else NA,
                recall=rec if prod else NA,
                boundary=(fx(float(kv[bnd]), 3) if bnd in kv else NS) if prod else NA,
                negctrl=(fx(float(kv[neg]), 1) if neg in kv else NS) if prod else NA))
    df = B.frame(rows, COLS)
    foot = (
        "Translated search of the family and adhesion-domain profiles against each assembly; a locus is a chain of "
        "hits with a bit-score anchor and support clusters under the rule fixed before the remaining assemblies "
        "were searched. Clean: not low-complexity, repeat-like or self-only. High-confidence: support rule v1.",
        "Loci are assembled sequence, not copy numbers. Counts are not compared between assemblies, and no "
        "per-family locus count is given.",
        "Positive controls: TSOL18, TSOL16, the TSO45 genes and Tso31, each found by at least one locus. Recall: "
        "fraction of annotated WBPS19 genes with adhesion-family domains above the Pfam gathering threshold that "
        "overlap a high-confidence locus on the same strand (WBPS19 only; not applicable to assemblies without "
        "annotation).",
        "Sensitivity rows: high-confidence loci under the other support rules and under the E-value anchor rule "
        "used before. not assessed: boundary accuracy and the negative-control bound await the regenerated "
        "validation.",
    )
    B.write(TID, df, title="Genome-wide translated search: one row per assembly, with its validation",
            footnotes=foot, column_labels=LABELS,
            number_formats={c: B.fx_format for c in ("size_mb", "recall", "boundary", "negctrl")})


if __name__ == "__main__":
    figio.main_guard(main, TID)
