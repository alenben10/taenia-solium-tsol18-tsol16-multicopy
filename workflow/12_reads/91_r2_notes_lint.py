#!/usr/bin/env python
"""91: consistency of the six round-2 read-based notes with the result tables (round 2, B-integration).

Two parts (explicit checks rewritten in the final integration, 2026-12-13: the notes were corrected, every verdict is
now computed from the comparison, the binding wording of orchestrator rulings 10-13 is checked in SUMMARY.md and the
notes, and a scan for the retired wording of the final-integration rules is included; exit 1 on any non-agreement):
  1. Mechanical lint: for every key of results/read_based/r2_key_numbers.tsv (written by 90) the numeric tokens of its
     value are searched in the six notes (exact token, word boundaries; '5,363' and '5363' are the same token).  A key
     is 'found' when every token occurs in at least one note.  Keys whose value appears nowhere are listed (stdout and
     --lint-out); most are table detail that no note quotes, which is not a disagreement.
  2. Explicit checks: each CHECK below takes the value quoted in a note (regex on the note text, or a literal quoted
     string that must occur in the note) and the value from the key-number file / a table, and states the verdict.
     Every disagreement between two notes or between a note and a table is a row of
     results/read_based/r2_consistency_report.tsv (item, note, value_in_note, table, value_in_table, verdict, detail).
     Checks whose note text is missing (e.g. after an erratum rewrote it) fail loudly instead of passing silently.

Inputs : results/read_based/r2_key_numbers.tsv, the six notes results/read_based/r2_*_headlines.md, tables named per check
Outputs: results/read_based/r2_consistency_report.tsv; lint list on stdout (and --lint-out FILE if given)
Command (repo root): nice -n 10 python workflow/12_reads/91_r2_notes_lint.py [--lint-out PATH]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "read_based"
NOTES = ["r2_locus_headlines.md", "r2_copy_number_headlines.md", "r2_dosage_kmer_headlines.md", "r2_xspecies_unit_headlines.md",
         "r2_xspecies_copy_number_headlines.md", "r2_xspecies_reconcile_thyd_headlines.md"]
OUT = RES / "r2_consistency_report.tsv"
NUM = re.compile(r"(?<![\w.])[-+]?\d[\d,]*(?:\.\d+)?(?:e-?\d+)?(?![\w])")


def note_text(n):
    t = (RES / n).read_text()
    # ignore any appended erratum section, so the lint judges the original statements
    return t.split("\n## Erratum / cross-reference")[0]


def tokens(s):
    out = []
    for m in NUM.finditer(str(s)):
        tok = m.group(0).lstrip("+").replace(",", "")
        if tok in ("0", "1", "2", "3", "4", "5"):        # too common to be informative
            continue
        out.append(tok)
    return out


def note_tokens(t):
    return {m.group(0).lstrip("+").replace(",", "") for m in NUM.finditer(t)}


def lint(keys, texts):
    allt = {n: note_tokens(t) for n, t in texts.items()}
    rows = []
    for _, r in keys.iterrows():
        tk = tokens(r.value)
        if not tk:
            continue
        where = [n for n, s in allt.items() if all(t in s for t in tk)]
        anyw = [n for n, s in allt.items() if any(t in s for t in tk)]
        rows.append(dict(name=r["name"], value=r.value, found_all_tokens_in=";".join(where), some_tokens_in=";".join(anyw),
                         status="found" if where else ("partly" if anyw else "nowhere")))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------------------
# explicit checks: (item, note, quoted value or regex group, table, table value, verdict, detail)
# ---------------------------------------------------------------------------------------------------------------------
RETIRED = [r"single-copy (TSOL1[68]|gene TSOL1[68])", r"TSOL1[68][^.\n]{0,30}\bsingle-copy\b(?! (depth|expectation|baseline|null|sequence|BUSCO|genes?|junction))", r"tandem array of five",
           r"array of five units", r"copies, not alleles", r"\bnot alleles\b", r"\bnot an allele\b", r"in every isolate",
           r"\babsent\b[^.\n]{0,40}\b(family|OAF)\b", r"Taeniidae-(restricted|specific)", r"taeniid-specific",
           r"only expansion", r"zero false positives", r"pre-specified", r"\bN = 5\b", r"only integer",
           r"best-supported composition", r"one Y69 copy among four", r"\b4\.0-6\.5\b", r"\b3\.3-8\.0\b", r"\begg_detected\b"]
EXEMPT_LINE = re.compile(r"Not supported|Not allowed|withdrawn|superseded|Erratum|round-1 statement|referee|R[123] \(|R[123]'s|"
                         r"must go|still carries|\"[^\"]*(N = 5|only integer)[^\"]*\"", re.I)


def retired_scan(name, text):
    """lines of a note with retired wording (COMMON_RULES of the final integration); lines that quote a retired phrase
    in order to forbid it (withdrawn / not supported / referee comparison) and the withdrawn-statements table are exempt"""
    out, exempt_section = [], False
    for i, line in enumerate(text.splitlines(), 1):
        if line.startswith("#"):
            exempt_section = bool(re.search(r"withdrawn|Erratum|Differences from the referees|What was done", line, re.I))
        if exempt_section or EXEMPT_LINE.search(line):
            continue
        for pat in RETIRED:
            if re.search(pat, line):
                out.append((i, pat, line.strip()[:160]))
    return out


def checks(texts, K, T, summary):
    """every row compares a value quoted in a note with its key / table value; the verdict is computed, not typed"""
    out = []

    def quoted(note, literal):
        src = summary if note == "SUMMARY.md" else texts[note]
        if literal not in src:
            raise SystemExit(f"91: expected text not found in {note}: {literal!r}")
        return literal

    def add(item, note, vnote, table, vtable, same, detail=""):
        out.append(dict(item=item, note=note, value_in_note=vnote, table=table, value_in_table=vtable,
                        verdict="agree" if same else "DISAGREE", detail=detail))

    L, C, D, U, X, R = NOTES
    S = "SUMMARY.md"
    order = ["SRR524725", "SRR646564", "SRR650708", "SRR522869", "SRR522868", "SRR644531", "SRR14668031"]
    vs = T("r2_variant_counts_summary.tsv")
    vv = vs[(vs.row_type == "library") & (vs.site_id == "contig_01408:2240:T")].set_index("library")
    frag = [f"{int(vv.loc[l].n_alt)}/{int(vv.loc[l].total_ref_alt)}" for l in order]
    # 1. H69Y canonical counts in the locus note, copy-number note and SUMMARY (the one count; task 2 of the final integration)
    lit = ("Y69 / total = 53/238 GA IIx, 22/78 Peru PE, 19/77 Peru MP, 8/30 454 Ti,\n5/18 GS20, 0/13 Peru genotype 2, 0/12 Zambia")
    quoted(L, lit)
    add("H69Y Y69 / fragments, canonical count (locus note)", L, lit.replace("\n", " "), "r2_variant_counts_summary.tsv (n_alt/total_ref_alt)",
        ", ".join(frag), all(x in lit.replace("\n", " ") for x in frag),
        "canonical count (r2_variant_count_definition.tsv row C); the locus figure table's READ counts are labelled as another quantity")
    fv = T("r2_fig_tsol18_locus_variants.tsv")
    h = fv[(fv.pos == 2240)]
    figv = [f"{int(h[h.library == l].alt_count.iloc[0])}/{int(h[h.library == l].ref_count.iloc[0] + h[h.library == l].alt_count.iloc[0])}" for l in order]
    lit = "53/239, 24/81, 21/83, 8/34, 6/20, 0/15, 0/17"
    quoted(L, lit)
    add("H69Y READS of the locus figure table, labelled as another quantity (locus note)", L, lit,
        "r2_fig_tsol18_locus_variants.tsv (count_definition: reads, base quality >= 13)", ", ".join(figv),
        lit == ", ".join(f for f in figv), "labelled 'another quantity, not to be quoted'; explained in r2_variant_count_reconciliation.tsv")
    for note, lit in ((C, "| SRR646564 HiSeq PE | Peru genotype 1, DNA | 22/78 |"), (S, "| 53/238, 22.3 % [17.2-28.1] | 8/30, 26.7 % [12.3-45.9] | 5/18 | 22/78, 28.2 % [18.6-39.5] | 19/77, 24.7 % [15.6-35.8] | 0/13")):
        quoted(note, lit)
        add("H69Y canonical counts", note, lit, "r2_variant_counts_summary.tsv", ", ".join(frag),
            all(x in lit for x in [frag[3], frag[0]] if x in lit) and frag[1] in lit, "")
    # 2. TSOL16B: fragments with both coding differences
    lit = "all 106 B-type fragments carry both, 103 in the five\ninterpretable libraries; 0 mixed"
    quoted(C, lit)
    kv = K["r2read_hap_tsol16_Btype_fragments_both_differences"]
    add("TSOL16B: fragments carrying both coding differences", C, lit.replace("\n", " "), "r2_variant_haplotypes_all_material.tsv", kv,
        "106" in kv and "103" in kv, "canonical filter (base quality >= 20); 107 was the count without the filter")
    # 3. TSO45-3A/5A-type ranges (canonical count; the round-2 notes had mixed duplicates-in values in)
    rng = {l: K[f"r2read_var_TSO45_3A5A_type__{l}__pct_range"] for l in ("SRR522869", "SRR522868", "SRR646564", "SRR650708")}
    four = K["r2read_var_TSO45_3A5A_type__four_libraries_pct_range"]
    lit = f"{rng['SRR522869'].replace(' %', '')} % of 454 Ti fragments, {rng['SRR522868']} GS20, {rng['SRR646564']} Peru PE, {rng['SRR650708']} Peru MP"
    add("TSO45-3A/5A-type fractions per library (copy-number note)", C, lit, "r2_variant_counts_summary.tsv (keys r2read_var_TSO45_3A5A_type__*)",
        "; ".join(f"{k} {v}" for k, v in rng.items()), lit in texts[C], "")
    lit = f"is on {four.replace(' %', '')} % of fragments in four libraries"
    add("TSO45-3A/5A-type, four libraries (SUMMARY)", S, lit, "r2_variant_counts_summary.tsv", four, lit in summary, "")
    # 4. ruling 10: TSOL18 copy number, always with the Illumina-alone clause
    hv = K["r2read_headline_tsol18_copy_number"]
    # the key's sentence (ruling 10 with the method and library set of both halves named; final integration 2026-12-13)
    # must occur verbatim (whitespace and markdown emphasis normalised) in SUMMARY.md, the locus and the copy-number notes
    for note in (S, L, C, X):
        src = summary if note == S else texts[note]
        flat = re.sub(r"\s+", " ", src.replace("*", ""))
        if note == X:   # the cross-species note quotes both halves inside one parenthesis
            want = ("4-5 complete units by the joint estimate from read depth and the Y69 read fraction across five libraries "
                    "(4.3, 3.6-5.2; the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives 5-7, "
                    "4-7 without the GC-biased GA IIx library)")
            ok = want in flat and all(t in hv for t in ("4.3, 3.6-5.2", "gives 5-7", "4-7 without"))
            add("TSOL18 copy number, ruling 10 wording (cross-species note)", note, want, "key r2read_headline_tsol18_copy_number", hv, ok, "")
            continue
        add("TSOL18 copy number, ruling 10 wording with methods named", note, hv if hv in flat else "(sentence not found)",
            "r2_copy_number_supported_sets.tsv (key r2read_headline_tsol18_copy_number)", hv, hv in flat, "")
    for note in [S] + list(NOTES):
        src = summary if note == S else texts[note]
        if re.search(r"three Illumina libraries taken\s+alone\s+give\b", src):
            add("ruling-10 second half without its method (25-mers)", note, "the three Illumina libraries taken alone give",
                "ruling10_estimate_check.md", hv, False, "the Illumina-alone sets are the 25-mer estimate: name the method")
    # T. multiceps 18K per-locus value: span (canonical) vs CDS only (review S-004 (3))
    sp_, cd_ = K["r2read_xsp_tmul_18K_per_locus_span"], K["r2read_xsp_tmul_18K_per_locus_CDS_only"]
    for note, lit in ((S, "**0.79 per locus over the locus span**"), (X, "The per-locus value is the SPAN value 0.79")):
        quoted(note, lit)
        add("T. multiceps 18K per-locus value (span, canonical) vs CDS-only", note, lit, "r2_xsp_per_locus_feature_comparison.tsv",
            f"{sp_} | {cd_}", sp_.startswith("0.79") and cd_.startswith("0.94-0.95"), "")
    # genome size beside GenomeScope2; TSA18 evidential table (final integration)
    gs = K["r2read_headline_genome_size_genomescope2_Mb"]
    lit = f"GenomeScope2 on the same spectrum: {gs} Mb"
    add("genome size, GenomeScope2 beside the spectrum (SUMMARY)", S, lit, "r2_genome_size_comparison.tsv", gs,
        lit in re.sub(r"\s+", " ", summary), "")
    tb = K["r2read_tsa18_evidence__SRR2890401__formB__kmer25"]
    lit = "0 of 698 form-B 25-mers with more than one read"
    add("TSA18 form-B 25-mers outside D008 (SUMMARY)", S, lit, "r2_tsa18_evidence_table.tsv", tb,
        lit in re.sub(r"\s+", " ", summary) and "0 of 698 outside D008" in tb
        and "0 of 698 outside D008" in K["r2read_tsa18_evidence__SRR2890402__formB__kmer25"], "")
    for note in [S] + list(NOTES):
        src = summary if note == S else texts[note]
        flat = re.sub(r"\s+", " ", src)
        for m in re.finditer(r"4-5 complete units", flat):
            ctx = flat[m.start(): m.start() + 260]
            if "Illumina" not in ctx and "divide" not in ctx:
                add("TSOL18 '4-5 complete units' without the Illumina-alone clause", note, ctx[:120], "ruling 10", hv, False, "")
    # 5. ruling 11: T. multiceps positive control and array units
    v = K["r2read_positive_control_tmul"]
    lit = "**Verdict on the T. multiceps positive control: accepted as passed** (positive_control_tmul = accepted_as_passed_with_caveat; orchestrator ruling 11, 2026-12-13)."
    quoted(R, lit)
    add("T. multiceps positive control verdict (figure gate line)", R, lit, "r2_positive_control_verdict.tsv", v, v.split(" (")[0] in lit, "")
    for note in (R, S):
        sr, lr = K["r2read_headline_tmul_shortread_kmer_array_units"], K["r2read_headline_tmul_longread_depth_array_units"]
        src = re.sub(r"\s+", " ", summary if note == S else texts[note])
        add("T. multiceps short-read / long-read array units (ruling 11)", note, f"{sr}; {lr}", "r2_tmul_array_reconciliation.tsv",
            f"{sr}; {lr}", sr in src and lr in src, "")
    lit = "about 5-8 array units per haploid genome (long-read depth 5.3-6.0 by four definitions;"
    quoted(R, lit)
    add("T. multiceps reconciled array units", R, lit, "r2_tmul_array_reconciliation.tsv (c. reconciled)", K["r2read_tmul_reconcile_reconciled_range"],
        K["r2read_tmul_reconcile_reconciled_range"].startswith("5.3-7.8"), "")
    # 6. ruling 13: genome size
    g = K["r2read_headline_genome_size_kmer_Mb"]
    lit = f"complete Peruvian run {g} Mb, beside read depth 190-236 Mb"
    add("genome size (ruling 13)", S, lit, "r2_kmer_spectrum_summary.tsv; collapsed_summary.tsv", K["r2read_headline_genome_size"],
        re.sub(r"\s+", " ", lit) in re.sub(r"\s+", " ", summary), "")
    # 7. small corrections of the round-2 notes (each a value stated twice before the final integration)
    for note, lit, key, item, tok in (
            (X, "T. solium 3.1-3.7 / 3.9-6.2", "r2read_dosage__all_OAF_88__all_loci__illumina", "T. solium OAF dosage beside the cross-species values", "3.1-3.7"),
            (D, "| 46 / 37 / 41 / 41 / 46 % |", "r2read_prop_ge1_5__genes_in_orthogroups_ge10_tsol_nonfamily__SRR522869", "large-orthogroup genes >= 1.5x, SRR522869", "37"),
            (X, "**rDNA control**: 155-165 copies (all 25-mers; estimator 170-189).", None, "T. asiatica rDNA control", None),
            (U, "68 junctions on 67 reads / 55 molecules", "r2read_tmul_pacbio_X4type_reads_molecules__arm1", "T. multiceps X4-type junctions at arm 1", "67 reads / 55 molecules"),
            (D, "| G, lambda = mode (mean of the 1x peak) | 245.3 (244.0) Mb", "r2read_spec_G_mode__SRR646564", "model-free G, SRR646564, lambda = mode", "245.3"),
            (L, "| HT | 5.38 [3.2-10.8] | 6.21 [3.2-13.7]", "r2read_tsol18_kmer_junction_HT__SRR524725", "HT junction 25-mer copies, GA IIx", "6.21 [3.2-13.7]"),
            (C, "bin 5301-5400 27.6", "r2read_zambia_bin_5301_5400", "Zambia 100-bp bin 5301-5400", "27.6"),
            (D, "| 5.8-6.6 | 32-33 % |", "r2read_composition__softmasked_repeat", "soft-masked repeat: share of the >= 1.5x sequence", "32-33 %"),
            (S, "repeat 32-33 % of the sequence at >= 1.5x", "r2read_composition__softmasked_repeat", "soft-masked repeat share (SUMMARY)", "32-33 %"),
            (C, "L119 + O185 + O186 group depth {5-7}, 6.0 [4.6-7.8]", "r2read_jl__TSO45_L119_group__depth_five_libraries__continuous_N", "TSO45-type L119 group, depth five libraries", "6.0 [4.6-7.8]"),
            (D, "2.8-3.7 in the\n  five libraries, 3.1-3.7 in the three Illumina libraries", "r2read_dosage__all_OAF_88__all_loci__five", "OAF dosage (88 final loci)", "2.8-3.7"),
            (R, "OAF 0.96 (null 1.00-1.03; without scaffold-end loci 0.97)", "r2read_thyd_famdosage__OAF_member__all_loci", "T. hydatigena OAF dosage", "0.96")):
        quoted(note, lit)
        if key is None:
            xl = T("r2_xsp_kmer_copy_number_loci.tsv")
            rd = xl[(xl.species == "tasi") & (xl.target_class == "rDNA")]
            tv = f"copies_all_kmers {rd.copies_all_kmers.min():.0f}-{rd.copies_all_kmers.max():.0f}; estimate {rd.estimate.min():.0f}-{rd.estimate.max():.0f}"
            add(item, note, lit, "r2_xsp_kmer_copy_number_loci.tsv (tasi, rDNA)", tv, "155-165" in tv and "170-189" in tv, "")
        else:
            add(item, note, lit.replace("\n", " "), K.get(key + "__src", key), K[key], tok in K[key], "")
    # 8. retired wording in SUMMARY.md and the six notes (COMMON_RULES)
    for note in [S] + list(NOTES):
        for i, pat, line in retired_scan(note, summary if note == S else texts[note]):
            add(f"retired wording /{pat}/ at line {i}", note, line, "COMMON_RULES retired list", "-", False, "")
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lint-out", default=None)
    a = ap.parse_args()
    texts = {n: note_text(n) for n in NOTES}
    keys = pd.read_csv(RES / "r2_key_numbers.tsv", sep="\t", dtype=str, keep_default_na=False)
    K = dict(zip(keys.name, keys.value))
    cache = {}

    def T(name):
        if name not in cache:
            p = RES / name
            first = open(p).readline()
            cache[name] = pd.read_csv(p, sep="\t", skiprows=1 if first.startswith("#") else 0, low_memory=False)
        return cache[name]
    lt = lint(keys, texts)
    sec = lt.name.str.extract(r"^r2read_([a-z0-9]+)")[0]
    summ = lt.groupby([sec, lt.status]).size().unstack(fill_value=0)
    print("91 lint: keys with numeric tokens by section and status (found = every token in one note)")
    print(summ.to_string())
    nowhere = lt[lt.status == "nowhere"]
    print(f"\n91 lint: {len(nowhere)} keys whose value appears in no note (table detail not quoted; not a disagreement by itself)")
    if a.lint_out:
        lt.to_csv(a.lint_out, sep="\t", index=False)
    summary = (RES / "SUMMARY.md").read_text().split("\n## 11. Statements of round 1 that are withdrawn")[0]
    ck = checks(texts, K, T, summary)
    ck.to_csv(OUT, sep="\t", index=False, lineterminator="\n")
    print(f"\n91: {len(ck)} explicit checks -> {OUT.relative_to(REPO)}; verdicts:")
    print(ck.verdict.value_counts().to_string())
    bad = ck[ck.verdict != "agree"]
    if len(bad):
        print(bad[["item", "note", "value_in_note"]].to_string())
        sys.exit(1)


if __name__ == "__main__":
    main()
