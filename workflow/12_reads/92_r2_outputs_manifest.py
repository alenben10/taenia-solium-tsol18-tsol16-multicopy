#!/usr/bin/env python
"""92: round-2 figure-data index, superseded round-1 figure rows, and the outputs manifest of the read-based module.

Stages (all run by default, in this order):
  figindex    results/read_based/r2_fig_data_index.tsv: one row per round-2 figure-data file (r2_fig_*.tsv, the
              dot-plot segments) and quick-look PNG: intended figure / panel (from the notes and READMEs), one-line
              content, n rows, n columns, columns, producing script.
  superseded  appends to results/read_based/r2_superseded_files.tsv one row per ROUND-1 figure file in
              results/read_based/ (fig_*) whose content is superseded (round-0 locus list of 71 OAF loci, 'tandem'
              labels), with the replacement; idempotent (a row whose old_file is already listed is not added again).
              The judgement per file was made by reading each caption / data table (2026-12-13; see FIG_SUPERSEDED);
              the script checks the evidence it cites (e.g. that panel (a) of the overview data still holds 89 round-0
              loci) and fails if the file no longer shows it.
  manifest    manifests/reads_r2_outputs.tsv: every round-2 output - results/read_based/r2_*, the round-1 tables
              rewritten in round 2 (those with a copy in results/read_based/superseded_round1/), superseded_round1/*,
              the scripts 40-92 and the round-2 READMEs (+ README.md, README_depth.md), manifests/reads_xspecies_runs.tsv,
              and kept data files > 1 MB under data/reads/r2_* and data/reads_xspecies/ except *.sra - with path,
              bytes, md5, mtime (UTC), producing script (from the READMEs; 'unknown' if not established) and the
              triage ids served.  Run AFTER everything else (it fingerprints the final files).
Inputs : the files listed above; README_r2_*.md (script -> output mapping below follows them)
Outputs: results/read_based/r2_fig_data_index.tsv, results/read_based/r2_superseded_files.tsv (rows appended),
         manifests/reads_r2_outputs.tsv
Command (repo root): nice -n 10 ionice -c3 python workflow/12_reads/92_r2_outputs_manifest.py [figindex|superseded|manifest|all]
         (~2-4 min: md5 of ~11 GB of data files)
"""
from __future__ import annotations

import argparse
import hashlib
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "read_based"
W = REPO / "workflow" / "12_reads"
OUT_IDX = RES / "r2_fig_data_index.tsv"
OUT_SUP = RES / "r2_superseded_files.tsv"
OUT_MAN = REPO / "manifests" / "reads_r2_outputs.tsv"

TRIAGE = {"R1": "S1-01; S1-02; S1-20", "R2": "S2-01; S1-04; S2-02; S1-02; S3-13", "R3": "S1-18; S3-14; S1-03; S3-20; S1-07",
          "R4": "S1-05; S1-17; S2-05; S2-06", "R5": "S1-16; S2-06; S1-04; S1-17", "R6": "S1-05; S2-05; S2-06; S1-17",
          "R7": "all round-2 read-based items (integration)"}

# figure-data files of round 2: file -> (intended figure / panel, one-line content, producing script)
FIG = {
    "r2_fig_tsol18_locus_depth.tsv": ("TSOL18 locus figure, depth panel (r2_locus_headlines.md sections 1-4)", "200-bp bin depth ratios along contig_01408 per library (all MAPQ, GC-corrected, MAPQ >= 20), region labels", "44_fig_tsol18_locus_data.py"),
    "r2_fig_tsol18_locus_junction_arcs.tsv": ("TSOL18 locus figure, junction-arc panel (sections 1-3)", "junctions (HT, EF, INV, SPACER, END, controls) per library: split-read templates, copies with NB interval, 25-mer copies", "44_fig_tsol18_locus_data.py"),
    "r2_fig_tsol18_locus_variants.tsv": ("TSOL18 locus figure, variant track (section 3: H69Y reads, base quality >= 13)", "variable positions on contig_01408 per library: depth, ref/alt read counts, alt fraction (READS, base quality >= 13)", "44_fig_tsol18_locus_data.py"),
    "r2_fig_tsol18_locus_features.tsv": ("TSOL18 locus figure, feature track", "unit, partial unit ends, CDS exons, N positions, flank segments, variant site, contig-end links, T. multiceps alignment blocks", "44_fig_tsol18_locus_data.py"),
    "r2_fig_tsol18_models_schematic.tsv": ("TSOL18 arrangement-model schematic (section 5; arm splits of r2_copy_number_headlines.md section 5)", "ordered oriented pieces of each model (M1-M5, N = 4-6, arm splits) with verdict label and Peru PE compatible observables", "44_fig_tsol18_locus_data.py"),
    "r2_fig_tsol18_locus_quicklook.png": ("quick look of the TSOL18 locus figure (not for publication)", "PNG rendering of the four TSOL18 locus tables above", "44_fig_tsol18_locus_data.py"),
    "r2_fig_variant_fractions.tsv": ("variant-fraction figure: H69Y, TSOL16B, TSO45-type sites in nine libraries (r2_copy_number_headlines.md section 1)", "per site x library: alt / total FRAGMENTS (base quality >= 20), fraction with exact 95 % interval, spliced subset for egg libraries", "50_variant_counts_all_material.py"),
    "r2_fig_xsp_copy_number.tsv": ("cross-species copy-number figure (r2_xspecies_copy_number_headlines.md sections 0-3)", "per species x run: BUSCO-gene null values, random-window null, window GC relation, target estimates with nulls and calls", "72_xsp_kmer_copy_number.py"),
    "r2_fig_xsp_18K_locus_alignment.tsv": ("18K architecture figure, panel 'alignment to T. multiceps' (r2_xspecies_reconcile_thyd_headlines.md section 2)", "T. solium contig_01408 blocks aligned to T. multiceps LG5 with feature track and read support (arm 2 'assembled, not supported by reads')", "76_tmul_reconcile.py architecture"),
    "r2_fig_xsp_18K_locus_alignment.png": ("quick look of the 18K architecture alignment panel", "PNG rendering of r2_fig_xsp_18K_locus_alignment.tsv", "76_tmul_reconcile.py architecture"),
    "r2_fig_tmul_array_longreads.tsv": ("T. multiceps long-read figure: the most informative molecules (r2_xspecies_unit_headlines.md section 5)", "segments of the 30 most informative PacBio molecules plus one read per array-end class (unit, J, X4, flank, other)", "66_tmul_pacbio_units.py"),
    "r2_fig_tmul_array_longreads.png": ("quick look of the T. multiceps long-read figure", "PNG rendering of r2_fig_tmul_array_longreads.tsv", "66_tmul_pacbio_units.py"),
    "r2_xsp_18K_dotplot_segments.tsv": ("dot plots T. solium unit / T. multiceps array (r2_xspecies_unit_headlines.md section 2)", "alignment segments (query, target, coordinates, strand, identity, length) of the dot-plot panels", "61_xsp_unit_align.py"),
    "r2_xsp_18K_dotplot.png": ("quick look of the 18K dot plots", "PNG rendering of r2_xsp_18K_dotplot_segments.tsv", "61_xsp_unit_align.py"),
}

# round-1 figure files judged superseded after reading their captions / data (2026-12-13)
FIG_SUPERSEDED = [
    ("results/read_based/fig_copy_number_overview.png; fig_copy_number_overview.pdf; fig_copy_number_overview_data.tsv",
     "panel (a): 89 round-0 loci (52 modelled + 19 ORF-only OAF + 18 oncA-like genes; 23 of them not final loci); panel (b): sets 'OAF loci' n = 71 and 'oncA-like loci' n = 18",
     "results/read_based/r2_family_loci_depth_summary.tsv (126 final loci, per-library tiers); family_dosage.tsv and r2_family_dosage_classes.tsv (88 OAF / 38 oncA-like, proportions >= 1.5x with cluster-bootstrap intervals); r2_kmer_copy_number_loci.tsv",
     "round-1 figure on the round-0 locus list; panel (c) (library reproducibility) is not affected. Not deleted.", "overview"),
    ("results/read_based/fig_read_depth_captions.md (section fig_copy_number_overview)",
     "panel (a) loci '52 modelled + 19 ORF-only fragments and the 18 oncA-like genes, n = 89'; panel (b) table OAF loci 71 / oncA-like 18",
     "as fig_copy_number_overview (final loci: r2_family_loci_depth_summary.tsv, r2_family_dosage_classes.tsv)", "caption of a superseded panel. Not edited.", "caption_overview"),
    ("results/read_based/fig_read_depth_loci.png; fig_read_depth_loci.pdf; fig_read_depth_captions.md (section fig_read_depth_loci, panel a)",
     "panel (a) contig_01408: shaded segment labelled 'head-to-tail tandem repeat unit', junction drawn from tandem_junction_evidence.tsv (one junction at 5,364 -> 2)",
     "results/read_based/r2_fig_tsol18_locus_depth.tsv, r2_fig_tsol18_locus_junction_arcs.tsv, r2_fig_tsol18_locus_features.tsv, r2_fig_tsol18_models_schematic.tsv (quick look r2_fig_tsol18_locus_quicklook.png)",
     "panel (a) framing superseded (ruling 4: 'joined head to tail', two partial unit ends, spacer, flank ~2 copies); the plotted depth itself (fig_read_depth_loci_data.tsv) is unchanged and still valid; panels (b) TSOL16 and (c) Tso31/TSO45 are not affected. Not deleted.", "depth_loci"),
]


def md5(p, buf=1 << 22):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        while True:
            b = fh.read(buf)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def table_shape(p):
    if p.suffix != ".tsv":
        return "NA", "NA", ""
    first = p.open().readline()
    d = pd.read_csv(p, sep="\t", skiprows=1 if first.startswith("#") else 0, low_memory=False)
    return str(len(d)), str(d.shape[1]), ", ".join(d.columns)


def figindex():
    rows = []
    found = sorted(p.name for p in RES.glob("r2_fig_*") if p.name != OUT_IDX.name) + ["r2_xsp_18K_dotplot_segments.tsv", "r2_xsp_18K_dotplot.png"]
    missing = [f for f in found if f not in FIG]
    if missing:
        raise SystemExit(f"92 figindex: figure files without an index entry: {missing}")
    for f in found:
        p = RES / f
        if not p.exists():
            raise SystemExit(f"92 figindex: missing {f}")
        fig, content, script = FIG[f]
        n, c, cols = table_shape(p)
        rows.append(dict(file=f"results/read_based/{f}", intended_figure_panel=fig, content=content, n_rows=n, n_columns=c,
                         columns=cols, producing_script=f"workflow/12_reads/{script}"))
    pd.DataFrame(rows).to_csv(OUT_IDX, sep="\t", index=False, lineterminator="\n")
    print(f"92 figindex: {len(rows)} rows -> {OUT_IDX.relative_to(REPO)}")


def superseded():
    # check the evidence cited for each superseded figure (fails if the round-1 file changed)
    ov = pd.read_csv(RES / "fig_copy_number_overview_data.tsv", sep="\t", low_memory=False)
    fin = set(pd.read_csv(RES / "r2_family_loci_depth_summary.tsv", sep="\t", usecols=["locus"]).locus)
    a = set(ov[ov.panel == "a"].locus)
    nb = ov[ov.panel == "b"].set.value_counts()
    if not (len(a) == 89 and len(a - fin) == 23 and nb.get("OAF loci") == 71 and nb.get("oncA-like loci") == 18):
        raise SystemExit("92 superseded: fig_copy_number_overview_data.tsv no longer shows the round-0 list as recorded")
    cap = (RES / "fig_read_depth_captions.md").read_text()
    if "head-to-tail tandem repeat unit" not in cap or "n = 89" not in cap:
        raise SystemExit("92 superseded: fig_read_depth_captions.md no longer carries the superseded text as recorded")
    # text-level append: existing rows are kept byte for byte (a pandas round trip would re-quote fields that contain '"')
    text = OUT_SUP.read_text()
    have = {ln.split("\t")[0] for ln in text.split("\n")[1:] if ln}
    new = ["\t".join((o, r, b, n + " (registered by 92_r2_outputs_manifest.py, 2026-12-13)"))
           for o, r, b, n, _ in FIG_SUPERSEDED if o not in have]
    if new:
        OUT_SUP.write_text(text + ("" if text.endswith("\n") else "\n") + "\n".join(new) + "\n")
    print(f"92 superseded: {len(new)} rows appended to {OUT_SUP.relative_to(REPO)} ({len([l for l in OUT_SUP.read_text().split(chr(10))[1:] if l])} rows)")


# --------------------------------------------------------------------------------------------- producing script map
RESMAP = [  # (regex on the results/read_based file name, script, block)
    (r"^r2_tsol18_(clip_clusters|junction_census|split_read_chains)\.tsv$", "40_tsol18_junction_census.py", "R1"),
    (r"^r2_tsol18_(junction_sequences\.fa|junction_sequence_support\.tsv|junction_kmer_copies\.tsv|kmer_window_profile\.tsv)$", "41_junction_kmers.py", "R1"),
    (r"^r2_tsol18_arrangement_(models|fit)\.tsv$", "42_tsol18_arrangement_models.py", "R1"),
    (r"^r2_gc_diagnostic_", "43_gc_diagnostic.py", "R1"),
    (r"^r2_fig_tsol18_", "44_fig_tsol18_locus_data.py", "R1"),
    (r"^r2_tsol16_", "45_tsol16_links.py", "R1"),
    (r"^r2_locus_headlines\.md$", "hand-written note (B1-locus; numbers from 40-45 tables)", "R1"),
    (r"^r2_(variant_counts_all_material|variant_counts_summary|variant_haplotypes_all_material|fig_variant_fractions|zambia_[a-z0-9_]+)\.tsv$", "50_variant_counts_all_material.py", "R2"),
    (r"^r2_genbank_record_types\.tsv$", "51_genbank_record_types.py", "R2"),
    (r"^r2_copy_number_kmer_extra\.tsv$", "41_junction_kmers.py extra", "R2"),
    (r"^r2_copy_number_(inputs|tau|rho|joint_likelihood|supported_sets|genotype_N)\.tsv$", "52_joint_copy_number.py", "R2"),
    (r"^r2_copy_number_headlines\.md$", "hand-written note (B1-copy-number; numbers from 50-52, 41, 42 tables)", "R2"),
    (r"^r2_(family_loci_depth|family_loci_depth_summary|family_dosage_classes|family_multimap_groups|targets_final_family_loci)\.tsv$", "55_dosage_final_loci.py", "R3"),
    (r"^r2_pvalue_removal_log\.tsv$", "56_remove_pvalues.py", "R3"),
    (r"^r2_(kmer_copy_number_loci|kmer_vs_depth_summary|kmer_qc_tsol)\.tsv$", "57_tsol_kmer_loci.py analyse", "R3"),
    (r"^r2_family_dosage_kmer_all_species\.tsv$", "57_tsol_kmer_loci.py analyse; column tsol_reference_dosage of the copied rows: 72_xsp_kmer_copy_number.py --tsol-reference-only", "R3"),
    (r"^r2_(kmer_spectrum_histo|kmer_spectrum_summary|genomescope_fits|read_vs_assembly_spectrum)\.tsv$", "58_kmer_spectra_summary.py (counts: 58_kmer_spectra.sh)", "R3"),
    (r"^r2_collapsed_composition\.tsv$", "59_collapsed_composition.py", "R3"),
    (r"^r2_dosage_kmer_headlines\.md$", "hand-written note (B1-dosage; numbers from 55-59 tables)", "R3"),
    (r"^r2_xsp_18K_(tsol_vs_tmul_alignments|tmul_units|tmul_unit_pairs|tsol_self_hits|breakpoints_in_tmul|dotplot_segments)\.tsv$|^r2_xsp_18K_dotplot\.png$", "61_xsp_unit_align.py", "R4"),
    (r"^r2_xsp_18K_unit_(hits|summary)\.tsv$", "62_xsp_unit_other_genomes.py", "R4"),
    (r"^r2_tsol18_unit_insilico_digest\.tsv$", "63_tsol18_insilico_digest.py", "R4"),
    (r"^r2_(tmul_pacbio_[a-z_]+|tmul_array_arm_differences|tmul_array_depth|tmul_array_depth_windows|fig_tmul_array_longreads)\.(tsv|png)$", "66_tmul_pacbio_units.py", "R4"),
    (r"^r2_xspecies_unit_headlines\.md$", "hand-written note (B2; numbers from 60-66 tables)", "R4"),
    (r"^r2_xsp_(kmer_qc|kmer_copy_number_loci|named_type_copy_number|18K_unit_kmer_profile)\.tsv$|^r2_fig_xsp_copy_number\.tsv$", "72_xsp_kmer_copy_number.py", "R5"),
    (r"^r2_xsp_family_dosage\.tsv$", "72_xsp_kmer_copy_number.py (column tsol_reference_dosage: 72 --tsol-reference-only)", "R5"),
    (r"^r2_xsp_(named_type_depth|depth_qc)\.tsv$", "74_xsp_depth_named.py", "R5"),
    (r"^r2_tsa18_genbank_records\.tsv$", "75_tsag_tsa18_forms.py records", "R5"),
    (r"^r2_(tsag_tsa18_[a-z_]+|xsp_18K_within_sample_variants|tmul_illumina_arm_differences)\.tsv$", "75_tsag_tsa18_forms.py analyse", "R5"),
    (r"^r2_xspecies_copy_number_headlines\.md$", "hand-written note (B2-copy-number; numbers from 70-75 tables)", "R5"),
    (r"^r2_(tmul_array_reconciliation|tmul_spacer_copies|xsp_18K_architecture_comparison)\.tsv$|^r2_fig_xsp_18K_locus_alignment\.(tsv|png)$", "76_tmul_reconcile.py", "R6"),
    (r"^r2_thyd_(busco_summary|selfalign_summary|selfalign_oaf_blocks)\.tsv$", "77_thyd_selfalign.py", "R6"),
    (r"^r2_thyd_(kmer_qc|kmer_copy_number_loci|family_dosage|haplotig_verdict)\.tsv$", "78_thyd_kmer.py analyse", "R6"),
    (r"^r2_xspecies_reconcile_thyd_headlines\.md$", "hand-written note (B2-hydatigena+reconciliation; numbers from 76-78 tables)", "R6"),
    (r"^r2_(key_numbers|old_vs_new_headline_numbers)\.tsv$", "90_r2_key_numbers.py", "R7"),
    (r"^r2_consistency_report\.tsv$", "91_r2_notes_lint.py", "R7"),
    (r"^r2_variant_count_(definition|reconciliation)\.tsv$", "93_variant_count_reconciliation.py", "R7"),
    (r"^r2_positive_control_verdict\.tsv$", "94_r2_control_verdict.py", "R7"),
    (r"^r2_(genome_size_comparison|tsa18_evidence_table|xsp_per_locus_feature_comparison)\.tsv$", "95_r2_evidence_tables.py", "R7"),
    (r"^r2_fig_data_index\.tsv$", "92_r2_outputs_manifest.py figindex", "R7"),
    (r"^r2_superseded_files\.tsv$", "hand-maintained register (B1-locus, B1-copy-number, B1-dosage); round-1 figure rows: 92_r2_outputs_manifest.py superseded", "R7"),
]
REWRITTEN = {  # round-1 tables rewritten in round 2 (copy in superseded_round1/) -> producing script
    "published_variant_read_support.tsv": ("50_variant_counts_all_material.py supersede", "R2"),
    "family_dosage.tsv": ("55_dosage_final_loci.py", "R3"),
    "locus_depth_copy_number.tsv": ("12_copy_number.py (re-run by 56_remove_pvalues.py verify)", "R3"),
    "gene_ratio_context.tsv": ("13_genomewide_scan.py (re-run by 56_remove_pvalues.py verify)", "R3"),
    "psv_vs_depth.tsv": ("56_remove_pvalues.py apply", "R3"), "variants_family_loci.tsv": ("56_remove_pvalues.py apply", "R3"),
    "isolate_genotypes.tsv": ("56_remove_pvalues.py apply", "R3"), "named_antigen_site_matrix.tsv": ("56_remove_pvalues.py apply", "R3"),
    "library_offset_checks.tsv": ("56_remove_pvalues.py apply", "R3"),
    "tsol16AB_distinguishing_positions.tsv": ("56_remove_pvalues.py apply (count_definition added, final integration)", "R7"),
    "fig_variant_map_data.tsv": ("56_remove_pvalues.py apply (count_definition added, final integration)", "R7"),
    "af_depth_compatibility.tsv": ("16_cross_library.py (count_definition added, final integration)", "R7"),
}
# depth_headlines.md / variants_family_headlines.md / fig_read_variants_caption.md: moved to superseded_round1/ in the final
# integration (2026-12-13; retired wording; content covered by SUMMARY.md and the r2_*_headlines.md notes)
DATAMAP = [  # (path prefix, script, block)
    ("data/reads/r2_locus/kmers/extra", "41_junction_kmers.py extra", "R2"), ("data/reads/r2_locus/kmers", "41_junction_kmers.py", "R1"),
    ("data/reads/r2_locus/tsol16", "45_tsol16_links.py", "R1"), ("data/reads/r2_locus", "40_tsol18_junction_census.py", "R1"),
    ("data/reads/r2_copy_number/published", "51_genbank_record_types.py", "R2"), ("data/reads/r2_copy_number", "50_variant_counts_all_material.py / 52_joint_copy_number.py", "R2"),
    ("data/reads/r2_kmer/tsol25", "57_tsol_kmer_loci.py", "R3"), ("data/reads/r2_kmer/pvalue_rerun", "56_remove_pvalues.py verify", "R3"),
    ("data/reads/r2_kmer", "58_kmer_spectra.sh", "R3"),
    ("data/reads_xspecies/unit_align", "61_xsp_unit_align.py / 62_xsp_unit_other_genomes.py", "R4"),
    ("data/reads_xspecies/tmul_pacbio/ref", "64_tmul_control_windows.py", "R4"), ("data/reads_xspecies/tmul_pacbio/jpanel", "66_tmul_pacbio_units.py", "R4"),
    ("data/reads_xspecies/tmul_pacbio", "65_tmul_pacbio_map.sh", "R4"), ("data/reads_xspecies/tmul_reconcile", "76_tmul_reconcile.py", "R6"),
    ("data/reads_xspecies/thyd/compleasm", "77_thyd_selfalign.sh compleasm", "R6"), ("data/reads_xspecies/thyd/selfalign", "77_thyd_selfalign.sh selfalign / selfalign_c", "R6"),
    ("data/reads_xspecies/thyd/kmer", "78_thyd_kmer.py / 78_thyd_kmer_count.sh", "R6"), ("data/reads_xspecies/tsag/genbank", "75_tsag_tsa18_forms.py records", "R5"),
    ("data/reads_xspecies/meta", "60_xspecies_download.sh", "R4"), ("data/reads_xspecies/logs", "60-78 (logs)", "R4"),
]


def kind_of(rel):
    m = re.match(r"data/reads_xspecies/(tmul|tsag|tasi)/(kmer|bait|bam)/", rel)
    if m:
        return ({"kmer": "70_xsp_kmer_targets.py / 71_xsp_kmer_count.sh / 72_xsp_kmer_copy_number.py",
                 "bait": "73_xsp_bait_map.sh / 74_xsp_depth_named.py", "bam": "73_xsp_bait_map.sh"}[m.group(2)], "R5")
    for pre, s, b in DATAMAP:
        if rel.startswith(pre):
            return s, b
    return "unknown", ""


def manifest():
    items = []   # (path, script, block, category)
    for p in sorted(RES.glob("r2_*")):
        for rx, s, b in RESMAP:
            if re.search(rx, p.name):
                items.append((p, s, b, "round-2 result / note"))
                break
        else:
            items.append((p, "unknown", "", "round-2 result / note"))
    for p in sorted((RES / "superseded_round1").glob("*")):
        if p.name.endswith(".before_tsolref_fix.tsv"):
            s, b = "copy kept by B-integration before 72_xsp_kmer_copy_number.py --tsol-reference-only (2026-12-13)", "R7"
        elif p.name.startswith("published_variant_read_support"):
            s, b = "50_variant_counts_all_material.py supersede (copy of the round-1 file)", "R2"
        elif p.name.startswith("family_dosage"):
            s, b = "55_dosage_final_loci.py (copy of the round-1 file)", "R3"
        elif p.name.startswith("r2_superseded_files.before_B1dosage"):
            s, b = "copy kept by B1-dosage before editing r2_superseded_files.tsv", "R3"
        elif p.name.startswith("key_numbers.round1_db8a989"):
            s, b = "git show db8a989:results/integrated/key_numbers.tsv (frozen round-1 key table read by 90; sha256 beside it)", "R7"
        elif p.name.endswith("_note_pvalues_removed.md") or p.name == "fig_read_variants_caption.round1.md":
            s, b = "round-1 note moved out of the current folder (final integration, 2026-12-13; hand-written, not regenerated)", "R7"
        else:
            s, b = "56_remove_pvalues.py apply (copy of the round-1 file)", "R3"
        items.append((p, s, b, "superseded round-1 copy"))
    for f, (s, b) in REWRITTEN.items():
        items.append((RES / f, s, b, "round-1 table rewritten in round 2"))
    for p in sorted(W.glob("[4-9][0-9]_*")):
        if p.suffix in (".py", ".sh") and 40 <= int(p.name[:2]) <= 95:
            n = int(p.name[:2])
            b = "R1" if n in (40, 41, 42, 43, 44, 45, 49) else "R2" if n in (50, 51, 52) else "R3" if 55 <= n <= 59 else \
                "R4" if n in (60, 61, 62, 63, 64, 65, 66, 69) else "R5" if n in (70, 71, 72, 73, 74, 75, 79) else "R6" if n in (76, 77, 78) else "R7"
            items.append((p, "script", b, "round-2 script"))
    for f, b in (("README_r2_locus.md", "R1"), ("README_r2_copy_number.md", "R2"), ("README_r2_dosage_kmer.md", "R3"),
                 ("README_r2_xspecies_unit.md", "R4"), ("README_r2_xspecies_copy_number.md", "R5"),
                 ("README_r2_xspecies_reconcile_thyd.md", "R6"), ("README.md", "R7"), ("README_depth.md", "R7")):
        items.append((W / f, "hand-written README", b, "README"))
    items.append((REPO / "manifests" / "reads_xspecies_runs.tsv", "60_xspecies_download.sh", "R4", "manifest"))
    data = []
    for base in sorted(REPO.glob("data/reads/r2_*")) + [REPO / "data" / "reads_xspecies"]:
        for p in sorted(base.rglob("*")):
            if p.is_file() and not p.is_symlink() and p.suffix != ".sra" and p.stat().st_size > 1_000_000:
                data.append(p)
    for p in data:
        rel = str(p.relative_to(REPO))
        s, b = kind_of(rel)
        items.append((p, s, b, "kept data file > 1 MB"))
    rows, seen = [], set()
    for p, s, b, cat in items:
        rel = str(p.relative_to(REPO))
        if rel in seen:
            continue
        seen.add(rel)
        if not p.exists():
            raise SystemExit(f"92 manifest: missing {rel}")
        if rel == str(OUT_MAN.relative_to(REPO)):
            continue
        st = p.stat()
        rows.append(dict(path=rel, category=cat, bytes=st.st_size, md5=md5(p),
                         mtime_utc=datetime.fromtimestamp(st.st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                         producing_script=s, block=b, triage_ids=TRIAGE.get(b, "")))
    df = pd.DataFrame(rows)
    df.to_csv(OUT_MAN, sep="\t", index=False, lineterminator="\n")
    print(f"92 manifest: {len(df)} rows, {df.bytes.sum():,} bytes -> {OUT_MAN.relative_to(REPO)}; producing script unknown: "
          f"{(df.producing_script == 'unknown').sum()}")
    print(df.groupby("category").agg(n=("path", "size"), bytes=("bytes", "sum")).to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", nargs="?", default="all", choices=["figindex", "superseded", "manifest", "all"])
    a = ap.parse_args()
    if a.stage in ("figindex", "all"):
        figindex()
    if a.stage in ("superseded", "all"):
        superseded()
    if a.stage in ("manifest", "all"):
        manifest()


if __name__ == "__main__":
    main()
