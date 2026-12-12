#!/usr/bin/env python3
"""29_outputs_manifest.py (agent F) -- index of every read-based output -> manifests/reads_outputs.tsv

One row per file in results/read_based/, per permanent data product under data/reads/ (reference, BAMs + stats,
family BAMs, trimmed FASTQ + fastp reports, provenance metadata, host references, variant call sets / masks /
tables, depth arrays, targets), per script / README / environment file in workflow/12_reads/ and per
manifests/reads_*.tsv. Scratch is NOT indexed: data/reads/tmp, sra/, logs/ (except deleted_files.tsv and the two
headline-table logs), *.done / *.skipped markers, __pycache__, the host minimap2 index (.mmi, derivable) and the
host-screen read samples (data/reads/host/screen/<run>.*; derivable).

Columns: path, bytes, md5, md5_source, modified (ISO time), producing_script, description, deliverable
(1 provenance, 2 mapping, 3 copy number, 4 variation, 5 limits/validation, 6 packaging), owner, note.

md5: computed by this script (hashlib, 4-MB blocks, one thread). With --reuse (default) a previous
manifests/reads_outputs.tsv row is reused when path, bytes and mtime are unchanged (md5_source says so), so a
re-run only hashes changed files. Run under low priority:
    nice -n 19 ionice -c3 python -I -B workflow/12_reads/29_outputs_manifest.py [--no-reuse] [--out PATH]
Runtime: 2 min for 845 files / 65.8 GB on the first run (largely page-cached); seconds when nothing changed. 1 thread.
"""
import argparse
import datetime as dt
import fnmatch
import hashlib
import os
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT_DEFAULT = ROOT / "manifests" / "reads_outputs.tsv"

B2_OWNED = ["workflow/12_reads/1[0-9]_*", "workflow/12_reads/README_depth.md",
            "results/read_based/depth_headlines.md", "results/read_based/validation_notes.md",
            "results/read_based/locus_depth_copy_number.tsv", "results/read_based/family_dosage.tsv",
            "results/read_based/collapsed_*", "results/read_based/copy_number_cross_library.tsv",
            "results/read_based/library_reproducibility.tsv", "manifests/reads_depth_outputs.tsv",
            "results/read_based/fig_read_depth*", "results/read_based/fig_copy_number_overview*"]

# results/read_based: (producing script, deliverable, description)
RES = {
    "reads_provenance.tsv": ("01_provenance.py", "1", "every T. solium genomic SRA/ENA run: labels, BioSample/BioProject attributes, publication-derived material, conflicts"),
    "run_notes.tsv": ("hand-written (agent A; no script)", "1;5", "per-run caveats for depth and variant work (library type, insert orientation, depth)"),
    "host_fraction.tsv": ("05_classify_host.py (via 05_host_screen.sh)", "1", "pig / human / ambiguous / unclassified fraction of T. solium-unmapped reads per run"),
    "mapping_stats.tsv": ("06_mapping_stats.py", "2", "per-run reads, % mapped, duplicates, MAPQ0, insert size, nuclear and mito depth"),
    "targets.tsv": ("10_targets.py", "3", "depth targets (loci, CDS, flanks, arrays, BUSCO, controls, 1-kb windows) with GC and mappability"),
    "family_pairwise_identity.tsv": ("10_targets.py", "3", "pairwise identity of family / oncA-like locus spans (blastn)"),
    "family_pairwise_identity_hsps.tsv": ("10_targets.py", "3", "HSPs behind family_pairwise_identity.tsv"),
    "family_multimap_groups.tsv": ("10_targets.py", "3", "multi-map groups (mmg90 / mmg95) of family loci"),
    "rdna_units.tsv": ("10_targets.py", "3;5", "rDNA control contigs"),
    "sim_mappability_family.tsv": ("15_sim_mappability.py", "3;5", "simulated-read mappability of family loci (74 / 100 bp)"),
    "sample_baselines.tsv": ("12_copy_number.py", "3", "single-copy depth baselines per library (BUSCO odb10/odb12, window mode)"),
    "gc_bias_curves.tsv": ("12_copy_number.py", "3", "LOWESS GC-bias curves per library and scale"),
    "gc_bias_binned_observed.tsv": ("12_copy_number.py", "3", "binned observed depth ratio vs GC"),
    "locus_depth_copy_number.tsv": ("12_copy_number.py", "3", "per library x target: depth, GC-corrected ratio, matched-null CI, copy-number call, flags"),
    "family_dosage.tsv": ("12_copy_number.py / 16_cross_library.py", "3", "family / subfamily dosage, implied copies, tiered dosage across libraries"),
    "fig_depth_tracks_data.tsv": ("12_copy_number.py", "3", "binned depth tracks along named-antigen contigs (plot data)"),
    "collapsed_regions_genomewide.tsv": ("13_genomewide_scan.py", "3", "merged genome regions at >= 1.5x / >= 2x single-copy depth per library"),
    "collapsed_summary.tsv": ("13_genomewide_scan.py", "3", "genome-wide collapsed fraction, excess sequence, read-implied size"),
    "gene_ratio_context.tsv": ("13_genomewide_scan.py", "3", "family loci vs all WBPS genes: CDS depth-ratio context and tests"),
    "gene_ratio_by_family_size.tsv": ("13_genomewide_scan.py", "3", "gene depth ratio by T. solium orthogroup size"),
    "zero_coverage_blocks.tsv": ("13_genomewide_scan.py", "3;4", "stretches >= 500 bp without any alignment, per library"),
    "fig_window_ratio_hist_data.tsv": ("13_genomewide_scan.py", "3", "histogram of 1-kb window depth ratios (plot data)"),
    "spikein_pairs.tsv": ("14_validation_pairs.py", "5", "assembled two-copy segment pairs used for the collapse spike-in"),
    "spikein_results.tsv": ("14_validation_summary.py", "5", "spike-in recovery per pair and library"),
    "validation_copy_number.tsv": ("14_validation_summary.py", "5", "copy-number validation: nulls, leave-one-out, positive controls, spike-in bins"),
    "samtools_crosscheck.tsv": ("14_validation_samtools_check.py", "5", "independent samtools depth re-computation at selected targets"),
    "copy_number_cross_library.tsv": ("16_cross_library.py", "3;5", "per locus / array / control: copy number across libraries"),
    "library_reproducibility.tsv": ("16_cross_library.py", "5", "library-to-library reproducibility of depth ratios"),
    "library_offset_checks.tsv": ("16_cross_library.py", "5", "Illumina-vs-454 offsets vs candidate technical causes"),
    "read_level_checks.tsv": ("16_cross_library.py", "5", "read-level mismatch / MAPQ / pair checks"),
    "af_depth_compatibility.tsv": ("16_cross_library.py", "3;4", "integer copy numbers compatible with depth and PSV allele fractions"),
    "depth_headlines.md": ("hand-written from 16_headline_tables.py output (agent B/B2)", "3;5", "copy-number headline numbers"),
    "validation_notes.md": ("hand-written (agent B/B2)", "5", "validation of the depth estimates"),
    "fig_read_depth_loci.png": ("18_fig_depth_tracks.py", "3", "figure: depth along named-antigen contigs (PNG)"),
    "fig_read_depth_loci.pdf": ("18_fig_depth_tracks.py", "3", "figure: depth along named-antigen contigs (PDF)"),
    "fig_read_depth_loci_data.tsv": ("18_fig_depth_tracks.py", "3", "plot data of fig_read_depth_loci"),
    "fig_read_depth_captions.md": ("hand-written (agent B2)", "3", "captions of the depth figures"),
    "fig_read_depth_loci_null.tsv": ("18_fig_depth_tracks.py", "3", "single-copy null band of fig_read_depth_loci"),
    "fig_copy_number_overview.png": ("18_fig_copy_number_overview.py", "3", "figure: copy-number overview (PNG)"),
    "fig_copy_number_overview.pdf": ("18_fig_copy_number_overview.py", "3", "figure: copy-number overview (PDF)"),
    "fig_copy_number_overview_data.tsv": ("18_fig_copy_number_overview.py", "3", "plot data of fig_copy_number_overview"),
    "variant_filter_cascade.tsv": ("23_diversity.py", "4;5", "bp / sites left after each mask and filter step"),
    "callable_genome.tsv": ("23_diversity.py", "4", "callable bp per run and per pair"),
    "diversity_genomewide.tsv": ("23_diversity.py", "4", "het / hom-alt SNVs, pi, fixed differences, d_xy with block-bootstrap CIs"),
    "fig_allele_balance_data.tsv": ("23_diversity.py", "4", "allele-fraction histograms (plot data)"),
    "fig_het_vs_depth_data.tsv": ("23_diversity.py", "4", "het-looking SNV density by window depth ratio (plot data)"),
    "allele_fraction_replication.tsv": ("23_diversity.py", "4", "recurrence of alleles of one run in the other runs"),
    "sample_identity.tsv": ("24_identity.py", "4;1", "identity tests: Illumina pairs, 454 allele presence, admixture, assemblies"),
    "sample_identity_notes.md": ("hand-written (agent C1)", "4;1", "plain reading of the identity tests"),
    "mito_variants.tsv": ("25_mito_analysis.py", "4;1", "mitochondrial SNVs, indels and heteroplasmy-like sites per run"),
    "mito_pairwise.tsv": ("25_mito_analysis.py", "4;1", "pairwise mitochondrial differences among runs and published genomes"),
    "mito_summary.tsv": ("25_mito_analysis.py", "4;1", "per-run mitochondrial depth, consensus, lineage, nearest haplotypes"),
    "variants_genomewide_headlines.md": ("hand-written (agent C1)", "4;5", "genome-wide variation headline numbers"),
    "variants_family_loci.tsv": ("32_classify_sites.py", "4", "family-locus site x run allele counts, depth context, consequence, class"),
    "published_variant_read_support.tsv": ("33_summaries.py", "4", "read support of every published-sequence difference"),
    "tsol16AB_distinguishing_positions.tsv": ("33_summaries.py", "4", "TSOL16A vs TSOL16B positions with read counts"),
    "assembly_snv_read_check.tsv": ("33_summaries.py", "4", "assembly-based isolate variants checked against reads"),
    "isolate_genotypes.tsv": ("33_summaries.py", "4", "locus x run: depth, site counts by class, fixed Mexico-vs-Peru candidates, verdict"),
    "named_antigen_site_matrix.tsv": ("33_summaries.py", "4", "named-antigen sites x runs: AF, depth, class"),
    "fig_variant_map_data.tsv": ("33_summaries.py", "4", "plot-ready variant map of named antigens"),
    "psv_vs_depth.tsv": ("33_summaries.py", "4", "intermediate-AF sites per kb vs CDS depth ratio"),
    "fragment_haplotypes.tsv": ("34_fragment_haplotypes.py", "4", "locus x run: allele combinations within single fragments"),
    "published_variant_phasing.tsv": ("34_fragment_haplotypes.py", "4", "within-fragment combinations of published-sequence differences"),
    "structural_family_loci.tsv": ("35_structural.py", "4", "zero-coverage blocks / junctions at family loci with evidence and classification"),
    "tandem_junction_evidence.tsv": ("35_structural.py", "4", "TSOL18 / TSOL16 tandem-junction evidence"),
    "variants_family_headlines.md": ("hand-written from 37_headline_tables.py output (agent C2)", "4;5", "family-locus variation headline numbers"),
    "fig_read_variants.png": ("28_fig_variants.py", "4", "figure: read-backed variation (PNG, 300 dpi)"),
    "fig_read_variants.pdf": ("28_fig_variants.py", "4", "figure: read-backed variation (vector PDF)"),
    "fig_read_variants_data.tsv": ("28_fig_variants.py", "4", "every value plotted in fig_read_variants"),
    "fig_read_variants_caption.md": ("hand-written (agent F)", "4", "caption of fig_read_variants"),
}

# data/reads (and workflow / manifests): ordered (glob, producer, deliverable, description); first match wins
DATA = [
    ("data/reads/ref/tsol_wbps_mt.fa", "02_reference.sh", "2", "mapping reference: WBPS19 PRJNA170813 genome + NC_004022.1"),
    ("data/reads/ref/tsol_wbps_mt.fa.fai", "02_reference.sh", "2", "samtools faidx index of the reference"),
    ("data/reads/ref/tsol_wbps_mt.fa.*", "02_reference.sh", "2", "bwa-mem2 index file of the reference"),
    ("data/reads/ref/NC_004022.1.*", "02_reference.sh", "2", "T. solium mitogenome NC_004022.1 (GenBank, plain curl)"),
    ("data/reads/ref/*.paf", "02_reference.sh", "2", "mitogenome vs WBPS minimap2 asm20 alignment"),
    ("data/reads/ref/reference_notes.tsv", "02_reference.sh", "2", "reference md5, mito intervals and roles"),
    ("data/reads/bam/*.bam", "03_qc_map.sh", "2", "whole-genome BAM (bwa-mem2, duplicates marked)"),
    ("data/reads/bam/*.bai", "03_qc_map.sh", "2", "BAM index"),
    ("data/reads/bam/stats/*mosdepth*", "06_mapping_stats.py", "2", "mosdepth summary / distribution (no per-base)"),
    ("data/reads/bam/stats/*mapq_hist*", "06_mapping_stats.py", "2", "MAPQ histogram of primary mapped reads"),
    ("data/reads/bam/stats/*", "03_qc_map.sh", "2", "samtools flagstat / idxstats / stats / markdup report"),
    ("data/reads/bam_family/*.bam", "30_family_bams.py", "2;4", "family-region BAM (all alignments, flags unchanged)"),
    ("data/reads/bam_family/*.bai", "30_family_bams.py", "2;4", "family-region BAM index"),
    ("data/reads/bam_family/*", "30_family_bams.py", "2;4", "family BAM regions"),
    ("data/reads/fastp/*", "03_qc_map.sh", "2", "fastp JSON / HTML report"),
    ("data/reads/trimmed/*", "03_qc_map.sh", "2", "fastp-trimmed FASTQ (kept for k-mer work)"),
    ("data/reads/raw/*.extract.json", "02_download.sh", "1;2", "extracted read counts per mate"),
    ("data/reads/raw/*.subsample_blocks.tsv", "02_download.sh", "1;2", "spot ranges of the subsample blocks"),
    ("data/reads/meta/sdl_*", "02_download.sh", "1", "SRA Data Locator record (URL, size, md5)"),
    ("data/reads/meta/papers/*", "01_provenance.py --fetch", "1", "PMC full text used for provenance"),
    ("data/reads/meta/*", "01_provenance.py --fetch", "1", "raw NCBI / ENA / Datasets / PubMed response"),
    ("data/reads/logs/deleted_files.tsv", "02_download.sh / 03_qc_map.sh / 09_run_core.sh", "1;6", "log of every deleted transient file"),
    ("data/reads/logs/16_headline_tables.md", "16_headline_tables.py", "3", "number tables behind depth_headlines.md"),
    ("data/reads/host/*.fa.gz", "05_host_screen.sh index", "1", "Ensembl 116 host genome (pig / human)"),
    ("data/reads/host/CHECKSUMS.*", "05_host_screen.sh index", "1", "Ensembl CHECKSUMS file"),
    ("data/reads/host/host_checksums_verified.tsv", "05_host_screen.sh index", "1", "host genome checksum verification"),
    ("data/reads/host/phix/*", "08_fetch_aux_sequences.sh (first downloaded by hand by agent A; same md5)", "1", "PhiX174 NC_001422.1, used by 05_classify_host.py"),
    ("data/reads/host/screen/reference_*", "05_host_screen.sh refcheck", "1;4", "host-like contigs of the T. solium reference"),
    ("data/reads/variants/genomewide/cs1/*.bed", "20_call_genomewide.sh make_chunks", "4", "contig chunk BED"),
    ("data/reads/variants/genomewide/cs1/*allsites.bcf*", "20_call_genomewide.sh run", "4", "CS1 all-sites joint call (3 Illumina runs), one chunk"),
    ("data/reads/variants/genomewide/cs1/*rawalt.bcf*", "20_call_genomewide.sh run", "4", "CS1 raw mpileup records with >= 2 ALT reads, one chunk"),
    ("data/reads/variants/genomewide/tables/dp_cs1.npy", "21_extract_callset.py", "4", "per-sample mpileup DP at every position (uint16, 3 x G)"),
    ("data/reads/variants/genomewide/tables/chunk_*", "21_extract_callset.py", "4", "CS1 variant / raw-allele records of one chunk"),
    ("data/reads/variants/genomewide/tables/*", "23_diversity.py", "4", "CS1 genotype / indel / error-rate table"),
    ("data/reads/variants/genomewide/masks/*", "22_masks.py", "4", "per-base mask / class array (callable-genome construction)"),
    ("data/reads/variants/genomewide/callable_*.bed.gz", "23_diversity.py", "4", "callable mask (BED) used for denominators"),
    ("data/reads/variants/genomewide/cs2/sites.tsv.gz*", "23_diversity.py --cs2-sites", "4", "CS2 site list"),
    ("data/reads/variants/genomewide/cs2/*", "26_call_454.sh", "4", "CS2: 3 Illumina + 3 454 runs at CS1 SNV sites"),
    ("data/reads/variants/identity/*.paf.gz", "24_align_assemblies.sh", "4;1", "minimap2 asm5 alignment of an assembly to WBPS19"),
    ("data/reads/variants/identity/identity_sites.tsv.gz", "24_identity.py", "4;1", "identity-test sites with run alleles and assembly bases"),
    ("data/reads/variants/identity/*", "24_align_assemblies.sh", "4;1", "assembly-alignment log / runtime"),
    ("data/reads/variants/mito/ref/*", "25_mito.sh", "4", "NC_004022.1 reference + bwa-mem2 index for mito re-mapping"),
    ("data/reads/variants/mito/bam/*.bam*", "25_mito.sh", "4", "mito reads re-mapped to NC_004022.1 alone"),
    ("data/reads/variants/mito/pileup/*", "25_mito.sh", "4", "raw mpileup allele counts vs NC_004022.1"),
    ("data/reads/variants/mito/consensus_*", "25_mito_analysis.py", "4", "SNV-only mito consensus (NC_004022.1 coordinates)"),
    ("data/reads/variants/mito/published/*.fa", "08_fetch_aux_sequences.sh (first downloaded by hand by agent C1; same md5)", "4", "published T. solium mito sequences (FASTA)"),
    ("data/reads/variants/mito/published/*.gb", "08_fetch_aux_sequences.sh (first downloaded by hand by agent C1; same md5)", "4", "published T. solium mito records (GenBank)"),
    ("data/reads/variants/mito/published/*", "manual curl download (agent C1; search records, not re-fetched)", "4", "esearch / esummary / PubMed records of the mito sequence search"),
    ("data/reads/variants/mito/*.fa", "25_mito_analysis.py", "4", "NUMT / WBPS mito-contig sequence used for the NUMT check"),
    ("data/reads/variants/family/*.vcf.gz*", "31_call_family.sh", "4", "family-locus calls (bcftools / freebayes / all-run mpileup)"),
    ("data/reads/variants/family/called_sites.tsv", "31_call_family.sh", "4", "union of called sites"),
    ("data/reads/variants/family/calling_regions.bed", "31_regions.py", "4", "calling regions"),
    ("data/reads/variants/family/named_regions.bed", "31_regions.py", "4", "named-antigen contigs"),
    ("data/reads/variants/family/regions_loci.tsv", "31_regions.py", "4", "loci behind the calling regions"),
    ("data/reads/variants/family/validation_*", "36_validate.py", "4;5", "validation table (counts, codons, callers)"),
    ("data/reads/variants/family/fragment_haplotype_windows.tsv.gz", "34_fragment_haplotypes.py", "4", "all fragment-combination windows"),
    ("data/reads/variants/family/structural/*", "35_structural.py", "4", "structural-check intermediate (block contigs vs assemblies)"),
    ("data/reads/variants/family/logs/37_headline_tables.md", "37_headline_tables.py", "4", "number tables behind variants_family_headlines.md"),
    ("data/reads/variants/family/published/*", "32_classify_sites.py / 33 / 34 (39_family_common.published_alignments)", "4", "published-sequence alignment intermediate"),
    ("data/reads/variants/family/*", "32_classify_sites.py", "4", "family-site classification intermediate (models, baselines, caches)"),
    ("data/reads/depth/*/spikein/*", "14_validation_spikein.sh", "5", "spike-in re-mapping output"),
    ("data/reads/depth/*/*.depth.npy", "11_depth.sh", "3", "per-base depth array (uint32, concatenated coordinates)"),
    ("data/reads/depth/*/*mosdepth*", "11_depth.sh", "3", "mosdepth summary / distribution"),
    ("data/reads/depth/*/target_depth_all.tsv.gz", "12_copy_number.py", "3", "per-target depth table incl. 1-kb windows"),
    ("data/reads/depth/*/family_contigs_perbase.tsv.gz", "12_copy_number.py", "3", "per-base depth on family / oncA-like contigs"),
    ("data/reads/depth/*/gene_ratios.tsv.gz", "13_genomewide_scan.py", "3", "CDS depth ratio of all WBPS genes"),
    ("data/reads/depth/*", "12_copy_number.py", "3", "per-library depth product"),
    ("data/reads/targets/spikein/*", "14_validation_pairs.py", "5", "spike-in pairs, regions, masked reference + index"),
    ("data/reads/targets/sim_mappability/*", "15_sim_mappability.py", "3;5", "simulated-read mappability output"),
    ("data/reads/targets/*", "10_targets.py", "3", "targets / mappability / repeat-mask / controls product"),
    ("workflow/12_reads/README.md", "hand-written (agent F)", "6", "entry-point README of workflow/12_reads"),
    ("workflow/12_reads/README_mapping.md", "hand-written (agent A)", "1;2;6", "mapping / provenance methods"),
    ("workflow/12_reads/README_variants_genomewide.md", "hand-written (agent C1)", "4;6", "genome-wide variant methods"),
    ("workflow/12_reads/README_variants_family.md", "hand-written (agent C2)", "4;6", "family-locus variant methods"),
    ("workflow/12_reads/README_depth.md", "hand-written (agent B/B2)", "3;6", "copy-number methods"),
    ("workflow/12_reads/AUDIT_rerun.md", "hand-written (agent F)", "6", "re-runnability audit"),
    ("workflow/12_reads/environment.yml", "hand-written (agent A; pinned to the solve)", "6", "conda environment spec (pinned)"),
    ("workflow/12_reads/environment*", "00_env.sh", "6", "conda environment lock (export / explicit with md5)"),
    ("workflow/12_reads/env_spec_unpinned.yml", "hand-written (agent A)", "6", "unpinned environment spec"),
    ("workflow/12_reads/_env.*", "source (agent G)", "6", "location of the conda env (ADHESOME_READS_BIN)"),
    ("workflow/12_reads/*", "source", "6", "pipeline script"),
    ("manifests/reads_runs.tsv", "07_runs_manifest.py", "1;6", "download / extraction / deletion manifest per run"),
    ("manifests/reads_tool_versions.tsv", "00_env.sh", "6", "tool versions (package and tool-reported)"),
    ("manifests/reads_aux_sequences.tsv", "08_fetch_aux_sequences.sh --manifest", "1;6", "accessions, efetch URLs and md5 of the auxiliary sequences"),
    ("manifests/reads_family_bams.tsv", "30_family_bams.py", "6", "family BAM manifest"),
    ("manifests/reads_depth_outputs.tsv", "17_manifest.sh", "6", "md5 manifest of the depth outputs"),
    ("manifests/reads_variants_genomewide_outputs.tsv", "27_manifest.sh", "6", "md5 manifest of the genome-wide variant outputs"),
    ("manifests/reads_variants_family_outputs.tsv", "38_manifest.sh", "6", "md5 manifest of the family-locus variant outputs"),
]
SKIP_DIRS = {"data/reads/tmp", "data/reads/sra", "data/reads/logs", "data/reads/variants/genomewide/logs",
             "data/reads/variants/mito/logs", "data/reads/variants/mito/fq", "data/reads/variants/family/logs",
             "workflow/12_reads/__pycache__"}
KEEP_IN_SKIPPED = {"data/reads/logs/deleted_files.tsv", "data/reads/logs/16_headline_tables.md",
                   "data/reads/variants/family/logs/37_headline_tables.md"}


def skip_file(rel):
    b = os.path.basename(rel)
    if rel in KEEP_IN_SKIPPED:
        return False
    if any(rel.startswith(d + "/") for d in SKIP_DIRS):
        return True
    if b.endswith((".done", ".skipped", ".ok", ".fifo", ".pyc")) or b in ("ENV_READY",):
        return True
    if rel.startswith("data/reads/") and b.endswith(".log"):
        return True
    if rel.endswith(".mmi") or fnmatch.fnmatch(rel, "data/reads/host/screen/SRR*"):
        return True
    return False


def candidates():
    out = []
    for top in ["results/read_based", "data/reads", "workflow/12_reads"]:
        for dp, dn, fn in os.walk(ROOT / top):
            dn.sort()
            for f in sorted(fn):
                rel = os.path.relpath(os.path.join(dp, f), ROOT)
                if not skip_file(rel) and os.path.isfile(ROOT / rel):
                    out.append(rel)
    out += sorted(os.path.relpath(p, ROOT) for p in (ROOT / "manifests").glob("reads_*.tsv")
                  if p.name != "reads_outputs.tsv")
    return out


def classify(rel):
    if rel.startswith("results/read_based/"):
        b = os.path.basename(rel)
        if b in RES:
            return RES[b]
        return ("UNKNOWN (not in the index rules)", "", "result file without an index rule")
    for pat, prod, dlv, desc in DATA:
        if fnmatch.fnmatch(rel, pat):
            return prod, dlv, desc
    return ("UNKNOWN", "", "")


def owner(rel, prod):
    if "agent B/B2" in prod and not any(fnmatch.fnmatch(rel, p) for p in B2_OWNED):
        return "agent B / B2", "may be regenerated by agent B2 - re-hash at the end"
    if any(fnmatch.fnmatch(rel, p) for p in B2_OWNED):
        return "agent B2", "regenerated by agent B2 - re-hash at the end"
    s = os.path.basename(rel) if rel.startswith("workflow/12_reads/") else (prod.split()[0] if prod else "")
    num = s[:2] if s[:2].isdigit() else ""
    if rel.startswith(("data/reads/depth/", "data/reads/targets/")) or (num and "10" <= num <= "19"):
        return "agent B / B2", "agent B2 is regenerating depth products - re-hash at the end"
    if "agent G" in prod or prod.startswith("08_fetch") or os.path.basename(rel) == "08_fetch_aux_sequences.sh":
        return "agent G", ""
    if (num and num <= "09") or "agent A" in prod or rel.startswith("workflow/12_reads/env"):
        return "agent A", ""
    if num in ("20", "21", "22", "23", "24", "25", "26", "27") or "agent C1" in prod:
        return "agent C1", ""
    if num in ("28", "29") or "agent F" in prod:
        return "agent F", ""
    if num and "30" <= num <= "39" or "agent C2" in prod:
        return "agent C2", ""
    return "", ""


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description="index of read-based outputs -> manifests/reads_outputs.tsv")
    ap.add_argument("--out", default=str(OUT_DEFAULT))
    ap.add_argument("--no-reuse", action="store_true", help="recompute every md5")
    ap.add_argument("--no-md5", action="store_true", help="listing only (md5 left empty; for testing the rules)")
    a = ap.parse_args()
    prev = {}
    if not a.no_reuse and Path(a.out).exists():
        p = pd.read_csv(a.out, sep="\t", dtype=str)
        prev = {r.path: r for r in p.itertuples()}
    rows = []
    for rel in candidates():
        st = os.stat(ROOT / rel)
        mod = dt.datetime.fromtimestamp(st.st_mtime).astimezone().isoformat(timespec="seconds")
        old = prev.get(rel)
        if old is not None and str(old.bytes) == str(st.st_size) and old.modified == mod and isinstance(old.md5, str):
            m, src = old.md5, "reused (bytes and mtime unchanged since previous run of this script)"
        elif a.no_md5:
            m, src = "", "not computed (--no-md5)"
        else:
            m, src = md5(ROOT / rel), f"computed {dt.date.today().isoformat()}"
        prod, dlv, desc = classify(rel)
        own, note = owner(rel, prod)
        rows.append(dict(path=rel, bytes=st.st_size, md5=m, md5_source=src, modified=mod, producing_script=prod,
                         description=desc, deliverable=dlv, owner=own, note=note))
    df = pd.DataFrame(rows)
    df.to_csv(a.out, sep="\t", index=False)
    unk = df[df.producing_script.str.startswith("UNKNOWN")]
    print(f"wrote {a.out}: {len(df)} files, {df.bytes.astype(int).sum() / 1e9:.1f} GB; {len(unk)} without rule",
          file=sys.stderr)
    for r in unk.itertuples():
        print("  no rule:", r.path, file=sys.stderr)


if __name__ == "__main__":
    main()
