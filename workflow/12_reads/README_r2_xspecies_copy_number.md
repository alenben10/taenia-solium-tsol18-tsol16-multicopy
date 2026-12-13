# Round 2, sub-team B2-copy-number: read-based copy number of the oncosphere-antigen family in T. multiceps, T. saginata and T. asiatica, and the T. saginata TSA18 forms

Referee items: S1-16 (assembly-free family dosage in comparators), S2-06 (named-type copy number; T. multiceps positive
control; TSA18 genotypes), S1-04 (TSA18 test of "copies, not alleles"), S1-17 (T. multiceps part).
Binding wording: `reviews/round2/triage/orchestrator_rulings.md`; rows S1-04, S1-16, S2-06 of `triage_final.tsv`.
Number-first results: `results/read_based/r2_xspecies_copy_number_headlines.md`.
All scripts derive the repository root from their own location; every compute command runs under `nice -n 10`;
at most 2 threads at a time (jellyfish 1 thread; minimap2 1 thread; bwa-mem2 1 thread). Nothing was installed.

## Versions
conda env `adhesome-reads` (resolved by `_env.sh` / `_env.py`, override `ADHESOME_READS_BIN`): jellyfish 2.3.1;
sra-tools 3.4.1 (fastq-dump); minimap2 2.31-r1302; bwa-mem2 2.2.1; samtools 1.24; Python 3.11 with pysam 0.24.1,
numpy 2.4.6, pandas 3.1.2, scipy 1.17.1, Biopython 1.88. curl (one GenBank record, see below).

## Commands in run order (repo root)
```bash
PY=$(conda info --base)/envs/adhesome-reads/bin/python     # or "$(conda info --base)/envs/adhesome-reads/bin/python"
# 0. one GenBank record not on disk (plain curl, user agent "curl", no e-mail, no tool name, no EDirect):
mkdir -p data/reads_xspecies/tsag/genbank
curl -sS -A "curl" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=X98577.1&rettype=gb&retmode=text" \
     -o data/reads_xspecies/tsag/genbank/X98577.1.gb                    # fetched 2026-12-12
nice -n 10 $PY workflow/12_reads/75_tsag_tsa18_forms.py records        # TSA18 records table + FASTA (seconds)
# 1. per species: targets + assembly counts (~1 min), read counts streamed from the .sra (10-21 min per run)
for SP in tmul tsag tasi; do
  nice -n 10 $PY workflow/12_reads/70_xsp_kmer_targets.py $SP
  bash workflow/12_reads/71_xsp_kmer_count.sh $SP
done
nice -n 10 $PY workflow/12_reads/72_xsp_kmer_copy_number.py tmul tsag tasi   # QC, nulls, calls (~2 min per species)
# 2. bait + whole-assembly mapping (pass 1 ~20 min, pass 2 ~5 min per run; bwa-mem2 index ~10 min; mapping 10-40 min)
for SP in tmul tsag tasi; do THREADS=1 bash workflow/12_reads/73_xsp_bait_map.sh $SP; done
nice -n 10 $PY workflow/12_reads/74_xsp_depth_named.py depth tmul tsag tasi
# 3. TSA18 forms, within-sample variants, T. multiceps arm-difference sites in Illumina reads
nice -n 10 $PY workflow/12_reads/75_tsag_tsa18_forms.py analyse
```
`79_xsp_cn_common.py` is the shared helper (paths, species/run table, canonical 25-mers, GFF3 CDS, deletion log);
`73` calls `74 regions` itself when `bait.fa` is missing. Scripts are re-runnable; existing counts / BAMs are reused.

## QC thresholds (fixed before any read count was looked at; also in the header of 72)
* Q1 streamed reads = 2 x spots and streamed bases = bases of `manifests/reads_xspecies_runs.tsv`.
* Q2 k-mer baseline >= 10.
* Q3 per-gene null (BUSCO genes with >= 100 assembly-unique CDS 25-mers; median ratio per gene): 2.5 % quantile >= 0.5
  and 97.5 % quantile <= 2.0.
* Q4 GC: least-squares fit of log2(window ratio) on GC over >= 500 random 2-kb windows; the fitted fold change between
  the 5 % and 95 % GC quantiles of the species' family-locus spans must lie in 0.67-1.5.
* A run failing any rule is reported and dropped from every call; a species without a usable run gets no statement.
* Calls: 'multi-copy' only if above the per-gene null 97.5 % in EVERY usable run of the species; 'fewer copies than
  assembled' only if below 2.5 % in every usable run; otherwise 'within null' or 'discordant between runs'.

## Estimators (72; also in its header)
g_k = read count of canonical 25-mer k (both mates, both strands) / baseline; c_k = count of k in the assembly.
* **baseline** = median read count of BUSCO-CDS 25-mers with c = 1 (compleasm metazoa_odb12 'Single' genes of that
  assembly; CDS from the WBPS19 GFF3). Its spread is the **null**: per-gene medians (2.5/5/50/95/97.5 %) and, as genome
  context, 500 random 2-kb windows with >= 90 % assembly-unique 25-mers.
* **ratio_unique** = median g over a target's assembly-unique 25-mers (reported when >= 100 exist).
* **ratio_per_asm_copy** = median over all the target's 25-mers of g_k / c_k = read copies per assembled copy. For a
  family of near-identical assembled copies the genome copies of each shared k-mer are shared equally among the assembled
  copies; = ratio_unique for a unique target. Assumes that the assembled copies are equally represented in the genome
  and that k-mers absent from the assembly (diverged unassembled copies) are not counted (they are invisible here).
* **copies_all_kmers** = median g over all 25-mers of a target = genome copies of sequence identical to the target at the
  25-mer level, whatever the assembly holds (used for the 18K unit: "copies of the unit per haploid genome").
  A copy diverged by d per bp shares a given 25-mer with probability (1-d)^25 (0.36 at 4 %), so copies more than a few
  per cent diverged are not counted by the median.
* **estimate** = ratio_unique if available, else ratio_per_asm_copy; **interval** = estimate / [null 97.5 %, null 2.5 %].
* **family dosage** ("sequence dosage relative to the assembly"; never a gene number): overlapping spans of one class
  are merged; dosage = sum(len_i x ratio_per_asm_copy_i) / sum(len_i); null = the same length-weighted mean with a random
  BUSCO gene ratio per interval (10,000 draws, seed 20261212), 2.5-97.5 %. With and without loci within 2 kb of a
  scaffold end (or flagged contig_edge in locus_membership_r1).
* **named type sum** = sum over the type's assembled loci of their estimates (gene-equivalents of read-based sequence);
  null = sum of as many random BUSCO gene ratios (10,000 draws).
* **spectrum**: fractions of baseline k-mers at g in [0.35, 0.65) and in the mirror bin [1.35, 1.65); the excess is the
  half-coverage signal of two haplotypes (heterozygosity or a pool); rough heterozygous-site rate = excess / 25.
* GC-corrected estimates (window median ratio at the target GC, 0.02 bins) are a sensitivity column only.
* Mapping (74): mean depth over the target / median of the 300 BUSCO genes' mean CDS depth, MAPQ >= 0 and >= 20,
  duplicates excluded; null = per-gene ratios.

## Bias of the baiting (73/74), stated
Reads are kept if either mate has a minimap2 `-x sr` hit to the bait (named loci +- 20 kb, 18K units/flanks +- 20 kb,
300 BUSCO genes +- 2 kb); target and baseline regions are baited by the same rule and measured only in their interior
(locus / CDS), so edge loss does not differ. Baited pairs are mapped to the whole assembly, so reads of paralogs elsewhere
in the assembly compete genome-wide. Reads of diverged copies that are NOT in the assembly and do not hit the bait are lost
in both methods (the k-mer method misses them too); reads of identical unassembled copies are captured by both.
Repeats inside the bait regions attract extra reads (bait = 8-9 % of spots for 1.5 % of the genome); they map
elsewhere and do not affect the target depth.

## Changes made after the first data were seen (stated, not hidden)
* 72: `estimate` uses ratio_unique only when >= 50 % of the target's 25-mers are assembly-unique (MIN_FRAC_UNIQUE).
  Added after the first T. multiceps run: in mostly multi-copy targets (tandem arrays) the few 'unique' 25-mers sit at
  assembly-specific, often erroneous, positions and can have zero reads (e.g. tmul:L049, 237 'unique' 25-mers, median 0).
  Both columns are always reported. The QC rules Q1-Q4 were not changed.
* 72: the half-coverage peak is searched on the integer count spectrum (the first version used 0.05-bins of g, which at a
  baseline of 13 have empty bins and gave a spurious 'peak'). Reported only; not a QC rule.
* 72: the named-type sum carries two single-copy ranges: independent loci (random BUSCO draws) and identical copies
  (n x the per-gene 2.5 / 97.5 % quantiles). For arrays of identical assembled copies (T. multiceps 18K) only the second
  is appropriate.
* 73: minimap2 appends /1 and /2 to the names of interleaved mates; the first T. multiceps bait run therefore extracted
  nothing. Fixed (suffix stripped); the empty outputs and the interrupted index were deleted and logged.

## Outputs and column dictionaries (results/read_based/)
**r2_xsp_kmer_qc.tsv** (one row per run): species, species_name, run, platform; reads_streamed / reads_expected
(2 x spots), bases_streamed / bases_expected, stream_seconds, Q1_reads_bases_match; baseline_kmer_count (median),
baseline_n_kmers, baseline_mean, baseline_sd, baseline_var_over_mean, baseline_frac_zero, Q2_baseline_ge10;
n_busco_genes, gene_null_q2_5 / q5 / q50 / q95 / q97_5 (per-gene median ratio), Q3_gene_null_within_0_5_2; n_windows,
window_null_q* (500 random 2-kb windows), window_frac_ge1_5, window_frac_le0_65; gc_log2_slope_per_0_1 (windows),
busco_gc_log2_slope_per_0_1, family_gc_q5 / q95, gc_fold_change_over_family_gc_range, Q4_gc_fold_0_67_1_5;
spectrum_frac_half ([0.35, 0.65) x baseline), spectrum_frac_mirror ([1.35, 1.65)), half_coverage_excess,
het_site_rate_rough (= excess / 25), half_peak_present (integer spectrum), spectrum_integer_counts_0_to_2x (number of
baseline k-mers with count 0, 1, 2, ... 2 x baseline); usable; qc_fail.

**r2_xsp_kmer_copy_number_loci.tsv** (species x run x target; targets = OAF / oncA-like loci (span and CDS), 18K unit
copies, J segments, spacer, flanks, mito, rDNA): species, run, run_usable, usable_runs, target_id, target_class,
feature (span / CDS / unit / segment / contig), named_type, locus, contig, strand, blocks (1-based), length, gc,
dist_to_contig_end, at_scaffold_end (< 2 kb or contig_edge), n_kmers, n_unique (c = 1), frac_unique, c_asm_median,
c_asm_max, baseline, ratio_unique (NA if < 100 unique), iqr_lo / iqr_hi (25 / 75 % of the unique k-mers' g: spread,
not an interval), ratio_per_asm_copy, copies_all_kmers, n_shared (k-mers with c >= 2), shared_read_copies_median,
shared_c_asm_median ("read copies vs assembled copies" for the shared k-mers), frac_kmers_zero_reads, estimate,
estimator, interval_lo / interval_hi, null_lo / null_hi (per-gene 2.5 / 97.5 %), estimate_gc_corrected, call_run
(above / below / within), call_species, note.

**r2_xsp_named_type_copy_number.tsv** (species x run x named type, plus 18K unit rows): measure, n_assembled_loci,
n_merged_intervals, estimate, null_lo / null_hi (single-copy range of the measure: independent loci for the sums,
interval of the estimate for the unit rows), null_lo_if_copies_correlated / null_hi_if_copies_correlated, per_locus
(locus estimate; * = at a scaffold end), n_above / n_below (loci outside the per-gene null in this run),
sequence_dosage_rel_assembly, c_asm_median, run_usable, statement (plain language).

**r2_xsp_family_dosage.tsv** (species x run x class x subset): n_loci, n_merged_intervals, assembled_bp,
sequence_dosage_rel_assembly, sequence_dosage_mean_based (mean of g/c per interval instead of median),
read_based_bp_equivalent, dosage_null_q2_5 / q97_5, frac_assembled_bp_at_ge1_5, n_loci_above_null_run,
n_loci_below_null_run, run_usable, tsol_reference_dosage (T. solium, family_dosage.tsv: mapping depth over the CDS union,
calibrated; a different estimator).

**r2_xsp_18K_unit_kmer_profile.tsv**: species, run, unit_target, unit_bin_start / end (100-bp bins of the reference
unit, unit coordinates of the T. multiceps reference unit), n_kmers, read_copies_median, c_asm_median,
frac_unique_in_asm.

**r2_fig_xsp_copy_number.tsv** (tidy figure data): species, run, panel (null_busco_gene: one value per BUSCO gene;
null_random_window: one per window; window_gc: value = window ratio, x = GC; target: value = estimate, x = length, with
target_class, named_type, feature, null_lo, null_hi, call), item, value, x.

**r2_xsp_named_type_depth.tsv** (74; species x run (each run and 'pooled') x MAPQ class x target): target_id,
target_class, feature, named_type, locus, contig, blocks, length, at_scaffold_end, mean_depth, baseline_mean_depth,
depth_ratio, null_lo / null_hi (per-gene 2.5 / 97.5 % of the 300 baited BUSCO genes), interval_lo / interval_hi, call,
note. Rows UNITEQ|... = 18K unit-equivalents = sum(ratio x length) / unit length over a set of unit copies (all unit-like
copies; T. multiceps also arm 1, arm 2, both arms); the note gives the assembly's unit-equivalents for the same copies.
**r2_xsp_depth_qc.tsv**: species, run, mapq_min, n_busco_genes, baseline_mean_depth, null_q2_5 / q5 / q50 / q95 /
q97_5; het_callable_sites (BUSCO CDS positions with >= 20 reads, MAPQ >= 20, base quality >= 20), het_like_sites
(minor base >= 3 reads and >= 20 %), het_like_per_kb, het_minor_fraction_median, het_minor_fraction_hist (bins 0.20-0.25 ...
0.50-0.55).

**r2_tsa18_genbank_records.tsv** (75 records): accession, organism, mol_type, isolate, clone, country, host, note,
definition, references, record_length, cds_location, protein_length, protein, protein_differences_to_groups
(differences / aligned residues to the first record of each identical-protein group), form_assignment, how_assigned.
**r2_tsag_tsa18_diagnostic_sites.tsv**: site_id, site_type, contig, pos (T. saginata assembly), assembly_base,
formA_base_genome / formB_base_genome (genome + strand), assembly_matches, AJ319900_pos, HQ318711_pos (record
coordinates), X95983_base_genome / X98577_base_genome (NA outside the 307-bp exon these mRNA records align over),
region (CDS / non-coding), coding_consequence (codon numbers in each record, codons, amino acids).
**r2_tsag_tsa18_read_support.tsv**: run, evidence (fragments at site / fragment-sites pooled / fragment haplotypes /
kmer), mapq_min, site_id, pos, region, coding_consequence, n_formA, n_formB, n_other_or_conflict, formB_fraction,
formB_ci95_lo / hi (exact binomial), note; k-mer rows: species, n_kmers, n_kmers_in_assembly, n_kmers_with_reads,
median_read_count, baseline, copies_per_haploid_genome, copies_interval_lo / hi, note (sorted counts, truncated).
**r2_xsp_18K_within_sample_variants.tsv**: species, run, locus, contig, pos (genome, or unit position for the pooled
T. multiceps arm-1 units), pos_type, ref_base, depth_fragments, major, major_n, minor, minor_n, minor_fraction,
minor_ci95_lo / hi, n_positions_tested; one SUMMARY row per locus and run (median fragments per position, number of
variant positions).
**r2_tmul_illumina_arm_differences.tsv**: the SNV arm-difference sites of data/reads_xspecies/unit_align/
arm_differences_sites.tsv with Illumina fragment counts at the arm-1 and arm-2 positions (MAPQ >= 0 and >= 20, base
quality >= 20; counts as base:n), arm1_allele, arm2_allele_genome.

Work files (data/reads_xspecies/<sp>/): kmer/{targets.tsv, kmers.tsv.gz, targets.fa, asm.counts, <RUN>.counts.gz,
<RUN>.stream_stats.tsv, <RUN>.per_target.tsv.gz}; bait/{bait_regions.bed, bait.fa, depth_targets.tsv,
depth_blocks.bed, <RUN>.ids, <RUN>.bait_stats.tsv}; bam/<RUN>.bam(.bai), .flagstat.txt, .markdup.txt;
tsag/genbank/{X98577.1.gb, X98577.1.retrieved_utc.txt, tsa18_records.fa}. Logs: data/reads_xspecies/logs/71_*, 73_*.
Deletions: data/reads_xspecies/logs/deleted_files.tsv.

## Run times and disk (2026-12-12, machine load ~30 on 24 cores)
71 (jellyfish, 1 thread): SRR3103080 1,466 s; SRR2890401 819 s; SRR2890402 714 s; SRR2890209 672 s; SRR2890205 692 s.
73: bait pass 1 3-17 min per run; pass 2 2-4 min; bwa-mem2 index ~1 min; mapping (1 thread) 55 min for SRR3103080
(2.48 M baited 250-bp reads), 4-5 min per T. saginata / T. asiatica run (1.7-2.2 M reads). Spots baited: SRR3103080
1,240,439 of 26,567,434; SRR2890401 1,096,900; SRR2890402 1,053,410; SRR2890209 833,932; SRR2890205 880,669.
Kept: data/reads_xspecies/{tmul,tsag,tasi} 1.9 GB in total (BAMs 153-346 MB each, k-mer dumps, targets). Peak extra
disk < 3 GB (bwa-mem2 index 0.9-1.3 GB + baited FASTQ, deleted after mapping). The .sra files were not touched.
