# Round 2: variant counts in all material, GenBank record types, joint copy-number likelihood, arm splits (workflow/12_reads, scripts 50-52 + extensions of 41, 42, 44; sub-team B1-copy-number)

Answers referee points S2-01, S1-04 (variant counts in all material; wording), S2-02 (what the GenBank records say),
S1-02 / S3-13 (one joint likelihood instead of the intersection of per-library sets) following
`reviews/round2/triage/orchestrator_rulings.md` (rulings 4 and 5) and rows S1-02, S1-04, S2-01, S2-02, S3-13 of
`reviews/round2/triage/triage_final.tsv`. Numbers and the sentences they support: `results/read_based/r2_copy_number_headlines.md`.
Builds on the locus work of `README_r2_locus.md` (scripts 40-45, 49). Nothing is typed in by hand: every number in the
outputs is computed by these scripts from files on disk. No p-values, q-values or z-scores anywhere; probabilities of an
observation under a stated copy model and likelihood differences only.

## Commands, in run order (repo root)
```bash
PY="${ADHESOME_READS_BIN:-$(conda info --base)/envs/adhesome-reads/bin}/python"
# 1. variant counts in nine libraries, Zambia characterisation, summaries, corrected published_variant_read_support.tsv
#    (~2 min; stages: counts | zambia | summary | supersede | all)
nice -n 10 $PY workflow/12_reads/50_variant_counts_all_material.py all
# 2. GenBank record types (seconds; needs stage 'counts' of 50 for the site list; minimap2 re-alignment of the records)
nice -n 10 $PY workflow/12_reads/51_genbank_record_types.py
# 3. k-mers of the TSO45-type loci (extension of 41; separate jellyfish pass, ~15 min per Illumina library, 1 thread + zcat)
nice -n 10 $PY workflow/12_reads/41_junction_kmers.py extra            # [--runs SRR646564 SRR524725 SRR650708] [--force]
# 4. joint likelihood (stages inputs | tau | rho | fit | all; ~10 min, one thread, ~4.5 GB RAM)
nice -n 10 $PY workflow/12_reads/52_joint_copy_number.py all
# 5. arrangement models with explicit arm splits and the mate-pair same-strand pair geometry (~2 min), then the figure data
nice -n 10 $PY workflow/12_reads/42_tsol18_arrangement_models.py
nice -n 10 $PY workflow/12_reads/44_fig_tsol18_locus_data.py
```
Prerequisites (round-1 / B1-locus outputs, read-only): the module BAMs, depth arrays and tables listed below; 40 and 41
(main dumps) of `README_r2_locus.md` for the HT census and k-mer dumps.

## Environment and determinism
conda env `adhesome-reads`: Python 3.11.18, pysam 0.24.1, numpy 2.4.6, scipy 1.17.1, pandas 3.1.2, biopython 1.88,
jellyfish 2.3.1, minimap2 2.31-r1302, samtools 1.24. Located by `_env.py` (override `ADHESOME_READS_BIN`). Every
command under `nice -n 10`, one thread (jellyfish `-t 1` + one `zcat`). Random draws: 50 stage zambia picks six
single-copy BUSCO genes with `numpy.random.default_rng(20261212)`; 52 uses the module Sampler's generator
(`12_copy_number.RNG`, seed 20261211) in a fixed order; 42 uses no random numbers (400 evenly spaced BUSCO points).

## Inputs (read-only)
* `data/reads/bam/<RUN>.bam` - bwa-mem2 2.2.1 to `data/reads/ref/tsol_wbps_mt.fa`, samtools markdup flags, no MAPQ filter.
* `data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam` - HISAT2 2.2.1 egg RNA-seq (no duplicate marking; read
  names carry `/1` `/2`, stripped here).
* `data/rnaseq/egg_calibration/gdna/SRR14668031.tsol_wbps.bam` - the Zambian genomic run (first 100 nt) aligned with
  HISAT2 exactly like the egg libraries (workflow/06_expression/11): used only to count spliced fragments.
* `data/reads/depth/<RUN>/q0.depth.npy`, `target_depth_all.tsv.gz`; `data/reads/targets/genome_offsets.tsv`.
* `results/read_based/`: `published_variant_read_support.tsv` (round-1 site list), `tsol16AB_distinguishing_positions.tsv`,
  `named_antigen_site_matrix.tsv`, `targets.tsv`, `sample_baselines.tsv`, `gc_bias_curves.tsv`, `variants_family_loci.tsv`,
  `rdna_units.tsv`, `r2_tsol18_junction_census.tsv`, `r2_gc_diagnostic_summary.tsv`, `r2_tsol18_kmer_window_profile.tsv`.
* `results/antigen_family/family_loci.tsv`; `results/expression/egg_replicated_spliced_genes.tsv`;
  `data/antigen_family/refseqs/published_nuccore.gb` (93 GenBank records, on disk; no network).
* `data/reads/r2_locus/kmers/` (41 dumps), `data/reads/r2_locus/busco_control_points.tsv`.

## 50_variant_counts_all_material.py
**Sites** (`data/reads/r2_copy_number/sites.tsv`, built from the round-1 table, primary alignments only): (a) H69Y
contig_01408:2240 C/T; (b) TSOL16 A/B differences contig_02541:4602 (T37M), 4604 (Y38H), 4615 (third, synonymous
TSOL16B difference); (c) every difference of a published TSO45-1A/2A/3A/5A/4B record (AF267115-AF267119, AF267123,
AF267124, AY379478/9) at a TSO45-type locus (L011, L014, L047, L119, O185): 55 sites incl. 4 insertions and 3
deletions; (d) every other difference of a published T. solium record at TSOL18 / TSOL16 (HQ318713 at 1841;
AY147843 TSOL16A gene at 2914, 4246, 4322, 6034, 6422, 6484-del). Amino-acid labels from `named_antigen_site_matrix.tsv`,
else computed on the curated CDS model.
**Fragment rule**: all primary records of one read name = one fragment (secondary, supplementary, QC-fail, unmapped
ignored). Per record the state at the site: base + base quality, `del` (CIGAR D), nothing (CIGAR N or not covering).
Indel sites: a deletion / insertion within +-5 bp of the published indel position (as `33_summaries.py`), the read must
span the +-5-bp window. Filters: base quality >= 20 or >= 0 (indel states pass), MAPQ >= 0 or >= 20 (per record);
duplicates excluded / included. Mates that both pass and disagree: the fragment is dropped and counted as
`n_discordant_pairs`. Duplicates: DNA BAMs - samtools markdup flag on any record; RNA BAMs (not marked) - position-based,
computed here (same contig, leftmost start, |TLEN|, strand of the leftmost mate; single records start/end + strand;
alphabetically first read name kept). RNA fragments are `spliced` when any of their primary records within +-1.5 kb of
the sites has a CIGAR N (certainly RNA); `unspliced` fragments cannot be assigned (RNA or genomic DNA).
**Default filter** (summary, figure, 52): base quality >= 20, MAPQ >= 0, duplicates excluded, all fragments.
Fraction = alt / (ref + alt); exact Clopper-Pearson 95 % interval. For 0 alt fragments:
`prob_0alt_if_1_copy_in_4_binomial` = 0.75^n and `..._in_5_` = 0.8^n - the probability of the observation under that
stated copy model, not a test.
**Zambia characterisation** (stage zambia): per library (SRR14668031 bwa and HISAT2, SRR646564 as the genomic
reference, the two egg libraries) and region (TSOL18 unit CDS exons / introns / non-genic unit / unit end 4611-5363 /
flank; TSOL16 CDS / introns / rest; Tso31 L012; all 678 single-copy BUSCO genes, CDS and introns; six random BUSCO genes;
the two genes with most unique spliced egg fragments outside TSOL18/TSOL16; the rDNA unit scaffold_02185;
mitochondrion NC_004022.1, or the mtDNA-like contig_02247 in the HISAT2 index that lacks NC_004022.1): fragments,
duplicate rates (markdup flag; position-based), mean depth (aligned bases in the region / length), ratio to the
library's own BUSCO-CDS depth, distinct 5' start positions per read, largest number of reads at one start, read-1
forward fraction, median insert, fraction soft-clipped >= 15 nt, mismatches per 100 aligned bases (NM), spliced
fragments (HISAT2 BAMs). Derived rows (`row_type = summary`) give exon/intron depth ratio, unit-end/unit-body ratio,
the unit/flank step in 100-bp bins, rDNA and mitochondrion relative depth.
**Superseding `published_variant_read_support.tsv`** (stage supersede; what was done): the round-1 file is copied to
`results/read_based/superseded_round1/published_variant_read_support.round1.tsv` (once), then rewritten under the same
name with (i) 14 new columns `SRR1466803{2,3}_{q0,q20}_{ref,pub,depth}` and `_af_pub` (same counting rule as
`33_summaries.base_counts` / `indel_near_counts`: fragment level, best-quality observation, base quality >= 20,
duplicates excluded - position-based here; CIGAR N = not covering), (ii) `read_verdict` reworded (the round-1 rule
used three Illumina libraries of two genotypes but said "all Illumina runs"; the new text names them and lists the other
material as seen / not seen / < 8 fragments), (iii) the round-1 text in `read_verdict_round1`, (iv) `r2_note`. All
other columns and all rows are unchanged (checked: identical to the round-1 copy). The change is registered in
`r2_superseded_files.tsv`.

## 51_genbank_record_types.py
Every T. solium record whose definition / product names TSOL18 (HP6, "18 kDa oncosphere antigen", "vaccine antigen"),
TSOL16, TSO45 (incl. TSO45W), Tso31 or Tso22, plus any other T. solium record whose primary alignment lies on the
named-antigen contigs (55 records). Columns copied from the record (source qualifiers, CDS notes, comment, references).
`derived_class` from the record's own qualifiers only: `PCR product` (/PCR_primers or 'PCR_primers' in a /note);
`cDNA clone` (mol_type mRNA + /clone or /clone_lib or 'clone' in the definition); `genomic clone` (same for genomic
DNA); otherwise `cDNA (cloning/PCR not stated in the record)` / `genomic DNA (cloning/PCR not stated in the record)`.
`class_evidence` = the exact qualifier text. Paper titles are listed but never used for the class. Variant states at
the diagnostic sites from a fresh minimap2 alignment of the records (`39_family_common.published_alignments`, asm20 for
genomic, splice for mRNA; primary alignments; scratch `data/reads/r2_copy_number/published/`).

## 41_junction_kmers.py, step `extra` (extension)
25-mers of the CDS unions of L119, O185, O186, L011, L014, L047 (`targets.tsv`), counted in a separate jellyfish pass
(`--if extra_targets.fa`, same options) so that the main dumps and outputs are untouched. Copies = median count over ALL
25-mers of the CDS union / the run's BUSCO baseline from the main dumps (a k-mer count is the number of copies
genome-wide, which is what a multi-mapping group needs); the median over assembly-unique 25-mers is also given.

## 52_joint_copy_number.py: data, model, tau, rho
*Targets*: TSOL18 unit BODY contig_01408:1-4609 and CDS span 1843-2986 (not the whole 1-5363 unit, which the two partial
unit ends inflate); TSOL16 contig_02541 and its CDS span 3245-5749; TSO45-type L119 + O185 + O186 (one multi-mapping
group, mmg90_04; copy-equivalents of the L119 CDS = sum of members' ratio x length / L119 CDS length), L011, L014, L047
(CDS unions); Tso31 L012 (single-copy control); TSOL18 flank 5365-18098 (~2-copy control).
*Per library l* (five interpretable libraries; SRR644531 listed only): depth y_l = log2 GC-corrected ratio (module
arrays, baseline_all, LOWESS curve - window scale for regions, exon scale for CDS unions; identical arithmetic to
`16_cross_library.region_ratio`), sigma_l = (log2 q97.5 - log2 q2.5)/3.92 of 300 single-copy units of the same length and
GC (module Sampler: genomic space for regions, BUSCO-CDS space for CDS unions). k-mers (three Illumina libraries):
y_l = log2(median count of the target's assembly-unique 25-mers / BUSCO k-mer baseline), sigma_l from BUSCO genes with
>= 200 unique 25-mers. GA IIx GC-adjusted value (TSOL18 targets): y - (a + c x GC_target) with the flank-window
regression of 43, variance + s_r^2. Alleles: default-filter fragment counts of 50 (Y69 / H69 at 2240; B-type / A-type at
4602). HT: split-read templates, single-copy expectation and NB shape from `r2_tsol18_junction_census.tsv`.
*Model*: y_l = log2 N + b_l + e_l, e_l ~ N(0, sigma_l^2), b_l ~ N(0, tau^2) integrated out (y_l ~ N(log2 N, sigma_l^2 +
tau^2)); k_l ~ BetaBinomial(n_l, j_g / N, rho), j_g = 1..N-1 per genotype group (Peru genotype 1 = two libraries, one
N and one j; GA IIx genotype, Mexico reference genotype, GS20 pool each their own j), j profiled; HT: n_l ~ NegBin(mean
N E_l 2^{b_l}, shape k_l) with the same b_l as that library's depth ratio (Gauss-Hermite, 40 nodes). Depth and k-mer
ratios of the same library are never combined (same reads): separate variants. Integer N = 1..12; continuous N on a
0.01 grid 1-15. Supported set = N within 1.92 log-likelihood units of the maximum; 95 % posterior set under a flat prior
on N (j profiled; a j-marginal weight with a uniform prior on j is also given). Genotype-specific N: one N per genotype
group (GA IIx genotype, Mexico reference genotype, Peru genotype 1, GS20 pool) vs one common N; the difference of
maximised log-likelihoods is reported (descriptive; no test).
*tau* (stage tau; `r2_copy_number_tau.tsv`): GC-corrected ratios of genome 1-kb windows (frac_N 0, mappability >= 0.9
for 74- and 100-nt reads, antigen contigs excluded) and of 5-kb blocks (mean of 5 consecutive windows), selected by the
median ratio over the five libraries (3-7 primary; 2-10, 4-6, 1.5-2.5, 0.8-1.25 for comparison), and WBPS gene CDS unions
(>= 300 bp). tau_total = sqrt(mean between-library variance of log2 ratio); tau_excess = sqrt(tau_total^2 - mean
within-library null variance at that scale) (the null part is already in sigma_l); library offsets (mean deviation of each
library in collapsed sequence) are reported. PRIMARY: tau_excess at the target's scale (1 kb if the target is < 2.5 kb,
else 5 kb), selection 3-7. Also fitted: tau_total, 0.31 (referees), 0, and tau profiled jointly with N.
*rho* (stage rho; `r2_copy_number_rho.tsv`): SNVs of `variants_family_loci.tsv` with >= 20 fragments in both Peru
genotype 1 libraries and pooled minor fraction 0.1-0.9 (TSOL18/TSOL16 contigs excluded). Method of moments on the
between-library difference of fractions, E(f1 - f2)^2 = p(1-p)[(1+(n1-1)rho)/n1 + (1+(n2-1)rho)/n2], used in the model;
the grid profile MLE with one free p per site (biased towards 0 with two libraries) is given beside it.

## 42 / 44 extension: arm splits and same-strand mate pairs
See the 42 docstring. New model rows `M4s_N{N}_a{a}_b{b}` (both arms hold >= 1 complete unit) and `M5_N{N}_a{a}_b{b}`
(one arm holds none: inverted partial unit end directly followed by the inverted flank), N = 3-7, every split; new
columns `arm_a`, `arm_b`, `pred_SS_*` (predicted same-strand mate-pair copies per class, incl. a chimera background)
and `pred_SS_*_geometry` (geometry only). Fit rows with evidence `read_pairs (same-strand, mate-pair geometry)` and a
`SUMMARY_MP_PAIRS` row per model (library SRR650708). 44 labels the M4s / M5 rows of the schematic from these verdicts.

## Outputs and column dictionaries (results/read_based/)
**r2_variant_counts_all_material.tsv** (tidy; site x library x filter x fragment class): site_id (contig:pos:alt);
site_class (a_H69Y, b_TSOL16B, c_TSO45, d_other_published); site_label; antigen; locus; contig; pos; ref; alt (published
base; '+SEQ' insertion, '-' deletion); diff_type (SNV / insertion / deletion); aa_change; in_cds; library;
library_label; platform; origin (DNA / RNA-seq library that is mostly genomic DNA / DNA with a note); genotype_group;
min_base_quality; min_mapq; duplicates (excluded / included); fragment_class (all; spliced / unspliced for the RNA
libraries); n_ref; n_alt; n_other_base; n_deletion (SNV sites: fragments with a deletion at the base); n_discordant_pairs;
total_ref_alt; alt_fraction; alt_fraction_lo95 / _hi95 (Clopper-Pearson); prob_0alt_if_1_copy_in_4_binomial;
prob_0alt_if_1_copy_in_5_binomial (only when n_alt = 0); duplicate_rule; published_records_with_alt.
**r2_variant_haplotypes_all_material.tsv**: linked_sites; contig; positions; alt_bases; library; library_label;
genotype_group; origin; min_base_quality; min_mapq; duplicates; haplotype (ref/alt/del/other per site, in position order);
n_fragments; n_fragments_informative_all_sites.
**r2_variant_counts_summary.tsv** (default filter; one row per site x library, plus pooled rows): the count columns above;
filter; spliced_alt / spliced_total / unspliced_alt / unspliced_total (RNA libraries); alt_noBQ / total_noBQ (no
base-quality filter); alt_mapq20 / total_mapq20; alt_dupincl / total_dupincl; row_type (library / pooled); pool_note;
statement (plain language, consistent with ruling 5).
**r2_fig_variant_fractions.tsv**: site; site_label; site_class; library; library_name; genotype; origin; alt; total;
fraction; lo; hi; fragment_class (all / spliced (certainly RNA)); filter.
**r2_zambia_library_characterisation.tsv**: library; aligner; library_label; region_id; region_category; region_note;
region_bp; n_records; n_records_nodup; n_fragments_nodup; dup_rate_markdup_flag; dup_rate_position_based;
mean_depth_nodup; mean_depth_incl_dup; distinct_starts_per_record; max_records_one_start; frac_read1_forward;
median_insert; frac_softclip15; mismatch_per_100_aligned; n_fragments_spliced; frac_fragments_spliced;
ratio_to_busco_cds_depth; ratio_to_busco_intron_depth; ratio_to_module_busco_baseline; row_type / summary_value /
summary_note (derived rows).
**r2_zambia_depth_bins_100bp.tsv**: library; library_label; contig; bin_start1; bin_end; region; mean_depth_nodup;
mean_depth_incl_dup; busco_cds_depth; ratio_to_busco_cds.
**r2_genbank_record_types.tsv**: accession; definition; mol_type; product; gene; seq_length; clone; clone_lib; isolate;
strain; country; host; tissue_type; dev_stage; PCR_primers; source_note; other_source_qualifiers; cds_note; comment;
publication_titles; publication_journals; pmids; direct_submission; derived_class; class_evidence; class_rule;
aligned_contig; aligned_span; aligned_identity; aligned_locus; H69Y_contig_01408_2240; TSOL16_4602_T37M;
TSOL16_4604_Y38H; TSOL16_4615_syn; TSO45_L119_652_E91K; TSO45_L119_1046_E20K (base: meaning, or 'not covered');
diagnostic_site_states (pos:base=ALT/=ref for every covered site of 50); n_diagnostic_sites_alt; n_diagnostic_sites_covered.
**r2_copy_number_kmer_extra.tsv**: library; platform; busco_kmer_baseline; feature (CDS|locus); contig; n_kmers;
n_kmers_unique_in_assembly; frac_kmers_multicopy_in_assembly; median_count_all; copies_all_kmers; copies_iqr_lo / _hi;
copies_unique_kmers; kmer_usable.
**r2_copy_number_inputs.tsv** (tidy per-library inputs; the figure plots depth and k-mer estimates side by side):
target; library; genotype_group; method (depth (GC-corrected, all alignments) / depth (member, GC-corrected) / depth, GA
IIx GC-adjusted / k-mer (mapping-free) / k-mer, GA IIx GC-adjusted / allele counts / HT junction split-read templates);
member; ratio (copies per haploid genome; allele rows: minor fraction; HT rows: census copies); log2_ratio; null_sd_log2
(sigma_l); null_lo / null_hi (2.5 / 97.5 % of the single-copy null; HT rows: the census NB interval); n_minor / n_total
(allele rows); n_ht / sc_expect / nb_shape (HT rows); used_in_model; note; source; ratio_raw; gc; length; null_n;
null_gc_tol; null_robust_sd_log2; n_kmers; kmer_baseline.
**r2_copy_number_tau.tsv**: scale (1kb / 5kb / gene_CDS); selection; n_units; tau_total; tau_median_sd; tau_robust;
mean_within_library_null_var; tau_excess; tau_after_removing_library_offsets; offset_log2_<RUN>.
**r2_copy_number_rho.tsv**: rho (grid); loglik_profile_sites; delta_to_max; n_sites; rho_method_of_moments;
rho_profile_mle_grid; rho_used; note.
**r2_copy_number_joint_likelihood.tsv**: target; variant; tau_mode; tau; rho; N (1-12); best_j (per genotype group);
loglik; delta_to_max; relative_likelihood; posterior_weight_flatN (j profiled); posterior_weight_flatN_j_marginal;
within_1p92.
**r2_copy_number_supported_sets.tsv**: target; target_label; variant; tau_mode; tau; tau_scale; rho; libraries_used;
n_libraries; N_max_likelihood; supported_set_within_1p92; posterior_95_set_flatN; posterior_weight_of_best;
continuous_N_ml; continuous_N_lo95; continuous_N_hi95; best_composition_minor_copies; loglik_N4_minus_N5; expected;
statement; primary (the two pre-declared primary variants at the primary tau).
**r2_copy_number_genotype_N.tsv**: target; variant; tau_mode; tau; genotype_group; libraries; N_max_likelihood;
supported_set_within_1p92; posterior_95_set_flatN; best_j; common_N_supported_set; common_N_max; loglik_common_N;
loglik_N_free_per_genotype; loglik_difference_free_minus_common; extra_parameters; note.
**r2_tsol18_arrangement_models.tsv / _fit.tsv / r2_fig_tsol18_models_schematic.tsv**: as in README_r2_locus.md, plus
the columns and rows listed under "42 / 44 extension".
**r2_superseded_files.tsv**: rows added for `published_variant_read_support.tsv` (verdict wording, egg columns),
`af_depth_compatibility.tsv` (compatible-N columns) and the key `readcn_tsol18_unit_compatible_N_all_libraries`.
Scratch: `data/reads/r2_copy_number/` (sites.tsv, published/ alignments, null_sd_windows.tsv, logs);
`data/reads/r2_locus/kmers/extra_targets.*`, `*_x.extra.counts`, `asm_x.extra.counts`.
