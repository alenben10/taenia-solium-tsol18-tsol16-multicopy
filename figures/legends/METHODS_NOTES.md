# Facts taken out of the figure legends that the Methods must carry (WP-LEGENDS, 2026-12-13)

Not a legend fragment (`build_legends.py` skips this file). One block per figure key; each line is a fact a reader of the
figure may need and that now lives only in the Methods (or in the table the legend cites). Values in brackets are those
of the current inputs; the Methods cite them by key.

## design (Fig 1)
- How single-copy depth is measured (mean depth over coding sequence of single-copy BUSCO genes; aligner, filters) and why
  Peruvian genotype 2 and the Zambian runs are not used for depth.
- The haplotig-inflation check of the *T. hydatigena* assembly (rule fixed before the counts; BUSCO duplicated share,
  flanked duplicated OAF loci, dosage, half-depth loci).
- How the positional layer was assessed and why the *M. corti* intervals are "not assessed" (anchors at contig ends).
- Accessions and checksums of every run: Table S1 (`ts_data_sources`).

## locus (Fig 2)
- Depth: GC-corrected ratio to single-copy depth in 200-bp windows; mapping and duplicate filters; mappability.
- Unit and flank defined from reads (unit 1–5,363 of contig_01408); probes and aligner used to place unit/flank hits in the
  four assemblies (minimap2 rows of the cross-species unit table).
- Junction census: split reads, clip clusters and read pairs; normalisation to the single-copy junction expectation measured
  at about 3,000 BUSCO points per library; negative-binomial interval with over-dispersion; clip clusters judged noise.
- Arrangement models: the seven model families, 3–7 units and all arm splits, with predicted against observed observables
  (50/52 observables in the Peruvian paired-end library, 53/54 in the 454 Titanium library).

## unit_species (Fig 3)
- Aligners (two) for the cross-species unit and flank search; how windows of one assembly were merged into a row.
- Identity: median over full-length alignments of the *T. solium* unit to read-supported *T. multiceps* units (0.881).
- PacBio read placement, mapping-quality filter (≥ 20; counts at any quality in Table S4), typing of reads to the J
  sequences by their distinguishing bases, 25-mer copies of each J sequence in the short-read run.

## copy_number (Fig 4)
- Joint likelihood across five libraries with a library random effect (tau 0.34 log2 units), beta-binomial Y69 fraction,
  target = unit body 1–4,609; supported set and 95% interval definitions; the 14 estimator variants.
- 25-mer copy-number estimator and its GC check (GA IIx 25-mers fail it); single-copy controls (genes and windows).
- Variant counting rule in full: base quality ≥ 20, duplicates excluded, fragment counting, exact (Clopper–Pearson) 95%
  interval; probability of zero under 1-in-4/1-in-5; the 20-read display rule.
- Heterozygous-looking sites: caller, QUAL ≥ 30, read fraction 0.2–0.8 on both strands, window depth classes,
  mappability filter; GenomeScope2 heterozygosity of the complete Peruvian run.
- The Zambian genomic run's TSOL18 unit at 29 times single-copy depth (unexplained) and what its count can show.
- TSA18 forms: 56 diagnostic sites, mapping and form-specific 25-mers, interpretation rule written before the counts.
- Cross-species: per-run QC and single-copy null rules fixed in advance; baited reads placed genome-wide for mapping.

## family (Fig 5)
- Family rule (floor 32 bits, margin 10 bits; bit scores of units against prototypes); named-type rule; genus rule.
- Recall simulation (divergence grid, rate bases, species-pair cluster bootstrap) and the held-out specificity sets
  (leave-one-species-out pooled over 5 runs; never-used outgroup gene sets; non-taeniid cestode gene sets).
- Genome-wide translated search and its validation (Table S12); OAF dosage estimator (25-mers over locus span).
- Synteny: anchor genes, orthogroups, interval bracketing, evidence classes.

## gene_models (Fig 6)
- Junction calling on RNA-seq (aligner, unique fragments), library depth (egg libraries full depth; others first 10 million
  pairs), the support rule (≥ 2 unique spliced fragments in one library), EST evidence not counted in the score.
- Model selection (curated where curated), GenBank model alignment, the 56-bp transcript block and cross-contig evidence.
- Evidence classes (within-contig class) and the fragment flags of the final membership.

## stage_tsol (Fig 7)
- Counting on the selected models: coding introns and 3′-UTR introns counted separately; one count per fragment and gene
  (a fragment spanning both coding introns counted once; panel A 1,200/2,334 against per-intron sums in C).
- Normalisation of C: unique spliced fragments per million mapped fragments of each library, mean over libraries.
- Egg evidence classes and the chosen k (Fig S21); intergenic null.

## stage_taeniids (Fig 8) and s_comparator_oaf_genes / s_comparator_onca_genes (Figs S24, S25)
- TPM quantification of the comparator libraries; library exclusion (E. multilocularis 4-week in-vivo run) and the
  low-mapping-rate rule; the split/disrupted model flag (checked in all three species).

## s_contigs, s_depth_other_loci (Figs S1, S2)
- Locus placement by unit/locus probes in assemblies without gene models; window sizes 200 bp (Illumina) and 500 bp (454);
  GC of the 1-kb context of each window; deletion length 4,582 bp from read depth (integrated key still 4,585: handover).

## s_library_gc (Fig S3)
- GC-bias fit (genome-wide 1-kb windows; loess or spline as used), fitted GC range per library; 500-bp diagnostic windows
  of contig_01408; reproducibility classes, minimum coding length 300 bp, the minimum class size for a summary.

## s_longread (Fig S4)
- Selection of the 30 molecules and of one read per array-end class; in-silico digest with 40 common six-base cutters.

## s_copy_number_named_oaf, s_copy_number_onca, s_family_dosage (Figs S5–S7)
- Locus coordinates (coding-sequence union), the technical interval that defines "discordant", the 25-mer GC check,
  orthogroup size classes (≥ 10 *T. solium* members), the median over three Illumina libraries.

## s_genome_collapse (Fig S8)
- 21-mer counting of the complete Peruvian run, trough/peak rules for the model-free size, GenomeScope2 ploidy 1 and 2,
  why the GA IIx and the 11× mate-pair subsample give no usable fit; exclusive annotation classes of collapsed sequence.

## s_read_variants (Fig S9)
- Genotype-diagnostic sites (homozygous in the Illumina libraries), the 55 published TSO45-type sites and their records.

## s_xsp_copy_number (Fig S10)
- Per-run single-copy null (2.5–97.5% of single-copy genes) and the scaling of 25-mer intervals; mapping interval.

## s_boundary, s_boundary_grid, s_embedding, s_structure, s_stable_groups, s_recall (Figs S11–S16)
- Single-linkage join levels from the per-unit table; exact range 20–55 bits; the oncA-like series on the 5-bit grid.
- t-SNE parameters (perplexity, seed) of the embedding.
- Structure prediction: models, TM-score against reference sets (mean of the five highest), thresholds fixed before
  prediction, pLDDT confidence threshold, calibration sets.
- Tree runs (7 alignment/tree runs), SH-aLRT ≥ 80 and UFBoot ≥ 95 for a stable bipartition.
- Recall: Wilson intervals for held-out recovery; rate bases and the bootstrap of the predicted recall.

## s_family_screen, s_adhesion_census (Figs S18, S19)
- Screen classes, filters (strict filter: most gene models with a Pfam domain), ordering; OrthoFinder levels.
- Census family definitions (permissive counting), the families that could not be scored (selectins: PRINTS not run;
  CAM proteins and other lectins: name route only), host panel.

## s_egg_calibration, s_rnaseq_qc, s_adhesion_expression (Figs S21–S23)
- Intergenic null (99th percentile, exon-length class 500–999 nt), thinning simulation, Poisson band, chosen k.
- PCA on log2(TPM + 1) of the 2,000 most variable genes; Spearman correlation.
- Exclusion of gene models with unreliable TPM (transcript contradicted by RNA or differing from the selected model).
