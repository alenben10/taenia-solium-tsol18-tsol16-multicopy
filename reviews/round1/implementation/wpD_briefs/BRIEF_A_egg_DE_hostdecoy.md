# Brief A — calibrated egg evidence (R2-07, R2-08, R3-17, R2-42), DE definitions/designs (R3-18, R3-19, R3-20), host decoys (R3-21)

Read `COMMON.md` in this directory first; it is binding.

## Files you own
- `workflow/06_expression/`: existing `04_tximport_deseq2.R`, `05_summarise.py`, `README.md`, `run_all.sh`,
  `build_manifest.py`; new scripts numbered `10_`–`19_` (e.g. `10_egg_background_null.py`,
  `11_egg_evidence_classes.py`, `12_egg_detection_power.py`, `13_activation_response.R`, `14_host_decoy_index.sh`,
  `15_host_decoy_quant.sh`, `16_host_decoy_compare.py`, ...). Do not touch `slots.py`, the `environment*` files,
  `VERSIONS.txt`, or scripts numbered `20_`–`29_` and `README_splice_evidence.md` (agent B).
- `results/expression/` except the sub-directory `results/expression/splice_evidence/` (agent B).
- `data/rnaseq/` sub-directories `egg_calibration/`, `host_decoy/`, `index/salmon_wbps19_hostdecoy*`, `trimmed/`
  (transient). Disk: at most 15 GB at any time. Do not touch `data/rnaseq/hisat2/`, `data/rnaseq/est/` (agent B).
- `manifests/rnaseq_samples.tsv` (add columns only).
A copy of the pre-revision state of `results/expression/` and `workflow/06_expression/` is in
`/tmp/claude-1000/-media-berg-ba5636bc-c880-4dcb-99bf-7ff8711e8633-taenia-solium-adhesome/90d1919d-1495-4f51-86d0-fc449d5062c5/scratchpad/baseline/`
(read-only; use it for old -> new numbers).

## Order of work
Compute is the long pole. FIRST start part 3's long jobs (index build, then quantification) detached through the
slot wrapper with N=2, THEN do part 1 (highest scientific priority), then part 2, then finish part 3.

## Part 1 — calibrated egg evidence (R2-07 canonical; R3-17, R2-42 merged; R2-08)

Facts verified by the lead (re-verify): the egg libraries are SRR14668032 / SRR14668033 (2 SMART-Seq2 libraries of
2 stool-derived eggs each, BGISEQ PE100, unstranded, ~121 M pairs each, ~1.5 % of reads on parasite mRNA, ~17 % on
the parasite genome outside gene models, ~81 % neither parasite nor host). With the current flag (salmon TPM >= 1 in
>= 1 library) 28.1 / 28.5 % of 12,459 genes pass per library, 42.8 % in either, 13.9 % (1,728) in both; a gene at
1 <= TPM < 2 has a median of 2.2–2.4 assigned reads; Spearman rho between the libraries is 0.35. Of 18 OAF loci
called "egg-expressed" only TSOL18 (locus `tsol_wbps:L050`, TsM_000390400) has spliced-read support (5,217 spliced
reads on curated introns vs <= 5 at any other locus); Tso31 has zero reads.

Inputs: full-depth HISAT2 alignments of both egg libraries to the WBPS19 genome exist (read-only):
`data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam` (HISAT2 2.2.1, `--no-unal --max-intronlen 20000`, no
annotation given; also three cyst libraries at 8 M pairs: SRR32203151, SRR28956998, SRR28957002 — useful as a
contrast with clean libraries). Contig names equal those of `data/rnaseq/ref/taenia_solium.PRJNA170813.WBPS19.*`
(GFF3 and genome there; the WBPS models are CDS-only, no UTRs). Salmon results per run: `data/rnaseq/salmon/<run>/`,
matrices in `results/expression/`. Curated OAF models: `results/antigen_family/tsol_curated.gff3`; all OAF loci:
`results/antigen_family/family_loci.tsv` (rows `assembly_tag == tsol_wbps`, 71 loci); WBPS OAF genes and oncA-like
genes: `results/antigen_family/proteome_family_members.tsv`, `proteome_oncA_like.tsv` (tag `tsol_wbps`).

Deliver a CALIBRATED evidence scale that replaces "egg-detected", applied uniformly to every WBPS gene and to
every OAF / oncA-like locus:

1. **What is the non-genic 17 %?** Partition the parasite-mapped fragments of each egg library into CDS exons,
   introns, intergenic, rDNA contigs (`scaffold_02185`, `contig_01891` are rRNA; see README) and mtDNA-like;
   compare read density (fragments per kb) between exons, introns and intergenic space and against the genomic
   share of each class; give the fraction of spliced fragments; look at the evenness of intergenic coverage
   (e.g. counts in fixed windows: is it Poisson-like as for genomic DNA, or concentrated in few regions as for
   unannotated transcripts/repeats?) and compare with the same partition in the clean cyst BAMs. Say what the
   evidence supports (genomic DNA, unspliced/unannotated transcripts, UTRs missing from CDS-only models, repeats)
   and what it cannot decide.
2. **Empirical null.** Per library, build a background distribution of fragment counts in exon-sized windows placed
   in intergenic space (state the rule: distance from any WBPS gene model AND from any OAF locus of
   `family_loci.tsv`; rDNA/mito contigs and windows with assembly gaps excluded; seed fixed), matched to the
   distribution of gene exonic lengths (and, if it matters, GC/mappability). Because the annotation is incomplete,
   the intergenic null contains unannotated transcripts: show how the threshold moves with a robust variant
   (e.g. windows far from genes only; trimmed null) and choose the primary one with a stated reason. Derive, for
   each library and length class, the count thresholds at the 95th/99th/99.9th percentile of the null, and the
   empirical false-positive rate of the old flag and of fixed count thresholds 5 / 10 / 20 fragments (R3-17).
   A local-background test per gene (exon density vs its own introns + flanks) is welcome as a second line of
   evidence: genomic-DNA-like background gives exon = intron = flank density.
3. **Contamination-aware.** The eggs come from human stool. Flag genes whose egg signal may be host or bacterial:
   e.g. competitively re-map the parasite-mapped read pairs of the gene set (extract from the BAMs) against the
   existing screen index `data/rnaseq/index/salmon_screen` (parasite mRNA + genome + mtDNA + rRNA + pig + human)
   and/or use the host-similarity table `results/orthology/tsol_host_similarity.tsv`; rRNA/mito contigs are not
   evidence of mRNA. State what was done and how many genes are affected.
4. **Evidence classes** (explicit, mutually exclusive, defined in a table that is saved, applied by one function):
   at least — (a) spliced, replicated: uniquely mapped spliced fragments on an annotated intron in both libraries
   and exon counts above the null; (b) spliced in one library; (c) exon coverage above the null in both libraries
   but no spliced read (subdivide single-exon genes, for which splicing is not assessable); (d) above the null in
   one library only; (e) not above background; (f) not assessable (collapsed/unmappable). Unspliced-coverage-only
   is its own weak class. Give the spliced-fragment thresholds a justification too (what is the background rate of
   spliced fragments on random intergenic GT..AG pairs / on introns of genes with no exon signal?).
   Junction counting convention (the same convention is used by agent B, results must agree): a fragment supports
   an intron when a primary alignment (not secondary/supplementary, mapped) has an `N` CIGAR operation whose intron
   start/end equal the intron exactly (1-based inclusive first/last intronic base, as in
   `results/antigen_family/rnaseq_intron_support.tsv`), with at least 8 aligned bases on each side of that `N`;
   count each read pair once per intron; report all fragments and uniquely mapped (`NH:i:1`) fragments separately,
   classes use the unique count.
5. **Genome-wide result.** How many genes have solid egg evidence at all (per class, per library, both)? Give
   the old -> new table (old flag vs each class), replicate concordance (Jaccard, rho, and concordance as a
   function of count), and the classes of: the 34 WBPS OAF genes, the 18 oncA-like genes, the 356 adhesome genes
   and 217 surface candidates (`data/interpro/adhesome_work/tsol_expression_join.tsv`,
   `results/integrated/tsol_adhesome_master.tsv`), and the Tier-1 genes of `results/integrated/candidate_tiers.tsv`
   (read-only; report how many of the current Tier-1 genes keep any class above (e), and the R3-17 sensitivity
   at >= 5 / 10 / 20 fragments, either / both libraries). Do NOT recompute the tiers (another team does).
6. **OAF and oncA-like loci** (R2-08): per locus (keyed on contig:start-end and locus id), for the WBPS model
   and for the curated model separately: exon fragments (all / MAPQ>=10), spliced fragments per intron, junctions
   not in either model within the locus +- 2 kb (>= 2 unique fragments; with XS strand), coverage in introns and
   in a 500-bp 3' flank, and the evidence class under the same rules; plus one extra descriptive field for
   "3'-anchored / novel junction consistent with the gene strand" (e.g. the TSOL16 3'-UTR intron with ~299 spliced
   reads reported by referee 2). Report loci by evidence class (old: "18 egg-expressed", "16/34 with egg
   evidence"). Tso31: say exactly what the reads show.
7. **Detection power.** At what TPM would a gene be reliably seen in these libraries? Give (i) an analytical answer:
   the TPM at which a gene of exonic length 300 / 500 / 1,000 / 2,000 nt reaches the class thresholds with 50 / 80 /
   95 % probability, under Poisson sampling and under the over-dispersion observed between the two libraries; and
   (ii) an empirical answer: thin the counts of clean cyst libraries (binomially, fixed seed) to the effective
   depth of each egg library (parasite mRNA fragments) and report the fraction of genes re-detected per TPM bin under
   the same thresholds. Also the reverse statement needed to read "not detected": for a gene with zero reads, the
   upper 95 % bound on its TPM by length class. State the caveats (2 eggs per library: sampling of few cells, 3'
   bias, CDS-only models miss UTR reads; a 300-nt family member is at the worst end).
8. **Outputs** (names fixed so that other teams can rely on them):
   - `results/expression/egg_evidence_genes.tsv` — one row per WBPS gene: lengths, per-library exon fragments
     (HISAT2, all / unique), salmon counts and TPM, introns total / supported / spliced fragments (all, unique),
     local-background statistics, null percentile or empirical p per library, contamination flag, class per
     library, combined class `egg_evidence_class`, and the old flag for comparison (`egg_detected_old_tpm1_any`).
   - `results/expression/egg_evidence_family_loci.tsv` — item 6.
   - `results/expression/egg_evidence_class_definitions.tsv`, `egg_null_thresholds.tsv`,
     `egg_background_composition.tsv`, `egg_detection_power.tsv`, `egg_evidence_summary_counts.tsv`
     (old -> new counts for every set named in item 5), plus one or two figures (PNG + PDF + tidy data TSV;
     scripts `fig_*.py` in the module).
   - Add to `results/expression/gene_stage_summary.tsv` only NEW columns (e.g. `egg_evidence_class`,
     `egg_exon_fragments_rep1/2`, `egg_spliced_unique_rep1/2`); keep all existing columns and their meaning.
   - Statements: the README currently says these antigen loci "are transcribed specifically in eggs" and that about
     3.5k genes are "detected"; rewrite every such statement in `workflow/06_expression/README.md` to the new truth,
     remove superseded ones, and create `results/expression/SUMMARY.md` (it does not exist yet) with the numbers,
     each traceable to a table. R2-42: the old statement "96 / 217 surface candidates are egg-detected, no
     enrichment" must not be re-derivable as a result; say in SUMMARY.md that it is withdrawn and why.

## Part 2 — DE definitions and designs (R3-18, R3-19, R3-20)

Current state: `04_tximport_deseq2.R` writes `results/expression/de_results.tsv` (19 contrasts incl. one paired);
"significant" downstream means Wald padj (H0: LFC = 0) < 0.05 AND |ashr-shrunken LFC| >= 1;
`workflow/08_adhesome/60_expression_join.py` (read-only, another team) computes `activation_responsive` on 5
hard-coded contrasts (`PRE_TAneg_vs_NC, PRE_TApos_vs_NC, EV_vs_PRE_adjTA, POST_vs_EV_adjTA, POST_vs_PRE_adjTA`):
38 of 356 adhesome genes; over all 15 activation contrasts it would be 74.

1. R3-19: give every contrast a test with a defined error rate against the fold-change threshold: add to
   `de_results.tsv` NEW columns from `results(lfcThreshold = 1, altHypothesis = "greaterAbs")` (`pvalue_lfc1`,
   `padj_lfc1`) and the ashr s-value (`svalue`); keep all existing columns unchanged. Report per contrast how many
   calls change (old rule vs `padj_lfc1 < 0.05` vs s-value < 0.005) in `results/expression/de_call_comparison.tsv`.
2. R3-18: define "activation-responsive" ONCE, in the expression module, with a written rationale, and apply it to
   every gene: write `results/expression/activation_response.tsv` (one row per gene; the flag, direction(s), the
   contrasts that carry it, and the statistics) and `activation_response_definition.tsv` (the contrast set and why).
   Requirements: a pre-specified set of contrasts that actually describe activation over the time course
   (non-cultured -> 6 h -> 24–48 h -> 120 h), taurocholate (TA+ vs TA-) effects reported as a SEPARATE flag, the
   thresholded test of item 1, and multiplicity controlled over the whole set (one BH correction over all
   gene x contrast tests of the set, or an omnibus likelihood-ratio test across phases followed by the thresholded
   contrasts; choose, justify, and state it). Suggested default if you find nothing better: flag = union-BH
   padj < 0.05 in the |LFC| > 1 test for at least one of the six successive-phase contrasts within a TA arm
   (PRE_TA+/-_vs_NC, EV_TA+/-_vs_PRE_TA+/-, POST_TA+/-_vs_EV_TA+/-), with an omnibus LRT column as a companion.
   Report the number of responsive genes genome-wide, among the 356 adhesome genes and the 217 surface candidates
   under: the old 5-contrast rule, the old rule on all 15 contrasts, and the new definition. The flag is
   descriptive of an in-vitro culture series (each library is a pool of 4 cysts; n = 3 pools per group): say so.
   You cannot edit module 08; write in your report exactly which column the integration team should read instead.
3. R3-20: the scolex / bladder-wall pairing (`pairing_unit` in the manifest) was inferred from replicate numbers.
   Check the paper (Orrego et al. 2024, Sci Rep 14:11833, doi:10.1038/s41598-024-61973-9), its supplementary
   files, and the GEO (GSE266860) / BioSample records for a statement of which scolex came from which cyst. If the
   true pairing can be established, record the source; if not, say so plainly (the owner may then ask the authors)
   and mark the manifest column as unverified (add a column, do not delete). Either way run paired and unpaired and
   write `results/expression/de_pairing_sensitivity.tsv`: calls under each design, overlap, sign agreement, the
   other two possible pairings (all 6 permutations of the 3 x 3 assignment is cheap and shows how much the paired
   result depends on the assumed pairing). The unpaired contrast is the primary one.

## Part 3 — racemose contrasts and host decoys (R3-21)

Racemose cysts are from human surgery, vesicular cysts and scolices from pigs: the racemose contrasts are fully
confounded with host; racemose r1 (SRR28957005) has ~12 % human reads and is a PCA outlier; the salmon index
contains parasite transcripts + parasite genome decoys only.
1. Build a second salmon index: WBPS19 parasite mRNA + pig and human cDNA + ncRNA (Ensembl 116 files in
   `data/rnaseq/ref/host/`, already used for the screen index; add the human 45S rDNA and the Taenia rRNA/mtDNA
   sequences if you judge it useful) as additional TARGETS, parasite genome as decoys, `-k 31`; keep a
   transcript -> origin map. Re-quantify the nine cyst-type runs (study `Orrego2024_cysttypes`) at full depth with
   the same fastp and salmon settings as `03_trim_quant.sh` (trimmed FASTQs were deleted; fastp is deterministic,
   so re-trim and stream into salmon if you can, to save disk; the original-index results already exist and need
   no re-run — but verify on one run that re-trimming reproduces the original read counts). Output directory
   `data/rnaseq/host_decoy/salmon/<run>/`. Parasite TPMs must be re-normalised over parasite transcripts only.
   For the other 24 libraries (activation, China, eggs) do the same comparison cheaply on the existing 2 M-pair
   trimmed subsamples `data/rnaseq/screen/<run>/sub_{1,2}.fq.gz` (quantify the subsample with both indices).
2. Report how much each gene's estimate changes: `results/expression/host_decoy_gene_effect.tsv` (per gene x run:
   reads and TPM with the original and the host-augmented index, ratio; per gene summary incl. host-similarity
   class from `results/orthology/tsol_host_similarity.tsv`), and `host_decoy_summary.tsv` (per run: reads moved to
   host, number of genes losing > 10 % / > 50 % of their reads, by host-similarity class). Name the genes that
   lose most and whether any adhesome / OAF / oncA-like gene is affected.
3. Re-run the three cyst-type contrasts on (i) original quantification, (ii) host-augmented quantification, each
   (a) with all replicates and (b) without racemose r1; write `results/expression/de_racemose_sensitivity.tsv`
   (number of calls per variant; how many of the original racemose-vs-vesicular genes survive each variant; sign
   agreement). State the host confound in the README, the SUMMARY and the `inference` column. Recommend, with the
   numbers, whether the racemose contrasts should stay in any table.
4. Keep `de_results.tsv` as the primary table from the original index unless the host-augmented quantification
   changes results materially; if you propose to switch, do not switch silently — say so in the report and keep
   the old numbers in a column or file.

## General
- Update `run_all.sh` and the README step table with the new steps and exact commands; README parameters and
  limitations must match what the code does now (e.g. the docstring/definition problems named by the referees).
- Final message: follow the hand-back section of `COMMON.md`; numbers first.
