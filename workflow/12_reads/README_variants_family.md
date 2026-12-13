# Read-backed variation at the antigen-family loci (workflow/12_reads, scripts 30-39; agent C2)

Purpose: referee item R2-24 / reviewer 2 M7 (i) and (iii): read-backed SNVs/indels at every OAF and
oncA-like locus in Mexican, Peruvian and (thinly) Zambian material, with copy number taken into
account, the TSOL16A/B question, published-variant matching, phasing of the TSO45 differences within
fragments, and structural differences at family loci. Genome-wide variant calling, diversity and
sample identity are agent C1's work and are not repeated here.

Inputs (read-only): reference `data/reads/ref/tsol_wbps_mt.fa`; BAMs `data/reads/bam/<RUN>.bam`
(agent A: bwa-mem2, duplicates marked, no MAPQ filter); depth tables of agent B
(`results/read_based/locus_depth_copy_number.tsv`, `data/reads/depth/<RUN>/target_depth_all.tsv.gz`,
`family_contigs_perbase.tsv.gz`, `zero_coverage_blocks.tsv`); loci `results/antigen_family/family_loci.tsv`
(71 `tsol_wbps` rows, exons + protein + SP/FnIII columns), `proteome_oncA_like.tsv` (18 tsol_wbps
genes) and `results/read_based/targets.tsv` (18 oncA-like genes used for depth; the two lists differ
by two genes each, so the union of 20 genes is used and flagged: `in_current_oncA_list`); WBPS19 GFF
for oncA-like models; published sequences `data/antigen_family/refseqs/`; other assemblies
`data/antigen_family/genomes_tsol/`.

Environment: conda env `adhesome-reads` (bcftools/samtools/htslib 1.24, freebayes 1.3.10, minimap2
2.31, pysam 0.24.1, python 3.11). Every command ran under `nice -n 10` with ONE thread.

Keys: every table carries WBPS contig + 1-based position AND the curated locus id
(`tsol_wbps:Lnnn` / `Onnn`) or WBPS gene id (oncA-like), so it can be re-joined if membership changes.

## Commands, in order

```bash
PY="${ADHESOME_READS_BIN:-$(conda info --base)/envs/adhesome-reads/bin}/python"   # env location: see _env.py / README.md
nice -n 10 $PY -I -B workflow/12_reads/30_family_bams.py          # family BAMs + manifest
bash workflow/12_reads/31_call_family.sh                        # regions (31_regions.py), bcftools x2, freebayes x2, all-run AD
nice -n 10 $PY -I -B workflow/12_reads/32_classify_sites.py        # counts, depth context, annotation, classes
nice -n 10 $PY -I -B workflow/12_reads/33_summaries.py             # per-locus table, matrix, published, assembly check
nice -n 10 $PY -I -B workflow/12_reads/34_fragment_haplotypes.py   # allele combinations within fragments
nice -n 10 $PY -I -B workflow/12_reads/35_structural.py         # zero-coverage blocks (3 Illumina runs), tandem junctions
nice -n 10 $PY -I -B workflow/12_reads/36_validate.py              # validation (counts, codons, freebayes)
$PY -I -B workflow/12_reads/37_headline_tables.py > data/reads/variants/family/logs/37_headline_tables.md
bash workflow/12_reads/38_manifest.sh                           # manifests/reads_variants_family_outputs.tsv
```
`39_family_common.py` holds paths, locus loading, WBPS model parsing and the published-sequence aligner.
Logs: `data/reads/variants/family/logs/`.

Runtimes (wall clock, 1 thread, nice 10, shared machine with load ~30; `logs/31_runtime.tsv` and the
`real` lines of the logs): 30: 0.2-5.7 s per run (all 7 with md5/count checks < 1 min); 31: 39 s in total
(bcftools 4-5 s per MAPQ mode, freebayes 12-13 s per mode, all-run AD 2 s each); 32: 37 s; 33: 14 s;
34: 15 s; 35: 9 s (incl. three minimap2 asm10 runs of 3 contigs against whole assemblies); 36: 10 s.
The whole chain runs in under 3 minutes.

## 0. Family BAMs (30)

`data/reads/bam_family/<RUN>.family.bam` (+ `.bai`) for all 7 runs: `samtools view -b -M -L
family_regions.bed <RUN>.bam`. Regions (`data/reads/bam_family/family_regions.bed`, 79 regions,
1,188,375 bp): every contig carrying one of the 71 tsol_wbps OAF loci or 20 oncA-like genes, whole if
<= 100 kb, else locus +- 10 kb (only contig_00083 is longer). ALL alignments overlapping a region are
kept with flags unchanged (duplicates, MAPQ 0, supplementary, unmapped mates placed at their mate's
position); a read overlapping two regions is written once (`-M`). A mate is present when it overlaps a
region itself; mates elsewhere are not fetched. Counts were checked against `samtools view -c -M -L`
on the source BAM. Manifest: `manifests/reads_family_bams.tsv` (path, size, md5, .bai md5, alignment
count, duplicate-flagged and MAPQ-0 counts, regions file, command).

## 1. Calling (31)

Regions (`data/reads/variants/family/calling_regions.bed`, 83 regions, 398,967 bp): every locus
+- 2 kb (clipped) U whole contigs 01408 (TSOL18), 02541 (TSOL16), 00794 (Tso31/TSO45), 01377 (L047).

* bcftools 1.24, joint over the three Illumina runs, twice (MAPQ >= 0 and MAPQ >= 20):
  `bcftools mpileup -f REF -R calling_regions.bed -A -B -Q 20 -q {0|20} --ns UNMAP,SECONDARY,QCFAIL,DUP
  -d 1000000 -L 1000000 -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP,INFO/AD |
  bcftools call -m -v -a GQ | bcftools norm -f REF -m -any`.
  * `-A`: keep non-proper pairs. The reference is fragmented (11.6 % of Mexican mates on another
    contig) and SRR650708 is a mate-pair library (40 % "properly paired"); the default drops these
    pairs and lost 21-60 % of reads at the family loci in a first run (detected by the validation in 36
    and corrected).
  * `-B`: no BAQ, so AD is a raw BQ >= 20 count; `-d 1000000`: no depth cap; `-L 1000000`: indel calling is
    not skipped at collapsed loci (default 250 per file would skip TSOL18 in Mexico, ~256x).
  * `call -m` uses a diploid model. Its GT is kept only as a column (`bcftools_GT`); it is NOT the
    primary record (copy number is not 2 at collapsed loci).
  * Output: `illumina_q0.bcftools.vcf.gz` (1,969 records), `illumina_q20.bcftools.vcf.gz` (1,980).
* freebayes 1.3.10 over the same calling regions, joint over the Illumina runs: `freebayes -f REF
  -t calling_regions.bed --pooled-continuous -F 0.10 -C 3 -q 20 -m {0|20} --haplotype-length -1`,
  atomised (`bcftools norm -a -m -any`, then `-m -any`). Minimum alternate fraction 0.10 and count 3 per
  sample; duplicates excluded (freebayes default); 2,612 / 2,388 records. Records with `*` alleles or N in
  REF/ALT are dropped.
  * Originally planned as a cross-check on the named antigens only. The cross-check showed that the
    diploid bcftools model misses low-AF PSVs (e.g. O185/contig_09015 and TSO45 sites), so freebayes was
    run over all regions and the downstream site set is the UNION of both callers x both MAPQ modes:
    2,558 sites (column `callers`).
  * Agreement (`validation_freebayes_vs_bcftools.tsv`): of the bcftools sites reaching AF >= 0.1 with >= 3
    alt reads in >= 1 Illumina run (own counts), 1,915 / 1,936 (98.9 %) are also freebayes calls (MAPQ >= 0;
    named contigs 113 / 114); freebayes adds 563 sites, 527 of which reach the same AF/alt-read threshold
    in the own counts. The 21 bcftools-only sites are 10 short indels (mostly homopolymer/repeat) and 11 SNVs (named contigs: only 02541:6482 GA>G, next to a reference N).
* Allele counts at the union of sites in all 7 runs with bcftools (same flags; `allruns_q*.mpileup_at_sites.vcf.gz`)
  - a cross-check of the primary counts below.

## 2. Primary record: allele counts (32)

Own pysam code (`32_classify_sites.py: count_site`), per site x run x MAPQ mode (>= 0, >= 20):

* skipped: UNMAP, SECONDARY, QCFAIL, DUP (supplementary kept, as bcftools/samtools); non-proper pairs kept;
* counted per FRAGMENT (query name): agreeing mates count once; disagreeing mates -> higher base quality
  wins, discarded if equal (`overlap_conflict_q*`);
* SNVs: base quality >= 20 (raw); indels: the read must span the whole repeat-equivalent shift window
  of the indel (left/right placements accepted as the same event); no base-quality filter for indels;
* reported: ref/alt/other counts, depth, AF = alt / (ref + alt + other), strand counts, alt reads with
  MAPQ 0, low-BQ count.

To reproduce a count by hand: `samtools mpileup -A -B -Q 20 -q 0 -f REF -r <contig>:<pos>-<pos>
data/reads/bam_family/<RUN>.family.bam` (default --ff UNMAP,SECONDARY,QCFAIL,DUP; overlap removal on).
Validation (36): vs bcftools AD at all 2,444 SNV sites (MAPQ >= 0; 2,396 at MAPQ >= 20) x 7 runs: exact
for both alleles in 99.96 % (SRR524725), 99.6-99.96 % (454 runs), 88-91 % (SRR646564), 57-69 %
(SRR650708), 97 % (Zambia); within +-2 reads in 95-100 %; AF correlation >= 0.9993. Own counts are lower
than or equal to bcftools (max excess +1 read in 2 cells); the residual differences are fragment-level
de-duplication (a primary + supplementary piece of one read, or overlapping mates with equal-quality
disagreeing bases, count once or not at all here) - frequent in the mate-pair library whose short-insert
pairs overlap. vs `samtools mpileup -A -B -Q 20` at 40 random SNVs x 7 runs x 2 MAPQ modes: 89 % exact,
max difference 3 reads, never higher (`validation_counts_vs_samtools_mpileup.tsv`).

## 3. Depth context per site x run (32)

* `locus_cds_ratio`, `locus_cds_ratio_ci`, `locus_cn_call`: agent B's GC-corrected CDS-union ratio of the
  primary locus, all 7 runs (`locus_depth_copy_number.tsv`; its 454 rows were added by agent B2 after C2's first
  run, and 32/33 were re-run on 2026-12-12 to use them - see "Refresh" below). Stored rounded to 3 decimals here;
  `isolate_genotypes.tsv` carries the depth-table value unrounded (4 decimals) and it is rounded once for display.
* `win1kb_ratio`: Illumina - agent B's GC-corrected ratio of the fixed 1-kb window containing the site
  (`target_depth_all.tsv.gz`, WIN rows); 454/Zambia - raw ratio = mean depth of the same window
  (`samtools bedcov -j` on the family BAM, dups excluded) / the run's median mean depth over the 678
  single-copy BUSCO odb10 CDS unions (`bedcov`, same flags; `baselines_all_runs_bedcov.tsv`: 32.2 / 21.5 /
  16.1 for the Illumina runs, cf. agent B 32.2 / 21.4 / 15.4; 454: 5.3 (SRR522868), 9.3 (SRR522869), 4.1
  (SRR644531); Zambia 0.67). NOT GC-corrected.
* `depth_context`: `collapsed` if the locus CDS ratio (site inside the locus span) or the window ratio
  is >= 1.5; `single_copy` if the window ratio is inside the run's single-copy window null (2.5-97.5 %
  of GC-corrected 1-kb windows at single-copy BUSCO genes from depth_headlines.md: SRR524725 0.71-1.45,
  SRR646564 0.79-1.25, SRR650708 0.78-1.30) and (inside a locus) the CDS ratio is inside its matched
  null; `low` if the window ratio < 0.5; else `ambiguous`. 454: `single_copy` if all ratios in
  [0.5, 1.5). Zambia: `unknown`.
* `copies_per_diploid_est` = round(2 x ratio) (ratio 1.0 = 2 copies per diploid genome), ratio = CDS
  ratio inside a locus, window ratio outside; `nearest_k_over_n` = the k/n nearest to the observed AF
  [final integration 2026-12-13: both are computed for the site class only and are NOT written into the current
  `variants_family_loci.tsv` (nor `k_over_n_Mexico` / `copies_per_diploid_Mexico` into `named_antigen_site_matrix.tsv`):
  integers from one library's depth are not copy-number estimates; the round-1 files with them are in
  `results/read_based/superseded_round1/`]
  (k = 1..n-1), given for collapsed sites only.

## 4. Classification rules (32)

First pass, per site x run (MAPQ >= 0 counts unless stated):
1. `low_depth`: depth < 10 (Illumina) / < 5 (454, Zambia).
2. `ref`: no alt read. `low_frequency`: alt < 3 reads or AF < 0.10 (unassessable).
3. `multimap_only`: MAPQ >= 20 alt reads < 2 and (MAPQ >= 20 depth below the minimum or MAPQ >= 20 AF < 0.10).
4. `fixed_alt`: AF >= 0.90.
5. AF 0.10-0.90: `PSV_candidate` if depth_context = collapsed; `polymorphic_single_copy` if single_copy;
   `intermediate_AF_depth_ambiguous` otherwise.

Second pass (Illumina runs; Mexico = SRR524725, Peru = SRR646564 + SRR650708):
* `sample_specific_in_collapsed`: the site is in collapsed sequence in at least one Illumina run, this
  run's first-pass class is intermediate (PSV/poly/ambiguous) or fixed_alt with its own context collapsed,
  AND the other isolate is `ref`/`low_frequency` (Mexico: both Peru runs; a Peru run: Mexico). Meaning: a
  copy-specific difference present in one isolate only; "allele of one copy" vs "copy gain/loss" is
  unresolvable.
* `library_discordant_in_collapsed`: a Peru-run `sample_specific_in_collapsed` call where a MEXICAN 454
  library (SRR522868 or SRR522869; same isolate as SRR524725, independent DNA preparation) carries the alt
  allele (>= 2 reads, AF >= 0.1): the allele is in Mexican material, only under-represented in the Mexican
  Illumina library - not an isolate-specific difference.
* `reference_N_artifact`: REF or ALT contains N (single N bases in the WBPS consensus; 24 site-alleles).
* Site-level columns: `site_fixed_mex_vs_peru` - "Peru_alt_fixed_vs_Mexico_ref(both Peru runs)" when both
  Peru runs are fixed_alt (first pass) and Mexico is ref/low_frequency; one-Peru-run and Mexico-fixed
  variants are named explicitly; `site_af_shift_mex_vs_peru` - |dAF| >= 0.25 against EACH Peru run in the
  same direction with >= 20 fragments (alt + ref, MAPQ >= 0) in each of the three libraries (round 2, S3-14; round 1
  required a Fisher exact p < 1e-3 instead of the fragment minimum; columns `fisher_p_*` removed); `psv_shared_all_illumina` - site
  intermediate in all three Illumina runs and collapsed in at least one (shared Mexican + Peruvian
  material: collapsed paralogue, not an allele); `site_peru_runs_agree`.
* `fixed_alt` in SRR524725 = reference consensus error or variable site in the reference isolate.
* `diploid_GT_single_copy_only`: 0/0 (AF <= 0.1), 0/1 (0.2-0.8), 1/1 (>= 0.9) only for Illumina runs at
  single_copy depth with depth >= 10.
* Quality flags: `alt_one_strand` (>= 6 alt reads all on one strand), `mapq0_gt20pct`,
  `454_indel_unreliable`, `GS20_short_reads` (SRR522868 has ~104-bp reads, not ~440), `low_depth_sample_0.43x`,
  `mate_overlap_conflicts=n`, `contig_edge_100bp`.

## 5. Coding consequence (own annotator, 32)

* OAF loci: exons from `family_loci.tsv` (identical to the curated GFF), translated in transcription
  order; for all 52 modelled loci the translation equals the `protein` column and `tsol_curated.faa`
  (`model_translation_check.tsv`). ORF fragments (O loci): their "exons" are overlapping ORF-hit
  segments, not gene models; each segment is annotated as a single-exon ORF piece in the frame whose
  translation shares 5-mers with the locus protein (all segments: frame 0, 100 % of 5-mers found).
* oncA-like genes: WBPS19 GFF CDS + phase; translations equal the WBPS19 proteins for all 20 genes.
* Consequences: synonymous / nonsynonymous / stop_gained / stop_lost / start_lost / frameshift /
  inframe_indel / splice_site(+-2 bp: intronic bases within 2 bp of an internal exon boundary) /
  intron / outside_CDS (UTRs are not annotated: "UTR_or_flank").
* Protein region: signal peptide = residues 1..cleave_after (deepsig value if present, else sigcleave;
  only when `sp_consensus` is yes or one_method); FnIII<i> = the i-th domain of `fnIII_domains_OAF`;
  C_terminal = residues after the END of the last FnIII domain to the stop; linker = everything else
  between the signal peptide and the end of the last domain. oncA-like: domains = the unit coordinates
  of `proteome_oncA_like.tsv` (OAF/generic/oncA units); no cleavage position is available, so residues
  before the first unit are "N_terminal(SP_predicted;cleavage_unknown)" when deepsig predicts an SP.
* Sites within +-2 kb of several loci are annotated on all of them (`other_model_annotations`); the
  primary locus is the one where the site is in CDS > intron > nearest flank, named antigens first.
* Hand check (36, `validation_codon_handcheck.tsv`): 5 sites; CDS position derived by hand from the
  curated exon coordinates, codon triplet read from `tsol_curated.cds.fna`: 01408:2240 C>T = L050 cds 205,
  CAC>TAC, H69Y; 02541:4602 C>T = L079 cds 110 ACG>ATG T37M; 02541:4604 T>C = cds 112 TAT>CAT Y38H;
  04413:1046 C>T = L119 (minus strand) cds 58 GAG>AAG E20K; 00794:36317 C>T = L014 cds 551 ACT>ATT T184I.
  All agree with the annotator.

## 6. Published sequences (32, 33, 34)

T. solium records (genomic: `minimap2 -cx asm20`; mRNA and CDS: `-cx splice -G 5000`; `--cs=long -N 50
-p 0.1 --secondary=yes`) aligned to the named-antigen contigs; alignments >= 85 % identity kept
(`published_alignments.tsv`). Per site: which published sequences carry the alt / ref base
(`published_carry_alt/ref` in the site table; label = id(product;identity)). Per published sequence:
every position where it differs from WBPS with read counts in every run, whether or not it was
called (`published_variant_read_support.tsv`); TSOL16A (AY147841, AY147843) vs TSOL16B (AY147842)
positions with per-base read counts (`tsol16AB_distinguishing_positions.tsv`); within-fragment
combinations of each published sequence's differences (`published_variant_phasing.tsv`).
Alignments < 95 % identity (e.g. TSO45-B transcripts on contig_00794, 85-90 %) are paralogues of a
different gene, and their "differences" are not variants of the assembled locus: interpret only
alignments >= 97 %.

## 7. Fragment allele combinations (34)

No haplotype reconstruction. Fragment = all alignments sharing a query name (two mates, supplementary
pieces; a 454 read). Sites: SNVs assigned to a locus whose class is fixed_alt / PSV / poly / ambiguous /
sample-specific in >= 1 Illumina run (multiallelic positions: one site, several alt letters). Windows:
consecutive sites spanning <= 700 bp, and any pair <= 3,000 bp apart. A fragment counts for a window only
if it is informative at all its sites. `max_hap_ge3` = the largest number of distinct combinations each
seen in >= 3 fragments in any window. > 2 at one assembled locus in one sample is depth-independent evidence
of more than one copy OR of pooled genotypes (several worms) - fragments cannot distinguish the two.

## 8. Structural (35)

See the docstring of `35_structural.py` for the evidence collected and the classification rule
(`structural_family_loci.tsv`, `tandem_junction_evidence.tsv`). Candidate blocks come from agent B's
`zero_coverage_blocks.tsv` restricted to the three Illumina runs (`BLOCK_RUNS`, option `--block-runs`): agent B2 later
added the 454 runs and Zambia to that table, which would give 49 mostly low-depth candidate blocks instead of 3.
Re-run on 2026-12-12 with the restriction (into scratch, `--res-dir/--work-dir`): both tables and the PAFs
byte-identical to the committed files.

## Known limits / deviations

* 454 and Zambian runs: counted at the Illumina-called sites only (no independent calling); 454 indels
  are not interpretable (homopolymer errors); SRR522868 is GS20 with ~104-bp reads (mean 104 after
  trimming), not ~440 bp; only SRR522869 (Titanium, mean 442 bp) and SRR644531 (434 bp) have long reads.
* Depth context for 454 runs is a raw window ratio (no GC correction, no null).
* 454 CDS ratios: agent B's GC-corrected values since the 2026-12-12 refresh (before: own raw bedcov ratios); the
  454 1-kb window ratio is still raw. Two oncA-like genes without a depth target (TsM_000321800, TsM_000497000) keep
  the own raw bedcov ratio in every run (`depth_source`).
* The diploid caller's genotype is not meaningful at collapsed loci and is not used.

## Refresh 2026-12-12 (agent G, closing fixes)

* 32, 33, 34, 36, 37 re-run (35 re-run into scratch only, identical; 28 re-run, `fig_read_variants_data.tsv` identical).
  Reason: the 454 rows had been classified before agent B2 added GC-corrected 454 rows to `locus_depth_copy_number.tsv`.
  Effect: `variants_family_loci.tsv` - 7,602 rows (all 454; columns `locus_cds_ratio`, `_ci`, `locus_cn_call`,
  `depth_context`, `ratio_used_for_k_over_n`, `copies_per_diploid_est`, `nearest_k_over_n`, `class_first_pass`,
  `class`, `class_note`), 58 site x run classes changed (SRR522868 6, SRR522869 23, SRR644531 29; all
  polymorphic_single_copy / ambiguous -> PSV_candidate / ambiguous); Illumina and Zambia rows identical.
  `isolate_genotypes.tsv` 454 rows: `depth_source` now agent B, ratio / CI / copy call / class counts / verdict.
  `named_antigen_site_matrix.tsv`: 30 cells of `class_SRR522869` / `class_SRR644531`.
* `isolate_genotypes.tsv` `cds_depth_ratio` is the depth-table value (4 decimals) instead of a 3-decimal re-rounding
  (all runs; |change| <= 0.0005); verdict texts round once (e.g. L119 SRR650708 4.87, L014 SRR650708 1.64; 9 Illumina
  verdict strings changed in the 2nd decimal only). Removing the rounding ties changes the Spearman statistics of
  `psv_vs_depth.tsv` slightly (SRR524725 rho 0.751 -> 0.752; round 2: the p column was removed, S3-14);
  bins, counts, medians and means are unchanged.
* `fig_variant_map_data.tsv`: `aa_pos` of the 4 frameshift rows is now the residue (157, 155, 85, 81) instead of the
  indel length (2, 2, 11, 11).
* 34: allele combinations with equal counts are now listed in a fixed order (count descending, then combination
  string), so `fragment_haplotypes.tsv`, `fragment_haplotype_windows.tsv.gz` and `published_variant_phasing.tsv` are
  reproducible byte-for-byte (two runs compared). All numbers unchanged; 13 `published_variant_phasing.tsv` rows keep
  a different subset of the combinations tied at rank 25 (`most_common(25)` cut).
