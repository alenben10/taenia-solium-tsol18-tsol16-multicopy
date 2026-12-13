# Egg splice evidence on the SELECTED gene models (final integration, review S-006): the rule

Written 2026-12-13T06:24-05:00, before any count under this rule was produced. The sha256 of this file as first
written, and the time, are recorded in `r2_egg_splice_rule.md.sha256` next to it. Any later change to the rule goes
into the section DEVIATIONS at the end (with the reason and the date); the text above that section is not edited.

Before writing it, only the numbers quoted by the review (S-006) were checked against the junction cache, so that the
problem statement is right: TSOL18 (TsM_000390400, contig_01408) egg_rep1 / egg_rep2 unique spliced fragments
1895-2087 26 / 245; 2394-2951 1,175 / 2,089; 3007-3084 1,139 / 2,869; 3011-3084 314 / 126; WBPS19 intron 2394-2956
0 / 0. TSOL16A (TsM_000130200, contig_02541): 4869-5723 1 / 0; 5801-5879 2 / 183. No other gene was looked at.

## Why (what a spliced egg fragment proves)

The two egg libraries (SRR14668032, SRR14668033; 2 stool-derived eggs each) are mostly unevenly amplified genomic
DNA: < 1 % of their exon fragments are spliced; 0 of 199,791 random intergenic GT..AG pairs carry a spliced egg
fragment; the genomic-DNA control has no fragment on any annotated intron (`results/expression/SUMMARY.md` 1-3).
DNA cannot produce a fragment spliced exactly at a canonical intron. Such a fragment is a processed RNA molecule of
the transcript that contains the intron, whether the intron interrupts the coding sequence or the untranslated
region. The WBPS19 models are CDS-only: whether their structure happens to contain a UTR intron (TSOL18's WBPS19
model reads through its true stop and turns the 3'-UTR intron 3007-3084 into a "coding" intron; TSOL16A's model
stops before its 3'-UTR intron 5801-5879) decides today whether the gene's UTR splicing is counted. The class is
therefore assigned on the fragments over coding AND UTR introns of the selected model; the class on coding introns
only is reported beside it (`class_coding_introns_only`), so that no class depends on the accident of an annotation
and the reader still sees what rests on coding introns. A spliced fragment is RNA evidence of the gene in the egg
sample only; it says nothing about protein, abundance, the cell that made it or stage specificity.

## R0 Units and selected models

* Units: the 95 rows of `results/integrated/gene_models/r2_model_evidence_classes.tsv` (60 WBPS19 genes: 39
  OAF_member, 3 OAF_oncA_mixed, 15 oncA_like, 3 family_associated_noFnIII - the last 3 are not family members - and
  35 family loci without a WBPS19 gene model). Same units as `family_member_table.tsv`.
* Selected model of a unit = its column `r2_model` (= `model_selected` of `model_selection.tsv` and of the member
  table after round 2): curated where curated (e.g. the 130-aa TSOL18 model `curated:tsol_wbps:L050`), round-2
  fragments, completed and joined models as graded, otherwise the WBPS19, revised or locus model selected in round 1.
* Structures: `results/integrated/gene_models/intermediate/models_all.tsv` (`cds_exons`, strand, `has_start_met`,
  `has_stop`, `stop_after_cds`); for round-2 models (`r2:*`) the exon list and `cds_length` of
  `intermediate/r2_model_catalogue.tsv` (exons in transcript order 5' -> 3'; their exons may include UTR).
* The class on the WBPS19 introns (`egg_rna_evidence` of `egg_evidence_genes.tsv`) is kept unchanged as the
  genome-wide scale of all 12,467 WBPS19 genes and as the "old" value of the comparison.

## R1 Data and counting unit (unchanged from the calibrated rule)

* Egg libraries: egg_rep1 = SRR14668032, egg_rep2 = SRR14668033, HISAT2 at full depth (module-10 BAMs); junction
  table `data/rnaseq/egg_calibration/<lib>.junction_fragments.tsv.gz` of step 10 (primary alignments; an N operation
  = an intron, 1-based first / last intron base; both anchors >= 8 aligned bases; one count per fragment per intron).
* Counting unit: unique fragments (every supporting mate NH:i:1), as for the calibrated classes.
* Per unit and library a fragment is counted once per category even if it spans several introns of the category
  (distinct fragment ids). Per-intron counts are reported separately; their sum can exceed the distinct count.
* No BAM is re-read, nothing is re-aligned.

## R2 Scorable part of a model

Only exons on WBPS19 contigs (`pathogen_TSM_*`) are scored. A gap between an exon on one contig and an exon on
another contig, and every part of a model on another assembly (`MIEF*`, completed models), cannot be crossed by a
spliced alignment to the WBPS19 assembly: such introns are counted as `n_introns_not_scorable`, never as zero
evidence.

## R3 (a) Coding introns of the selected model

The gap between two consecutive exons (transcript order) of the selected model on the same WBPS19 contig, when the
CDS continues on both sides of the gap. For round-1 catalogue models `cds_exons` are CDS, so every gap is a coding
intron. For round-2 models the CDS is the first `cds_length` nucleotides of the transcript-ordered exons; a gap that
lies wholly downstream of the CDS end (or upstream of its start) is an annotated UTR intron of the selected model and
goes to (b) without the support filter of R4(iii).

## R4 (b) UTR introns of the same transcript

Annotated UTR introns of the selected model (R3) plus every junction that meets all of:

1. **Inside a UTR window.** 3' window: from the first base after the stop codon (the last CDS base; + 3 bases when the
   stop codon lies outside the annotated CDS, `stop_after_cds`) to 2,000 bp downstream. 5' window: from 2,000 bp
   upstream of the start codon to the base before it. Both ends of the junction must lie inside the window. A 3'
   window exists only if the selected model has a stop codon on a WBPS19 contig; a 5' window only if it has a start
   Met on a WBPS19 contig (a 3' fragment has no 5' window, a 5' fragment no 3' window, a model completed on another
   assembly no window on the side that continues there). 2,000 bp is the locus +- 2 kb window of the expression
   team and of the gene-model team, fixed here in advance.
   The window stops 1 bp before the nearest base occupied, on the same strand, by another gene: any WBPS19 gene
   (span in `egg_evidence_genes.tsv`) other than the unit's own gene and the genes overlapping the selected model's
   CDS span, and the CDS span of the selected model of any other unit.
2. **On the gene's strand, canonical.** Splice dinucleotides canonical on the gene strand (GT-AG, GC-AG or AT-AC
   read on that strand; `dinuc_fwd` of the genome-wide junction table, reverse-complemented for minus-strand genes),
   and the junction's strand call (`strand`, from XS) equal to the gene strand.
3. **Minimum support, fixed in advance:** >= 2 unique spliced fragments in >= 1 library of the splice-evidence set
   (`results/expression/splice_evidence/junctions_genomewide.tsv.gz`: 33 libraries at 10 M pairs + the 2 egg
   libraries at full depth; the 10 M egg subsets are not used) - the rule by which the expression team and the
   gene-model team call an intron RNA-supported.
4. **One intron per overlapping set.** If qualifying junctions overlap each other (they cannot both be in one
   transcript), the one with the most pooled unique fragments (same pool) is the UTR intron; ties: smaller start,
   then smaller end. The others go to (c) as `alternative_utr_junction`. Non-overlapping qualifying junctions are
   all UTR introns (a UTR may have several).

## R5 (c) Other junctions inside the gene span (listed, not classed)

Gene span = the CDS span of the selected model on each WBPS19 contig extended by its windows as truncated in R4.1.
Every junction with >= 1 unique egg fragment in either library whose two ends lie inside the gene span and that is
neither (a) nor (b) is listed with its counts and a reason: `inside_coding_span_not_model_intron`,
`utr_window_below_support`, `utr_window_not_gene_strand_or_noncanonical`, `alternative_utr_junction`. They never
enter a class.

## R6 Classes (same function, same thresholds, same background logic; not re-tuned)

* Function: `rna_levels` of `workflow/06_expression/17_egg_evidence_classes.py`, taken from that script's source.
  S = `S_chosen` of `egg_spliced_threshold.tsv` (1), K = `chosen_K` of `egg_spliced_support_ladder.tsv` (5): strong =
  >= K in each library; replicated = >= S in each, < K in the weaker; one library = >= S in exactly one.
* **`egg_rna_evidence_selected_model`** (the class for every family statement): assigned on the distinct unique
  fragments over (a) + (b) per library.
* **`class_coding_introns_only`**: the same function on (a) alone.
* Not assessable (`not_assessable`): a WBPS19 gene unit whose gene is not assessable in `egg_evidence_genes.tsv`
  (salmon-collapsed identical gene, rDNA / mtDNA-like region, exons not uniquely mappable); gene-less loci are
  assessable, as in the locus table of step 17.
* **Single-exon models stay "cannot be scored"**: a selected model without a scorable coding intron gets
  `not_assessable_single_exon` in both classes, even if UTR-intron fragments are listed for it.
* Proven / probable 3' or 5' fragments are scored on the introns they have and carry their `fragment_flag`.
* Coverage scale for consumers that use it (module 14): `egg_evidence_class_selected_model` = function `combine` of
  step 17 with the per-library "spliced" flag replaced by (a) + (b) >= S and the exon-coverage flags of the WBPS19
  gene unchanged (`egg_evidence_genes.tsv`); WBPS19 gene units only. Exon coverage is not recounted on the selected
  model; it is DNA-dominated, not RNA evidence, and no sentence may rest on it.
* Units whose selected models share a scored intron (a joined model and the fragment it contains) each get the class
  of their own model; the shared units are named in `shared_evidence_units`, and every tally gives units and
  distinct genes (units joined through shared introns counted once).

## R7 Cysticercus libraries (descriptive)

The same (a) / (b) / (c) assignment is applied to the 31 cyst / scolex / bladder-wall libraries and the second
study's library with the counts of `junctions_genomewide.tsv.gz` (10 M pairs each; unique fragments per intron; that
table has no fragment ids, so per-unit values are sums over introns). Reported per stage group; no class.

## R8 Background check (declared in advance; reported, does not change the rule)

Expected number of spurious UTR introns: density of junctions meeting R4.2-R4.3 with egg support (>= 1 unique
fragment in an egg library) whose both ends lie in WBPS19 space >= 2 kb from every WBPS19 gene, per bp, times the
total length of the UTR windows of the 95 units. Reported beside the counts.

## R9 Two rule quirks found in round 2 (documented as they are, not changed)

* Q1 `rna_levels` assigns `no_spliced_read_multiexon` when the larger library count is < S, while the definition
  says 0 spliced fragments; identical while S = 1. Under this rule S is still 1: no effect.
* Q2 class e1 (`egg_evidence_class`) is assigned when the local background is not assessable (`locally_enriched` =
  `not_assessable` counts as not enriched). It only acts on genes without spliced evidence; any gene whose coverage
  class (R6) falls back to e1 under the new counting is listed in the report.

## R10 Outputs

`results/expression/r2_egg_splice_selected_models.tsv` (unit x egg library), `..._introns.tsv` (per junction),
`r2_egg_splice_selected_models_classes.tsv` (per unit: old class on WBPS19 introns, new class, coding-only class,
reason for any change), propagated by appended columns (existing columns keep their meaning) into
`gene_stage_summary.tsv`, `egg_evidence_family_loci.tsv`, `egg_family_evidence_by_class.tsv`, the figure data of
module 06, `SUMMARY.md`, module 14 and the egg columns of the family member table.

## DEVIATIONS

D1-D3 were settled while writing `31_egg_splice_selected_models.py`, before its first run (2026-12-13 ~06:45);
D4 and D5 were made after it and change no junction assignment, count or class (checked by comparing the tables).

* D1 (clarification of R4.1, no count seen when decided). "The CDS span of the selected model of any other unit" is
  read like the WBPS19 genes of the same sentence: a unit whose selected-model CDS span OVERLAPS this model's CDS
  span is not a blocker (it is the same gene, e.g. the joined model TsM_000085200 + TsM_000120000 and the 3'
  fragment TsM_000120000 share exons on contig_02710; read literally, each would empty the other's 3' window).
* D2 (label only). R5 lists four reasons for (c); junctions with one end inside the CDS span and the other in a UTR
  window or beyond it (or inside the span but in neither) get the fifth label `crosses_cds_boundary_or_window_edge`.
  Assignment and counts are as R5 says.
* D3 (cosmetic). The header says "Written 2026-12-13T06:24"; the time recorded with the sha256 is 06:23:19.
* D4 (descriptive column, added after the first run). The intron table gains `distance_from_cds_end_bp` (bp between
  the stop / start codon and the nearer end of a UTR intron); no rule input.

* D5 (implementation fix, after the first run, found by the fixture test). A UTR window is clipped to its contig
  (1 .. contig length). Unclipped, windows of models near a contig start ran to negative coordinates; that only
  inflated `utr_window_bp_total` of R8 (270,863 -> 229,821 bp) and the `utr_windows` text of 36 units; the intron
  table, the counts and the classes are byte-identical before and after.

The R8 background check (declared above) gave, for the record: 589 qualifying junctions with egg support in 47.2 Mb
of WBPS19 space >= 2 kb from every gene, 12.5 per Mb, i.e. 2.87 expected in the 229,821 bp of UTR windows (0.55 for
junctions with >= 5 unique fragments in both egg libraries; descriptive, computed outside the script). Those intergenic junctions are spliced RNA of
unannotated transcripts, not DNA background, so the figure bounds mis-assignment, not false RNA evidence; it is
discussed in the report, and the rule is not changed because of it.
