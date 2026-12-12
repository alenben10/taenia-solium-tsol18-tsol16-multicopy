# Round 2 triage — scientific value

Handling editor's rulings on the three round-2 reports and on the round-1 points still open. Written 2026-12-12.
This is the second and last improvement round: afterwards the figures are polished and the manuscript is written
from scratch. The test applied to every point is whether acting on it changes a conclusion, removes a flaw a
real referee would certainly attack, or materially raises the contribution. Feasibility and cost are assessed
separately by the second triager.

The table is `triage_value.tsv` (same directory). This brief gives the rulings that need an argument.

## 1. What was ruled on

| source | rows |
|---|---|
| Round-2 points: Reviewer 1 (S1-01 to S1-28), Reviewer 2 (S2-01 to S2-20), Reviewer 3 (S3-01 to S3-29) | 77 |
| Round-1 points carried over: 29 with `final_decision == implement_round2`, plus 8 `implement_round1` points whose response status is "partly" (25 partly and 12 deferred in all) | 37 |
| **Total** | **114** |

| decision | round 2 | carried over | all |
|---|---|---|---|
| `implement_round2` | 43 | 0 | 43 |
| `writing_stage` | 27 | 2 | 29 |
| `figure_stage` | 2 | 4 | 6 |
| `limitation` | 2 | 3 | 5 |
| `owner_decision` | 2 | 0 | 2 |
| `superseded` | 1 | 26 | 27 |
| `reject` | 0 | 2 | 2 |

Accepted analysis and code points by work package and priority (1 must, 2 should, 3 nice):

| work package | 1 | 2 | 3 | all |
|---|---|---|---|---|
| WP2-A family boundary, specificity, structure | 4 | 2 | 0 | 6 |
| WP2-B TSOL18/TSOL16 locus and read-based copy number | 9 | 4 | 0 | 13 |
| WP2-C gene models and nomenclature | 3 | 2 | 0 | 5 |
| WP2-D single source of truth and reproducibility | 4 | 5 | 2 | 11 |
| WP2-E locus layer | 0 | 2 | 1 | 3 |
| WP2-F cross-species and comparative items | 3 | 2 | 0 | 5 |
| all | 23 | 17 | 3 | 43 |

Three notes for reading the table.

- The 43 accepted rows are about 38 tasks: several pairs are one task seen by two referees (S1-02 with S3-13;
  S1-05 with S2-05; S1-16 with S2-06; S1-18 with S3-14; S1-08 with S1-19).
- Only two rows are rejected outright, but most of the cutting is inside accepted points, where a request was
  reduced or replaced by a wording. Section 4 lists what is not done.
- For `superseded` rows the superseding id is in `merged_with` as `superseded_by=…`. All 26 carried-over rows
  marked so are covered by a round-2 point; none is silently dropped.

The 27 round-1 writing-stage points and the 4 round-1 owner items were not re-ruled and stand. S3-06 renews the
owner item R3-01 (commit and tag).

**Checks made for these rulings.** Where a ruling hinges on a referee's factual claim, the claim was checked
against the files. All of the following were confirmed: the Y69 read counts per library (S2-01); the flank of
the TSOL18 unit at about two copies in the authors' own depth table (S1-01); the copy-number likelihood (S1-02,
S3-13; recomputed); the *T. multiceps* unit spacing (S1-05, S2-05); the bridging unit of the family boundary
(S1-08; from the referee's output on the authors' edge table); two, not three, synteny groups with positional
evidence in two genera (S1-28); the family-share ratios (S1-15); the split EST at L084 (S2-03); the gaps in the
synonym table and writing rules (S2-09, S2-10); the self-reads of the integration module and the ignored
baseline path (S3-01, S3-02); 55 against 42 OAF labels in the module-08 table (S3-04); and the identical
medians in the recall table (S3-15). No referee claim that was checked turned out wrong. Not re-checked: read
mapping, k-mer counts, the EST BLAST against contig_01079, and the Zambian egg-library counts (0/171), which
are Reviewer 2's own.

## 2. The must-do list, ranked

Rank follows dependency first, then what is at stake. Items 1 and 2 gate everything else; items 3 to 9 can run
in parallel in their work packages.

| rank | task | points | package | why it is a must |
|---|---|---|---|---|
| 1 | Commit and tag the tree as it stands | S3-06 | owner | The state the referees reviewed must be recoverable before round-2 changes begin. One to two hours. |
| 2 | Freeze family membership in one table read by every module; regenerate the stale module tables and figure data; make the integration run from an empty output directory | S3-04, S3-01, S3-02 | WP2-D | Five planned figures would be drawn from files that carry 55 OAF genes where the rule gives 42. Every other package reads this table. |
| 3 | TSOL18 locus: state what the reads show, draw the locus figure with junction evidence, replace "N = 5" by a joint likelihood, add the k-mer estimate as a second method | S1-01, S1-02, S3-13, S1-03 (parts a, d) | WP2-B | The headline claims an arrangement and a number that the authors' own tables contradict. |
| 4 | Y69 and TSOL16B counts in all material, including the libraries where Y69 is absent | S2-01 (with S1-04, S2-02 in the text) | WP2-B | "Present in every isolate, not alleles" is contradicted by the authors' data, and vaccine and PCR-survey readers would act on it. |
| 5 | Gene models graded with cross-contig evidence; L084 re-modelled; complement stated as annotated models with fragment flags | S2-03, S2-04 | WP2-C | A round-1 fix put a wrong model into a main figure; a published cDNA (Tsol15) shows it. |
| 6 | Family boundary: bridge sensitivity reported as a band; held-out specificity; check of the pooled row of the recall table | S1-08, S1-09, S3-15 (with S1-10 in the text) | WP2-A | The boundary towards *Mesocestoides* rests on one unit the rule itself rejects; "zero false positives" holds by construction; the central recall estimate may come from the wrong row. |
| 7 | Cross-species comparison of the 18K unit, *T. solium* against *T. multiceps* | S1-05, S2-05 | WP2-B | Minutes of compute turn two tentative observations into the paper's second strongest result. |
| 8 | Read-based dosage re-joined to the round-1 loci; p-values removed from the read module and from every table | S1-18, S3-14 | WP2-B | A headline number stands on a superseded locus list; the inference policy is applied unevenly. |
| 9 | Positional absence in *H. microstoma* moved into the family result; synteny count corrected to 2; family-share sentence corrected | S1-11, S1-28, S1-15 | WP2-F | Existing tables; they upgrade the weakest headline row and remove two statements that are wrong as worded. |
| 10 | Structure comparison of the boundary cases, with the decision rule fixed beforehand | S1-13 | WP2-A | Decides whether the family is "of the Taeniidae". CPU now for 100-aa units; GPU from 13 Dec. |
| 11 | Synonym table completed; family name fixed | S2-09 (with S2-10 in the text) | WP2-C | Two hours; the names must stop changing before writing. |
| 12 | Final freeze: re-run the integration from a clean state, tag | S3-05, S3-06 | WP2-D, owner | Writers and the figure team work only from the tagged state. |

The "should" list, in order of value: cross-species read-based copy number (S2-06 with S1-16); composition of
the collapsed sequence and the k-mer spectrum (S1-07, S1-03 parts b and c); stable bipartitions by composition
(S1-12); spliced-read check of the mixed-architecture models (S1-14); TSOL16 mate-link table (S1-20); published
results and conservation columns of the member table (S2-18, S2-19); the *D. caninum* contamination table
(S1-23); the locus layer (S3-07, S3-08); the real stage graph, v2 documentation, accession table, environment
diffs and reduced tests (S3-03, S3-12, S3-25, S3-23, S3-22). Deposit is the owner's (S3-24).

## 3. Rulings where the referees disagree with each other or with the evidence

**TSOL18 copy number: "5", "4–5", "four or five", "about 4 to 6".** The brief says 5 is the only integer that
fits every library. Reviewer 1 says 4–5 complete units, Reviewer 3 four or five, Reviewer 2 about 4 to 6.
Recomputed from `af_depth_compatibility.tsv`: with the authors' own likelihood summed over the five libraries,
N = 4 lies 1.2 log units below N = 5; with the between-library spread (0.31 log2 units), or with the GA IIx
ratio divided by 1.3, N = 4 is the maximum. The pooled Y69 fraction is 112/459 = 0.244, which fits one copy in
four (P = 0.79) and not one in five (P = 0.02). **Ruling: "4–5 complete units per haploid genome"; no integer
anywhere.** The 6.5 (unit) and 8.0 (coding sequence) of the GA IIx library are shown only as that library,
beside its GC diagnostic, so "4 to 6" is not used. The text adds that copy number may differ between genotypes.

**TSOL18 arrangement: "tandem array" or not.** Reviewer 2 accepts "a head-to-tail tandem array" and proposes it
for the title; Reviewer 1 shows that one array of five units does not fit the reads. The authors' own table
decides: the flank beside the unit reads at 2.2 copies (1.8–3.0) and is at ≥ 1.5 in every library. **Ruling:**
units "joined head to tail" and a "tandemly repeated unit" are supported; "a tandem array of five units" is not.
The locus also holds two unit-to-flank ends and two inverted flank–unit junctions, and its order is unresolved.
"Tandem" is never applied to TSOL16, which is not a head-to-tail repeat of its contig (S1-20).

**H69Y: "every isolate" against absent in some material.** Reviewers 1 and 2 agree against the brief, and the
authors' table confirms them: Y69 on 22–30 % of reads in the Mexican libraries and Peruvian genotype 1; 0/13 in
Peruvian genotype 2; 0/12 in the Zambian genomic run; Reviewer 2 adds 0/171 fragments in the Zambian egg
libraries. Reviewer 1 counts "two unrelated genotypes" with Y69, Reviewer 2 "three"; both describe the same
libraries (two Mexican genotypes that differ little, one Peruvian). **Ruling:** the wording of S2-01. "Copies,
not alleles" and "every isolate" are removed: a difference between copies can also be a presence/absence
difference between isolates.

**TSOL16B: "re-interpreted as a copy".** The primary paper (Gauci & Lightowlers 2003) already reported two
*tsol16* genes. **Ruling:** the study confirms them and shows both collapsed onto one locus; no novelty claim.
The published TSOL16B is not recovered exactly (its third, synonymous difference is in no read), so the text
says "a copy carrying the two coding differences of TSOL16B".

**Cross-species copy number: required or optional.** Reviewer 1 requires it only if cross-species size
statements stay; Reviewer 2 calls it the most valuable addition and not required. **Ruling: priority 2, first
among the "should" items.** It is not needed for a sound paper, but it is the one addition that turns a
*T. solium* result into a statement about taeniid vaccine antigens, and there is no later round. Order:
*T. multiceps* (positive control; settles "3 or 12"), *T. saginata* (18K copy number; do both published TSA18
forms occur in one worm?), *T. asiatica*. *E. multilocularis* is dropped. It must not delay a priority-1 item.
If it is not done, the loci table goes to the supplement and no sentence compares family size between species.

**Selection analysis.** Round 1 asked for it twice; Reviewer 1 now withdraws the request and Reviewer 2 says
drop it. **Ruling: not done**, in any form. Sequences from collapsed arrays are mixtures of copies and dN/dS on
them is not interpretable. One Discussion sentence says so.

**Structure comparison: required and large, or optional and small.** Reviewer 1: required, about 1,400
structures, 3–4 days. Reviewer 2: optional, named members and boundary cases, one day. **Ruling: required, in a
reduced set aimed at one question** — are the *M. corti* candidates members? — with the decision rule written
down before any structure is predicted. The reason is S1-08: the boundary is a 2-bit case, and the family name
and title depend on it. If the result is inconclusive, the paper stays sound with "undecided by sequence and by
predicted structure".

**Family rule: change it or freeze it.** Reviewer 1 suggests making the reference class a fixed point of the
rule or changing the linkage; Reviewer 3 needs one frozen membership table before any figure. **Ruling: the
rule is not re-tuned** (floor 32 bits, margin 10). Moving a threshold on a 2-bit case in the last round is
worse than stating the band (28–32 bits), and counts in *Taenia* do not move with floor or margin. The
*M. corti* group becomes a third state, "undecided by sequence".

**Locus layer: finish it or drop it.** Reviewer 2: not worth pursuing as a result. Reviewer 1: scope control;
do not let it delay writing. Reviewer 3: unfinished, with two must-fix items. Section 5 gives the position; the
two must-fix flags become priority 2, each with a fallback wording.

**TMbed on the remaining species; host-similarity cut-offs.** Reviewer 3 offers "run it or drop the statement"
for both; Reviewer 2 says drop. **Ruling: no analysis.** Cross-species statements move to the
topology-independent layer, on which the conclusion holds (log2 ratio 0.14 against 0.11 strict). The
host-similarity counts leave the paper; "no adhesion-domain gene has high identity to a host protein over its
full length" stays.

**"EG95-type genes in *T. solium*" as a main result.** The round-1 triage expected this. The evidence went the
other way: the clade is stable but contains neither EG95 nor EM95 and is not syntenic between genera. **Ruling:**
not a result; the name is not used.

**18K clade: "supported" or "not stable".** Reviewer 1 would treat it as supported (7 of 7 runs, minimum UFBoot
92); the authors' criterion (UFBoot ≥ 95) excludes it. **Ruling:** report the numbers; do not change the
criterion after the fact.

**Adhesion and localisation in the literature.** Reviewer 2 corrects their own round-1 statement: adhesion was
also reported for the 45W type of *T. saginata*, and a second paper reports surface staining of activated
oncospheres. **Ruling:** both camps cited, the disagreement stated (S2-10).

**Egg evidence: "only TSOL18".** Reviewer 2 accepts "only TSOL18 has both replicated spliced reads and exon
coverage above background"; Reviewer 3 shows that the coverage null ignores copy number. In egg library 1
TSOL18 has 4,434 exon fragments against an unscaled null of 4,241. **Ruling:** the claim rests on spliced
fragments (1,165 and 3,114). Three other OAF models also reach the strong spliced class, mainly in the second
library; the text gives their counts and does not say "only TSOL18".

**Where these rulings depart from a referee's must-fix flag.**

| point | flag | ruling | reason |
|---|---|---|---|
| S1-07 | must | priority 2 | Fallback wording exists; genome size is a secondary claim. |
| S1-12 | must | wording now; tabulation priority 2 | The must is deleting the monophyly count. |
| S1-14 | must | wording now; check priority 2 | As the referee states. |
| S1-17 | must: test or remove | remove | The totals serve no claim. |
| S3-07, S3-08 | must | priority 2 | The loci are a supplementary resource; fallback wordings exist. |
| S3-10, S3-11 | must | no analysis | The statements are removed or moved instead. |
| S2-05 | not must | priority 1 | It is half of S1-05. |

## 4. What is not done

Selection analysis of any kind. TMbed on the remaining species. Bit-score re-thresholding of host similarity
and the identity-by-coverage grid. Reciprocal cross-assembly comparison of loci. RepeatModeler2. Leave-taxon-out
recall of the locus caller and a benchmark on the GenBank annotation. Calibration of the divergence simulator
against real pairs. A haplotig test for *T. hydatigena* (its totals are removed). *E. multilocularis* reads. A
targeted search for host-interface loci in the four assemblies. A sequon column and epitope prediction.
Re-analysis of published proteomes. Clade-based transfer of stage calls beyond the 18K and 16K types. The full
1,400-structure set. New rankings for the family-agnostic screen (the existing table is shown). Scripting of
the unrecorded analyses (their sentences are deleted). SignalP 6 and NetGPI remain the owner's choice;
recommendation: decline and keep "predicted" before every topology term.

## 5. Position on the genome-wide translated search

**Supplementary resource and methods validation. Not a core result; not dropped.**

Reasons. No headline claim rests on it: the family loci in all four assemblies come from the family module,
and the copy numbers from reads. The validation shows what the search cannot do: the inherited family label is
confirmed for 6.3 % of clean annotated loci; 38 of 50 found OAF loci are labelled generic FnIII; both gene ends
are within 30 nt for 35 %; a third of loci on truth genes are merged. So it cannot count genes or assign
families. It can do two things: show that the annotation-based census is not missing a large unannotated
component, and serve as a deposited catalogue of domain-confirmed coding loci in four assemblies.

In the paper: one supplementary section, one supplementary table with a row per assembly, and one sentence in
the census paragraph. No per-family locus counts and no presence/absence result between assemblies.

What must still be done, and no more:

1. **Let the search finish** (about the morning of 13 Dec). Nothing in the paper waits for it, and stopping it
   would save under a day.
2. **Fix the rule in writing before the other three assemblies are seen** (S3-07). Ruling, for the owner to
   sign: bit-score anchors (≥ 63 bits; members ≥ 43) with support rule v1. The production E-value rule and
   rules v0 and v2 appear as sensitivity rows; the adhesion-domain set is 281 against 278 / 277 / 268.
3. **Migrate the revised locus code and re-derive the loci of all four assemblies** from the kept hit tables,
   with one code version (S3-07). The reported family of a locus is the Pfam domain family on its translation.
4. **Run the production-equivalent negative control on the reversed WBPS genome** (S3-08), after the structure
   predictions. Without it, the paper says nothing about loci without a gene model.
5. **Report the stratified saturation bound**, and run the saturation check and positive controls on the other
   three assemblies when they are re-derived (S3-09, priority 3).
6. **Deposit** hit tables and loci with the rest (S3-24, owner).

Fallback if time runs out after step 1: WBPS loci under the production rule, described as such, and the other
three assemblies deposited as hit tables only.

GPU order after the search ends: structure prediction (S1-13), then the negative control (S3-08).

## 6. Headline and claims

**Headline.** TSOL18 and TSOL16, the oncosphere antigens of the pig vaccine against *Taenia solium*, are
multi-copy genes collapsed to single loci in all four genome assemblies. Public reads place TSOL18 in a 5.36-kb
unit joined head to tail and present in 4–5 complete copies per haploid genome — a unit conserved in the
*T. multiceps* To18 array — and give about four copies of TSOL16. Both belong to an FnIII-like
oncosphere-antigen family found in every taeniid gene set examined and not detected in 12 other species.

**Title direction.** "Multi-copy TSOL18 and TSOL16 vaccine-antigen genes hidden by collapsed genome assemblies:
the FnIII-like oncosphere-antigen gene family of *Taenia solium*". No "tandem" attached to TSOL16, no
"adhesome", no "conserved", no function word, and no "of the Taeniidae" or "taeniid-specific" unless S1-13
supports it.

**Family name** (ruling under S2-09; the owner may overrule before writing starts, not after): the "FnIII-like
oncosphere-antigen family (OAF; 45W, EG95, 18K and 16K types; the TAF of González et al. 2007)" and, as its
neighbour, the "oncA-like FnIII group". Two named groups, not one family.

| # | claim | wording that is supported | constraints |
|---|---|---|---|
| 1 | The family and where it is found | "OAF units form a single-linkage cluster without non-taeniid units between 35 and 50 bits; the named types join each other at 55–81 bits; generic FnIII domains and a group of small *M. corti* proteins approach the family at 28–32 bits." "No member was called in 12 non-taeniid species; membership of the *M. corti* group is [outcome of S1-13]. The searches would recover fewer than about 30 % (central estimate 5 %) of homologues diverged at the family's rate. At the three array positions tested — two shared by *Taenia* and *Echinococcus*, one shared among *Taenia* species — the bracketed *H. microstoma* interval contains no candidate." | Not "taeniid-specific", "restricted" or "absent"; not "0.051"; not "zero false positives"; no monophyly count. Held-out specificity as n / n with an upper bound. Two, not three, synteny groups with positional evidence in two genera. |
| 2 | Copy number of the vaccine-antigen genes | "TSOL18 lies in a 5,363-bp unit present in 4–5 complete copies per haploid genome and joined head to tail; the locus also contains two unit-to-flank ends and inverted flank–unit junctions, and its order is unresolved." "TSOL16: about four copies; not a head-to-tail repeat of the assembled contig." "Tso31 is at single-copy depth." "The sequence dosage of the family is about 2–3 times the assembled value." | Two methods, read depth and k-mers. No integer. GA IIx values only as that library. Dosage on the round-1 loci; "sequence dosage", not "gene number". No p-values. "Collapsed in all four assemblies" means each has one TSOL18 and one TSOL16 locus. |
| 3 | The 18K unit is older than *T. solium* | "The unit and its neighbouring sequence are conserved in the *T. multiceps* To18 array (5,363 against 5,366 bp; 88 % identity over the full length): a repeated 18K unit predates the divergence of the two species." | A copy number for *T. multiceps*, *T. saginata* or *T. asiatica* only if S2-06 delivers it; otherwise *T. multiceps* is described from its assembly. Never "one TSOL18-type gene" for another *Taenia*. |
| 4 | Differences between copies, and between isolates | "The H69Y and T37M/Y38H forms are paralogous sequence variants, each on a minority of reads (20–33 %) in the genotypes with usable depth. Y69 was not seen in a second Peruvian genotype or in Zambian material, so the copy that carries it may be absent from some isolates." "Confirms the two *tsol16* genes of Gauci & Lightowlers 2003." "A Tso31-like locus is deleted in one Peruvian genotype." | Not "copies, not alleles"; not "every isolate"; not "re-interpreted". "Homozygous differences between the two sequenced genotypes", never "fixed", "diversity" or "population". Zero coding differences is the number expected by chance. "Genotype" and accession, not "isolate", for material of unknown origin. |
| 5 | Gene complement and gene models | "42 annotated gene models carry OAF units (n probable fragments of the same gene; a lower bound for copies)." "The curated 130-aa TSOL18 model is supported by spliced reads; the WBPS19 and GenBank models are wrong." "The L084 locus belongs to a two-domain 45W/Tso31-type gene split across contigs; a single-domain transcript with a signal-peptide exon is documented at L060 only." | Never "42 genes" alone. No "restored" models; no signal-peptide or GPI call for TsM_000120000. "Predicted" before every topology term. Member table with published immunisation and localisation results; no ranking. |
| 6 | Stage, and the wider repertoire | "TSOL18 is transcribed in eggs (1,165 and 3,114 unique spliced fragments)." "Some members are transcribed in cysticerci." "In single libraries of other taeniids, named-type genes are mostly oncosphere-enriched (descriptive)." "The adhesion-domain repertoire is not expanded in Taeniidae (permissive layer, log2 ratio 0.14); C-type lectin genes are few in cestodes and trematodes." | One paragraph for the census; figures in the supplement. Not "only TSOL18 is expressed in eggs". *T. multiceps* oncospheres "hatched"; *E. granulosus* "expressed in activated oncospheres". Nothing about the adult worm. |

For users (Discussion, S2-08): PCR products of TSOL18, TSOL16 and TSO45-type genes are mixtures of copies; a
variant is an allele only if it segregates between isolates; Tso31 is single-copy and invariant in the available
reads; copy number, absence or variation of family members should not be read from the assemblies.

**Guidance for the figure team.** Main figures follow the claims: (1) the family — unit-score band, counts per
gene set, the empty outgroup intervals; (2) the TSOL18 locus — depth, junctions, compatible models, alignment
to *T. multiceps*; (3) copy number with read fractions of Y69 and of the TSOL16B type in every library; (4) gene
structures with spliced-read arcs for TSOL18 and the L084 / L060 pair; (5) stage — egg evidence and the
comparator heat map with named genes. The census heat map, the tree collapsed to stable clades, the
host-interface panel and the expression figure go to the supplement. Nothing is drawn before the consistency
tests of S3-04 pass.

## 7. Limitations for the Discussion

1. The order and phase of the TSOL18 and TSOL16 copies are unresolved; no long reads of *T. solium* are public.
2. Copies diverged by more than 10–15 % are invisible to read depth; dosage is a lower bound for old duplicates.
3. All libraries usable for depth are cyst material; a somatic contribution cannot be excluded. The conserved
   array in the *T. multiceps* assembly argues for a germline structure.
4. Three genotypes with usable depth, one library each (the two Peruvian libraries are one genotype). Library
   and genotype effects cannot be separated; libraries of the same DNA differ by up to a third in collapsed
   sequence; one library has a GC-linked excess at the TSOL18 locus.
5. Copy content may differ between isolates; there is no population sample; the provenance of the Peruvian
   material is unverified.
6. The gene complement is a set of annotated models: some are fragments of one gene on different contigs, some
   stand for several collapsed copies, many are supported by homology only. Topology calls are predictions.
7. Absence outside Taeniidae cannot be shown: unit detection uses the family's own profiles, recall is low for a
   homologue diverged at the family's rate, and positional evidence covers three array positions in one outgroup.
8. Cross-species gene and locus counts are limited by assembly and annotation (unless S2-06 is done).
9. No selection analysis is possible on collapsed arrays.
10. Stage: no oncosphere or adult RNA-seq of *T. solium*; stool-derived eggs of unknown maturity, mostly genomic
    DNA; single-exon genes cannot be scored; comparator evidence is single libraries of other species; the
    pairing of scolex and bladder-wall libraries is unknown; one EST library has a conflicting stage label.
11. Phylogeny: units of about 100 columns; few stable clades; nothing on timing or on orthology between types.
12. Census: annotation-based; counts for promiscuous domains are lower bounds; species are not replicates.
13. Genome-wide loci carry no family label, boundaries or gene count; their recall estimate is partly circular.
14. No experiments: no localisation, binding or immunisation data. Published proteomes were not re-analysed.

## 8. Claims the paper must not make

**Copy number and arrangement.** A single tandem array; an integer copy number; "N = 5"; 6.5 or 8.0 as the end
of a range; "tandem" for TSOL16; "one TSOL18-type gene" in another *Taenia*; "gene number" for read dosage.

**Variation and the vaccine.** "Copies, not alleles"; "present in every isolate"; "variation is paralogous, not
allelic" as a general statement; that published variants are artefacts; which copy the vaccine represents;
antigenic consequences of H69Y; vaccine escape; that the antigens are conserved between isolates on the
strength of this study; "fixed differences", "diversity", "population", or Mexico against Peru as geography;
that TSOL16B was "re-interpreted".

**The family.** "Taeniidae-specific", "restricted to" or "absent outside" Taeniidae; "zero false positives";
recall "0.051"; monophyly of the OAF; "EG95-type genes in *Taenia*" or orthology between named types; order or
timing of duplications; independent expansions; "species differences in family size are genome-wide"; relative
family size between species from assemblies; anything about selection.

**Genes and proteins.** "42 genes" without "annotated models"; "restored" models as protein predictions; a
signal peptide or GPI anchor for TsM_000120000; topology without "predicted"; function, adhesins, surface
location, "candidates", "targets" or any ranking.

**Stage.** The stage of *T. solium* members other than TSOL18 from *T. solium* data; "only TSOL18 is expressed
in eggs"; anything about the adult worm; "enriched" for *E. granulosus*; "activated" for the *T. multiceps*
oncosphere library.

**Census, statistics, loci.** "Adhesome" in title or abstract; "depletion in parasitic flatworms"; "no host
homologue" or counts by E-value; strict cross-species values in the main text; "pre-specified"; any p, q or z
value for comparisons of loci, families or species; per-family locus counts; loci without a gene model unless
the negative control has run; presence or absence of loci between assemblies; thresholds called "published".
