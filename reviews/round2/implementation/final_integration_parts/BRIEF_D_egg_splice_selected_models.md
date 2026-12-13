# Brief D - egg splice evidence on the SELECTED gene models (review S-006), module 06 / 14 propagation

Read first: `COMMON_RULES.md` (this directory; binding, incl. the addendum). Then
`figures/review/science/REVIEW.md` and `issues.tsv` (row S-006 in full; also any other row about Fig 6 / Table 3 /
egg evidence / stage), `reviews/round2/triage/triage_value.md` (section 3 "Egg evidence: 'only TSOL18'", claim 6 in
section 6, limitation 10, section 8 "Stage"), `workflow/06_expression/README.md`, `results/expression/SUMMARY.md`,
`reviews/round2/implementation/team_models_comparative.md` (section 3: L084, L060, TSOL18 curated model;
`results/integrated/gene_models/R2_GENE_MODELS_REPORT.md`, `family_member_table.tsv` + data dictionary,
`r2_model_evidence_classes.tsv`), `REPORT_B.md` (module-14 fragment rule; gene-model plug-in tables),
`workflow/REGENERATE.md` (what is cheap; what must never be re-run), `reviews/round2/implementation/team_reproducibility.md`
section 3 row S3-22 (two rule quirks of module 06 that were found and NOT changed).

## The problem (confirmed by the lead from the review's evidence; verify it yourself first)
The egg evidence of family genes is counted on the introns of the WBPS19 annotation, including the WBPS19 TSOL18
model that the study itself shows to be wrong. The headline "TSOL18 is transcribed in eggs (1,165 and 3,114 unique
spliced fragments)" = 4,279 fragments = 271 at intron 1 (1895-2087) + 0 at the wrong WBPS19 intron 2 (2394-2956) +
4,008 at junction 3007-3084, which the curated 130-aa model places in the 3' UTR: 94 % of the count sits on a 3'-UTR
intron. The curated coding intron 2394-2951 carries 3,264 fragments; per the reviewer the coding introns of the
curated model carry 1,201 and 2,334 fragments in the two libraries. TSOL16A (TsM_000130200): 1 and 0 fragments on its
annotated introns -> class "spliced, one library", although 185 unique spliced fragments lie on a 3'-UTR intron
(5801-5879) that its annotation lacks. So the class of a gene depends on whether its annotation happens to contain a
UTR intron, and numbers are quoted for a model the paper calls wrong.

## Your ownership
`workflow/06_expression/**`, `results/expression/**`, `workflow/14_host_interface/**`, `results/host_interface/**`,
and - only for the egg-evidence columns - `workflow/11_integration/gene_models/e08_member_table.py`,
`e08_dictionary.py`, `e09_report.py` and their outputs in `results/integrated/gene_models/` (re-run that chain with
`workflow/11_integration/gene_models/run_all.sh`; it is cheap and reuses its tool cache; two runs must give identical
files). Other agents now: A2 (module 11 keys/lint; it reads your tables at run time - keep existing column names and
file names stable, APPEND new columns), C2 (module 12). Do not edit module 11 scripts outside `gene_models/`, nor
modules 12/13/18, nor `figures/`.

## Tasks
1. **Write the rule BEFORE recounting** (`workflow/06_expression/docs/r2_egg_splice_rule.md`, with a timestamp and
   sha256 recorded before any new count is produced; later departures go into a DEVIATIONS section). The lead's
   requirements for the rule:
   - evidence is counted on the SELECTED (evidence-graded) model of each family gene / locus - the model named in
     `results/integrated/gene_models/` (curated where curated, e.g. the 130-aa TSOL18 model; r2 fragments and joined
     models as graded) - not on the WBPS19 annotation where the two differ;
   - per gene and library report SEPARATELY: (a) unique spliced fragments on CODING introns of the selected model;
     (b) on UTR introns of the same transcript (including a UTR intron absent from the annotation, if it is inside the
     gene span, on the gene's strand, with canonical splice sites, and reaches a minimum support you fix in advance);
     (c) other junctions inside the gene span (alternative / unassigned), listed, not classed;
   - the class thresholds of the calibrated egg rule are NOT re-tuned (same numeric thresholds, same background
     logic); state explicitly on which count the class is assigned. Lead's expectation, to be argued in the rule file
     from what a spliced fragment proves in libraries that are mostly genomic DNA (a spliced fragment over any intron
     of the transcript is mRNA evidence for that gene): class on (a)+(b), and the coding-only class (a) reported
     beside it as `class_coding_introns_only`, so that no gene's class depends on whether its annotation contains a
     UTR intron and the reader still sees what rests on coding introns. If you conclude differently, say why;
   - single-exon models stay "cannot be scored"; proven 3' fragments are scored on the introns they have and carry
     their fragment flag; nothing is said about protein-level expression;
   - the two rule quirks found in round 2 (`rna_levels` "< S" vs 0; class e1 when local background is not
     assessable) are documented in the rule file as they are; do not change them unless they change a class under the
     new counting - then report the affected genes.
2. **Recount from caches only** (HISAT2 BAMs / junction and fragment tables under `data/rnaseq/` - find what
   `28_locus_evidence.py`, `29_summary.py`, `17_egg_evidence_classes.py --loci-only`, `21_loci_models.py` use; the full
   step 17 re-maps with salmon and must NOT be re-run; if spliced fragments must be recounted from BAMs, do it for the
   family loci only, one thread, nice 10, env `adhesome-quant`). Produce
   `results/expression/r2_egg_splice_selected_models.tsv` (one row per family gene/locus x egg library: selected model
   id, n coding introns, fragments on coding introns, on UTR introns, other junctions; per-intron detail in
   `r2_egg_splice_selected_models_introns.tsv`) and the per-gene class table (old class on WBPS19 introns, new class,
   coding-only class, reason for any change).
   Verify the reviewer's numbers independently from the BAMs/junction tables: TSOL18 271 / 3,264 / 0 / 4,008 / 440 and
   the per-library split 1,201 and 2,334 on the curated coding introns; TSOL16A 185 on 5801-5879.
   Also apply the same counting to the cysticercus libraries if the same tables feed "some members are transcribed in
   cysticerci" - only if it is the same cheap code path; otherwise state that those counts remain on the annotated
   introns and list which genes have a selected model that differs from WBPS19 (the possible effect).
3. **Propagate**: the egg-evidence class columns that module 06 exports (`gene_stage_summary.tsv`,
   `egg_family_loci_vs_splice_evidence.tsv`, the tables behind `results/expression/SUMMARY.md`,
   `fig_egg_evidence` data), `results/expression/SUMMARY.md` (generated by `30_summary_md.py` - change the generator),
   module 14 (`egg_specific_secreted*.tsv`, `SUMMARY.md`, `egg_results.fragment.md` via their generators; keep agent
   B's fragment rule working), the egg columns of the family member table (Table 3 input) and the gene-model report.
   Keep old column names valid where module 11 reads them (same meaning or clearly superseded: if the meaning of an
   existing column changes, keep the old values in `<name>_wbps19_introns` and tell the lead). Old outputs go to the
   module's `superseded/r2_*` directory as the other teams did.
4. **Report old -> new** (`final_integration_parts/egg_evidence_old_vs_new.tsv` and in your final message): the TSOL18
   headline counts (old 1,165 and 3,114; new: coding introns of the curated model per library, and the total with
   UTR introns); TSOL16A; the class counts "4 strong / 1 replicated / 3 one-library" (or whatever the current tables
   say - find the exact current statement and keys) -> new; the list of genes whose class changed and why; whether
   the triage statement still holds as worded: "the claim rests on spliced fragments; three other OAF models also
   reach the strong spliced class, mainly in the second library; the text gives their counts and does not say 'only
   TSOL18'"; the exact supported sentence for the paper (never "only TSOL18 is expressed in eggs"; never a stage call
   for members without evidence); whether the exon-coverage-above-background statement for TSOL18 is affected
   (the triage notes the coverage null ignores copy number: 4,434 exon fragments against an unscaled null of 4,241 -
   leave that analysis as it is, just make sure no sentence relies on it).
5. **Regeneration rows**: deliver `final_integration_parts/regenerate_steps_additions_D.tsv` (same columns as
   `workflow/regenerate_steps.tsv`; do not edit that file) for the new/changed cheap steps of module 06 and 14 with
   their pass and order, and prove that running your chain twice gives identical bytes. Tests: add tests for the new
   counting rule on a small fixture (`workflow/06_expression/tests/`), run module 06 and 14 tests.
6. **For the figure team** (do not edit their files): which input tables/columns Fig 6 (egg panel), Fig 5 (TSOL18
   arcs), Fig S14 and Table 3 must now read, old -> new, and the legend facts (composition of the TSOL18 count;
   TSOL16A's UTR-intron fragments).
