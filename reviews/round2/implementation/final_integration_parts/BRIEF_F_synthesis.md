# Brief F - the frozen synthesis for the writers: `results/integrated/SYNTHESIS.md` (template + keys, lint clean)

Read first: `COMMON_RULES.md` (this directory; binding, ALL addenda). Then, completely:
`reviews/round2/triage/orchestrator_rulings.md` (BINDING, incl. rulings 10-14 and the owner decisions),
`reviews/round2/triage/triage_value.md` (sections 5-8: locus-layer position, headline, the six claims with supported
wording and constraints, the 14 limitations, the must-not list), the six team reports
`reviews/round2/implementation/team_*.md` (sections "sentences the paper may use"), and in this directory
`REPORT_A1.md`, `REPORT_A2.md`, `REPORT_B.md`, `REPORT_C.md`, `REPORT_C2.md`, `ruling10_estimate_check.md`,
`read_values_old_vs_new.tsv`, `REPORT_D.md`, `egg_evidence_old_vs_new.tsv`, `membership_change_decisions.tsv`.
Then the current template and renderer: `workflow/11_integration/synthesis_template.md`, `10_render_synthesis.py`,
`11_lint_summaries.py`, `numbers_lint.py`, `summary_number_claims.tsv`, `list_keys.py`, `README.md`.

## How you work (important)
Another agent (R) is regenerating `results/` IN PLACE and edits module-11 files during this wave. You therefore work
in a SCRATCH COPY: copy `workflow/11_integration/` to `<scratch>/f/11_integration/` (scratch =
`/tmp/claude-1000/-media-berg-ba5636bc-c880-4dcb-99bf-7ff8711e8633-taenia-solium-adhesome/90d1919d-1495-4f51-86d0-fc449d5062c5/scratchpad/f/`),
render and lint there with outputs in scratch (`ADHESOME_INTEGRATED_OUT` / `--outdir`; find how A2 tested:
REPORT_A2). Do NOT edit any file under the repository's `workflow/` or `results/` in place. Deliver:
- `final_integration_parts/synthesis_template.final.md` (the complete new template, `{{key}}` placeholders only -
  no typed number that is a result; method constants are allowed where the allow-list rule covers them);
- `final_integration_parts/synthesis_template.final.NOTES.md`: any new key you need that does not exist (name,
  definition, source table - prefer existing keys of the 4,091-key table: integrated + module tables imported by
  reference, names unchanged; `python -B workflow/11_integration/list_keys.py` or the scratch `key_numbers.tsv`),
  any claim / allow-list row to add, any renderer change needed (as a patch file against the current file), and the
  exact render + strict-lint command you ran with its result. The lead swaps the template in after R has finished.
Key VALUES may still move slightly during R's regeneration and after phase B (locus numbers: four assemblies,
negative control): never rely on a value, only on key names; everything about the Peruvian assemblies, the four-way
comparison and the negative control must be written so that it renders correctly BOTH as `pending_phase_B` and with
numbers (use the gating the renderer already has, see REPORT_A1).

## What the document is
The authoritative results brief of the FINAL study, from which the manuscript is written from scratch (the 2024
draft was never circulated: the paper is not a correction of it). Readers: the manuscript writers and the figure
team. Order and content:
1. **Status block**: freeze id + sha256, regeneration stamp, key count, what is pending (phase B items).
2. **Headline and title direction** exactly as `triage_value.md` section 6 words them, updated ONLY where a ruling or
   a round-2 result requires: TSOL18 copy number by ruling 10 - but note `ruling10_estimate_check.md`: the ruling's
   numbers correspond to two different METHODS; use the sentence the tables support (value of key
   `r2read_headline_tsol18_copy_number`: "4-5 complete units per haploid genome by the joint estimate from read depth
   and the Y69 read fraction across five libraries (4.3, 3.6-5.2); the mapping-free 25-mer estimate from the three
   Illumina libraries taken alone gives 5-7 (4-7 without the GC-biased GA IIx library)") - both halves ALWAYS
   together, no single integer anywhere; the arrangement statement of the read team (units joined head to tail, not
   one array with one flank; compatible model = two inverted arms of head-to-tail units with a flank at each outer
   end; arm sizes and order unresolved); cross-species copy number included with the T. multiceps control accepted
   and its caveat (ruling 11: the assembly's ten units in two arms are not supported by reads; state the libraries
   each species really rests on - REPORT_C2 item 9 says T. multiceps is one short-read run plus three PacBio runs:
   write what the tables say and flag the difference from the ruling's "two libraries" in the NOTES file);
   "published variants are copies" limited by ruling 12 (TSA18 negative result, exact counts from REPORT_C2);
   genome size by ruling 13.
3. **The claims** (the six of triage_value.md section 6, in that order, plus the locus-layer supplementary item):
   for each - the supported wording (exactly as ruled; where a round-2 result changed a number or a clause, the new
   wording, marked "restated in round 2"), the numbers by key, the evidence files (paths), the strength
   (strong / moderate / descriptive / hypothesis), the constraints ("not to be written"). Use the teams' corrected
   sentences: family boundary / specificity / recall / positional absence / synteny (2 groups) / phylogeny /
   structure (team_family_structure.md section 3); copy number, arrangement, variants, dosage, genome size,
   cross-species (team_reads_locus.md section 4 as corrected by REPORT_C / REPORT_C2); gene complement: "42 annotated
   gene models carry OAF units (4 transcript-proven and 1 probable fragment ...; representing 41-42 distinct genes; a
   lower bound for copies)", evidence composition of the 42 as counts (never "most models rest on homology only"),
   canonical small antigens 33 by annotated architecture / 29 excluding fragments (owner question: 31 if completed
   proteins count), L084 / L060 / TSO45-1 / TSO45-4 statements (team_models_comparative.md section 3); mixed
   architecture (S1-14 wording); stage: the egg evidence ON THE SELECTED MODELS (REPORT_D: 1,200 and 2,334 unique
   spliced fragments on the two coding introns of the curated TSOL18 model, 1,798 and 3,856 with its 3'-UTR intron;
   class counts strong / replicated / one-library with BOTH the canonical and the coding-introns-only reading;
   TSOL16A replicated through its 3'-UTR intron; never "only TSOL18"; TsM_000085200 + TsM_000120000 are one gene -
   count genes, not models), comparator stage wording (S3-18), census (S3-11 permissive layer, S3-10 host statement,
   S3-17 one comparison defined in response to review, S1-15 corrected sentence), conservation table (S2-19),
   D. caninum (S1-23), nomenclature rules.
4. **What was withdrawn or restated in round 2** - a table (statement before | status | statement now | evidence),
   at least: "tandem array of five" / "N = 5"; "copies, not alleles" and "every isolate" -> limited; TSO45-3A/5A IS
   present in reads (14-44 % of fragments in four libraries); the T. multiceps palindrome is NOT supported by reads;
   the oncA-like group is NOT structurally closer to the OAF than generic FnIII is; the Mesocestoides candidates are
   undecided by sequence and by structure; 16 annotated models/units are fragments of split genes; locus family
   labels now come from the domain on the locus (6.3 % -> 96.3 % only with denominators); synteny groups 3 -> 2;
   "zero false positives" -> held-out specificity n/n with bounds; recall 0.051 -> 5 % with interval; monophyly count
   deleted; EG95-type genes in Taenia not a result; p-values removed; host-similarity class counts out; strict
   cross-species values supplementary; TSOL16B not "re-interpreted"; L084 hybrid model withdrawn, TsM_000120000 no
   signal peptide / GPI; the egg counts moved from WBPS19 introns to the selected models; H69Y counts under one
   canonical rule; T. multiceps per-locus ratio 0.95 -> 0.79 (span); TSA18 "0 of 701" -> exact counts; genome size
   now with the 21-mer spectrum.
5. **The complete limitations list**: the 14 of triage_value.md section 7 (updated: no. 8 now with read-based
   comparators) plus those the teams stated (each team report's limitations section; REPORT_C2 section 12;
   REPORT_D open questions 2 and 4; structure caveats; locus-layer caveats; the two reading frames 2 nt apart).
6. **Methods facts the writers need**: tool versions (from `envs/`, `VERSIONS.txt`, run manifests - by key or by
   citing the file; do not type versions you did not read), thresholds and rules (membership floor 32 / margin 10 and
   the sensitivity band; unit-level counting rule and the mixed-architecture rule; the fixed locus rule
   `bits63_43_supportv1_domainfamily_r2`; the canonical read-count filter; the copy-number likelihood and its three
   estimates; the egg splice rule (file + sha256); the structure decision rule (sha256); the high-confidence locus
   rule), sample provenance (libraries, genotypes, accessions; "genotype" not "isolate" for material of unknown
   origin), the accession table `manifests/public_data_accessions.tsv`, the freeze mechanism and the regeneration
   command, what is deposited.
7. **Figure and table list with status**: from `results/integrated/figure_table_plan.tsv` /
   `workflow/18_figures/figures.tsv`, `tables.tsv` and `figures/BUILD_STATUS.tsv` (READ-ONLY for you; the figure team
   is renumbering and rebuilding: say so; the status column must be rendered from a file at render time or be marked
   "see figure team's BUILD_STATUS", not typed).
8. Pointers: `results/integrated/WRITERS_BRIEF.md` (binding wording rules; written by another agent),
   `results/integrated/FIGURE_INPUTS_HANDOVER.md`, the response table of round 2.
No retired wording anywhere (the must-not list of triage_value.md section 8 may be reproduced once as a clearly
marked "must not be written" list - check how the lint/consistency checker treats such lists and keep that
convention). Family names: "FnIII-like oncosphere-antigen family (OAF)" and "oncA-like FnIII group"; nomenclature
from `results/integrated/gene_models/nomenclature_synonyms.tsv` and `nomenclature_wording_rules.tsv` (W1-W19).

Verify: render in scratch against the current key table (A2's scratch run or the in-place table once R has written
it - check its mtime), strict lint over your rendered SYNTHESIS with zero unexplained mismatches, and read the
rendered document once from top to bottom as a writer would (every number has a key, every claim an evidence file,
no contradiction between sections). Report: the items where you had to depart from a ruling's literal wording and
why, missing keys, and anything in the team reports that contradicts another team's statement.
