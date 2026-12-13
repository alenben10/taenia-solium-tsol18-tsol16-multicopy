# Brief C2 - module 12 follow-up: canonical TSOL18 estimates, review issues on read data, identifier rename, fixed point

Read first: `COMMON_RULES.md` (this directory; binding, incl. the addendum). Then `REPORT_C.md` (the first read
agent's report - you continue its work; read it completely, including "not done" and "open issues"),
`read_keys_changes.tsv`, `regenerate_steps_additions_C.tsv`, `BRIEF_C_reads_structure.md` (the original brief, for
context), `reviews/round2/triage/orchestrator_rulings.md` rulings 10-13 (BINDING),
`reviews/round2/implementation/team_reads_locus.md`, `figures/review/science/REVIEW.md` and `issues.tsv`
(rows S-001, S-002, S-003, S-005, S-008, S-020, S-050, S-053 and anything else about read-based values).

## Your ownership
`workflow/12_reads/**`, `results/read_based/**`, `workflow/15_structure/**`, `results/structure/**`.
At the same time: agent A2 edits module 11 (it imports `results/read_based/r2_key_numbers.tsv` BY REFERENCE at run
time: key names are kept, a duplicate or empty value is an error; keys whose `status` says superseded/withdrawn are
not imported) and owns `workflow/regenerate_steps.tsv`; agent D re-derives egg splice evidence in module 06.
Do not edit their files; deliver rows / requests in your report.

## Tasks
1. **Canonical TSOL18 copy-number estimates (review S-001 / S-002; ruling 10).** The key table must contain, ONCE
   each, with an EXACT definition (which libraries, which observables, which model, which target interval, table and
   row selector), clearly distinguished names:
   (a) the joint estimate from read depth AND the Y69 read fraction over five libraries - ruling 10 quotes it as
       "4.3, 3.6-5.2", supported set {4, 5} (`r2_copy_number_supported_sets.tsv` row 'depth + allele fraction | five
       libraries': 4.28 (3.56-5.20));
   (b) the depth-only joint estimate over five libraries: 4.59 (3.59-5.87);
   (c) the 25-mer joint estimate over the three Illumina libraries: 5.59 (4.04-7.76), supported set {5-7}; and without
       the GA IIx library (two Illumina libraries): 5.06 (3.43-7.47), set {4-7}.
   Check in the tables and in `43_*`/`52_*` what each estimate really is, and whether ruling 10's wording matches
   what was computed: "4-5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6-5.2)"
   together with "the three Illumina libraries taken alone give 5-7 (4-7 without the GC-biased GA IIx library)".
   In particular: is "5-7 / 4-7" the supported SET of the k-mer joint estimate (25-mers, mapping-free), i.e. a
   different METHOD as well as a different library set from (a)? Is the interval of (a) a profile-likelihood / 95 %
   interval, and of what model (library random effect tau; beta-binomial Y69)? If ruling 10's numbers do not
   correspond one-to-one to a defined estimate, do NOT force it: write precisely what differs in
   `final_integration_parts/ruling10_estimate_check.md` (one page: the three estimates, their definitions, and the
   exact sentence that the tables support). Make the ruling-10 headline keys added by the first agent consistent with
   this (one sentence key that states method and library set of BOTH halves).
2. **Genome size (S-005; ruling 13).** Keys exist (245-253 Mb; GenomeScope2 247-249 Mb; 190-236 Mb depth-implied;
   122.4 Mb assembled). Find every CURRENT table / note in `results/read_based` that still says the genome size was
   "not checked against a k-mer spectrum" (or similar) and correct it from the spectrum tables; make one tidy
   comparison table the figure team can render (`r2_genome_size_comparison.tsv`: estimate, method, library, value,
   source) if none exists.
3. **T. multiceps OAF/18K read-to-assembly ratio: 0.95 in one table, 0.79 in another** (review item; the team report
   says OAF sequence dosage relative to the assembly 1.12 for T. multiceps, and the 18K array 5-8 units against 9.7
   assembled). Find both values, establish what each measures (which loci, which estimator, which library, per-locus
   median vs sum), and resolve: one canonical value per defined quantity, the other relabelled as a different
   quantity or corrected; update keys, `SUMMARY.md` and notes.
4. **TSA18 negative result (S-053; ruling 12).** A key exists; make sure there is an evidential table the figure
   team can put into Table S13/S15 as it is (two published forms x two T. saginata libraries x two methods: mapping
   fragment-sites and form-specific 25-mers, with counts, e.g. 0 of 701 form-specific 25-mers), with a
   `count_definition` column, and keys for each cell that a legend would quote.
5. **Identifier `TSOL18_tandem_unit` (S-050).** No CURRENT table, key, note or figure-data file of module 12 may carry
   "tandem" in a target identifier (`UNIT|TSOL18_tandem_unit|...`): rename at the source (`10_targets.py` and every
   script that matches the string) to `TSOL18_unit`, regenerate the cheap chain from caches (the first agent measured
   20 steps, 727 s, peak RSS 11.1 GB in step 12.12 - check `free -g` first; nice 10; one thread; this is under the
   20-minute limit but if the machine is loaded and it would exceed it, run it as a detached unit
   `systemd-run --user --unit=adhesome-reads-regen --working-directory=<repo> -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 ...`
   and wait for it), and show that ONLY the identifier changed (numeric columns identical). Files that are superseded
   stay as they are under `superseded_round1/`. Also check `TSOL16` identifiers for "tandem".
6. **Remaining items of REPORT_C:**
   - `90_r2_key_numbers.py` reads the live `results/integrated/key_numbers.tsv` as "round-1 values": make it read a
     frozen copy of the committed round-1 table (`git show db8a989:results/integrated/key_numbers.tsv` saved under
     `results/read_based/superseded_round1/key_numbers.round1_db8a989.tsv` with its sha256), so that module 12 no
     longer depends on module 11's current output (tell A2 in your report: the feedback edge is gone);
   - the round-1 notes that still contain retired ranges or wording (`depth_headlines.md`,
     `variants_family_headlines.md`, any other note not rewritten in round 2): move them to `superseded_round1/` if
     their content is fully covered by `SUMMARY.md` / `r2_*_headlines.md` and no script regenerates them into the
     current directory (if a script does, change the script's output path or content); A2 is told to anchor lint
     claims only on `SUMMARY.md` and `r2_*_headlines.md`;
   - the round-1 integer columns `k_over_n_Mexico`, `copies_per_diploid_Mexico` (TSOL18 = 16 per diploid, GA IIx only)
     in the named-matrix and variant tables: remove them from the current tables at the generating script, or
     relabel them unmistakably as the GA IIx library only AND register them in `r2_superseded_files.tsv`; no current
     table may present an integer copy number of TSOL18/TSOL16 as an estimate;
   - step 52 rewrites the superseded-files register with different quoting: make its output byte-stable;
   - run the `56 verify` sandbox check of the edited scripts 32/33;
   - `SUMMARY.md` / notes: "13-44 %" -> canonical "14-44 %", "107" -> 106 etc. are done in the outputs; confirm by grep
     that no current file under `results/read_based` (outside `superseded*/`) still carries a non-canonical value, and
     write `final_integration_parts/read_values_old_vs_new.tsv` (quantity, old value, new value, cause, files) for
     EVERYTHING the two read agents changed (the lead quotes it in the final report).
7. **Fixed point.** After all edits run the complete cheap module-12 chain a second time and prove a fixed point
   (md5 of every file under `results/read_based` identical between the two consecutive runs, apart from files you
   can name and justify - there should be none); same for module 15 (02/05/06/07/08). Update
   `regenerate_steps_additions_C.tsv` if the chain changed (new scripts 93/94, order), and tell A2.
8. **For the figure team** (do not edit their files): update `reads_superseded_vs_figure_inputs.tsv` for the rename
   and any new/changed table; list in your report the canonical source table + column for every number a figure or
   table prints from read data (Y69 / TSOL16B / TSO45 counts -> `r2_variant_counts_summary.tsv` canonical columns;
   the three joint estimates; genome size; cross-species copy numbers and the control verdict with its caveat;
   T. hydatigena run SRR13396652 WAS used (haplotig test) - S-020).
