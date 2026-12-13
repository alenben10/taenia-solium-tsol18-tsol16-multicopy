# Common rules for every coding agent of the final integration (round 2 close-out)

Study: the FnIII-like oncosphere-antigen family "OAF" (contains the vaccine antigens TSOL18/TSOL16) and an
adhesion-domain census of *Taenia solium*, from public genomes, reads and RNA-seq. Six teams have finished round 2;
the final-integration lead (who briefed you) folds their outputs into ONE consistent, regenerable state. There is no
further analysis round: what is frozen now is what the paper reports.

Repository: `/media/berg/ba5636bc-c880-4dcb-99bf-7ff8711e8633/taenia-solium-adhesome-v2` (branch `redesign`,
last commit `db8a989`; everything since is uncommitted work of many teams).

## Hard rules
1. NO git write command of any kind: no `commit`, `push`, `checkout`, `switch`, `restore`, `reset`, `stash`, `clean`,
   `add`, `rm`, `mv` through git. Read-only git (`status`, `diff`, `log`, `show`) is fine. Other agents are editing
   other directories of the same working tree at the same time - a stash/checkout/reset would destroy their work.
2. NEVER touch the sibling original repository `.../taenia-solium-adhesome` (no `-v2`). Use absolute paths; your
   shell cwd is reset between calls (start every command with `cd /media/berg/.../taenia-solium-adhesome-v2 && ...`).
3. The production search is RUNNING as the systemd user service `adhesome-search` (status file
   `data/search/driver.status`). NEVER disturb it: `data/search/` and `data/loci/` are READ-ONLY; NO edits under
   `workflow/03_search`, `workflow/04_loci`, `workflow/07_run`; NO GPU use; never kill, renice or signal a process
   you did not start; no pytest cache or `__pycache__` written into those directories (always `python -B`,
   `-p no:cacheprovider`).
4. Shared machine (the owner's GROMACS jobs + the search): prefix compute with `nice -n 10`; use ONE thread
   (two at most, briefly). Anything expected to run longer than ~20 minutes must be reported back to the lead
   instead of started (it must run as a detached systemd user unit). Disk: add as little as possible (< 2 GB);
   delete nothing that you did not create in this task (list safe-deletion candidates instead).
5. Never re-run the expensive steps: read mapping, salmon, HISAT2, OrthoFinder, InterProScan, TMbed, DeepSig,
   PredGPI, MMseqs2 searches, DIAMOND/phmmer whole-proteome searches, structure prediction, downloads, module 10
   itself. Work from the caches on disk.
6. Do not redo science. If a module's result looks wrong, re-derive it only if that is a cheap deterministic
   recomputation and the error is clear; otherwise record it as an open issue for the owner in your report.
   The owner has ruled that robustness is never traded for speed: do not drop a scoped item to finish sooner; if
   something cannot be completed leave it in an explicit, non-misleading pending state and say so.
7. No NCBI EDirect. No external network request that carries a personal or project name.
8. Do NOT spawn further agents. Do the work yourself.
9. Stay inside the file ownership given in your brief. If a file outside it must change, make the smallest change,
   and list it (path + reason) in your report - or, if it is another agent's area, describe the needed change in your
   report instead of making it.
10. Conda: `source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome` (other envs:
    `adhesome-quant`, `adhesome-reads`, `adhesome-antigen`, `adhesome-structure`; see `envs/` and `ENVIRONMENTS.md`).
11. If the Write tool refuses a `.md` path, write the file with a Bash heredoc (authorised).
12. Verify your own work by re-running and spot-checking (recompute at least a few numbers independently from the
    source tables); run the tests of the code you touched. State plainly what you did NOT verify.

## Binding documents (read what your brief points to)
- `reviews/round2/triage/orchestrator_rulings.md` (BINDING; rulings 1-14 and the owner decisions).
- `reviews/round2/triage/triage_value.md` (headline, claims with wording constraints, limitations, must-not list),
  `triage_final.tsv`, `triage_feasibility.md`.
- Team reports: `reviews/round2/implementation/team_*.md` and their `*_parts/` directories.

## Retired wording / labels (must not appear in any CURRENT output, table, summary, legend or key)
"single-copy" for TSOL18/TSOL16; "tandem array of five"; any single integer TSOL18 copy number; ranges ending at
the GA IIx value (6.5 / 8.0); "copies, not alleles"; "in every isolate"; "absent" / "Taeniidae-restricted" /
"Taeniidae-specific" / "taeniid-specific" for the family; "only expansion"; "zero false positives"; recall "0.051"
without its interval; candidate tiers / "candidates" / "targets" / rankings; `egg_detected`; the 5-contrast
activation analysis; withdrawn statistics; any p, q or z value for comparisons of loci, families or species;
"pre-specified"; "restored" gene models; the label `TSO45-4B` used for TsM_001089500 (misuse); "42 genes" without
"annotated gene models"; "adhesome" in headline text; synteny groups = 3 (it is 2).
(Files under a `superseded*/` directory, review records under `reviews/`, and explicit "withdrawn / not to be
written" lists that quote a retired phrase in order to forbid it are exempt.)

## Report back (final message; concise, numbers first)
What you did per task item with evidence (commands run, test counts, spot checks); every file you created or
changed (grouped by directory, with the reason for anything outside your ownership); anything that failed, was
substituted, or was not verified; open issues/questions for the lead or the owner. No long prose.

## Addendum 2026-12-13 06:15 (binding; scope change from the coordinator)
- The figure team is revising `workflow/18_figures/` and `figures/` right now. Do NOT edit anything under
  `workflow/18_figures/` or `figures/`, and do NOT run `workflow/18_figures/build_all.sh`. Figure-side needs go into
  your report as "for the figure team" items (input path / schema / meaning changes old -> new, canonical keys for
  printed numbers, files they must not use); the lead collects them in `results/integrated/FIGURE_INPUTS_HANDOVER.md`.
- Freeze 2 has been cut (`config/frozen/`, `freeze_id = freeze2`; sets identical to freeze 1; annotation columns
  `fragment_flag`, `model_evidence_class_r2`, `protein_prediction_status_r2`, `canonical_small_antigen_r2`,
  `gene_level_*_r2`, `sp_gpi_topology_call_r2`, `mixed_architecture_*_r2`, ...). Do not cut another freeze.
- `results/loci_validation/` is back at its tracked path. A watcher unit (`adhesome-postdriver-watch`) will launch
  phase B of the locus layer (`adhesome-postdriver`: GPU negative control, Peruvian assemblies, four-way comparison;
  writes under `results/loci_next/`, `data/loci_next/`, `data/search_validation/`) automatically when the production
  search ends (expected 07:30-08:30). Do not touch either unit; do not write under `results/loci_next/`.
- Part reports of the first wave (context for you): `REPORT_A1.md` (module 11 locus join, key renames),
  `REPORT_B.md` (freeze 2, gene-model tables, membership decisions), `REPORT_C.md` (read counts canonical filter,
  read keys, module-12 regeneration chain, structure keys) in this directory.
- An independent scientific review of the figures is in `figures/review/science/REVIEW.md` and `issues.tsv`
  (read-only for you). Its DATA / key-number issues must be resolved in the frozen state by the owning module.

## Addendum 2026-12-13 07:50 (binding)
- The production search ENDED cleanly at 07:00 (`driver.status`: all / exited rc=0). Phase B of the locus layer is
  RUNNING as the systemd user unit `adhesome-postdriver` (GPU negative control with 12 threads, re-derivation of the
  Peruvian assemblies, four-way cross-assembly comparison; expected end 09:15-09:45; log
  `data/search_validation/post_driver/run.log`). Do not touch the unit, the GPU, `data/search`, `data/loci`,
  `data/loci_next`, `data/search_validation`, `results/loci_next`, or `workflow/03_search*`, `workflow/04_loci*`,
  `workflow/07_run` (phase B proves byte-identity of the production search code and the later migration checks base
  sha256 sums of those files). `results/loci_next` may change under you: the two Peruvian assemblies and the
  four-way presence matrix appear there during the next two hours; every interim module-11 run uses
  `--loci-allow-pending`; the final four-assembly join is done by the lead after phase B and the migration.
- Second-wave part reports (context): `REPORT_A2.md` (key numbers by reference: 4,091 keys; strict lint; regeneration
  steps; requests decided), `REPORT_C2.md` (canonical TSOL18 estimates, `ruling10_estimate_check.md`, read values
  old -> new, identifier rename, fixed point), `REPORT_D.md` (egg splice evidence on the selected models; classes
  old -> new) - all in this directory, with their side tables.
- CPU: one thread per agent, `nice -n 10`.
