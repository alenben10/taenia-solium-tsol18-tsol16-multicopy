# FIXED locus rule for round 2 — `bits63_43_supportv1_domainfamily_r2`

Machine-readable copy with the sha256 of every rule-defining file: `fixed_rule.json` (written by
`rule_manifest.py freeze`; `rule_manifest.py check` compares the current files with it). Every re-derived assembly
carries `data/loci_next/<ds>/RULE.json` = this rule + sha256 of its input hit tables + code sha256 as run + tool
versions + timestamp (+ `code_matches_fixed_rule`).

**Provenance.** Developed and checked on the WBPS assembly (`tsol_wbps`, WBPS19 PRJNA170813) ONLY. Frozen before any
locus of `tsol_mex`, `tsol_hua` or `tsol_pun` was computed or looked at under this rule (the anchor/member/support/hc
parts were already fixed by orchestrator ruling 1 before round 2; round 2 added the family assignment, the
`domain_confirmed_set`, and the TE-filter plumbing). After the freeze the rule may change only to fix a bug (crash or
an obviously broken column), never because of a number; any such fix is recorded below and both assemblies are re-run.

## 1. HSPs -> chains -> loci (`hsp_to_loci.py`, `loci_lib.py`; unchanged from round 1)
* Anchor HSP: bit score >= **63**, identity >= **30 %**, alignment length >= **50 aa** (any database: c50 library or
  self set). Member HSP: bit score >= **43**; a chain needs >= 1 anchor.
* Chaining / locus building / flags: `hsp_to_loci.py` defaults (intron <= 10 kb, exon overlap 0.2, over-merge guard,
  repeat_like, low_complexity, mito contigs from `data/search/<ds>.mito_contigs.txt`), written to `<ds>.params.json`.
* Database residues for standardised E: c50 268,904,741; self set 237,604.
* Support clusters: `data/search_validation/support_clusters/support_clusters.tsv.gz` (50 % id / 0.8 cov).

## 2. high_confidence (`validate_loci.py::hc_versions`, rule **v1**; unchanged)
Not mito_contig / self_only / repeat_like; not low_complexity unless the OLD vote family is Pfam-confirmed on the
locus (kept in the final table as `library_vote_family_domain_confirmed`); `best_chain_evalue_std` <= 1e-20;
`best_tcov` >= 0.30; loci without a gene model additionally: >= 3 non-self support clusters, no transposon Pfam
domain (`te_domain`), not antisense to a gene model. Assemblies without gene models: every locus is treated as
"novel" by validate_loci. WBPS reproduction: 1,450 hc / 47 novel hc (identical to round 1).
Reported, NOT adopted: with the LC excuse based on `domain_confirmed` instead, 0 WBPS loci would change hc.

## 3. Family of a locus (`locus_family.py`)
* Locus protein = translation of the merged same-frame HSP segments of the locus's non-bridging chains
  (`locus_domains.py`).
* Pfam route: GA-passing, clan-resolved Pfam-A **39.0** domains on the locus protein -> families with `b_route == yes`
  and non-empty `pfam_accessions` in `config/adhesion_families.tsv` (= the family set of the gene-level Pfam-GA truth
  set). `legacy_not_adhesion` rows (dystrophin, vimentin, ph_domain) never confirm (informational column
  `non_adhesion_config_families_on_locus`). InterPro-/name-only families (selectin, alpha_catulin, catenin, cam_named,
  lectin_other) cannot be confirmed on a locus (only Pfam is scanned).
* Unit route: frozen module-10 classifier `workflow/10_antigen_family/22_classify_units.py` with rule file
  `r1_family_rule.tsv` (floor 32 bits OAF, 54/40/54 oncA subclasses, margin 10; NOT re-tuned), `--tag <dataset>`
  (same-species reference units excluded, as in module 10's production call), one CPU.
  >= 1 OAF unit -> `taeniid_onco_antigen` (precedence 1, basis `oaf_unit_rule`); oncA-like unit(s) and no OAF unit ->
  `oncA_like_fn3` (precedence just before `fn3`, basis `oncA_like_unit_rule`). generic_FnIII / FnIII_ambiguous /
  unassigned units and family_associated_noFnIII confirm nothing; `fn3` only through PF00041 at GA.
* `family_locus` = confirmed family of highest precedence, else `family_unconfirmed`; `families_on_locus` = all
  confirmed families; `domain_confirmed` = `family_locus != family_unconfirmed`;
  `domain_confirmed_set` = `high_confidence` AND `domain_confirmed` (replaces `adhesome_set`).
* The old score-vote label survives only as `library_vote_family`, `library_vote_frac`,
  `library_best_target_family` (+ `library_vote_agrees`); the final table has no column `family`,
  `family_vote_frac`, `best_target_family`, `family_cluster`, `adhesome_set*`, `family_confirmed`,
  `family_domain_status`.

## 4. TE / repeat filter (`te_repeat_filter.py`; R1-30 rule unchanged)
`novel_locus_filter = pass` iff: no strong TE Pfam on the locus; none in the +-2 kb flanks (six frames, `--cut_ga`,
i-E <= 1e-3); not (>= 30 % of the top-10 targets carry a strong TE Pfam or TE keyword AND >= 2 such targets);
genomic copy number (blastn megablast word 16, >= 80 % identity over >= 50 % of the exonic query, own site excluded)
<= **3** (fixed: 95th percentile of 600 random WBPS19 gene models, round 1; the same cut-off for every assembly); and
an intact ORF over a non-TE Pfam domain (the `family_locus` domain preferred). Known limitation: unit-route loci
(OAF / oncA-like) that carry no non-TE Pfam domain on the locus always fail the last criterion (`no_pfam_domain`).
Implementation details that do not change results: blastn queries in chunks of 250 (identical table on WBPS, peak RSS
10.2 GB -> 1.3 GB); baseline genes only for WBPS-style GFFs.

## 5. Inputs and versions
Production hit tables `data/search/<ds>_{c50,self}/<..>.hits.tsv.gz` (copied, sha256-checked); library metadata
`data/library/{library_metadata.tsv.gz,self_set_metadata.tsv}`; Pfam-A 39.0 (`data/pfam/Pfam-A.hmm.gz`, sha256 in
`fixed_rule.json`); module-10 frozen detectors/reference units/sweep queries/full-length HMMs (sha256 in
`fixed_rule.json`). One thread, `nice -n 10`, CPU only. Command: `workflow/04_loci_next/rederive_fixed_rule.sh <ds>`.

## 6. Changes after the freeze (bug fixes only; recorded in `fixed_rule.json` -> `amendments`)
1. 2026-12-12 14:42, found on `tsol_mex` (a crash, not a number): `te_repeat_filter.py filter` crashed when the
   copy-number baseline is empty (`prep --gff none`, i.e. assemblies without WBPS-style gene models; the cut-off is
   the fixed 3 anyway): pandas merge on an empty float-typed `qseqid` column. Fix: `baseline_table()` returns an empty
   typed table. No effect on any result when a baseline exists. Both assemblies were re-run from the TE filter on;
   the WBPS outputs were byte-identical before and after (sha256 compared). Test:
   `tests/v2/test_next_family.py::test_te_filter_empty_baseline`. `rule_manifest.py` gained the `amend` subcommand
   used to record this (bookkeeping only).
2. 2026-12-12 16:25, `cross_assembly.py` (NOT a change of the locus rule; the file compares finished locus tables
   between assemblies and neither calls nor classifies loci). Round-2 extension for R1-29, made after the WBPS and
   Mexico re-derivations: new column names (`family_locus`, `domain_confirmed_set`), whole-assembly-alignment site
   state, `absent` additionally needs a contiguous whole-genome alignment, `calibrate` / `keynumbers` subcommands.
   No locus table depends on this file; it is recorded only because the file is in the manifest's list
   (`rule_manifest.py check` is green again). Tests: `tests/v2/test_next_crossasm.py`, `test_next_crossasm_r2.py`.
3. 2026-12-13, found on the dinucleotide-shuffled negative control `negctrl_dsh` (phase B, 08:37; a crash, not a
   number): "154 HSPs -> 0 chains -> 0 loci" is a legitimate result, but `hsp_to_loci.py` wrote a 1-byte `loci.tsv`
   without a header and `locus_domains.py` died (`EmptyDataError`). Fix, on the zero-locus path only (no parameter,
   threshold or decision of the rule changed): `hsp_to_loci.py` writes a header-only `loci.tsv` (the columns of a
   non-empty run), an empty `.bed`, a `.gff3` with its version line and header-only summaries; `annotate_loci.py`,
   `locus_domains.py` (no hmmsearch on an empty FASTA), `validate_loci.py` (family/tier counts, distributions) and
   `te_repeat_filter.py` (`run`: no hmmsearch on empty flanks; `filter`: explicit evidence columns) write the columns
   of a non-empty run; `locus_family.py empty-units` writes the module-10 classifier's own zero-unit schema
   header-only (it refuses unless the locus table is header-only and the locus FASTA holds no sequence, so a missing
   or truncated input still fails), and `rederive_fixed_rule.sh` calls it instead of `22_classify_units.py` only
   when the locus FASTA holds no sequence (the classifier command line is otherwise unchanged). Non-empty results
   cannot change (explicit column lists equal the former dict-key order; the new branches run only on zero loci).
   Evidence: `negctrl_rev` (10 loci) re-run with the amended code: every data and result table byte-identical to the
   pre-amendment run (only logs, timings and absolute paths inside hmmer/JSON headers differ). As for amendment 2 the
   four assemblies were not re-derived: their `RULE.json` record the code that produced them
   (`code_matches_fixed_rule: true` when written). Not a rule file, same day: `negctrl_fixed_rule.sh` now removes the
   control's own directories inside the view before each run (the step markers key on the command line, not on the
   code, so stale pre-amendment outputs would otherwise be reused). Test: `tests/v2/test_next_empty_loci.py`.
