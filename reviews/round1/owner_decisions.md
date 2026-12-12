# Decisions only the owner can take (revision round 1)

Prepared by the integration team, 2026-12-12. Each item: what is asked, why no agent can decide or do it, the options
with their consequences, what is ready, and the referee points concerned. The point-by-point status is in
`reviews/round1/response_to_reviewers.tsv`; the triage in `reviews/round1/triage/triage_final.tsv`. Numbers are
deliberately left out: every quantity mentioned is in the table cited next to it.

## 1. Commit and tag the v2 repository (R3-01; also R3-35, R3-34)

* **Asked.** Put the v2 tree under version control and tag the code of the production search, which still logs
  commit d812e27 (a commit containing none of the code it runs).
* **Why the owner.** Agents were not allowed to commit, and nothing has been committed or staged by any agent.
* **Options.** (a) Commit now, while the driver runs: `git add` / `git commit` only read the working tree and
  write inside `.git/`; search steps started afterwards log the new commit, which then contains their code
  (`docs/COMMIT_PLAN.md`, section "Can committing disturb..."). (b) Wait for the driver to finish: simpler, but
  the logs of all four assemblies keep pointing to a commit without their code. Either way, never run
  `checkout`, `switch`, `stash`, `reset`, `rebase`, `rm` or `clean` while `data/search/driver.pid` is alive.
* **Proposed sequence** (`docs/COMMIT_PLAN.md`, on branch `redesign`): first regenerate the candidate list,
  because teams are still writing files: `python -B workflow/repo_tools/commit_candidates.py`, and check that
  `git add -n -A` lists the same files as `manifests/repo_commit_candidates.tsv`. Then
  1. repository hygiene (`.gitignore`, `pytest.ini`, `conftest.py`, legacy banners, `docs/`);
  2. v2 workflow code, configuration and tests (`workflow/`, `config/`, `tests/v2/`, `legacy/`);
  3. manifests, including `manifests/search_code_manifest.tsv`;
  4. results and small data provenance records (`results/`, `data/`);
  5. review round 1 (`reviews/`; scratch copies are ignored);
  then tag `v2-search-run-2026-12-11` after
  `python -B workflow/repo_tools/write_search_code_manifest.py --check --code-only` reports no difference and the
  committed `run_translated_search.sh` / `search_tools.py` hash to the values in `data/search/*/logs/versions.txt`.
* **After the driver ends (separate, later commits).** The staged rewrite of absolute paths in the driver
  directories (`python workflow/repo_tools/rewrite_abs_paths.py --apply --quiet --allow-driver-dirs --only
  'workflow/03_search/*' --only 'workflow/07_run/*'`, then `python -B workflow/repo_tools/write_search_code_manifest.py`),
  and the migration of the `_next` locus code (`workflow/04_loci_next/MIGRATION.md`; item 6a). Write the
  locus-code hashes into each `data/loci/<ds>/<ds>.params.json`.

## 2. Provenance wording for the Peruvian assemblies (R2-29; consistency C20; R2-48)

* **Asked.** Which reads built which Peruvian assembly, and how to describe them: GCA_002082475.1 is labelled
  "Huancayo"; GCA_002221735.1 is labelled "Puno/Huancayo" (a hybrid assembly; "Peru"/Puno in our tables). The
  source paper describes Huancayo as pooled cysticerci from one pig and Puno as one proglottid from human faeces.
* **What the reads show** (`results/read_based/sample_identity_notes.md`, `sample_identity.tsv`): the two
  Peruvian Illumina runs (SRR646564, SRR650708) share one nuclear and mitochondrial genotype; both Peruvian
  assemblies carry that genotype at almost all informative sites, so they are not independent of each other or of
  those runs; the Peruvian 454 run SRR644531 (human DNA) is a different genotype, plausibly the Puno proglottid,
  but the SRA/BioSample labels, and a 2023 mitogenome paper that follows them, say the opposite. Sequence shows
  consistency, not provenance: which reads an assembler used cannot be proven. The Mexican read sets are not one
  genotype either (one 454 library is a pool).
* **Why the owner.** Only laboratory records or the original authors can settle it.
* **Options.** (a) Records available: state the exact provenance in Methods and correct the labels in the data
  table. (b) No records: refer to the assemblies by accession only, say that both Peruvian assemblies are built on
  one genotype and are not independent, report the label conflict, and make no geographic or isolate claim (the
  current C20 resolution, `results/integrated/consistency_issues.tsv`). (c) Ask the authors of the 2015 genome
  paper (BioProject PRJNA183343). Under (b) or (c) the Mexico-Peru comparison of R2-24 stays "Mexican versus
  Peruvian Illumina genotype", and differences between assemblies are assembly differences (R2-48).

## 3. SignalP 6 and NetGPI by hand (R2-43)

* **Asked.** Signal-peptide and GPI calls for the family proteins with SignalP 6 and NetGPI, and their concordance
  with the calls in use.
* **Why the owner.** Both are DTU tools under an academic licence that must be accepted personally; agents cannot
  accept licences or submit the web forms on the owner's behalf. Only DeepSig, TMbed and PredGPI are installed.
* **What to submit.** `results/integrated/gene_models/revised_models.faa`: the selected-model protein of every
  family unit (WBPS genes and gene-less loci, one record per unit, named by unit id). SignalP 6: organism
  "Eukarya"; NetGPI: defaults. Save the raw outputs with the date (for example under `data/topology/`), and an
  agent tabulates the concordance.
* **Compare against.** `results/integrated/gene_models/model_features_all.tsv` (`sp_deepsig`, `sp_tmbed`,
  `sp_call`, `predgpi_score`, `gpi_call`, `topology_class`; keyed by `model_id`; unit to model through
  `model_selection.tsv`) and `secretion_prediction` in `family_member_table.tsv`.
* **Options.** Run now on the current models, or after the manual model review of round 2 (the triage said "once
  the models are fixed"; the units flagged for review are in `models_for_manual_review.tsv`), or decline and state
  the limitation (triage's cheaper alternative: concordance of the three installed tools plus UniProt-annotated
  signal peptides).

## 4. Questions to depositors and authors (R3-20; consistency C29)

* **Cyst RNA-seq pairing (R3-20).** Ask the depositors of GEO GSE266860 (Orrego et al. 2024; vesicular-cyst
  bladder-wall and scolex libraries) which scolex and bladder-wall libraries come from the same cyst. Nothing in
  the paper, supplement, GEO or BioSample records says so (`results/expression/de_pairing_evidence.tsv`). If not
  answered: keep the unpaired analysis as primary (current state) and drop the paired columns from the master
  table; the sensitivity over all possible pairings is in `de_pairing_sensitivity.tsv`.
* **EST library SAMN00168559 (Lundstrom et al. 2010; dbEST stage "Cysticerca").** Ask the authors or the original
  library curators what material it contained: it carries oncosphere-antigen transcripts (TSOL18 among them) at a
  frequency that conflicts with the cyst RNA-seq libraries (`results/expression/splice_evidence/est_library_locus_share.tsv`).
  Until answered its ESTs count for splice structure only, never for stage, and models resting on it alone are
  flagged marginal.

## 5. Was the 2024 draft ever posted or circulated?

* **Asked.** Was the 2024 draft posted as a preprint, deposited, submitted, or circulated beyond the authors?
* **Points that depend on it.** R2-47 (verify its 2026 references before reuse), R2-48 (its "intraspecific
  diversity" reading must not return), R3-05 (per-ORF thresholds called "the published thresholds" of the 2024
  analysis), R3-34 (status of the legacy pipeline and its v1.0.0 release), and the framing items R2-01 and R2-21
  (reviewer 2 also argues, outside the numbered points, that the draft should not organise the paper).
* **If never public:** one Methods paragraph and the claim-by-claim table as a supplement; no correction narrative;
  thresholds are never called "published"; the legacy code can move to `legacy/2024/` without a citable release.
* **If public:** the paper must correct it explicitly (cite it; keep the claim-by-claim table prominent); R2-47
  applies in full; the v1.0.0 release stays citable and is archived as is.

## 6. Other decisions passed to the owner

* **a. Anchor rule and migration of the locus code (R3-04, R3-11, R1-29, R1-32).** Bit-score anchors (consistent
  across databases of different size; cost: short-exon recall, and one oncosphere-antigen locus changes class)
  versus the current E-value rule; support rule v1 (support clusters) as default or not; removal of the
  repeat-containing self-set entry that produces most self-only loci. Evidence:
  `results/loci_validation/thresholds_bitscore_derivation_tsol_wbps.md`, `thresholds_effect_tsol_wbps.tsv`,
  `classes_confidence_tsol_wbps.md`. The `_next` code replaces the production code only after the driver ends
  (`workflow/04_loci_next/MIGRATION.md`); loci are then re-derived from the kept hit tables, without a new search.
* **b. Deposit (R3-32).** Upload to Zenodo, licence of the data products, DOIs; the UniProt-derived library first,
  because it cannot be re-queried. Ready: `docs/DEPOSIT_PLAN.md`, `manifests/repo_deposit_blocks.tsv`,
  `repo_deposit_manifest.tsv`, draft statements in `docs/METHODS_STATEMENTS.md`.
* **c. Legacy move and v2 packaging (R3-34).** Approve moving the 2024 pipeline to `legacy/2024/` and replacing
  README, CITATION.cff and pyproject with v2 versions (`docs/LEGACY.md` lists what the move would break).
* **d. Naming (R2-20, R1-05, R1-21).** The data give two sequence groups linked by architecture
  (`results/antigen_family/oaf_oncA_mixed_architecture.tsv`): one family with mixed-architecture members, or two
  families (OAF and oncA-like); and the family name (prototype names such as 18K/16K/45W/EG95 type versus
  "oncosphere-antigen family", since oncA is an oncosphere antigen too).
* **e. Deletion of regenerable data.** `manifests/integration_safe_deletion_candidates.tsv` (verdict
  `regenerable_intermediate`; nothing deleted). Options: delete after the commit and the deposit, or keep until
  round 2 ends, because some candidates are round-2 inputs (full-depth re-alignment of marginal introns, cross-species
  re-quantification, read-depth re-join) and their regeneration needs downloads.
* **f. Judgement calls the teams flagged.** Which definition-dependent depletions are "descriptive" rather than
  dropped (`results/adhesome/depletion_statements_decision.tsv`); curated models kept as incumbents without RNA
  support (consistency C42) and the models listed for manual review (`models_for_manual_review.tsv`); whether the
  gap-bounded *T. multiceps* To18 palindrome is real (`type18_type16_array_structure.tsv`); InterProScan on whole
  proteomes versus restricting promiscuous-domain statements to the Pfam-only layer (`ips_ascertainment.tsv`);
  TsM_000495600 as one gene (`oaf_oncA_mixed_architecture.tsv`).
* **g. GPU time after the driver.** The production-equivalent negative control (`workflow/03_search_next/negative_control_gpu.sh`,
  R3-09) and TMbed on the remaining species (R3-24) need the GPU; schedule them after the four assemblies are done.
