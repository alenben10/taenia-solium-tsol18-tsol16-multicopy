# Module 15: predicted-structure test of OAF membership (M. corti candidates, oncA-like units)

This module answers one pre-registered question with ESMFold v1 models and TM-align: are the six sub-threshold
*Mesocestoides corti* candidate units (primary), and the oncA-like units (secondary), structurally closer to OAF
units than to generic FnIII units?

The rule is frozen in `DECISION_RULE.md` (sha256 in `DECISION_RULE.sha256`; it was not edited). Departures and
interpretations are listed in `DEVIATIONS.md`. Results and the verdict are in `results/structure/SUMMARY.md`.
The sequence-based membership tables of module 10 are read-only inputs and are not changed.

## Environment

`adhesome-structure` was cloned from `adhesome-tmbed` (torch 2.15.0+cu132, transformers 4.57.6). Added: bioconda
foldseek 11.b853a93, tmalign 20240303, mmseqs2 20.ae60e; pip pandas, scipy, scikit-learn, matplotlib, biopython,
accelerate (numpy/torch/transformers pinned). Exports: `envs/adhesome-structure.yml` (`conda env export --no-builds`,
no prefix) and `envs/adhesome-structure.explicit.txt` (`conda list --explicit --md5`, conda packages only; the pip
packages are in the yml and in `results/structure/VERSIONS.txt`). The weights are `facebook/esmfold_v1` @
`75a3841ee059df2bf4d56688166c8fb459ddd97a`, `pytorch_model.bin` sha256 `2ee07356...e116` (full hash in VERSIONS.txt).

Proposed row for `envs/environments.tsv` (not added here; that file belongs to another module):

```
adhesome-structure	envs/adhesome-structure.yml	envs/adhesome-structure.explicit.txt	(lock has md5)			workflow/15_structure/00_env.sh	NA					envs/adhesome-structure.yml	NA	conda-forge,bioconda (+pip)	3.11.18	python 3.11.18, torch 2.15.0+cu132, transformers 4.57.6, foldseek 11.b853a93, tmalign 20240303, mmseqs2 20.ae60e, biopython 1.88, pandas 3.1.2	15_structure	NA	NA	yes	yes
```

## Re-run (repository root, in order)

Every step is idempotent and skips existing outputs (`--force` recomputes). Threads: 1 throughout (CPU ESMFold
fallback: up to 4). Seed: 20261212 for set selection, splits and the bootstrap.

```bash
source workflow/15_structure/00_env.sh      # activates env; HF_HOME=data/structure/hf_cache; no HF token; OMP/MKL=1
$N python $W/01_fetch_esmfold.py            # NETWORK (HF Hub, token=False): ESMFold weights 8.4 GB -> data/structure/esmfold_weights.tsv  (~80 s)
$N python $W/02_select_sets.py              # sets, MMseqs2 70 % de-replication, splits, checks                        (~6 s)
$N python $W/03_fetch_afdb.py               # NETWORK (AFDB API + files): 19 accessions -> afdb_models.tsv           (~15 s)
$N python $W/04_predict_esmfold.py --warmup-cpu --device cpu --threads 4   # optional CPU load test (1 seq)       (~15 s)
$N python $W/04_predict_esmfold.py --device cuda                           # the single GPU burst (refuses if gpu_burst.tsv exists)
#   CPU fallback for anything missing:  OMP_NUM_THREADS=4 $N python $W/04_predict_esmfold.py --device cpu --threads 4 --cpu-budget-h 3
$N python $W/05_compare.py                  # model quality, TM-align vs reference halves, Foldseek x2, unit scores   (~4 min)
$N python $W/06_calibrate_verdict.py        # calibration, ESMFold-vs-AFDB, outcomes, verdicts                        (~4 s)
$N python $W/07_figure.py                   # figure + tidy data                                                       (~3 s)
$N python $W/08_record_versions.py          # results/structure/VERSIONS.txt
```

Runtime and GPU actually used (2026-12-12, RTX 5090 32 GB, shared with GROMACS jobs and a basecaller):
- Free memory before the burst: 30,185 MiB (`data/structure/gpu_before.txt`).
- One burst, 12:47:21-12:49:39 (138 s wall clock, 135 s in inference), all 306 sequences on the GPU, none on CPU.
- Timing phase (5 shortest sequences): 0.54 s/sequence.
- Peak memory: 8.55 GiB allocated, 9.11 GiB reserved, under the cap of 12/32.6 of the GPU
  (`results/structure/gpu_burst.tsv`, `data/structure/logs/04_predict_cuda.log`).
- After the burst: `gpu_after.txt` (taken while the burst process was still alive) and `gpu_after_exit.txt`
  (1,919 MiB used, the same as before).
- CPU: TM-align about 250 s, Foldseek about 1 min.
- Disk: `data/structure` is about 8 GB, almost all of it the weight cache.

## Inputs (read-only)

`results/antigen_family/fn3_units.tsv`, `data/antigen_family/r1/reference/catalogue_unit_classes.tsv`,
`results/antigen_family/oaf_unit_named_types.tsv`, `results/antigen_family/nontaeniid_OAF_like_candidates.tsv`,
`results/antigen_family/oaf_oncA_mixed_architecture.tsv`, `results/antigen_family/synteny_outgroup_intervals.tsv`,
`results/domains/hmic.pfam.tsv` (GA-filtered Pfam of H. microstoma), `data/antigen_family/r1/units/fn3_units.faa`,
`data/antigen_family/r1/units/targets.faa`, `data/proteomes/hmic.longest_isoform.faa`.

## Outputs (results/structure/) and columns

- `structure_set.tsv`: one row per model. Columns:
  - `model_id`: `<tag>__<gene/accession>__<env start-end>` or `__full`.
  - `unit_id`: catalogue id, or NA for full-length H. microstoma proteins.
  - `protein`, `tag`, `species`.
  - `set`: OAF, generic_FnIII, oncA_like, candidate_primary or context_*.
  - `stratum`: named type for OAF; taxon stratum for generic; subclass for oncA; tag or interval otherwise.
  - `named_type`.
  - `split`: reference, heldout or NA.
  - `env_start`/`env_end`: catalogue envelope in protein coordinates.
  - `seg_start`/`seg_end`/`seg_len`: envelope +-10 aa, clipped. This segment is what was predicted.
  - `sequence`.
  - `priority`: GPU order, 1 = candidates, 2 = prototypes, 3/4 = OAF/generic reference, 5/6 = held-out,
    7 = other units of the candidate genes, 8 = oncA-like, 9-12 = context.
  - `ref_class`, `ref_subclass`, `unit_len`, `is_prototype`, `named_prototype`.
- `structure_set_summary.tsv`, `structure_set_checks.tsv`: counts per set, split and stratum, and the pre-registered
  checks (16 prototypes; types with >= 4 units in both halves; no candidate gene in any reference or oncA set;
  max length).
- `afdb_models.tsv`: accession, `is_prototype` (OAF prototype), `afdb_status` (model / none (HTTP 404)), entry id,
  model version (6), model date, UniProt range, global pLDDT, URL, local file, sha256, AFDB sequence.
- `model_quality.tsv`: model_id, seg_len, mean_plddt_segment, mean_plddt_envelope (0-100, CA atoms), ptm,
  seconds, device, confident (= mean_plddt_envelope >= 70).
- `plddt_filter_counts.tsv`: per set and split, n, n_confident, n_discarded_plddt_lt70, fraction_confident.
- `unit_structure_scores.tsv`: one row per model.
  - S_OAF / S_GEN: mean of the 5 highest TM-align TM-scores (normalised by the query) to the confident OAF /
    generic reference half, after excluding same-species and >= 90 %-identity references and the query itself.
  - Delta = S_OAF - S_GEN.
  - best_hit_model / best_hit_class / best_TM: the single best TM hit over both reference halves.
  - foldseek_best_bits_* / foldseek_best_evalue_*: Foldseek 3Di+AA, exhaustive, -e 10, same exclusions.
  - n_ref_OAF_used / n_ref_GEN_used.
  - outcome, by the rule: OAF-like / generic-like / undecided / undecided (no confident model).
  - Extra columns: stratum, named_type, species, mean_plddt_envelope; foldseek_tmmode_best_qtm_* (Foldseek
    `--alignment-type 1`); secondary_SL_cluster (single-linkage cluster content at the separation level);
    S_OAF_LOTO / S_GEN_LOTO / Delta_LOTO (named-type OAF units only).
  - The outcomes of OAF and generic units are shown for information only, because the thresholds were derived
    from those same units.
- `calibration.tsv` (name, value, definition): n's, AUC with bootstrap CI, AUC_LOTO (+CI), can_discriminate,
  t_gen95, t_oaf05, t_hi, t_lo, ESMFold-vs-AFDB counts, median TM, adequacy, the secondary separation level and
  the oncA-vs-generic AUC.
- `calibration_units.tsv`: every Delta used (role = positive_heldout_OAF / negative_heldout_generic /
  positive_LOTO_named_type). AUC and thresholds can be recomputed from this file alone.
- `esmfold_vs_afdb.tsv`: per pair (ESMFold unit model, AFDB model cut to the same residues): both envelope
  pLDDTs, TM normalised by each model, RMSD, both_plddt_ge70.
- `verdict.tsv`: question, n_units, n_confident, n_OAF_like, n_generic_like, n_undecided (confident units only),
  verdict, basis. `candidate_units.tsv`: the six candidate units plus the three other units of their genes.
- `fig_structure_delta.{pdf,png}` and `fig_structure_delta_data.tsv` (panel, group, model_id, x, y, label).
- `gpu_burst.tsv`: header lines (start, end, wall, peak memory, status), then one row per prediction.
- `VERSIONS.txt`, `SUMMARY.md`.

## Intermediate files (data/structure/)

- `models/<model_id>.pdb`: B-factor = pLDDT 0-100. `models/<model_id>.json`: per-residue pLDDT, pTM, seconds,
  device, timestamp.
- `tm_pairs.tsv.gz`: every query x reference TM-align pair, with TM_q, TM_t, RMSD, lengths, target class and type,
  same_species, env_identity, excluded.
- `foldseek_3diaa.tsv.gz`, `foldseek_tm.tsv.gz`: all-vs-all over the confident models.
- `unit_scores_raw.tsv`, `unit_scores_loto.tsv`.
- `afdb/` (API JSON, PDB, `cut/` segments), `sets/` (FASTA, MMseqs2 clusters, selection log), `hf_cache/`
  (weights), `logs/`, `warmup/` (CPU load test; not used).
- `gpu_before.txt`, `gpu_after.txt`, `gpu_after_exit.txt`.

To recompute one Delta by hand, run `TMalign data/structure/models/<q>.pdb data/structure/models/<r>.pdb` (TM1 =
normalised by q) against every confident reference-half model, drop references of q's species and those with
env_identity >= 0.90 in `tm_pairs.tsv.gz` (3 pairs in total), then take the mean of the top 5 per class.
