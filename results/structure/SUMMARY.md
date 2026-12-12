# Predicted-structure test of OAF membership — module 15 summary

Question (pre-registered in `workflow/15_structure/DECISION_RULE.md`, written before any structure was predicted;
sha256 `4e679758...9d43` unchanged, equal to `DECISION_RULE.sha256`): are the six sub-threshold *M. corti* candidate
units (primary) and the oncA-like units (secondary) structurally closer to OAF units than to generic FnIII units?
All FnIII domains share one fold, so the test is relative similarity (Delta = S_OAF - S_GEN, TM-align), never
"has an FnIII fold". Departures from the rule: `workflow/15_structure/DEVIATIONS.md` (17 entries, none changes a
verdict). Code, environment and re-run: `workflow/15_structure/README.md`. Every number names its table (in
`results/structure/` unless a path is given).

## Numbers

| | value |
|---|---|
| Models | 306 unit / protein models, ESMFold v1 (`facebook/esmfold_v1` @ `75a3841e`), one GPU burst of 138 s wall clock (135 s inference), peak 8.55 GiB allocated (`gpu_burst.tsv`, `VERSIONS.txt`) |
| Confident models (envelope pLDDT >= 70) | OAF 73 / 100, generic FnIII 92 / 100, oncA-like 43 / 50, M. corti candidates 5 / 6, context 35 / 50 (`plddt_filter_counts.tsv`) |
| Predictor cross-check (ESMFold vs AlphaFold DB v6) | median TM 0.848 over 18 pairs with both pLDDT >= 70 (21 compared): adequate (rule: >= 0.70) (`calibration.tsv`, `esmfold_vs_afdb.tsv`) |
| Calibration | AUC 1.000 (95 % bootstrap 1.000-1.000; 36 held-out OAF vs 47 held-out generic units); AUC_LOTO 1.000 (28 named-type units); the method can discriminate (`calibration.tsv`) |
| Thresholds | t_hi = 0.078 (= t_oaf05), t_lo = -0.0731 (= t_gen95) (`calibration.tsv`) |
| M. corti candidates | 5 confident units, Delta -0.029 to +0.023: 0 OAF-like, 0 generic-like, 5 undecided; 1 unit without a confident model (`verdict.tsv`, `candidate_units.tsv`) |
| oncA-like units | 43 confident: 0 OAF-like (Wilson 95 % 0-8.2 %), 38 generic-like (75.5-94.9 %), 5 undecided (5.1-24.5 %); AUC of Delta, oncA-like vs held-out generic, 0.756 (`verdict.tsv`, `calibration.tsv`) |

## Verdicts under the rule (`verdict.tsv`)

* **M. corti group: undecided by structure.** None of the 5 confident candidate units is OAF-like and none is
  generic-like, so neither the "member" nor the "not a member" condition (>= 2/3 of the confident units) is met.
  With the sequence result (`results/antigen_family/r2_boundary_mcorti_candidates.tsv`, status
  `undecided_by_sequence`) the wording is **"undecided by sequence and by predicted structure"**.
* **oncA-like group: not closer to OAF than to generic FnIII.** 38 of 43 confident units are generic-like, 0 are
  OAF-like (rule: "not closer" if more than half are generic-like).
* The verdicts change no membership table (rule, last section); the sequence rule (floor 32 bits, margin 10) is
  unchanged.

## Sets (`structure_set.tsv`, `structure_set_summary.tsv`, `structure_set_checks.tsv`)

* OAF 100 (reference half 50, held-out half 50): all 16 named-type prototype units plus proteome OAF units
  de-replicated at 70 % identity (named types 45W_d1 12, 45W_d2 12, 18K 3, EG95 3, 16K 2, Tso31_d1 2, Tso31_d2 1,
  oncB 1; the rest `divergent_unnamed` or unlabelled). Only 45W_d1 and 45W_d2 have >= 4 units, and both are in
  both halves (check PASS; DEVIATIONS 2).
* Generic FnIII 100 (reference 49, held-out 51), length-matched, 4 strata of 24-26: taeniid, non-taeniid cestode,
  other flatworm, human + pig.
* oncA-like 50 (N/C type 35, middle type 15).
* Candidates (primary) 6: the OAF-top unit of MCU_013283, MCU_000941, MCU_014664, MCU_005639, MCU_013220,
  MCU_005641.
* Context 50 (no verdict): the 3 other units of the candidate genes, 14 other M. corti / H. microstoma rows of
  `results/antigen_family/nontaeniid_OAF_like_candidates.tsv`, the OAF unit of TsM_000955400, 20 OAF units of
  mixed-architecture models, 12 H. microstoma interval genes (SG001 10, SG129 2) without a Pfam domain and
  <= 250 aa.
* No candidate or context gene is in any reference, calibration or oncA-like pool (check PASS; DEVIATIONS 4).

## Quality filter (`plddt_filter_counts.tsv`, `model_quality.tsv`)

| set | n | confident | discarded (pLDDT < 70) |
|---|---|---|---|
| OAF reference / held-out | 50 / 50 | 37 / 36 | 13 / 14 |
| generic FnIII reference / held-out | 49 / 51 | 45 / 47 | 4 / 4 |
| oncA-like | 50 | 43 | 7 |
| M. corti candidates | 6 | 5 | 1 |
| context: candidate-gene units / other non-taeniid rows / TsM_000955400 / mixed architecture / H. microstoma intervals | 3 / 14 / 1 / 20 / 12 | 3 / 14 / 1 / 17 / 0 | 0 / 0 / 0 / 3 / 12 |

248 of 306 models are confident. A low-pLDDT model excludes nothing (rule).

## Predictor cross-check (`esmfold_vs_afdb.tsv`, `afdb_models.tsv`)

19 UniProt accessions requested (every `ref_uniprot` accession with a unit in the set, plus oncA P22080); 15 have
an AFDB v6 model, 4 TrEMBL entries return HTTP 404. 21 ESMFold / AFDB unit pairs, 18 with both envelope
pLDDT >= 70: TM-score (normalised by the ESMFold model) median 0.848, range 0.767-0.942: adequate.

## Calibration (`calibration.tsv`, `calibration_units.tsv`)

* Held-out OAF (36) vs held-out generic (47): AUC 1.000, bootstrap 95 % 1.000-1.000 (2,000 resamples).
* Leave-one-named-type-out (28 named-type units, each scored without its own type group): AUC_LOTO 1.000. The 28
  are 45W_d1 10, 45W_d2 8, 18K 3, 16K 2, EG95 2, Tso31_d1 2, Tso31_d2 1 (18 of 28 from the 45W types).
* Delta: held-out OAF 0.0505 to 0.184; LOTO 0.0505 to 0.145; held-out generic -0.256 to +0.030.
* t_gen95 = -0.0731, t_oaf05 = 0.078; t_hi = 0.078, t_lo = -0.0731.
* Secondary (never decisive): single linkage on Foldseek TM-mode similarity; the first held-out generic unit
  joins an OAF reference unit at TM 0.782.

## M. corti candidate units (`candidate_units.tsv`; sequence columns from `results/antigen_family/r2_boundary_mcorti_candidates.tsv`)

| gene | unit | best OAF bits / margin (sequence) | pLDDT | S_OAF | S_GEN | Delta | best structural hit (class, TM) | outcome |
|---|---|---|---|---|---|---|---|---|
| MCU_013283 | 39-130 | 29.3 / 12.2 | 79.9 | 0.688 | 0.686 | +0.002 | Q08EV8 27-123 (OAF, 0.724) | undecided |
| MCU_000941 | 169-256 | 28.4 / 10.6 | 80.0 | 0.717 | 0.746 | -0.029 | M. lignano BOX15_Mlig026250g1 522-618 (generic, 0.764) | undecided |
| MCU_014664 | 8-98 | 24.1 / 6.2 | 77.2 | 0.687 | 0.699 | -0.012 | human HGNC_14670 558-645 (generic, 0.714) | undecided |
| MCU_005639 | 75-167 | 21.7 / 6.1 | 76.2 | 0.691 | 0.702 | -0.011 | human HGNC_14670 558-645 (generic, 0.714) | undecided |
| MCU_013220 | 110-201 | 21.7 / 8.8 | 80.2 | 0.678 | 0.656 | +0.023 | T. saginata TSAs00073g07700 27-123 (OAF, 0.719) | undecided |
| MCU_005641 | 33-103 | 14.3 / 14.3 | 42.3 | - | - | - | - | undecided (no confident model) |

* The Delta of the 5 confident units (-0.029 to +0.023) lies between t_lo and t_hi: above 46 of the 47 held-out
  generic units (one H. microstoma generic unit, HmN_003000910 562-660, has +0.030) and below every OAF positive
  (minimum 0.0505).
* All 5 fall in the generic cluster of the secondary single-linkage clustering (`secondary_SL_cluster` =
  with_generic).

## Context units (`verdict.tsv`, `unit_structure_scores.tsv`; counts only, no group statement)

* OAF unit of TsM_000955400 (26-117): OAF-like (Delta 0.118).
* Mixed-architecture OAF units: 16 OAF-like and 1 undecided of 17 confident (20 units).
* The other units of the candidate genes (MCU_000941 52-144 and 265-355, MCU_013220 1-90): 3 of 3 generic-like.
* Other non-taeniid rows of `nontaeniid_OAF_like_candidates.tsv`: 14 confident, 10 generic-like, 4 undecided.
* H. microstoma interval genes: 0 of 12 confident (no outcome).

## Limitations

* Single-sequence ESMFold models; fast-evolving orphan units may be predicted poorly (27 of 100 OAF models are
  below pLDDT 70).
* All units share one fold; the differences measured are small relative differences in TM-score (candidate
  S_OAF 0.678-0.717, S_GEN 0.656-0.746).
* The calibration positives are closer in sequence to the OAF reference than the candidates are, so AUC 1.000
  overstates the power of the test at the candidates' distance; a "not a member" outcome would have been weaker
  evidence than "member" (rule).
* Leave-one-type-out rests mostly on the 45W types (18 of 28 units); 18K, 16K, EG95 and Tso31 contribute 1-3
  units each, oncB none.

## Not done (see `workflow/15_structure/DEVIATIONS.md`)

* No re-prediction with other settings, no other predictor, no full-length models of the candidate proteins.
* The 242 published non-prototype OAF units were not used (no unit-level named-type label; DEVIATIONS 1).
* H. microstoma interval context: 12 genes (all that pass the filter), not up to 60 (DEVIATIONS 6).
* The secondary clustering uses Foldseek TM-mode scores, not TM-align all-vs-all (DEVIATIONS 12).
* AFDB requests used a generic browser user agent (AFDB refuses curl-style agents; DEVIATIONS 9).
* No TSOL18 / TSOL16 residue-position panel (optional; not made).

## Files (`results/structure/`)

* `structure_set.tsv` - one row per model: model_id, unit_id, protein, tag, species, set, stratum, named_type,
  split, envelope and predicted-segment coordinates, sequence, priority, reference class.
* `structure_set_summary.tsv` / `structure_set_checks.tsv` - counts per set, split and stratum / pre-registered checks.
* `model_quality.tsv` - per model: segment and envelope mean pLDDT, pTM, seconds, device, confident.
* `plddt_filter_counts.tsv` - per set and split: n, confident, discarded, fraction confident.
* `afdb_models.tsv` - 19 accessions: AFDB status, entry, version, residues, global pLDDT, file, sha256.
* `esmfold_vs_afdb.tsv` - per pair: both envelope pLDDTs, TM normalised by each model, RMSD, both_plddt_ge70.
* `unit_structure_scores.tsv` - per model: S_OAF, S_GEN, Delta, best hit, Foldseek scores, outcome, LOTO columns.
* `calibration.tsv` (name, value, definition) / `calibration_units.tsv` (every Delta used, with its role).
* `candidate_units.tsv` - the 6 candidate units and the 3 other units of their genes.
* `verdict.tsv` - per question: n units, confident, OAF-like, generic-like, undecided, verdict, basis.
* `fig_structure_delta.{pdf,png}` + `fig_structure_delta_data.tsv` (panel, group, model_id, x, y, label).
* `gpu_burst.tsv` - burst header (start, end, wall, peak memory, status) + one row per prediction.
* `VERSIONS.txt` - env, model revision and weight sha256, library and tool versions, AFDB version.
