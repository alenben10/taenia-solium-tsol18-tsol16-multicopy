# Structure comparison: decision rule, written before any structure was predicted

Written 2026-12-12 by the WP2-A lead before the environment `adhesome-structure` existed, before any model
weight was downloaded and before any structure was predicted or fetched. This file is frozen: its sha256 is
recorded in `DECISION_RULE.sha256` next to it. Anything that has to deviate from it goes into
`DEVIATIONS.md` (what, why, when, effect on the verdict) and is never edited into this file.

## The one question

Are the sub-threshold *Mesocestoides corti* candidate units (primary), and the oncA-like units (secondary),
structurally closer to OAF units than to generic FnIII units?

All FnIII domains share one fold. The test is therefore **relative** similarity (to OAF versus to generic
FnIII), as in the sequence rule, never "has an FnIII fold". The primary metric is purely geometric (TM-score),
so it is not a repetition of the sequence test.

## Sets (fixed from tables that exist today; selection script uses seed 20261212)

Classes come from the frozen sequence rule (`data/antigen_family/r1/reference/catalogue_unit_classes.tsv`,
`results/antigen_family/fn3_units.tsv`); nothing here changes them. A "unit" is the catalogue envelope
extended by up to 10 residues on each side (clipped at the protein ends); units longer than 250 aa are not used.

* **OAF**: the 16 named-type prototype units, plus representatives of the other OAF units
  (de-replicated at 70 % identity, stratified by named type and species), about 100 in total.
* **generic FnIII**: about 100 units, length-matched to the OAF set (same length quartiles), de-replicated at
  70 % identity, in four strata of about 25: taeniid cestodes; non-taeniid cestodes (H. microstoma, M. corti;
  never a candidate gene); other flatworms (S. mansoni, S. mediterranea, M. lignano); human and pig.
* **oncA-like**: about 50 representatives (N/C-type and middle-type units, de-replicated at 70 %).
* **Candidates (primary)**: every FnIII-like unit of the M. corti genes whose top class is OAF below the floor
  (MCU_013283, MCU_000941, MCU_014664, MCU_005639, MCU_013220, MCU_005641) — the "OAF-top unit" of each gene is
  the candidate unit; other units of the same genes are predicted and reported but do not enter the verdict.
* **Context (reported, no verdict)**: the remaining M. corti and H. microstoma rows of
  `nontaeniid_OAF_like_candidates.tsv` whose unit is <= 250 aa; the OAF unit of TsM_000955400; the units of the
  mixed-architecture gene models (`oaf_oncA_mixed_architecture.tsv`, at most 20); H. microstoma genes of the
  three bracketed intervals (SG001, SG023, SG129) without a Pfam domain and <= 250 aa (full length, at most 60).

Each of OAF and generic FnIII is split once, at random within strata (seed 20261212), into a **reference half**
and a **held-out half**. For the OAF the split is by named type where a type has >= 4 units, so that both
halves contain every type.

## Prediction and quality filter

* ESMFold v1 (single sequence; exact repository id, revision hash and library versions recorded in
  `results/structure/VERSIONS.txt`), default recycles (4).
* A model is **confident** if the mean pLDDT over the catalogue envelope is >= 70. Models below 70 are
  discarded from every comparison and counted per class. No other filtering, no re-prediction with other
  settings to rescue a unit.
* Cross-check of the predictor on this fold: AlphaFold DB models of the UniProt accessions among the named
  proteins (TSOL18 O96346 and every other named accession that has one). For each pair (ESMFold unit model,
  AFDB model cut to the same residues) with both pLDDT >= 70: TM-score. The predictor is **adequate** if the
  median TM-score is >= 0.70; if it is < 0.50 the overall answer is "structure does not decide (predictor
  unreliable on this fold)"; between 0.50 and 0.70 the verdict is given but flagged.

## Statistic

For a query unit q and a reference set R (confident models only):

* TM(q, r) = TM-score from TM-align (or, if TM-align cannot be installed, Foldseek `--alignment-type 1`),
  normalised by the length of q.
* Reference units of the **same species** as q, and reference units with >= 90 % sequence identity to q, are
  excluded (mirrors the sequence rule).
* S_OAF(q) = mean of the 5 highest TM(q, r) over the OAF reference half; S_GEN(q) = the same over the generic
  FnIII reference half.
* **Delta(q) = S_OAF(q) - S_GEN(q).**

Secondary, reported beside it and never decisive: Foldseek 3Di+AA best E-value / bit score to each reference
set; the class of the single best structural hit; single-linkage clustering of all confident models on
TM-score, read at the level at which the held-out generic units separate from the OAF reference.

## Calibration (decides whether the method may speak at all)

1. **Positives**: the held-out OAF half. **Negatives**: the held-out generic FnIII half. Delta is computed
   against the reference halves exactly as for candidates.
2. Discrimination = ROC AUC of Delta (positives vs negatives), with a 95 % bootstrap interval (2,000
   resamples, seed 20261212).
3. **Harder positives** (because held-out OAF units are still close in sequence to their own type, while the
   candidates are remote): leave-one-named-type-out — each named-type unit is scored against an OAF reference
   from which every unit of its own type (both domains of a two-domain type) has been removed. AUC of these
   Deltas against the same negatives is reported as AUC_LOTO.
4. The method **can discriminate** if AUC >= 0.90 with lower bound >= 0.80 **and** AUC_LOTO >= 0.80.
   If not: the answer to the question is **"structure does not decide"** and no unit-level verdicts are issued.
5. Thresholds from the calibration, computed once:
   * t_gen95 = 95th percentile of Delta among held-out generic units;
   * t_oaf05 = 5th percentile of Delta among leave-one-type-out OAF units (the harder positives);
   * t_hi = max(t_gen95, t_oaf05), t_lo = min(t_gen95, t_oaf05).

## Unit-level outcome (only if the method can discriminate)

* no confident model -> **undecided (no confident model)**;
* **OAF-like** if Delta >= t_hi **and** S_OAF >= 0.60 **and** the single best structural hit over both
  reference halves is an OAF unit;
* **generic-like** if Delta <= t_lo;
* otherwise **undecided**.

## Verdicts

* **M. corti group (primary).** Over the six candidate units:
  * **member by structure** if at least 3 have a confident model, at least two thirds of the confident ones are
    OAF-like and none is generic-like;
  * **not a member by structure** if at least 3 have a confident model, at least two thirds of the confident
    ones are generic-like and none is OAF-like;
  * otherwise **undecided by structure** (this includes: fewer than 3 confident models).
  Because the candidates are more remote from the OAF than any calibration positive, a "not a member" outcome
  is weaker evidence than a "member" outcome; the report must say so.
* **oncA-like group (secondary).** Fraction of confident oncA-like units that are OAF-like / generic-like /
  undecided, with a Wilson 95 % interval; and the AUC of Delta for oncA-like vs held-out generic units.
  "Closer to OAF than to generic FnIII" if more than half are OAF-like and fewer than 10 % generic-like;
  "not closer" if more than half are generic-like; otherwise "intermediate / undecided".
* Context units: outcome listed per unit; no group statement beyond counts.

## What the result may and may not be used for

* A structural verdict never changes the membership tables of this round (the sequence rule is frozen). It
  decides only the wording for the M. corti group: "member", "not a member", or "undecided by sequence and by
  predicted structure".
* Single-sequence predictions of fast-evolving orphan units may be poor; a low-pLDDT model excludes nothing.
* "Structure does not decide" and "undecided" are acceptable results and are reported as such.
