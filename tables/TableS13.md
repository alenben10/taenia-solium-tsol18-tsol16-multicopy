**Table S13.** Predicted-structure comparison: sets, quality filter, calibration, verdicts

**A. Unit sets and verdicts**

| Unit set | Half | Units (n) | Confident models (n) | Discarded, pLDDT below 70 (n) | OAF-like (n) | Generic-like (n) | Undecided (n) | Verdict |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| OAF units | reference | 50 | 37 | 13 | – | – | – | calibration set |
| OAF units | held out | 50 | 36 | 14 | – | – | – | calibration set |
| generic FnIII units | reference | 49 | 45 | 4 | – | – | – | calibration set |
| generic FnIII units | held out | 51 | 47 | 4 | – | – | – | calibration set |
| oncA-like units | – | 50 | 43 | 7 | 0 | 38 | 5 | not closer to OAF units than to generic FnIII units |
| *Mesocestoides corti* sub-threshold units | – | 6 | 5 | 1 | 0 | 0 | 5 | undecided by sequence and by predicted structure |
| context: TsM\_000955400 | – | 1 | 1 | 0 | 1 | 0 | 0 | context only: no group statement (rule) |
| context: other units of the *Mesocestoides corti* genes | – | 3 | 3 | 0 | 0 | 3 | 0 | context only: no group statement (rule) |
| context: genes of the *Hymenolepis microstoma* intervals | – | 12 | 0 | 12 | 0 | 0 | 0 | context only: no group statement (rule) |
| context: units of mixed gene models | – | 20 | 17 | 3 | 16 | 0 | 1 | context only: no group statement (rule) |
| context: non-taeniid units | – | 14 | 14 | 0 | 0 | 10 | 4 | context only: no group statement (rule) |

**B. Calibration**

| Quantity | Value |
|:---|:---|
| confident held-out OAF units (Delta vs reference halves) | 36 |
| confident held-out generic FnIII units | 47 |
| confident named-type OAF units (both halves) scored with their own type group (both domains of 45W / Tso31) removed from the OAF reference | 28 |
| ROC AUC of Delta, held-out OAF vs held-out generic | 1.0 |
| 2.5th percentile of 2,000 bootstrap AUCs (positives and negatives resampled separately with replacement) | 1.0 |
| 97.5th percentile of the same bootstrap | 1.0 |
| ROC AUC of LOTO Delta (named-type units) vs the same held-out generic negatives | 1.0 |
| bootstrap as above (reported, not part of the rule) | 1.0 |
| bootstrap as above (reported, not part of the rule) | 1.0 |
| AUC >= 0.90 and AUC\_CI95\_low >= 0.80 and AUC\_LOTO >= 0.80 | True |
| 95th percentile of Delta among held-out generic units | -0.0731 |
| 5th percentile of LOTO Delta among named-type OAF units | 0.078 |
| upper threshold: the larger of the 95th percentile among held-out generic units and the 5th percentile among held-out OAF units | 0.078 |
| lower threshold: the smaller of the two percentiles | -0.0731 |
| ESMFold unit models of UniProt-named units with an AFDB model | 21 |
| pairs with ESMFold envelope pLDDT >= 70 and AFDB envelope pLDDT >= 70 | 18 |
| median TM-score (TM-align, normalised by the ESMFold model) of the used pairs; AFDB model cut to the same residues | 0.848 |
| >= 0.70 adequate; &lt; 0.50 unreliable (structure does not decide); else flagged | adequate |
| single linkage on Foldseek TM-mode similarity (mean of qTM and tTM, max over directions): similarity at which the first held-out generic unit joins an OAF reference unit; clusters read just above it | 0.7816 |
| ROC AUC of Delta, confident oncA-like vs held-out generic | 0.7561 |

**C. Units scored**

| Unit | Role | Mean pLDDT of the unit envelope | Similarity to OAF units | Similarity to generic FnIII units | Difference (OAF minus generic) | Best structural hit; class; TM-score | Outcome |
|:---|:---|---:|---:|---:|---:|:---|:---|
| *Mesocestoides corti* MCU\_005641 (residues 33–103) | *Mesocestoides corti* sub-threshold unit | 42.3 | – | – | – | – | undecided (no confident model) |
| *Mesocestoides corti* MCU\_013220 (residues 110–201) | *Mesocestoides corti* sub-threshold unit | 80.2 | 0.678 | 0.656 | 0.023 | *Taenia saginata* TSAs00073g07700 (residues 27–123); OAF, unnamed; TM-score 0.72 | undecided |
| *Mesocestoides corti* MCU\_000941 (residues 169–256) | *Mesocestoides corti* sub-threshold unit | 80.0 | 0.717 | 0.746 | −0.029 | *Macrostomum lignano* BOX15\_Mlig026250g1 (residues 522–618); generic FnIII; TM-score 0.76 | undecided |
| *Mesocestoides corti* MCU\_014664 (residues 8–98) | *Mesocestoides corti* sub-threshold unit | 77.2 | 0.686 | 0.699 | −0.012 | *Homo sapiens* HGNC:14670 (residues 558–645); generic FnIII; TM-score 0.71 | undecided |
| *Mesocestoides corti* MCU\_005639 (residues 75–167) | *Mesocestoides corti* sub-threshold unit | 76.2 | 0.691 | 0.702 | −0.011 | *Homo sapiens* HGNC:14670 (residues 558–645); generic FnIII; TM-score 0.71 | undecided |
| *Mesocestoides corti* MCU\_013283 (residues 39–130) | *Mesocestoides corti* sub-threshold unit | 79.9 | 0.688 | 0.685 | 0.002 | published UniProt record Q08EV8 (residues 27–123); OAF, unnamed; TM-score 0.72 | undecided |
| *Mesocestoides corti* MCU\_013220 (residues 1–90) | other unit of the same gene | 84.2 | 0.690 | 0.767 | −0.076 | *Hymenolepis microstoma* HmN\_000326600 (residues 1490–1582); generic FnIII; TM-score 0.79 | generic-like |
| *Mesocestoides corti* MCU\_000941 (residues 265–355) | other unit of the same gene | 87.8 | 0.616 | 0.781 | −0.165 | *Macrostomum lignano* BOX15\_Mlig000129g2 (residues 656–750); generic FnIII; TM-score 0.80 | generic-like |
| *Mesocestoides corti* MCU\_000941 (residues 52–144) | other unit of the same gene | 87.1 | 0.663 | 0.772 | −0.109 | *Homo sapiens* HGNC:12601 (residues 3866–3959); generic FnIII; TM-score 0.78 | generic-like |

The decision rule was written before any structure was predicted: a group is in the family if at least three units have confident models and at least two thirds of these are OAF-like with none generic-like; out of the family in the mirror case; otherwise undecided. A model is confident at a mean envelope pLDDT of at least 70.

Similarity: structural similarity (TM-mode) to the nearest reference unit of each class; a unit is OAF-like above the upper threshold of the difference and generic-like below the lower threshold (part B). The *Mesocestoides corti* group is undecided by sequence and by predicted structure.

–, not applicable; AUC, area under the receiver operating characteristic curve (interval: 95% bootstrap); pLDDT, predicted local distance difference test; TM-score, template modelling score; OAF, FnIII-like oncosphere-antigen family; AFDB, AlphaFold Protein Structure Database.

<!-- generated by workflow/18_figures/tables/ts_structure.py via workflow/18_figures/tablelib.py at 2026-12-13T11:20:13-05:00; wording check: figstyle.wording.check_text; names: figstyle.names (species) + nomenclature_synonyms.tsv (gene, transcript and protein names); key numbers: figstyle.numbers; do not edit -->
