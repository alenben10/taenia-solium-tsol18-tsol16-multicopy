# Egg-specific / egg-enriched genes, genome-wide (R2-05) — results fragment

Methods: `workflow/14_host_interface/README.md, section "Egg-specific / egg-enriched genes"`.

**Caveat attached to every statement below.**
* The egg evidence is 2 libraries of stool-derived eggs, SRR14668032 and SRR14668033, whose parasite signal is
  dominated by genomic DNA (expression team, round 1: `results/expression/SUMMARY.md`; the earlier "~1.5 % parasite
  reads" description is withdrawn).
* Replicate agreement is poor (`egg_count_distribution.tsv`):
  - Spearman rho is 0.35 over all genes and 0.36 over genes ≥ 1 TPM in both libraries;
  - the Jaccard index of genes ≥ 10 TPM is 0.27.
* There is no oncosphere-only and no adult sample. "Egg-specific" means only "seen in the 2 egg libraries, not in
  the 31 cyst libraries".
* The tiers of the first part use the **interim rule**: TPM ≥ 10 and salmon NumReads ≥ 10 per egg library, < 2 TPM
  in all 31 cyst libraries; `egg_enriched` = egg mean ≥ 10 TPM and ≥ 8× the highest cyst stage mean. **This TPM rule
  is withdrawn as egg evidence in round 1** (egg TPM measures mostly the genomic-DNA background); its tables are kept
  for the record and the reviewer comparison. The current answer uses the expression team's calibrated scale
  (`--egg-evidence`; last section).
* The outputs give counts, ranks and shares only. There are no p-values.
* Membership is the frozen round-1 tables, unless stated otherwise.

## Reviewer's numbers reproduced

| reviewer count | reviewer | here | note |
|---|---:|---:|---|
| ≥ 10 TPM in both egg libraries, < 2 in all cysts | 123 genes, 11 in the adhesome | **122**, 11 | the 123rd, TsM_000334500, is not in the 12,356-gene proteome |
| ≥ 10 TPM in either library | 500 genes, 27 with DeepSig SP, 20 outside the adhesome | **496**, 27, 20 | |

## Tier sizes under the interim rule (withdrawn as egg evidence)

| tier | genes | secreted / GPI-anchored | TM, flagged separately |
|---|---:|---:|---:|
| egg_specific_strict | 106 | 7 | 10 |
| egg_specific_lenient | 372 | 15 | 42 |
| egg_enriched | 1,007 | 26 | 101 |

TM counts after membership freeze 2 (11 and 43 before): TsM_000120000 (strict) and TsM_000501100 (lenient) get no
signal-peptide / GPI / TM call, because their annotated proteins are fragments of genes split across contigs (frozen
annotation `sp_gpi_topology_call_r2`; `30_egg_specific_table.py`).

## OAF share of the egg-specific secreted / GPI repertoire (r1 membership; interim rule, withdrawn)

| tier | OAF genes / secreted+GPI genes | OAF share by gene number | OAF share of summed egg TPM |
|---|---|---:|---:|
| strict | 3 / 7 (TSOL18 TsM_000390400, TsM_000406700, TsM_000955400) | 42.9 % | 30.0 % |
| strict + lenient ("egg-specific") | 5 / 22 (adds TsM_000885400, TsM_000794200) | 22.7 % | 26.3 % |

**Sensitivity grid** (`egg_tier_sensitivity.tsv`: TPM 5/10/20 × NumReads floor 0/5/10/20 × cyst max 1/2/5):
* both libraries: OAF share 27–50 % of genes, 26–31 % of TPM;
* either library: 18–29 % of genes, 24–28 % of TPM;
* the best-ranked OAF gene is always 2nd (TSOL18).

**Under the withdrawn interim rule only, the single largest contributor is not OAF.** TsM_000027300 (99 aa,
Taenia-specific, no Pfam domain, no host hit in the sequence search (E ≤ 1e-5; supplementary sensitivity class that depends on database size, S3-10); 8,897 / 6,161 TPM) carries 45.3 % of the egg-specific secreted TPM and 54.9 % of the strict secreted
TPM (`egg_specific_family_summary.tsv`, root OG0010389).

**oncA-like:** 4 genes are in egg tiers (2 strict, 2 lenient), none of them predicted secreted or GPI-anchored.

**Host-interface panel families in the egg tiers** (grouping `host_interface_panel`):
* kunitz: 1 strict, secreted — TsM_000647700, rank 7 among secreted;
* gp50: 2 lenient — TsM_001046700, secreted, rank 27; TsM_000277700, no SP;
* tetraspanin: 2 lenient + 1 enriched, all TM;
* papain_c1: 2 enriched (cathepsin L);
* innexin: 1 lenient + 2 enriched;
* glypican: 1 lenient.
CAP is not a panel family; TsM_000342900 is listed among the named genes below.

**Answer to R2-05 (calibrated scale; the interim-rule answer is withdrawn):**
* 18 genes are egg-specific on the calibrated scale (spliced egg reads, < 2 TPM in all 31 cyst libraries; family
  genes counted on their selected gene models, final integration); 8 of them are predicted secreted or GPI-anchored,
  and 5 of these 8 are OAF members (62.5 % of the genes, 75.3 % of their summed egg TPM; calibrated section below).
  TSOL18 is the egg-specific gene with by far the most spliced egg fragments (class a; what separates a from b1 is
  exon coverage above an unscaled background, which ignores TSOL18's 4-5 collapsed copies, so no statement rests on
  that difference: triage, "Egg evidence").
* The OAF is the largest part, not the whole, of this set: the Kunitz TsM_000647700, the cestode-specific
  TsM_000790500 and the *Taenia*-specific GPI protein TsM_001234300 are egg-specific too.
* TsM_000027300, a non-OAF *Taenia*-specific short secreted protein, is the top egg-specific transcript only under
  the withdrawn interim rule (about half of the interim egg-specific secreted TPM); on the calibrated scale it is a
  single-exon model without spliced evidence and drops out.
* Every part of this statement depends on 2 poor stool-derived libraries and on egg-versus-cyst contrast only;
  absence of spliced reads is not evidence of absence.

## r1 versus round-0 membership (`egg_specific_family_summary.membership_round0.tsv`; interim rule, withdrawn)

| | round 0 | round 1 |
|---|---|---|
| OAF, strict secreted: genes, TPM share | 2 / 7 (28.6 %), 25.7 % | 3 / 7 (42.9 %), 30.0 % |
| OAF, egg-specific secreted: genes, TPM share | 4 / 22 (18.2 %), 22.7 % | 5 / 22 (22.7 %), 26.3 % |

The difference is TsM_000955400 (fn3-fn3, GPI, in the mixed OG0000011). It is an OAF member under r1 only.

## Reviewer-named genes (`egg_named_genes_check.tsv`, r1 membership; tiers and ranks of the withdrawn interim rule — calibrated classes in `egg_named_genes_interim_vs_calibrated.tsv`)

| gene | label | tier | rank among secreted/GPI | egg TPM (lib 1 / lib 2; reads) | cyst max TPM | spliced support | topology | OAF (r1) |
|---|---|---|---|---|---:|---|---|---|
| TsM_000027300 | top egg transcript (interim rule only) | strict | 1 | 8,897 / 6,161 (3,441 / 2,730) | 0.8 | NA (1 exon) | secreted | no |
| TsM_000390400 | TSOL18 | strict | 2 | 2,299 / 3,233 (1,381 / 2,225) | 0.6 | yes | secreted | yes |
| TsM_000647700 | Kunitz | strict | 7 | 398 / 2,122 | 0.0 | yes | secreted | no (panel: kunitz) |
| TsM_000522700 | Cys/Gly-rich | strict | 9 | 736 / 816 | 0.6 | NA | secreted | no |
| TsM_000187100 | reviewer 2 | lenient | 19 | 33 / 730 (5 / 133 reads) | 1.1 | NA | secreted | no |
| TsM_000140700 / TsM_000367600 | paralogous pair | lenient | 21 / 22 | 0 / 653 and 604 / 0 | 0.3 / 1.3 | no / no | secreted | no |
| TsM_001046700 | GP50-like | lenient | 27 | 419 / 1.1 | 0.0 | no | secreted | no (panel: gp50) |
| TsM_001234300 | Ser/Thr-rich, GPI tail | lenient | 40 | 12 / 115 (4 / 45 reads) | 0.4 | yes | GPI | no |
| TsM_000235800 | TSO45-1C-like (R2-06) | strict | – (TM by the uniform rule: no DeepSig SP) | 1,843 / 2,158 | 0.0 | yes | tm_no_sp | no |
| TsM_000342900 | CAP / GLIPR1-like | strict | – (78 aa, no SP: fragment) | 3,084 / 396 | 0.0 | no | none | no |
| TsM_000277700 | GP50-like | lenient | – (no SP) | 0 / 222 | 0.0 | no | none | no (panel: gp50) |
| TsM_000025400 / TsM_000331400 | tetraspanins | lenient | – (TM) | 6 / 519 and 63 / 0 | 0.4 / 0.2 | yes / no | TM | no |
| TsM_000968800 / TsM_000404200 | cathepsin L | enriched | – | 0.6 / 780 and 0 / 552 | 3.3 / 5.6 | no / no | none | no |
| TsM_000308000 | 58-aa fragment | none | – | 26.5 / 0 (3 / 0 reads) | 0.0 | no | none | no (dropped from OAF in r1) |
| TsM_000130200 / TsM_000203200 | TSOL16 / Tso31 | none | – | 0 / 0 | 2.8 / 0.0 | no / no | secreted / GPI | yes |

TSOL16 and Tso31 have TPM 0 because of their 2013 gene models: the egg reads lie outside the models. This is a
known limitation, and the per-gene BAM flag cannot catch it. Counted on the selected gene model with its UTR introns
(final integration, `results/expression/r2_egg_splice_selected_models_classes.tsv`), TSOL16A (TsM_000130200) has 2 / 183
unique spliced fragments on its 3'-UTR intron 5801-5879 and 1 / 0 on its coding introns (class replicated / b1); it is not
egg-specific (2.8 TPM in a cyst library). Tso31 has no egg read of any kind.

**Model/read discordance.** 47 genes have at least 5 spliced egg alignments while salmon TPM is < 1 in the same
library (`egg_bam_salmon_discordant.tsv`); none is an OAF member.

## Under the expression team's calibrated egg-evidence scale (revised 2026-12-12, round-1 integration)

**What changed on 2026-12-12.** The calibrated run first counted every class whose `evidence_strength` is not
"none" (a, b1, b2, c1, c2, d) and called a, b1, c1, c2 "replicated". Classes c1, c2 and d are unspliced exon
coverage whose numbers are of the order the intergenic null predicts; the expression team's definitions table marks
only a, b1, b2 as RNA evidence (`recommended_use == yes`). `30_egg_specific_table.py` now counts a, b1, b2
(replicated = a, b1). Old -> new (2026-12-12): egg-specific genes 64 -> 16 (18 since the final integration, see below); secreted or GPI 10 -> **8**; OAF among them
5 -> **5**; TM 5 -> 4 (3 since membership freeze 2: TsM_000120000 not called, see below).

**What the scale is.**
* It is the expression team's calibrated egg-evidence table, `results/expression/egg_evidence_genes.tsv`.
* **Final integration (review S-006, 2026-12-13).** For the 60 WBPS19 family genes the class is now counted on the
  SELECTED gene model (coding + UTR introns; rule `workflow/06_expression/docs/r2_egg_splice_rule.md`, table
  `results/expression/r2_egg_splice_selected_models_classes.tsv`, column `egg_evidence_class_selected_model`), not on
  the WBPS19 introns; every other gene keeps the external class. `30_egg_specific_table.py` does this by default
  (`--egg-evidence-selected-models`; `--no-selected-models` reproduces the previous outputs byte for byte, checked).
  Four genes change: TsM_000085200 e -> b1 (its selected model is the joined gene with TsM_000120000, whose 3'
  introns carry the fragments), TsM_000130200 (TSOL16A) b2 -> b1 (3'-UTR intron 5801-5879, 2 / 183 fragments),
  TsM_000501100 e -> b1 (round-2 3' fragment, 8 / 2 fragments on its coding intron), TsM_000955400 b2 -> b1 (3'-UTR
  intron 15183-15259, 3 / 180). Old -> new: genes with a spliced class 877 -> 879; egg-specific 16 -> 18 (TsM_000085200,
  TsM_000501100 added; TSOL16A stays out: 2.8 TPM in a cyst library); secreted / GPI set unchanged (8; both added
  genes are fragments without a call); replicated (a, b1) secreted / GPI 6 -> 7 (TsM_000955400). Previous files:
  `superseded/r2_egg_wbps19_introns/`.
* The run reads the frozen copy in `data/orthology/egg_evidence/external/` (md5 a7f8efa374c37a1d29c0129aa7962b4f,
  file mtime 2026-12-12 01:19). The current table (07:15) has the same `egg_evidence_class` for all 12,467 genes
  and identical values in every shared column; it only adds `egg_rna_evidence` and three helper columns. An
  independent recount from the current table gave the same 16 genes (2026-12-12, before the selected-model classes).
* Its class REPLACES our TPM / count / spliced evidence for "present in eggs". The egg-evidence classes are the
  spliced-RNA classes a, b1, b2 (spliced reads on annotated introns in >= 1 egg library).
* The cyst side is ours and unchanged: egg-SPECIFIC = < 2 TPM in all 31 cyst libraries.
* "Replicated" = classes a, b1 (spliced reads in both egg libraries); this plays the role of the interim strict
  tier.
* Files: `*.calibrated.tsv`, `egg_table.calibrated.run.json`, `egg_interim_vs_calibrated_crosstab.tsv` and
  `egg_named_genes_interim_vs_calibrated.tsv`. The interim files are unchanged.
* Same caveat: 2 poor stool-derived libraries; egg vs cyst only; no p-values. Absence of spliced reads is not
  evidence of absence (`results/expression/egg_detection_power.tsv`), and single-exon models cannot be assessed.

**Sizes.**
* 879 genes have a spliced-RNA class (a, b1, b2). Only **18** of them are < 2 TPM in every cyst library:
  - a 1, b1 14, b2 3;
  - 11 of the 18 are in the adhesome, 8 are OAF members, 1 is oncA-like.
* **8** of the 18 are predicted secreted or GPI-anchored; 3 more are TM (TsM_000235800, the tetraspanin
  TsM_000025400 and the OAF member TsM_000334200). These predictions are on the WBPS19 models; the RNA-supported
  model of TsM_000334200 (L060) is predicted GPI-anchored (`results/integrated/gene_models/family_member_table.tsv`),
  which would add it to the secreted / GPI set.
* The OAF member TsM_000120000 gets no signal-peptide, GPI or topology call (`not_called_fragment`) and is in
  neither subset: its annotated protein is the 3' fragment of a gene split across contigs (round-2 gene models,
  `results/integrated/gene_models/r2_model_evidence_classes.tsv`; the round-1 model built for it is withdrawn,
  `r2_withdrawn_models.tsv`). The rule is read from the frozen membership (`sp_gpi_topology_call_r2`).

**Secreted / GPI egg-specific genes, calibrated** (rank by mean egg TPM):

| rank | gene | class | interim tier | protein | note |
|---:|---|---|---|---|---|
| 1 | TsM_000390400 TSOL18 | **a (spliced, replicated)** | strict | 151 aa (WBPS19 model; RNA-supported model 130 aa), secreted | OAF |
| 2 | TsM_000647700 | b1 | strict | 88 aa, secreted | Kunitz (panel) |
| 3 | TsM_000406700 | b1 | strict | 149 aa, GPI | OAF |
| 4 | TsM_000955400 | b1 (b2 on the WBPS19 introns) | strict | 434 aa, GPI | OAF under r1 only (mixed OG0000011) |
| 5 | TsM_001234300 | b1 | lenient | 102 aa, GPI | Ser/Thr-rich, *Taenia*-specific |
| 6 | TsM_000790500 | b1 | strict | 179 aa, secreted | cestode-specific |
| 7 | TsM_000794200 | b2 | lenient | 239 aa, GPI | OAF (TSO45-like) |
| 8 | TsM_000621200 | b1 | none (4.9 TPM) | 155 aa, GPI | OAF |

Dropped by the revision (classes c2 / d, no spliced read): TsM_000027300 (c2: unspliced, replicated, single-exon
model, so splicing cannot be assessed) and TsM_001226600 (d).

**OAF share of the calibrated egg-specific secreted / GPI set:**

| set | membership | genes | share of genes | share of summed egg TPM |
|---|---|---|---:|---:|
| all egg-evidence classes (a, b1, b2) | r1 | 5 of 8 | 62.5 % | 75.3 % |
| all egg-evidence classes (a, b1, b2) | round 0 | 4 of 8 (TsM_000955400 not OAF) | 50 % | 64.6 % |
| replicated classes (a, b1) | r1 | 4 of 7 (TSOL18, TsM_000406700, TsM_000955400, TsM_000621200) | 57.1 % | 75.2 % |
| replicated classes (a, b1) | round 0 | 3 of 7 (TsM_000955400 not OAF) | 42.9 % | 64.5 % |

TSOL18 alone carries 50.2 % of the summed egg TPM of the calibrated secreted / GPI set, the Kunitz TsM_000647700
22.9 %. These TPM shares rest on egg salmon TPM, which the expression team considers dominated by background;
the gene counts are the more robust statement.

**Interim versus calibrated** (`egg_interim_vs_calibrated_crosstab.tsv`):
* Of the 106 interim strict genes: 74 are `e_not_above_background`, 21 are unspliced classes c1 / c2 / d, 1 is e1,
  1 is f, 9 stay egg-specific (1 a = TSOL18, 7 b1, 1 b2; before the selected-model count 6 b1, 2 b2).
* Of the 372 interim lenient genes: 332 are `e`, 27 are `d`, 6 are `f`, 7 stay egg-specific (6 before:
  TsM_000501100 is added by its selected 3'-fragment model).
* Of the 1,007 egg-enriched genes: 759 are `e`; none is egg-specific (all have >= 2 TPM in a cyst library).
* Only 2 calibrated egg-specific genes are not in an interim tier: TsM_000621200 and TsM_000085200 (0 egg TPM on
  its WBPS19 model; spliced fragments on the 3' introns of its selected joined model).
* **The interim tiers over-call relative to the calibrated scale.** 16 of the 478 interim strict + lenient genes
  have spliced egg reads and are < 2 TPM in all cyst libraries.

**Statements that hold under BOTH definitions:**
* TSOL18 is egg-specific, predicted secreted and spliced. On the calibrated scale it has by far the most spliced egg
  fragments of the set and is the top-ranked secreted / GPI gene. (It is also the only egg-specific gene in class a,
  i.e. with exon coverage above background in addition; that criterion uses an unscaled null that ignores the 4-5
  collapsed copies, so no statement rests on it: triage, "Egg evidence".)
* The OAF is a large part, but not the whole, of the egg-specific secreted / GPI set: 23–43 % of genes and
  26–30 % of TPM (interim tiers), 42.9–62.5 % of genes and 64.5–75.3 % of TPM (calibrated: replicated or all
  classes, r1 or round-0 membership).
* Kunitz TsM_000647700 and the non-OAF genes TsM_000790500 (cestode-specific, secreted) and TsM_001234300
  (*Taenia*-specific, GPI) are egg-specific under both.

**Statements that exist only under the interim rule:**
* TsM_000027300 as the most abundant egg-specific secreted transcript (interim: rank 1, about half of the
  egg-specific secreted TPM). On the calibrated scale it has no spliced read (class c2, single exon, not
  assessable by splicing), so it is not egg evidence. It remains outside the OAF and outside the adhesome under
  any definition.
* The Cys/Gly-rich TsM_000522700 (736 / 816 TPM).
* TsM_000187100.
* The paralogous pair TsM_000140700 / TsM_000367600.
* GP50-like TsM_001046700 and TsM_000277700.
* The CAP fragment TsM_000342900.
* The tetraspanin TsM_000331400.
* All of these except TsM_000027300 are class `e_not_above_background` on the calibrated scale.

**Observation, not adjudicated.** The calibrated per-library "above background" threshold is about 2,000–2,900
unique exon fragments (`t_joint_rep1/2`). It therefore also excludes genes with high salmon TPM and strong local
enrichment:
* **TsM_000522700:**
  - 735.8 / 816.2 TPM;
  - 1,209 / 1,610 unique exon fragments, against thresholds of 2,930 / 2,744;
  - local density ratio 0.80 / 2.18;
  - 0 / 0 unique spliced fragments;
  - class `e`.
* **TsM_001173000:**
  - 1,711.5 / 1,315.3 TPM;
  - 604 / 742 unique exon fragments, against thresholds of 2,012 / 1,968;
  - local density ratio 24.5 / 4.5;
  - class `e`. It is cyst-expressed in any case (cyst max 20.9 TPM), interim tier `egg_enriched`.

Whether such genes are egg-expressed is a question for the calibration's owners. Here they are reported under
both definitions.
