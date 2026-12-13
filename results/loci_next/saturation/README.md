# Saturation bound, stratified (S3-09 iii, reduced; round 2)

**Design.** Pass 1 caps the prefilter list at 4,000 targets per ORF; ORFs that look saturated are re-searched uncapped
in pass 2. A stratified random sample of the ORFs NOT re-searched was re-searched uncapped on CPU
(`saturation_uncapped_check.sh`: full target list, production alignment settings). Lost HSP = in the uncapped result,
not in pass 1. Anchor = FIXED rule (bits >= 63, identity >= 30 %, >= 50 aa; the round-1 tables flagged the E rule and
bits 60/68). Bound (`workflow/03_search_next/saturation_stratified_bound.py`): per stratum the exact one-sided 95 %
Clopper–Pearson bound x stratum population (census strata: the observed count), summed — separately for ORFs with
pass-1 hits and hit-less ORFs. Summing per-stratum 95 % bounds is conservative. Files: `saturation_stratified_bound.tsv`
(dataset x stratum + totals + pooled-naive rows), `saturation_per_stratum_<ds>.tsv`, `saturation_production_stats.tsv`,
`saturation_tsol_mex_uncapped_{check,lost_hsps,sample}.tsv` (Mexico report copies).

| | WBPS (3 runs pooled) | Mexico (1 run, 12 Dec) |
|---|---|---|
| ORFs re-searched (with hits / hit-less) | 1,099 / 1,000 | 874 / 500 |
| pass-1 rows reproduced | all (0 missing) | all (0 missing) |
| lost HSPs (non-saturated strata) | 136 in 83 ORFs | 250 in 117 ORFs (229 distinct contig-level HSPs) |
| lost HSPs >= 63 bits / fixed-rule anchors | 1 (70 bits, 28.3 % id) / **0** | 26 / **25 in 19 ORFs** (15 census nb_rank, 1 acc100_999_deep, 1 acc10_99_deep, 2 acc10_99_shallow) |
| stratified ub95, ORFs with hits | **552 ORFs = 2.44 % of 22,610** (2.50 % of the 22,101 in sampled strata) | **1,669 = 6.94 % of 24,044** (7.05 % of 23,470 sampled) ; point estimate 199 (0.83 %) |
| stratified ub95, hit-less | 0 / 1,000 -> **0.30 %** of 2,464,666 | 0 / 500 -> **0.60 %** of 2,617,927 |
| pooled naive ub95 (with hits) | 0.27 % | 3.2 % |
| saturated controls vs production pass 2 | 10/10 identical (round 1) | 5/5 identical (0 rows differ either way) |
| loci re-called with lost HSPs (fixed rule) | 5,715 -> 5,715, 0 changed | 6,253 -> 6,254 (+1, not hc); 13 attribute changes, 0 hc / domain_confirmed_set changes |

**Reviewer's figures reproduced exactly** for WBPS: 551.7 ORFs = 2.50 % of 22,101 and 0.30 % of 2.46 M (census strata
nb_acc 45 + nb_rank 464 contribute 0). The bound is dominated by the shallow strata where few ORFs were sampled: WBPS
acc1_9_shallow 125 of 17,242 (408 of the 552), Mexico acc1_9_shallow 50 of 18,035 (1,049 of 1,669, with 0 losses
observed) and acc10_99_shallow 2/50 of 4,305 (519). Mexico, unlike WBPS, does lose fixed-rule anchors (mostly in the
census near-boundary-rank stratum, mostly collagen / C-type lectin / laminin targets on low-complexity loci). Their
locus effect was checked directly (`sat_loci_recheck_fixed.py`, the frozen hsp_to_loci of the fixed rule on the hit-table
copies + lost HSPs): one extra locus (MIEF01010759.1:83241-83780 -, 64 bits, E_std 1.4e-9, tcov 0.24: not
high_confidence) and 13 loci with more chains/support (12 low-complexity, 1 hc locus with 2 extra chains); no locus lost
or moved, no high_confidence or domain_confirmed_set change (L003349 crosses E 1e-20 but fails hc on low_complexity).
**What the bound does not show.** It bounds ORFs losing >= 1 anchor HSP, not loci or classes (the re-call does that for
the sampled ORFs only); its width reflects sample size, not observed losses (WBPS 0 events everywhere); it assumes random
sampling within strata and the fixed stratum definitions; hit-less ORFs are bounded only to 0.3 / 0.6 % of millions of
ORFs (7,372 / 15,638 ORFs). Saturated ORFs are not bounded (pass 2 is the uncapped search). Huancayo / Puno: not run
(mechanical once their search ends; ~1.6 h CPU each per the triage).
Production statistics (`saturation_production_stats.tsv`, c50 library): WBPS 24,126 ORFs with hits, 1,516 saturated
(6.3 %) re-searched in pass 2 (+2.07 M alignments); Mexico 25,701 / 1,657 (6.4 %) (+2.08 M).
