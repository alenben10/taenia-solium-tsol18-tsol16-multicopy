# Locus layer (genome-wide translated search) -- round-2 summary

Generated 2026-12-13T11:30:42 by `workflow/04_loci_next/make_summary_r2.py` from the tables of `results/loci_next/` (every number is read from a table; nothing is typed by hand).

## What the locus layer is and is not

A locus is a genomic interval whose translation aligns to library proteins (MMseqs2-GPU translated search of each whole assembly against the c50 library and the T. solium self set), chained into gene-like structures. It is a SUPPLEMENTARY resource and a methods validation, not a core result: loci are not genes, locus counts are not gene counts, locus ids are not stable across rules or assemblies (join by coordinates), and a locus without a gene model is a candidate, not a discovery, unless it passes the classes and the negative control below.

## The fixed rule

Rule id `bits63_43_supportv1_domainfamily_r2` (`workflow/04_loci_next/fixed_rule.json`, frozen 2026-12-12T14:14:05-05:00, 10 documented amendment(s)); developed on: tsol_wbps only (WBPS19 PRJNA170813); written before any locus of tsol_mex/tsol_hua/tsol_pun was looked at. Anchor HSP: bits >= 63, identity >= 30 %, >= 50 aa; member HSP: bits >= 43. High confidence: validate_loci rule v1 (support clusters); family from the domain on the locus protein (Pfam GA or the module-10 unit rule); TE/repeat filter for loci without a gene model. Every assembly's `data/loci_next/<ds>/RULE.json` must show `code_matches_fixed_rule: true`.

## Per assembly (`table_S_locus_layer.tsv`)

| assembly | size (bp) | contigs | ORFs | HSPs c50 | anchors | loci | clean | high-conf. | dom.-conf. set | dom.-conf. set w/o gene model | ... after TE filter | max not-assessable frac | neg. ctrl false hc ub95/genome |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| tsol_wbps | 122,393,951 | 11,237 | 2,488,792 | 4,487,312 | 868,081 | 5,715 | 3,771 | 1,450 | 244 | 22 | 11 | 0.1045 | 18.3 |
| tsol_mex | 129,649,264 | 12,834 | 2,643,628 | 4,554,641 | 890,473 | 6,253 | 3,818 | 1,485 | 241 | 39 | 22 | 0.1634 | 19.38 |
| tsol_hua | 114,435,280 | 17,126 | 2,320,762 | 4,423,733 | 850,448 | 5,232 | 3,751 | 1,069 | 227 | not_applicable_no_annotation | not_applicable_no_annotation | 0.0497 | 17.11 |
| tsol_pun | 116,377,769 | 17,275 | 2,362,006 | 4,440,344 | 857,957 | 5,340 | 3,742 | 1,098 | 235 | not_applicable_no_annotation | not_applicable_no_annotation | 0.0715 | 17.4 |

`not_applicable_no_annotation` = no gene models for that assembly. Per-family counts (`domain_confirmed_set_by_family`) are in the table file only (internal QC policy, SCHEMA.md 3.9).

## Benchmarks against gene models (WBPS), old rule -> fixed rule

* Family label precision (clean annotated loci in Pfam-defined families whose gene carries that family's GA domain): old library vote 6.3 % (196/3,108) -> domain on the locus 96.3 % (155/161). The denominator SHRINKS from 3,108 to 161: the new label is given only where the domain is confirmed on the locus, so precision rises by abstaining; read it with the recall table below.

| recall of the 249 Pfam-GA truth genes | all loci | clean | high-confidence |
|---|---|---|---|
| any locus | 100.0 % | 96.4 % | 98.8 % |
| locus confirming one of the gene's families | 90.0 % | 86.4 % | 89.2 % |
| family_locus = gene's primary family | 73.1 % | 69.5 % | 73.1 % |
| old vote label strict | 89.2 % | 85.5 % | 88.3 % |
| old vote label lenient | 97.2 % | 93.6 % | 96.0 % |

* Curated oncosphere-antigen (OAF) loci of module 10 found by a fixed-rule locus: 50; labelled OAF by the old vote: 12/50 (fn3 38) -> by the domain rule: 50/50. Caveat: NOT independent -- the module-10 unit rule that labels the loci was built from the same curated OAF units.

## Same-isolate cross-assembly calibration (WBPS19 vs Mexico GenBank, one isolate)

* wbps loci in mex: 5,715 loci; absent 0 (one-sided 95 % upper bound 0.054 %); not assessable 3.7 %; high-confidence absent 0 (ub95 0.207 %).
* mex loci in wbps: 6,253 loci; absent 0 (one-sided 95 % upper bound 0.053 %); not assessable 9.7 %; high-confidence absent 0 (ub95 0.203 %).
Every `absent` between two assemblies of one isolate would be a method or assembly error; the four-way reciprocal matrices are in `crossasm/` (README there).

## Saturation of the pass-1 prefilter cap

* tsol_wbps: 0 of 1,099 sampled ORFs with hits lost a fixed-rule anchor in the uncapped re-search; stratified one-sided 95 % bound 2.4 % of 22,610 ORFs with hits; loci re-called with the lost HSPs: 0 changed.
* tsol_mex: 19 of 874 sampled ORFs with hits lost a fixed-rule anchor in the uncapped re-search; stratified one-sided 95 % bound 6.9 % of 24,044 ORFs with hits; loci re-called with the lost HSPs: 1 extra locus/loci, 0 high-confidence / domain-confirmed-set changes (lost anchors on low-complexity collagen-like loci, saturation/README.md).
* tsol_hua / tsol_pun: production saturation statistics only (`<ds>.saturation.tsv`); no uncapped re-search.

## Negative control (S3-08)

| control | class | false loci | Mb | one-sided 95 % upper bound per WBPS19 genome |
|---|---|---|---|---|
| reversed | all | 10 | 10.02 | 207.2 |
| reversed | clean | 3 | 10.02 | 94.7 |
| reversed | high_confidence | 0 | 10.02 | 36.59 |
| reversed | domain_confirmed | 0 | 10.02 | 36.59 |
| reversed | domain_confirmed_set | 0 | 10.02 | 36.59 |
| reversed | domain_confirmed_set_te_pass | 0 | 10.02 | 36.59 |
| dinuc_shuffled | all | 0 | 10.02 | 36.59 |
| dinuc_shuffled | clean | 0 | 10.02 | 36.59 |
| dinuc_shuffled | high_confidence | 0 | 10.02 | 36.59 |
| dinuc_shuffled | domain_confirmed | 0 | 10.02 | 36.59 |
| dinuc_shuffled | domain_confirmed_set | 0 | 10.02 | 36.59 |
| dinuc_shuffled | domain_confirmed_set_te_pass | 0 | 10.02 | 36.59 |
| combined | all | 10 | 20.04 | 103.6 |
| combined | clean | 3 | 20.04 | 47.35 |
| combined | high_confidence | 0 | 20.04 | 18.3 |
| combined | domain_confirmed | 0 | 20.04 | 18.3 |
| combined | domain_confirmed_set | 0 | 20.04 | 18.3 |
| combined | domain_confirmed_set_te_pass | 0 | 20.04 | 18.3 |

Details, what the control does and does not bound: `negctrl/README.md`.

## Limitations

* Loci are alignment-based gene-like intervals; exon boundaries and short terminal exons are less precise than gene models; merges with neighbouring gene models occur (benchmark tables).
* Family labels are given only where the domain is confirmed on the locus protein; unlabelled loci are not evidence of absence of a family.
* Unannotated assemblies (Huancayo, Puno) have no gene-model classes; their loci are all `not_applicable_no_annotation`.
* Cross-assembly `absent` requires a whole-assembly alignment spanning the site; fragmented assemblies make many loci not assessable.
* Saturation and negative-control bounds are limited by sample size (10 Mb controls; stratified samples).

## Status of the phase-B steps (`workflow/03_search_next/run_post_driver.sh`)

| step | status |
|---|---|
| gate | gate 2026-12-13T07:03:40-05:00 |
| negctrl | negctrl 2026-12-13T11:19:12-05:00 |
| rederive | rederive 2026-12-13T07:48:00-05:00 (assemblies in assembly_summary.tsv: tsol_wbps, tsol_mex, tsol_hua, tsol_pun) |
| crossasm | crossasm 2026-12-13T11:24:33-05:00 |
| migrate | migrate_apply 2026-12-13T11:29:22-05:00 (preflight verdict: GREEN_WITH_E2E_RETARGET; applied: yes) |
| final | not run |
