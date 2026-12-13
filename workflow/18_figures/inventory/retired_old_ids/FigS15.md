# Fig S15 — Calibration of the egg evidence scale

Status: **READY NOW** (module 06, genome-wide; key_numbers pre-freeze only for printed keys).
(b) A: `egg_scatter` (exon_frag_unique_rep1 vs rep2, egg_evidence_class / class_group; 12,467 genes); B: `egg_power_fig` (44 rows) with
`egg_detection_power` (full); C: `egg_spliced_ladder` (k, rep1, rep2, both, expected_both_if_independent, chosen_K at k = 5).
```
 k  n_denominator  rep1  rep2  both  expected_both_if_independent  chosen_K
 1          10407   729   420   263                         29.42     False
 2          10407   403   227    94                          8.79     False
 3          10407   232   167    50                          3.72     False
 5          10407    99   139    32                          1.32      True
10          10407    44   123    17                          0.52     False
20          10407    31   106    11                          0.32     False
50          10407    25    80    10                          0.19     False
```
(c) Old: `workflow/06_expression/fig_egg_evidence.py` main() 35-110 (panels A, B). (d) Poisson bound '53-110 TPM for 500-1,000 nt' — no key
found: derive from egg_power_fig (tpm_required by exonic_length) or request a key.
(e) Class letter codes (a_, b1_, b2_, c, d, e1, e) retired -> display names of the egg RNA evidence scale; exon-coverage classes are not
interpreted at collapsed loci.
