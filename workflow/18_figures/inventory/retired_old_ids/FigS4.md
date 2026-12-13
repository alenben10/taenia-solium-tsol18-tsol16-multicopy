# Fig S4 — Predicted-structure test

Status: **READY NOW** (module 15, 13:00-13:02).
(a) M. corti candidates neither OAF-like nor generic-like; oncA-like units not closer to OAF than to generic FnIII.
(b) `structure_delta` (857 points): panel A (x = unit set, y = Delta = S_OAF - S_GEN), A_margin (M. corti), B (x = S_GEN, y = S_OAF),
C (mean pLDDT); groups 'OAF\nheld-out', 'own\ntype left out', 'generic...', 'M. corti\ncandidates' (labels with embedded newlines):
map to 'OAF', 'generic FnIII', 'oncA-like FnIII group', 'M. corti candidates (undecided)'.
```
panel         group                     model_id   x      y
    A OAF\nheld-out  ref_uniprot__O76993__12-107 NaN 0.1794
    A OAF\nheld-out  ref_uniprot__Q867R3__28-124 NaN 0.1321
    A OAF\nheld-out  ref_uniprot__O76992__19-115 NaN 0.1312
    A OAF\nheld-out ref_uniprot__O76993__108-204 NaN 0.1207
```
Thresholds: `structure_calibration` rows t_hi 0.078 / t_lo -0.073 (= keys `r2_struct_t_hi`, `r2_struct_t_lo`), dashed (fixed before prediction).
Candidates: `structure_candidates` (Delta, outcome); verdict: `structure_verdict`.
(c) Old: `workflow/15_structure/07_figure.py` (script without functions; panel A lines 68-104, B 105-120, C 121-137). Do NOT carry bare
'S_OAF', 'S_GEN', 't_hi', 't_lo' axis labels.
(d) `r2_struct_mcorti_delta_range` '-0.029 to 0.023', `r2_struct_oncA_generic_like` '38/43', `r2_struct_mcorti_outcomes`.
(e) Relative similarity only; no surface-patch or epitope statement.
