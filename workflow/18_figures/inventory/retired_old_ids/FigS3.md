# Fig S3 — Recall: leave-one-out and per-type curves

Status: **READY NOW** for B (round-2); A on round-1 data (fresh; membership-independent).

## Panel A — leave-one-type-out / leave-one-genus-out (ready-data)
(b) Preferred `recall_calibration_r1` panel 'A' (series 'LOTO_<type>:all', 'LOGO_<genus>...'; y recall, n held-out units) = the old plotted
data; full source `recall_leave_one_out` (15,049 rows; filter design/threshold to the frozen rule, scenario as in 36_detection_limit.py).
```
panel                series      x   y   n
    A          LOTO_18K:all 0.9655 8.0  29
    A          LOTO_16K:all 1.0000 7.0  12
    A       LOTO_45W_d1:all 1.0000 6.0  46
    A LOTO_45W_d2+Tso31:all 0.9360 5.0 125
```
(d) Printed n / N per bar: frozen-rule leave-one-genus-out keys `r2_recall_logo_echinococcus` 102/105, `r2_recall_logo_hydatigera` 87/90,
`r2_recall_logo_taenia` 545/666 (r2_key_numbers) — check they equal the bars (figF panel A predates round 2).
(c) Old: `workflow/10_antigen_family/36_detection_limit.py` main() ~lines 215-236. Neutral bar colour.

## Panel B — recall per named type and rate basis (ready-data)
(b) `recall_curve` all types (exclude controls or show dashed); marks per rate basis from `recall_statement` (split Taeniidae-Hymenolepididae,
level fnIII_unit, interval_kind IQR_...: expected_subs_per_site and its interval); `recall_pairs` (used_in_summary) for the rate spread.
(d) `r2_recall_rate_ratio_median` 6.471, `r2_recall_rate_ratio_iqr` '4.96-9.26'. (e) 'inter-quartile range of rates', not a CI; panel c
(specificity) dropped.
