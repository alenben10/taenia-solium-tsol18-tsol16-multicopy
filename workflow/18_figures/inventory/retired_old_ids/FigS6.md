# Fig S6 — Gene order around the named arrays

Status: **READY NOW** (module 10; relabel required). Height: split over two pages if needed.
(b) `array_synteny` (464 features, 6 panels; row = assembly track; feature anchor / family locus / gene; x_kb window-relative; flipped);
evidence class per row from `synteny_groups` (evidence_strength) and `synteny_groups_positional`.
```
          panel        row_label        row_kind  tag     feature        id   type   x_kb
45W/Tso31 array T. multiceps LG1 array tmul:A001 tmul anchor_gene OG0003543 anchor 147.61
45W/Tso31 array T. multiceps LG1 array tmul:A001 tmul anchor_gene OG0004599 anchor 185.47
45W/Tso31 array T. multiceps LG1 array tmul:A001 tmul anchor_gene OG0003413 anchor 195.94
45W/Tso31 array T. multiceps LG1 array tmul:A001 tmul anchor_gene OG0003988 anchor 203.32
```
(c) Old: `workflow/10_antigen_family/fig_synteny.py` main() lines 57-185 (win() 69-...). Reuse window/flip logic.
(d) 'Two, not three, synteny groups with positional evidence in two genera': `synteny_groups_OAF_in_ge2_genera_positional` = 2 in
r2_synteny_key_numbers (key_numbers.tsv still says 3: stale).
(e) Retired data labels: panel "round-0 'EG95-type' clade: Taenia arrays" / "... Echinococcus arrays" -> 'unnamed OAF array (SG023 / SG129)';
'18-kDa type (To18 array)' -> '18K type'; 'T. solium GCA Mex' -> accession; no 'EG95-type genes in Taenia'.
