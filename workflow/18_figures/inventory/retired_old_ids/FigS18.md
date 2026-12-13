# Fig S18 — Adhesion-domain census with the oncA-like row and the host-interface panel

Status: **DRAFT-ON-CURRENT-DATA** (module 11/08/14 tables pre-date freeze1; plan: regenerate after S3-04). OAF counts in the canonical
table already equal freeze1 (42/38/59/71/86/36/16/23 for tsol_wbps/tsol_gb/tsag/tasi/tmul/htae/emul/egra).
(b) `census_counts` definition == 'permissive', count_mode == 'multilabel' (check which count_mode the plan's 'permissive layer' means:
'genes' and 'primary' also exist); cell colour = per_10k_genes, printed n_genes; rows = families (display names via `adhesion_families_config`),
then 'oncA_like_FnIII_group', then host-interface families from `host_panel_counts` (row_type); columns = 15 gene sets in the order of
`census_tree_order` (cladogram) / consistency_rules; completeness strip busco_C (`geneset_completeness`).
```
           family_id species_tag definition count_mode  n_genes  per_10k_genes
taeniid_onco_antigen   tsol_wbps permissive multilabel       42         33.992
taeniid_onco_antigen     tsol_gb permissive multilabel       38         32.057
taeniid_onco_antigen        tsag permissive multilabel       59         44.833
taeniid_onco_antigen        tasi permissive multilabel       71         53.295
```
(c) Old: `workflow/08_adhesome/80_figures.py` lines 34-83 (fig1 heat maps) and `82_fig_counts_on_tree.py` main() 57-151. Reuse cladogram
layout(); drop '+OAF', '+oncA', '-oncA', Dollo labels, 'stable: expanded' footer, '[core adhesion]', 'taeniid_onco_antigen'.
(e) No strict cross-species values; 'adhesion-domain repertoire', not 'adhesome'; hosts are a control; no p/q/z.
