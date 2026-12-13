# Frozen phase-1 selection (WP-E, integration phase 1, 2026-12-12)

`model_selection_phase1.tsv` = selected columns of `results/integrated/gene_models/model_selection.tsv` as written by the
phase-1 run (md5 of the full phase-1 file: `455123cb94506dffe4a9a3fd55feefaa`), frozen before the lead-review fix-backs of phase 2 (stricter
selection rule, evidence sources / support strength, automatic-model labels). `e03_select_models.py` compares the
current selection with it and writes `selection_changes_after_lead_review.tsv`; nothing else reads it.

`master_phase1_model_columns.tsv` = model-dependent columns of `results/integrated/tsol_adhesome_master.tsv` as built in
phase 1 with the round-0 model rule behind the plug-in (md5 of the full phase-1 master: `fffa76e0412b81bd4ede43fa5c5783b1`). Step
`04_build_master.py` compares the evidence-graded plug-in with it and writes `results/integrated/model_plugin_effect.tsv`.
