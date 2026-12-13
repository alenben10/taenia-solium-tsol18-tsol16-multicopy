# Fig S16 — RNA-seq quality control

Status: **READY NOW**.
(b) `rnaseq_pca` (scope all_runs_top2000var_log2TPM 33 runs; within_CastanedaCarpio2025_activation 21; within_Orrego2024_cysttypes 9):
PC1/PC2, colour study, marker stage_group; `rnaseq_pca_variance` (index column unnamed; fractions per scope); `rnaseq_correlation`
(33 x 33 Spearman, reorder to canonical stage order).
```
        run        PC1        PC2                       scope                          study                     stage_group condition
SRR32203157 -48.568353 -15.386045 all_runs_top2000var_log2TPM CastanedaCarpio2025_activation cyst_activated_6h_nonevaginated   PRE_TA-
SRR32203156 -47.934103 -15.013664 all_runs_top2000var_log2TPM CastanedaCarpio2025_activation cyst_activated_6h_nonevaginated   PRE_TA-
SRR32203155 -48.943015 -17.969583 all_runs_top2000var_log2TPM CastanedaCarpio2025_activation cyst_activated_6h_nonevaginated   PRE_TA-
```
(c) Old: `workflow/06_expression/05_summarise.py` scatter() 101-106, panels lines 107-150 (script-level code). Remove the 'Notes' block.
(e) Stage ids with underscores and 'cyst_noncultured_china' -> display names; egg libraries stand apart (mostly genomic DNA).
