# Fig S20 — Expression of the strict adhesion-domain set (priority 3)

Status: **DRAFT-ON-CURRENT-DATA** (stale 167-gene set; canonical strict set is 168; regenerate after S3-04).
(b) `adhesome_expression_fig` (167 genes: log2TPM1__<stage> for 8 stage groups, egg excluded; architecture_class incl. 'taeniid_onco_antigen'
40 = superseded count; surface_candidate; egg_rna_evidence; activation_responsive) or rebuild from `gene_stage_summary` (mean_TPM__<stage>)
for the canonical strict set (168, `adhesome_counts_canonical` strict_new) and `egg_evidence_genes` (egg strip).
```
      gene_id architecture_class surface_candidate          egg_rna_evidence  log2TPM1__cyst_noncultured  log2TPM1__scolex
TsM_000358200      adhesion_gpcr               yes no_spliced_read_multiexon                    2.258217          1.620586
TsM_000376800      classical_cam               yes       spliced_one_library                    8.381738          6.682306
TsM_000233200      classical_cam               yes no_spliced_read_multiexon                    6.397495          6.757330
```
(c) Old: `workflow/08_adhesome/80_figures.py` lines 172-212. One panel and one colour scale per study (R2-37).
(e) Genes with unreliable quantification (gene_models expression_reliability / `genes_expression_unreliable_model` = 20) show the locus-level
evidence class, not TPM; 'surface' strip -> 'adhesion-type domain predicted extracellular'; no 'adhesome'; columns of different studies not compared.
(g) Strict gene list: `adhesome_master` (in_strict == 1 (integer) -> 168 genes; expression_reliability_flag); `derive/figS20_matrix.py`
from=adhesome_master,gene_stage_summary,egg_evidence_genes,rnaseq_samples.
