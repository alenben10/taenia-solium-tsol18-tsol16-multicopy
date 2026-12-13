# Fig S11 — Read-based variation

Status: **DRAFT-ON-CURRENT-DATA** (plotted data fresh; `variants_family_loci` is on the round-0 locus list, pre-freeze -> stale).
(b) A: `het_vs_depth` (het_per_kb by window_ratio_bin, per library; 'isolate' column = genotype label) or `read_variants_fig` panel 'a';
B: `read_variants_fig` panel 'b' (element per_Mb_95CI, genotype_membership) + `sample_identity`; C: `read_variants_fig` panel 'c'
(protein_region, locus_CDS_depth_ratio, allele fractions per library) with source rows in `variants_family_loci` (aa_change, af_q0 per run).
```
panel                        element                         series       x        y      n
    a het_per_kb_by_window_ratio_bin SRR524725|het_GT_QUAL30_any_AB    <0.5 0.637650  135.0
    a het_per_kb_by_window_ratio_bin SRR524725|het_GT_QUAL30_any_AB 0.5-0.8 0.018022  226.0
    a het_per_kb_by_window_ratio_bin SRR524725|het_GT_QUAL30_any_AB 0.8-1.2 0.025833 1785.0
    a het_per_kb_by_window_ratio_bin SRR524725|het_GT_QUAL30_any_AB 1.2-1.5 0.244340 3673.0
```
(c) Old: `workflow/12_reads/28_fig_variants.py` panel_a() 99-155, panel_b() 156-274, panel_c() 337-442, legend_c() 443-461. Reuse data logic;
TSOL18 and TSOL16 rows of panel c move to Fig 4C/4D (refer).
(d) Key `read_assembly_snv_peru_confirmed_fixed` 0 is NOT printed (caption: zero coding differences is the number expected by chance).
(e) Retired strings inside data: 'fixed', 'Fixed Mexico-vs-Peru coding differences: 0', 'isolate', 'in one isolate's Illumina library only',
'SP' without 'predicted'; 'homozygous differences between the two sequenced genotypes'.
