# Fig S10 — Library diagnostics and the general collapse

Status: **PENDING in part** (k-mer spectrum S1-03 b,c and collapsed-by-class S1-07 not delivered); A-C drawable now.
(b) A GC response: `gc_bias_curves` (sample_id x mode x scale; gc, fitted_ratio) + `gc_diagnostic` (GA IIx TSOL18 excess: row_type gc_effect,
gc_adjusted_estimate). B reproducibility: `library_reproducibility` (pair, gm_bin, median_log2, q2_5, q97_5) or `copy_number_overview` panel 'c'.
C window depth: `window_ratio_hist` (ratio_type all_gc / unique_gc; window_set all_windows / map_ge0.9; bin_lo, bin_hi, n_windows) and
`collapsed_summary` (frac_assembly_ge1.5, Mb_ge1.5, read_implied_nuclear_Mb_gc). D spectrum: `kmer_spectrum` (pending).
```
                pair         A         B                                                           differs_by  gm_bin     n  median_log2    q2_5  q97_5
Peru1 MP vs Peru1 PE SRR650708 SRR646564 technical only: same genotype, same platform, different library type 0.8-1.2 94125       0.0039 -0.4321 0.4621
Peru1 MP vs Peru1 PE SRR650708 SRR646564 technical only: same genotype, same platform, different library type 1.2-1.5  5284       0.1676 -0.2499 0.7071
Peru1 MP vs Peru1 PE SRR650708 SRR646564 technical only: same genotype, same platform, different library type 1.5-2.5  7600       0.1742 -0.2292 0.7330
```
(c) Old: 18_fig_copy_number_overview.py lines 139-163 (panel c).
(d) `readcn_genome_frac_ge1_5` '15.0-17.2 %', `readcn_read_implied_genome_mb` '190-236' (mapping-based).
(e) Drop SRR644531 and SRR14668031 everywhere; libraries of the same DNA differ by up to a third in collapsed sequence (SRR646564 vs SRR650708).
(f) Fallback: 'mapping-based; not checked against a k-mer spectrum'.
