# s_library_gc (FigS3) - coder notes (WP-5)
- Script `figS_library_gc.py`; data `FigS3_data.tsv`: A = fitted curves (gc_bias_curves, mode all, genome_windows, within gc_fit_range); B = 35 TSOL18 windows (10 unit, 25 flank; the one 'mixed' window is left out as before), `gaiix_over_pe`; C = library_reproducibility rows (pair Peru1 MP vs PE, ratio_type all_gc; `summarised` False for family loci > 10, n = 4).
- B target: the read team's 500-bp diagnostic windows of contig_01408; "unit" = windows inside the whole unit 1-5,363 (not the unit body 1-4,609), "flank" = outside.
- C: three small panels (A-073) instead of three shapes; median as a 1.5-pt tick, ranges n300 (IQR) and n200 (2.5-97.5 %).
- B y axis linear (0.6-2.2); the old log axis with 0.8 / 1.5 labels is refused by the log-tick rule.
