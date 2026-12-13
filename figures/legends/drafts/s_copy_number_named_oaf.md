# s_copy_number_named_oaf (FigS5) - coder notes for WP-LEGENDS (WP-5)
- Script `figS_copy_number_named_oaf.py`; data `FigS5_data.tsv` (one row per locus x library x method; `locus_key` = the key column of ts_locus_copy_number; `row_label`; `depth_lo_four`/`depth_hi_four`/`depth_median_four` = drawn range and tick; `depth_gaiix`; `kmer_lo_peru1`/`kmer_hi_peru1` = open bar; `discordant`; `n_block`; `row_pitch_mm`).
- Target: CDS union of each locus (never the TSOL18 unit). Library sets: depth range = four interpretable libraries other than GA IIx; 25-mer range = two Peruvian genotype 1 libraries; GA IIx 25-mers not drawn (run_usable False in the read team's table; in the table).
- Per-library values asserted equal (two decimals) to the locus table TSV (704 values at the last run).
- Order: blocks named / OAF-only; within a block by the four-library median, highest first (stated in the key).
- 0 after the axis break: one locus each with a 0 read depth or 0 read 25-mers (e.g. the Tso31-like locus deleted in Peruvian genotype 1 has 25-mers 0).
- Labels: name of a named antigen (italic; with gene id or contig:start where the name repeats), else WBPS19 gene id of the member gene, else contig_N:start (bp; scaffolds written "scaffold N" because the wording check refuses snake_case other than contig names). No locus IDs (A-009/A-069).
- Height 210 mm (brief 195): 46 rows at the 3.8-mm minimum plus two-line reference labels and a two-row key.
