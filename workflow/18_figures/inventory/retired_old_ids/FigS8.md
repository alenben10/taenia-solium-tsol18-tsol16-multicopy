# Fig S8 — Depth along the TSOL16 and 45W/Tso31 contigs

Status: **READY NOW** (round-1 read tables; locus-specific, membership-independent).
(b) `locus_depth_tracks_r1` contig 'pathogen_TSM_contig_02541' (TSOL16, 6,665 bp) and 'pathogen_TSM_contig_00794' (45W/Tso31, 36.6 kb);
ratio_all_gc per bin (bin_start0 0-based); drop SRR644531; grey band null_band_lo_union5/hi. Deletion: `zero_coverage_blocks` contig 00794
rows of SRR646564 / SRR650708 (length 4,582) and `structural_family_loci` (block_len 4582, L013). TSOL16 links: `tsol16_mate_links`,
`tsol16_clip_clusters` (head_to_tail_test rows).
```
sample_id                    contig  bin_start0  bin_end  ratio_all_gc
SRR524725 pathogen_TSM_contig_02541           0      200        3.9718
SRR524725 pathogen_TSM_contig_02541         200      400        4.5655
SRR524725 pathogen_TSM_contig_02541         400      600        4.8353
```
```
                   contig          locus    s0     e  block_len       run                                                                                                             classification
pathogen_TSM_contig_00794 tsol_wbps:L013 22629 27211       4582 SRR524725 homozygous_deletion_relative_to_reference (Peruvian material); supported by spanning pairs, Peruvian assembly joins flanks
pathogen_TSM_contig_00794 tsol_wbps:L013 22629 27211       4582 SRR646564 homozygous_deletion_relative_to_reference (Peruvian material); supported by spanning pairs, Peruvian assembly joins flanks
pathogen_TSM_contig_00794 tsol_wbps:L013 22629 27211       4582 SRR650708 homozygous_deletion_relative_to_reference (Peruvian material); supported by spanning pairs, Peruvian assembly joins flanks
```
(c) Old: `workflow/12_reads/18_fig_depth_tracks.py` main() panels b, c (lines 115-151 loop). Gene tracks: `model_exons`.
(d) Deletion length 4,582 from the table (old note said 4,585 = withdrawn key `read_l013_deletion_bp_report`).
(e) 'TSO45-4-type' for L011; never 'tandem' for TSOL16; 'deleted in one Peruvian genotype', not 'in Peru'.
