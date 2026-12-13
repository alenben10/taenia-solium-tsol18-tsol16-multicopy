# Fig S12 — The 18K unit across species; T. multiceps long reads; digest

Status (re-checked 14:40): **DRAFT-ON-CURRENT-DATA** (A: `xsp18k_unit_hits` / `xsp18k_unit_summary` written 14:40; B long-read files
14:15, verdict not reported; C ready).
(b) A: `xsp18k_unit_summary` (13 genomes; unit_hits_minimap2, unit_length_hits, unit_identity_range 'a-b' string, strands, flank adjacency)
and `xsp18k_unit_hits` (122 hits; filter method to minimap2, probe 'tsol_unit'; identity 0-1); cross-check `type18_16_copies`. B: `tmul_array_longreads`, `tmul_pacbio_units_per_read`, `tmul_pacbio_gap_edges`,
`tmul_array_depth`, `key_numbers_tmul_pacbio` (see Fig3.md panel E). C (optional, priority 3): `tsol18_insilico_digest`
(cuts_per_unit == 1 rows -> one band of unit_length_band 5,363 bp).
```
                    sequence enzyme  cuts_per_unit unit_length_band    cds_carrying_fragment_bp site_overlaps_N
tsol_unit_contig01408_1-5363  BamHI              1              yes 5363(1144/1144 CDS-span bp)            none
tsol_unit_contig01408_1-5363   PstI              1              yes 5363(1144/1144 CDS-span bp)            none
tsol_unit_contig01408_1-5363  BglII              1              yes 5363(1144/1144 CDS-span bp)            none
tsol_unit_contig01408_1-5363  EcoRV              1              yes 5363(1144/1144 CDS-span bp)            none
```
(e) Never 'one TSOL18-type gene' for another Taenia; assembled loci are not copy numbers; T. solium assembly names by accession
(62's GENOMES list labels tsol_hua 'Huang' and tsol_pun 'Puno': do not print).
