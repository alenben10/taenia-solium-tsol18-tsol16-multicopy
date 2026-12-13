# Fig S7 — Contigs carrying TSOL18, TSOL16 and the Tso31/TSO45 array in four assemblies

Status: **READY NOW** (data fresh; figio marks it draft only because freeze1 is not the final freeze).
(b) `locus_map_tracks` (29 loci; assembly, track OG004 / OG020 / OG030, contig, contig_len, locus, start, end, strand, completeness, label);
per-assembly loci of round 1 for checking: `family_loci_membership` (tags tsol_mex / tsol_hua / tsol_pun) — this is the "round-2 per-assembly
locus table" the plan expected (chosen); `type18_16_copies` for 'one locus per assembly'.
```
 assembly track                    contig  contig_len          locus  start   end strand                        label
tsol_wbps OG004 pathogen_TSM_contig_00794       38278 tsol_wbps:L011      2  1301      -              TSO45-4B (edge)
tsol_wbps OG004 pathogen_TSM_contig_00794       38278 tsol_wbps:O158   4729  6317      -                          NaN
tsol_wbps OG004 pathogen_TSM_contig_00794       38278 tsol_wbps:L012  15174 17366      -                        Tso31
tsol_wbps OG004 pathogen_TSM_contig_00794       38278 tsol_wbps:L013  22551 22943      +                   Tso31-like
tsol_wbps OG004 pathogen_TSM_contig_00794       38278 tsol_wbps:L014  35248 36640      + TSO45-like (TsM_000794200) ψ
tsol_wbps OG020 pathogen_TSM_contig_01408       18098 tsol_wbps:L050   1843  2986      +                       TSOL18
```
(c) Old: `workflow/10_antigen_family/fig_maps.py` fig_b() lines 68-160 (panel b2 from ~105). Drop panel b1.
(e) Labels: 'TSO45-4B' / 'TSO45-4B (edge)' -> 'TSO45-4-type two-FnIII product (contig-edge model)'; 'ψ' marks; assemblies by accession
(tsol_wbps = WBPS19, tsol_mex = GCA_001870725.1, tsol_hua = GCA_002082475.1, tsol_pun = GCA_002221735.1; never 'Huancayo'/'pooled Peru');
caption 'assembled loci, not copy numbers'.
