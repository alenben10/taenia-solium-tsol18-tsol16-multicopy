# Fig S9 — Copy number of every family locus per library

Status: **PENDING** (S1-18 re-join to the 88 freeze loci; k-mers per locus S1-03). Test on the current round-0 files (draft).
(b) `copy_number_all_loci` (113 targets incl. 71 round-0 OAF loci, 18 oncA-like; ratio_/ci_lo_/ci_hi_<run> for the five libraries);
`copy_number_overview` panel 'a' (534 rows: locus x library, x position, tier, cls); expected `kmer_copy_number_all_loci` (pending).
```
panel          locus   x        tier          cls named_antigen sample_id  ratio
    a tsol_wbps:L050 0.0 named\ncore OAF_modelled        TSOL18 SRR524725 7.9522
    a tsol_wbps:L050 0.0 named\ncore OAF_modelled        TSOL18 SRR522869 3.8125
    a tsol_wbps:L050 0.0 named\ncore OAF_modelled        TSOL18 SRR522868 3.3104
    a tsol_wbps:L050 0.0 named\ncore OAF_modelled        TSOL18 SRR646564 4.2034
```
(c) Old: `workflow/12_reads/18_fig_copy_number_overview.py` lines 49-106. Do NOT carry tiers ('named\ncore'), 'OAF loci (71)', Peru2 points.
(d) Discordant loci flag: copy_number_all_loci discordant_between_libraries. 'Several loci at 7-15x': from data.
(e) Group by family class from `family_loci_membership` (count_class) after the re-join; subfamily column = best-profile labels (never shown).
(f) Pending: WP2-B S1-18 regenerated tables; WP2-B S1-03 k-mers for all loci.
