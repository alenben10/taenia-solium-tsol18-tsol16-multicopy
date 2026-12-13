# Requests to WP-TABLES (tablelib, textlib, tables) from the figure set

The new table set (keys, numbers in order of first mention) is in `figures/FIGURE_SET_FINAL.tsv` (kinds "main table" and
"supplementary table") and section 5 of `figures/FIGURE_SET_FINAL.md`. Ids refer to `figures/review/RESPONSE.tsv`.

<!-- ISSUES:BEGIN -->
Issue ids assigned to WP-TABLES (full text in RESPONSE.tsv and the two issues.tsv): A-098, A-099, A-100, A-101, A-102, A-103, A-104, A-105, A-106, S-002, S-030, S-031, S-032, S-053.
<!-- ISSUES:END -->

## Assumed by the figure briefs
1. **Cross-reference resolver** in `textlib`: `{ref:<key>}` and `{ref:<key>.<panel>}` -> "Fig 4", "Fig 4B", "Table S6", from
   `figures/FIGURE_SET_FINAL.tsv`; error on an unknown key; used by tables, legends (WP-LEGENDS) and, through `fs.text.ref`, by
   figure text (WP-STYLE request 24). Tables, notes and scripts never type a figure or table number (CONTRIBUTING 7.3).
2. **Renumbering** of the table set as in the TSV: old S25 -> `ts_nomenclature` (S2), S12 -> `ts_junctions` (S3), S15 -> S4,
   S11 -> S5, S13 -> S6, S14 -> S7, S3 -> S8, S4 -> S9, S5 -> S10, S7 -> S11, S23 -> S12, S10 -> S13, S8 -> S14, S6 -> S15, S9 -> S16,
   S21 -> S17, S22 -> S18, S19 -> S19, S20 -> S20, S16 -> S21, new `ts_mixed_architecture` (S22), S17 -> S23, new
   `ts_adhesion_gene_expression` (S24), S18 -> S25, S2 -> S26, S24 -> S27, S26 -> S28. Output files named by new id, the key in the
   manifest note; old outputs superseded.
3. **New table `ts_mixed_architecture`** (old Fig S14B, A-082): per mixed-architecture gene model, gene set, bridge-intron fragments
   (1-3), joining fragments, libraries, result of the check; inputs `mixed_architecture_check_r2`, `mixed_architecture_introns_r2`
   (registered); "not assessed" per the table rule (A-101).
4. **New table `ts_adhesion_gene_expression`** (per-gene values of old Fig S20, A-095): gene model, adhesion family (registry display
   name), TPM per T. solium stage group (study named), egg RNA evidence class, unreliable-model flag; inputs `adhesome_master`,
   `gene_stage_summary`, `egg_evidence_genes`, `adhesion_families_config`, `rnaseq_samples`; > 60 rows: TSV/XLSX only (A-104).
5. **TSA18 part of `ts_variant_reads`** (S-053, R12): rows form A / form B x the two T. saginata libraries; mapping counts at the
   diagnostic sites and form-specific 25-mer counts; assembly state; inputs to register: `tsa18_read_support` ->
   `results/read_based/r2_tsag_tsa18_read_support.tsv`, `tsa18_diagnostic_sites` -> `r2_tsag_tsa18_diagnostic_sites.tsv`,
   `tsa18_genbank_records` -> `r2_tsa18_genbank_records.tsv` (all on disk, not superseded); key numbers `r2read_tsa18_*`.
6. **One counting rule** for variant reads (S-008): `ts_variant_reads` and Table 3 use `r2_fig_variant_fractions.tsv` (base quality
   >= 20, duplicates excluded), the same as Fig 4B-C (WP-4 registers it as `variant_fractions_r2`); mate-pair Y69 19/77.
7. **Table 2** (S-002, S-005, S-031): ruled joint estimate 4.3 (3.6-5.2) with supported sets of every joint estimate (incl. k-mers of
   two Illumina libraries without GA IIx); 21-mer genome size 245-253 Mb (GenomeScope2 247-249 Mb) beside 190-236 Mb and 122.4 Mb
   (R13); OAF share >= 1.5 per library; junction-based numbers (head-to-tail 5.3, unit-to-flank 1.9); interval kind in its own
   column; R10 companion statement in the note.
8. **Table 3** (S-006, S-032, S-035): TSOL16A egg class on the selected model (3'-UTR fragments counted separately; never "not
   detected in eggs"); rows for Tsol15 (TsM_000120000) and TsM_000334200; TSO45-3A/5A-type row (13-44 % in four libraries; nearly
   missing from Mexican genotype A); k-mer copies; "not called: incomplete model"; "deleted in Peruvian genotype 1".
9. **Table 1** (S-013, S-030): footnote on genotype assignment; footnote for the Zambian genomic run (29-fold unit, unexplained);
   one wording for its single-copy depth.
10. **Shared formatters and registries**: `frac(k, n)` and the class-name / species / gene-italic registry shared with figstyle
    (A-012, A-100), so that a class has one spelling in figures, legends and tables.
11. **Identifiers**: figures and legends carry no locus/group IDs (L..., O..., SG...); tables that are the data key may keep them in
    a TSV/XLSX column (PLAN_NOTES question 2 asks the lead); rendered DOCX/Markdown follow the lead's answer.
12. Values that the figures read from tables are the same numbers: Fig 4E and `s_xsp_copy_number` vs `ts_unit_species`; Fig 5A vs
    `ts_complement`; Fig 7A vs `ts_egg_evidence` (selected models).
