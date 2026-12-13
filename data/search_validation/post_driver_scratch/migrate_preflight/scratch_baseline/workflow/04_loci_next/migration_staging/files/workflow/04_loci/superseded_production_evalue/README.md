# Superseded production versions (E-value anchor rule) -- kept for the record

These are the exact files that produced the round-1 production loci of all four assemblies
(`data/loci/<ds>/`, driver `workflow/07_run/run_all_genomes.sh`, 11-13 Dec 2026). They were replaced by the
round-2 fixed-rule versions from `workflow/04_loci_next/` (bit-score anchors >= 63 bits, members >= 43 bits,
support clusters, hc rule v1; `workflow/04_loci_next/FIXED_RULE.md`, `MIGRATION.md`) by
`workflow/03_search_next/run_post_driver.sh` (step `migrate`). Nothing imports from this directory. The `04_loci/` copies keep their names, so the superseded caller still runs
(`python workflow/04_loci/superseded_production_evalue/04_loci/hsp_to_loci.py ...`; tests/v2/test_next_e2e.py uses it
for the legacy-equivalence test after the migration); the two `07_run/` scripts carry the suffix `.superseded` so
that they are not scanned as code of stage 04_loci (they name data/loci, data/search, results/loci, results/domains).
All are byte-identical copies of the originals (sha256 below, recorded before the migration in
`workflow/04_loci_next/migration_staging/STAGING_MANIFEST.tsv`). To reproduce the round-1 production loci,
`workflow/04_loci_next/hsp_to_loci.py --anchor-mode evalue --output-columns legacy` gives byte-identical tables
(`thresholds_legacy_equivalence_tsol_wbps.tsv`).

| file here | original location | sha256 | replaced by |
|---|---|---|---|
| `04_loci/loci_lib.py` | `workflow/04_loci/loci_lib.py` | `466b652e87023388c6b42b9c276300bd065b19217674e5efe41b6f5451e6b02c` | workflow/04_loci_next/loci_lib.py (byte-identical copy) |
| `04_loci/hsp_to_loci.py` | `workflow/04_loci/hsp_to_loci.py` | `8bea862f003909e3000f78c12e0fd8eb4a2f9b329dfa0aaa4912a6edfa56ec3b` | workflow/04_loci_next/hsp_to_loci.py (byte-identical copy) |
| `04_loci/annotate_loci.py` | `workflow/04_loci/annotate_loci.py` | `1a47ed670b7e79c23ad48cf85c3ea3730c0b9a6c58e068a0206e5942c941c09c` | workflow/04_loci_next/annotate_loci.py (byte-identical copy) |
| `04_loci/validate_synth.py` | `workflow/04_loci/validate_synth.py` | `0482a39bfad5f249b8bf383db822d11cd779029cccfa7477700b2647ffbc0ff4` | workflow/04_loci_next/validate_synth.py (byte-identical copy) |
| `04_loci/README.md` | `workflow/04_loci/README.md` | `4d5503ca35609e8628699926c1dcb650a4b452700fc5439c38242f6c04e7684e` | workflow/04_loci_next/README.md (byte-identical copy) |
| `07_run/validate_loci.py.superseded` | `workflow/07_run/validate_loci.py` | `6ad2fbfe0191c6acc6e3c47beb7cbeef679419859ff4bcf188cb91fd7d22018f` | workflow/04_loci_next/validate_loci.py (byte-identical copy) |
| `07_run/locus_domains.py.superseded` | `workflow/07_run/locus_domains.py` | `959fc04e7d1092f41e8a97d8038248a0f50bc18aff9c9bd102a85727fcaf3c4e` | workflow/04_loci_next/locus_domains.py (byte-identical copy) |
| `07_run/run_all_genomes.sh` | `workflow/07_run/run_all_genomes.sh` | `a59e618b14199274c066e7cc6a87893646dc2f7e7b4062d09c0be430becbf6c9` | NOT copied here (sha256 for the record only): staged migration version (path rewrite + MIGRATION section 2) |
| `07_run/postprocess_domains.sh` | `workflow/07_run/postprocess_domains.sh` | `38a8b5c737a0e2fff778c280897f8baf3bc2942407add8b494387fa8b92eb397` | NOT copied here (sha256 for the record only): staged migration version (path rewrite + MIGRATION section 2) |

`annotate_loci.py`, `validate_synth.py` and `locus_domains.py` were already byte-identical to their `_next` versions; they are kept here only so that the set is complete. The two driver scripts are listed with the sha256 of their versions BEFORE the path rewrite (R3-02) and the migration but are not copied here (they contain machine-specific absolute paths, which the repository's path audit forbids in new files); their pre-migration bytes are in the migration backup tarball `data/search_validation/post_driver/backup/` and in the git history.
