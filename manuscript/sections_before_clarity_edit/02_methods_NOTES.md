# Methods Drafting Notes, Markers, and Source Audits

## 1. `[PENDING]` Markers Inserted

1. **`manuscript/sections/02_methods.md`** (section: *Genome-wide translated search and locus calling*)
   * Marker: `[PENDING: negctrl_dsh locus calling exited with rc=22 on an empty locus table in data/search_validation/post_driver/run.log, leaving negctrl_summary.tsv, four-way reciprocal cross-assembly comparison, code migration from workflow/04_loci_next/ to workflow/04_loci/, and the final four-assembly summary pending completion.]`
   * Evidence: `data/search_validation/post_driver/run.log` and `data/search_validation/post_driver/logs/negctrl.log` show that `MMseqs2`-GPU searches completed for both `negctrl_rev` and `negctrl_dsh` and locus calling finished for `negctrl_rev`, but `locus_domains.py` raised `pandas.errors.EmptyDataError` on `negctrl_dsh.loci.tsv` (`rc=22`), halting the driver before `negctrl_summary.tsv`, four-way `crossasm`, `migrate`, and `final`.
2. **`manuscript/sections/02_methods_supplementary.md`** (section: *S10. Genome-Wide Translated Search, Fixed Locus Rule, Validation, and 2024 Comparison*)
   * Marker: `[PENDING: in data/search_validation/post_driver/run.log, negctrl_dsh locus calling exited with rc=22 due to an empty locus table in locus_domains.py, leaving negctrl_summary.tsv, four-way reciprocal cross-assembly comparison across all four T. solium assemblies, code migration from workflow/04_loci_next/ to workflow/04_loci/, and the final four-assembly summary pending completion.]`

## 2. `[CHECK]` Markers Inserted

1. **`manuscript/sections/02_methods.md`** (section: *Reproducibility, code, and data availability*) and **`manuscript/sections/02_methods_supplementary.md`** (section: *S2.2 Locked environments and cross-environment tool-version notes*)
   * Issue: `envs/adhesome-structure.yml` and `envs/adhesome-structure.explicit.txt` exist and are used by stage `15_structure` (making nine locked Conda environments), whereas `envs/environments.tsv` and `workflow/stages.tsv` (row `00_env`) still list eight environments and omit `adhesome-structure`.
   * Files: `envs/environments.tsv`, `workflow/stages.tsv`, `envs/adhesome-structure.yml`, `envs/adhesome-structure.explicit.txt`.
2. **`manuscript/sections/02_methods_supplementary.md`** (section: *S1.1 Genome assemblies and proteomes*)
   * Issue: NCBI FCS-GX contamination report files (`*_fcs_report.txt`) downloaded from NCBI FTP are pinned by MD5/SHA-256 in `manifests/public_data_accessions.tsv`, but the NCBI FCS-GX software release version that produced those reports is not recorded in `workflow/01_data/README.md` or `manifests/public_data_accessions.tsv`.
   * Files: `workflow/01_data/README.md`, `manifests/public_data_accessions.tsv`.

## 3. `[OWNER]` Placeholders Inserted

* `[OWNER: repository DOI]` — `manuscript/sections/02_methods.md` (*Reproducibility, code, and data availability*)
* `[OWNER: deposit DOI]` — `manuscript/sections/02_methods.md` (*Reproducibility, code, and data availability*)

## 4. Source Inconsistencies, Version Nuances, and Exclusions Audited

* **`bwa-mem2` version string**: `envs/adhesome-reads.explicit.txt` installs bioconda package `bwa-mem2 2.3`, whereas the installed binary and BAM `@PG` headers report `2.2.1` (explicitly documented in `workflow/12_reads/README.md`; reported accurately in both main and supplementary Methods).
* **Cross-environment tool versions**:
  * `HISAT2`: `2.2.1` in `adhesome-antigen` (WBPS19 index, full-depth egg/cyst BAMs) vs `2.2.3` in `adhesome-quant` (33-library pass-1/pass-2 splice evidence, gDNA negative control, cross-species RNA-seq).
  * `samtools`: `1.21` (`adhesome-antigen`), `1.23` (`adhesome-quant`), `1.24` (`adhesome-reads`).
  * `minimap2`: `2.28` (`adhesome-antigen`, `17_conservation`) vs `2.31` (`adhesome-quant`, `adhesome-reads`, `11a_gene_models`).
  * `MUSCLE`: `5.3` (`adhesome-antigen`, used for FnIII unit phylogeny) vs `3.8.1551` (`adhesome`, not used for unit phylogeny).
  * `trimAl`: Conda package `1.5.1` (`envs/adhesome.explicit.txt`) reports `1.5.rev1` at runtime (`workflow/10_antigen_family/r1_synteny_phylogeny.md`).
  * `pysam`: `0.23.3` (`adhesome-quant`) vs `0.24.1` (`adhesome-reads`).
  * `Biopython`: `1.83` (`adhesome-deepsig`) vs `1.88` (`adhesome`, `adhesome-reads`).
* **`PF20805` / `PF20806` library–config discrepancy**: Integrin-alpha beta-propeller Pfam accessions `PF20805` and `PF20806` were added to `config/adhesion_families.tsv` during round 1 for the proteome census (`workflow/08_adhesome/README.md`), whereas the UniProtKB 2026_04 translated-search library (`workflow/02_library/`, `manifests/library_summary.md`) was built earlier and not rebuilt. Noted explicitly in both main and supplementary Methods.
* **Pfam `#=GF NE` code fix vs stored tables**: A nested-family (`#=GF NE`) bug in `workflow/05_domains/pfam_scan.py` was fixed in code without regenerating stored Pfam domain tables because zero proteins in adhesion or host-interface families changed (`workflow/05_domains/README.md`, `workflow/08_adhesome/README.md`). Documented in Supplementary Methods S9.
* **`freeze1` vs `freeze2` reference in `FIXED_RULE.md`**: `workflow/04_loci_next/FIXED_RULE.md` references `r1_family_rule.tsv` (`freeze1`), whereas `config/frozen/VERSION` is at `freeze2` (2026-12-13). `config/frozen/VERSION` confirms `sets_sha256` is identical between `freeze1` and `freeze2` (only 16 gene and 4 locus annotation columns were appended).
* **Public dataset citation placeholders**: `manifests/public_data_accessions.tsv` carries `TODO(owner)` for genome assembly citations (`tsol_wbps`, `tsol_insdc`, etc.), and `manifests/xspecies_samples.tsv` notes that the publication link for *H. microstoma* `PRJNA637398` (`Preza M et al. 2021`) is inferred because the BioProject carries no PubMed link. All 80 `[ref:...]` keys are listed in `manuscript/sections/02_methods_refs.tsv`, with bibliographic fields populated strictly where verbatim present in repository files and left blank otherwise.
* **Unscripted analyses excluded** (`docs/METHODS_STATEMENTS.md`, `manifests/unscripted_statements.tsv`): All five unscripted statements — (1) `Salmon --minScoreFraction 0.5/0.3` re-mapping, (2) BLAST of unassigned egg reads (`egg_unassigned_reads_blast.txt`), (3) 500-protein `InterProScan` timing/sensitivity pilot, (4) `c50`-vs-`c70` pilot locus/family counts and timings, and (5) Swiss-Prot proxy runtime benchmarks — were excluded from both `02_methods.md` and `02_methods_supplementary.md`.
* **Binding wording compliance** (`reviews/round2/triage/orchestrator_rulings.md`, `reviews/round2/triage/triage_value.md`, `results/integrated/gene_models/nomenclature_synonyms.tsv`): Verified zero occurrences of forbidden terms ("absent", "Taeniidae-specific", "restricted to", "pre-specified", "published thresholds", "restored", "copies, not alleles", "present in every isolate", "TSO45-4B" for `TsM_001089500`/L011), zero cross-species/locus/family *p*-values, italic gene names vs roman protein names, "predicted" before topology calls, and zero outcome numbers in Methods.
