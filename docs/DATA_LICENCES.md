# Licences and terms of the data in the repository and in the planned deposit (S3-12, S3-24)

Status 2026-12-12 (round 2, agent d2_docs_data). **Facts are stated only where a file in this repository records them**
(the file is named). Everything else is marked **to be confirmed by the owner**: the terms were not looked up for
this document, and the URLs given for those rows are where to look, not a verified statement. The choice of a licence
for the study's own data products is the owner's (proposal with reasons: [`LICENSE-DATA.md`](../LICENSE-DATA.md)).

## 1. What `LICENSE` covers

[`LICENSE`](../LICENSE) is the MIT licence ("Copyright (c) 2025 Mishell Landa, María B. Balta, Alen Zimic, Patricia
Sheen, Robert H. Gilman, Hector H. García, Mirko Zimic — Universidad Peruana Cayetano Heredia"). Its grant is for
"this software and associated documentation files": it covers the **code and documentation** of the repository. It
does not state that it covers data, and it cannot license third-party data. TODO(owner): confirm that the 2025
copyright line also applies to the v2 code (written 2026), or update it.

## 2. Third-party data: what is used, what is redistributed, and the recorded terms

"Redistributed" = copied into git (tracked) or into the planned deposit (`manifests/deposit_manifest.tsv`); every
public dataset used is listed in `manifests/public_data_accessions.tsv`.

| source | used for | redistributed? | terms as recorded in the repository | status |
|---|---|---|---|---|
| **UniProtKB** release 2026_04 (REST queries; reference proteomes) | adhesion reference library (02_library); host and outgroup proteomes (01_data, 08b) | **yes**: library FASTA + metadata + per-query accession lists (deposit record Z1; the 77 accession lists `data/library/queries/*.acc.txt.gz` are in git) | **CC BY 4.0**: the UniProt `RELEASE.metalink` files downloaded with the proteomes state `<license><name>Creative Commons Attribution 4.0 International (CC BY 4.0)</name>` (tracked: `data/proteomes/checksums/*UP000005640_RELEASE.metalink`, `*UP000008227_RELEASE.metalink`, `data/outgroups/checksums/*RELEASE.metalink`) | recorded; attribution required (release, accessions); exact attribution wording: to be confirmed by the owner (https://www.uniprot.org/help/license) |
| **Pfam** 39.0 | domain annotation (05, 07, 08, 14) | HMMs **no**; per-domain hit tables (our output) **yes** (deposit B4) | **CC0 1.0**: Pfam 39.0 release notes `data/pfam/relnotes.txt` (downloaded file; sha256 in `manifests/data_manifest.tsv`): "This database is free; you can redistribute it and/or modify it as you wish, under the terms of the CC0 1.0 license" | recorded |
| **InterPro** 109.0 member data (InterProScan 5.78-109.0); InterPro 111.0 entry records | InterProScan annotation (08); config check | InterProScan installation **no**; InterProScan output tables **yes** (deposit B4); 63 entry JSON files in git (`data/interpro/api/`) | InterProScan software: Apache-2.0 (`envs/EXTERNAL_TOOLS.md`). Terms of the InterPro data and of the member databases (SMART, PANTHER, CDD, Gene3D, SUPERFAMILY, PROSITE) inside the output: **not recorded** (`docs/DEPOSIT_PLAN.md`: "not verified") | **to be confirmed by the owner** (https://www.ebi.ac.uk/interpro/ and each member database) |
| **WormBase ParaSite** WBPS19 (genomes, annotations, proteins; projects listed in `manifests/public_data_accessions.tsv`) | genomes, gene sets (01, 08b, 10) | raw files **no**; derived one-protein-per-gene sets, gene maps and loci **yes** (deposit B9, B3) | **not recorded** in the repository (the WBPS19 `CHECKSUMS` file carries no licence) | **to be confirmed by the owner** (https://parasite.wormbase.org/) |
| **INSDC** (NCBI GenBank / ENA / DDBJ): assemblies GCA_*, GenBank and RefSeq records, dbEST | assemblies searched (07), comparators (10), published sequences, ESTs | raw assemblies **no**; FCS-cleaned assemblies **yes** (deposit B9); record accessions only | **not recorded** in the repository (`docs/DEPOSIT_PLAN.md` states "INSDC data are unrestricted" without a source) | **to be confirmed by the owner** (INSDC policy: https://www.insdc.org/) |
| **SRA / ENA runs** (RNA-seq, genomic, long reads; T. solium and comparators) | expression (06, 13), read depth and variants (12) | raw reads **no** (run accessions + md5 only); family-locus BAMs, VCFs, masks, salmon quantifications **yes** (deposit B10, B7) | **not recorded** | **to be confirmed by the owner** (as INSDC) |
| ENA/SRA/GEO run reports, BioProject/BioSample XML (`data/rnaseq/meta`, `data/reads/meta`, `data/xspecies_expression/meta`) | provenance | **yes, in git** | not recorded | to be confirmed by the owner |
| **PubMed abstracts** (`data/reads/meta/pubmed_abstracts.txt`, 356 lines; `pubmed_pmc_links.xml`) | provenance of run metadata | **yes, in git** | not recorded; abstracts may be under the publishers' copyright | **to be confirmed by the owner; consider removing the abstracts from git** (the full-text papers `data/*/meta/papers/` are git-ignored) |
| **AlphaFold DB** models (15 entries, model v6) | reference structures (15) | model files in `data/structure/afdb/` **yes** (deposit B11) | not recorded | **to be confirmed by the owner** (https://alphafold.ebi.ac.uk/) |
| ESMFold weights `facebook/esmfold_v1` | structure prediction (15) | **no** (`data/structure/hf_cache/` excluded from the deposit) | `reviews/round2/triage/triage_feasibility.md` calls the weights "MIT, not gated"; not checked against the model card | to be confirmed if quoted |
| ProtT5 encoder `Rostlab/prot_t5_xl_half_uniref50-enc` | TMbed (08) | **no** | "not stated on the model card (HF API `license`: none)" (`envs/EXTERNAL_TOOLS.md`) | not needed (not redistributed) |
| BUSCO / OrthoDB lineages (metazoa_odb12, eukaryota_odb12, metazoa_odb10) | compleasm (07, 08, 08b) | **no** | "CC BY 4.0 per OrthoDB; not verified" (`envs/EXTERNAL_TOOLS.md`) | not needed (not redistributed); cite |
| Ensembl release 116 (pig / human cDNA, ncRNA, genomes; host decoys and host screen) | 06, 12 | **no** | not recorded (and no manifest: gap listed in `workflow/repo_tools/build_public_data_accessions.py`) | not needed (not redistributed); cite |
| PredGPI (GPL-3), TMbed (Apache-2.0), MMseqs2 | tools | **no** (outputs only) | `envs/EXTERNAL_TOOLS.md` | tool licences do not cover outputs |

## 3. Compatibility summary (for the owner's decision)

* **UniProt-derived library (deposit record Z1).** Redistribution is allowed under CC BY 4.0 with attribution
  (recorded above); the deposit must carry the UniProt attribution and keep the accessions (the library metadata does).
  A licence for the deposit that is at least as permissive as CC BY 4.0 for this material, with the attribution
  statement, is compatible; a more restrictive licence on the UniProt-derived part is not.
* **Pfam-derived tables.** CC0 input: no constraint.
* **INSDC / SRA / WBPS-derived files** (cleaned genomes, BAMs, VCFs, proteomes, loci): compatible with an open licence
  **if** the INSDC and WormBase ParaSite terms are as open as is commonly assumed: **to be confirmed by the owner**.
* **InterProScan output with member-database annotations** and **AlphaFold DB models**: to be confirmed before upload.
* **PubMed abstracts in git**: to be confirmed; removing them costs nothing (they are provenance, not inputs).
* The study's own tables (results/) have no third-party restriction beyond the attribution of their inputs.

Owner actions: (1) choose the data licence (`LICENSE-DATA.md`); (2) confirm the rows marked "to be confirmed";
(3) add the attribution statements to each Zenodo record (`docs/DEPOSIT_PLAN.md`).
