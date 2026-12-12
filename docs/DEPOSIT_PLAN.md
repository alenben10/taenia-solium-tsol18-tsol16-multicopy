# Data deposit plan (review point R3-32; referee report §7 E) — PROPOSAL, nothing has been uploaded

**The upload, the choice of licence for the data products and the DOIs are the repository owner's actions.**
This document, the block definitions (`manifests/repo_deposit_blocks.tsv`) and the file manifest with sizes and
sha256 (`manifests/repo_deposit_manifest.tsv`, per-block totals in `manifests/repo_deposit_summary.tsv`) make the
deposit reproducible. Regenerate the manifest right before uploading (other teams are still writing `results/`):

    nice -n 10 python workflow/repo_tools/deposit_manifest.py                # sha256 of files <= 500 MB (~10 s when cached)
    nice -n 10 python workflow/repo_tools/deposit_manifest.py --hash-large   # all files (adds 2 files, 1.6 GB)

## Why a deposit is needed

* **UniProt cannot be re-queried.** The library was fetched from UniProt `current_release` and by REST queries:
  release **2026_04** (04-November-2026), pinned 2026-12-11T16:36:22Z (`data/library/uniprot_release.json`;
  `workflow/01_data/README.md`, `workflow/02_library/README.md`). After the next UniProt release the same queries
  return different sets; the scripts abort when the release changes mid-build. The library therefore has to be
  deposited, not described.
* **Inputs of module 11 exist only on this disk** and are git-ignored: Pfam per-domain tables (`results/domains/*.pfam*.tsv`,
  222 MB), InterProScan outputs (`data/interpro/*.ips.tsv.gz`, `data/interpro/adhesome_work/`), topology
  predictions (`data/topology/{deepsig,tmbed,predgpi_out}/`), > 10 MB tables (`results/expression/de_results.tsv` etc.,
  `manifests/repo_ignored_notable.tsv`).
* **The GPU search is expensive** (WBPS: 10.4 h on an RTX 5090, 2026-12-11 15:51 → 12-12 02:15) and needs a GPU build
  of MMseqs2; its hit tables and run records let a reader re-derive every locus on a CPU.
* Nothing is deposited today; there is no data-availability statement (drafts: `docs/METHODS_STATEMENTS.md`,
  section "WP-I part B").

## Blocks (sizes MEASURED 2026-12-12 03:44 −05:00 by `deposit_manifest.py`; `du -sb` of whole directories at 03:23)

| block | content (globs: `manifests/repo_deposit_blocks.tsv`) | files | size now | deposit or regenerable? | licence / attribution |
|---|---|---:|---:|---|---|
| **B1 library** | `library_main.fasta.gz` (818 MB), `library_metadata.tsv.gz` (accession, **sequence sha1**, labels; 168 MB), `library_nr100_groups.tsv.gz`, `clusters/library_c50.fasta.gz` (production target), `library_c{90,70,50}_members.tsv.gz`, `self_set.fasta` + metadata, `plan.json`, `uniprot_release.json`, `queries/*.acc.txt.gz` (77 accession lists = query logs), `manifests/library_*`, support clusters | 106 | **1.269 GB** (1,268,964,528 B) | **deposit**: not re-fetchable after UniProt 2026_04; rebuilding from the deposit = `workflow/02_library/05_cluster.py` (minutes–hours, CPU) | UniProtKB **CC BY 4.0**: "Data from UniProt release 2026_04 (UniProt Consortium, Nucleic Acids Res. 2025), retrieved 2026-12-11 via the REST API"; keep accessions |
| B1x library, optional | `records/` (raw REST records per query, 903 MB), `library_c70.fasta.gz`, `library_c90.fasta.gz`, `library_nr100.fasta.gz` | 15 | 2.353 GB | regenerable from B1 (members tables + main FASTA, minutes); `records/` only as raw provenance | as B1 |
| **B2 search, per assembly** | `<ds>_c50/` and `<ds>_self/`: `hits.tsv.gz`, `alnseq.tsv.gz`, `saturation.tsv`, `orf_saturation.tsv.gz`, `run.params(.sha256)`, `run.paths`, `MANIFEST.tsv`, `logs/` (search.log with every module's parameter line, `versions.txt`, timing), `*.sha256`; `<ds>.mito_contigs.*`, `driver.log`, `driver_state/<ds>/timing.tsv`, `targetdb/*.manifest.tsv` | 35 | **0.771 GB** (tsol_wbps) | **deposit** (re-running needs a GPU and ~10–13 h per assembly) | derived from WormBase ParaSite WBPS19 (PRJNA170813) and INSDC assemblies GCA_001870725.1, GCA_002082475.1, GCA_002221735.1 (cite accessions; INSDC data are unrestricted) + UniProt (CC BY 4.0) |
| B2x search resultDB, per assembly (optional) | `result/` (mmseqs alignment resultDB) + `db/` (ORF query DB) | 20 | 0.841 GB (tsol_wbps) | deposit **if size allows**: lets readers re-extract any `convertalis` column without a GPU (`workflow/03_search/reextract.sh`); otherwise regenerable only by re-searching | as B2 |
| B2/B2x other assemblies | `tsol_mex` (search running now), `tsol_hua`, `tsol_pun` | — | **do not exist yet**; extrapolated from WBPS × ORF ratio (Mexico 2.64 M ORFs vs WBPS 2.49 M; Huancayo/Puno genomes of WBPS size): B2 ≈ 0.82 + 0.77 + 0.77 ≈ **2.4 GB**, B2x ≈ 0.89 + 0.84 + 0.84 ≈ **2.6 GB**. Kept disk per finished WBPS dataset: `tsol_wbps_c50` 2.554 GB + `tsol_wbps_self` 0.490 GB (incl. `aln/` work DBs, not deposited) | deposit after the driver finishes | as B2 |
| **B3 loci** | `data/loci/tsol_wbps/` (production loci, chains, QC, params, annotation; 228 MB), `results/loci/`, `results/loci_validation/` (bit-score derivation, sweeps, benches, negative control, saturation checks), `data/search_validation/rerun_tsol_wbps/{loci_bits,loci_evalue}/` (re-derived bit-score loci and the legacy-equivalent E-value re-run, 486 MB) | 245 | **0.726 GB** | **deposit** (cheap to regenerate from B2 with `workflow/04_loci[_next]` on a CPU — minutes per assembly — but they are the paper's unit); other assemblies: ≈ 0.23 GB each when done (≈ 0.7 GB) | as B2 |
| **B4 gene-level tables** | `results/{adhesome,domains,integrated (without work/),host_interface,read_based,assembly_qc}/`, InterProScan TSVs `data/interpro/*.ips.tsv.gz` (+ raw `out/`), `data/interpro/adhesome_work/`, topology predictions `data/topology/{deepsig,tmbed,predgpi_out}/` | 468 | **0.434 GB** | **deposit** (inputs of module 11 that are not in git; regenerating InterProScan alone takes ≈ 5.5 h + a 49 GB install) | Pfam **CC0**; InterPro **CC0** (member-database signatures inside InterProScan outputs: check SMART/PANTHER/… terms before upload — **not verified tonight**); predictions are our outputs of GPL/Apache tools (outputs are not covered by the tool licences) |
| **B5 orthology** | OrthoFinder `Results_ultrasens/{Orthogroups,Phylogenetic_Hierarchical_Orthogroups,Species_Tree,Resolved_Gene_Trees,Gene_Duplication_Events,Comparative_Genomics_Statistics,Orthologs}`, `Log.txt`, `Citation.txt`, `data/orthology/{cafe,host_diamond,membership_inputs}/`, `id_map.tsv`, `results/orthology/` | 140 | **0.211 GB** | deposit (OrthoFinder ≈ 1.7 h on the shared machine; `WorkingDirectory/` 0.95 GB and the MSAs/sequences 0.30 GB are regenerable and not included) | derived from WBPS19 / NCBI / UniProt proteomes (sources and checksums: `workflow/01_data/sources.tsv`, `manifests/data_manifest.tsv`): cite them |
| **B6 oncosphere-antigen family** | `results/antigen_family/` (curated GFF3/FASTA, tables, figures), `data/antigen_family/{profiles (HMMs, seed alignments),phylogeny,phylogeny_r1 (alignments, trees),curation,loci,synteny,refseqs,published_map,variation,round0_snapshot}/`, StringTie GTFs, HISAT2 summaries/junction tables (not BAMs) | 470 | **0.409 GB** | deposit (curated models and trees are the result; BAMs, genomes and searches (≈ 20 GB) regenerable) | GenBank/UniProt records of published antigens: cite accessions |
| **B7 expression** | `results/expression/` (`de_results.tsv`, salmon count/TPM matrices, QC), `results/xspecies_expression/`, salmon `quant.sf` + run metadata (`data/rnaseq/salmon/`: 33 runs; `data/xspecies_expression/salmon/`: 17 runs), ENA/SRA run reports (`data/{rnaseq,xspecies_expression,reads}/meta/`, without `papers/`), `manifests/{rnaseq,xspecies,reads}_*` (run accessions with md5) | 1044 | **0.235 GB** | deposit; **raw reads stay in SRA/ENA** (121 GB `data/rnaseq/fastq` + 25 GB `data/xspecies_expression/fastq` + 66 GB `data/reads`): list run accessions with md5 only | SRA/ENA: unrestricted; cite BioProjects/runs |
| **B8 code + environments** | GitHub release of the repository archived by Zenodo (code, `config/`, `workflow/`, `tests/`, tracked results ≈ 170 MB per `docs/COMMIT_PLAN.md`), `envs/` (specs + locks), `manifests/search_code_manifest.tsv`, `manifests/data_manifest.tsv` | 41 (envs + 2 manifests) | < 0.001 GB here (+ release archive) | deposit as the code record | code **MIT** (`LICENSE`); data products **CC BY 4.0** (proposed, referee §7 B 4) |

**Total measured now: 7.249 GB in 2,584 files** (03:44; a re-run at 03:51 gave 7.251 GB / 2,639 files because other teams are still adding files to `results/` — per-block numbers below are the 03:44 snapshot) (core blocks B1–B8 without the optional B1x/B2x: **4.054 GB**).
**Projected when all four assemblies are done:** core ≈ 4.05 + 2.4 (B2) + 0.7 (B3) ≈ **7.2 GB**; with the optional
blocks ≈ 7.2 + 2.35 (B1x) + 0.84 + 2.6 (B2x) ≈ **13 GB**. Every proposed record is far below Zenodo's 50 GB limit.

Not deposited, by design: the InterProScan installation and tarball (52 GB + 7 GB; third-party, EBI),
the PredGPI clone (GPL-3; cite URL + commit), the ProtT5 weights (4.8 GB HF cache; cite repo + revision), Pfam HMMs
(4.3 GB; Pfam 39.0 is archived by EBI), BUSCO lineages, genomes/annotations/proteomes (public: WBPS19, NCBI,
UniProt — checksums in `manifests/data_manifest.tsv`; the FCS-cleaned NCBI genomes are regenerable from
NCBI + the FCS reports), raw reads, BAMs, MMseqs2 work DBs, full-text papers (`data/*/meta/papers/`, licence not checked).
Tool versions and checksums for all of these: `envs/EXTERNAL_TOOLS.md`.

## Proposed Zenodo record structure (one record per group; each < 50 GB)

| record | blocks | size now → final | notes |
|---|---|---|---|
| Z1 "Adhesion reference library (UniProt 2026_04)" | B1 (+ B1x optional) | 1.27 GB (3.62 GB with B1x) | upload first: it is the irreplaceable input |
| Z2 "Translated search and loci, four *T. solium* assemblies" | B2, B3 (+ B2x optional) | 1.50 GB → ≈ 4.6 GB (≈ 8.0 GB with B2x) | new version of the record per finished assembly, or one upload after the driver finishes |
| Z3 "Gene-level tables, orthology, oncosphere-antigen family, expression" | B4, B5, B6, B7 | 1.29 GB | after round-2 results are final |
| Z4 "Code release" | B8 (GitHub–Zenodo integration of the tagged release) | small | DOI goes into `CITATION.cff` |

Each record carries: a README with the block table above, `MANIFEST.sha256` (from `repo_deposit_manifest.tsv`;
Zenodo additionally shows md5 per file), the licence, the attribution statements, the git commit of the code that
produced it and the run records (`run.params`, `versions.txt`). Large tables are uploaded gzip-compressed (keep
the uncompressed sha256 in the manifest as well).

## Checksums

* `manifests/repo_deposit_manifest.tsv`: sha256 of every file ≤ 500 MB (2,582 files); the two larger files
  (`library_main.fasta.gz` 818 MB, `library_nr100.fasta.gz` 805 MB) are hashed with `--hash-large` before upload.
* Cross-check done tonight: manifest sha256 of `data/search/tsol_wbps_c50/tsol_wbps_c50.hits.tsv.gz` =
  `9f4fb751…ad31f` = the `.sha256` file written by the search run.

## Re-measure

    du -sb data/library data/loci/tsol_wbps results data/search/tsol_wbps_c50     # whole directories (03:23 values: 5,339,416,981; 227,734,734; 671,381,421; 2,554,089,049 B)
    python workflow/repo_tools/deposit_manifest.py --sizes-only && column -t manifests/repo_deposit_summary.tsv
