# Data deposit plan (R3-32 -> S3-24) - PROPOSAL, nothing has been uploaded

**The upload, the licence of the data products and the DOIs are the repository owner's actions** (record DOIs:
TODO(owner)). This plan, the block definitions (`workflow/repo_tools/deposit_blocks.tsv`) and the file manifest
(`manifests/deposit_manifest.tsv`: one row per file - record, block, core/optional, path, bytes, sha256, licence,
regenerable, source stage) make the deposit reproducible. **Regenerate the manifest at the tagged commit, right
before uploading, and again after the production search has finished** (other teams still write `results/`):

    make deposit-manifest          # = nice -n 10 python -B workflow/repo_tools/build_deposit_manifest.py
    nice -n 10 python -B workflow/repo_tools/build_deposit_manifest.py --hash-large   # also the 3 files > 500 MB

Round 2 changes (S3-24): the manifest is rebuilt by a new script with record / licence / regenerable columns and
now includes the primary data of the read analysis (family-locus BAMs, VCFs, callable masks), the FCS-cleaned
genomes, the one-protein-per-gene proteomes with their gene maps, the revised gene models
(`results/integrated/gene_models/`), the frozen family membership (`config/frozen/`), all **26** cross-species salmon
quantifications (the round-1 plan said 17), the structure data of module 15, and the search tables and loci of every
assembly whose search has finished (`tsol_wbps`, `tsol_mex`; `tsol_hua` running, `tsol_pun` not started: pending
rows). The round-1 files `manifests/repo_deposit_manifest.tsv`, `repo_deposit_blocks.tsv`, `repo_deposit_summary.tsv`
and `workflow/repo_tools/deposit_manifest.py` are superseded; they are kept only because
`workflow/11_integration/response_to_reviewers.src.tsv` (R3-32 evidence paths, checked by module 11) and
`docs/REPRODUCE.md` name them, and they serve as a hash cache for the new script.

## Why a deposit is needed

* **UniProt cannot be re-queried.** The library was fetched from UniProt release **2026_04** (`data/library/
  uniprot_release.json`); after the next UniProt release the same queries return different sets. **Upload record Z1
  first.**
* **Inputs of module 11 and of the read analysis exist only on this disk** and are git-ignored (Pfam per-domain tables,
  InterProScan outputs, topology predictions, family-locus BAMs, VCFs and masks, large result tables).
* **The GPU search is expensive** (WBPS: 10.4 h; `workflow/stages.tsv`) and needs a GPU build of MMseqs2; its hit tables
  and run records let a reader re-derive every locus on a CPU.
* Copy-number and variant statements rest on read alignments of the family loci; the denominators of every gene-level
  count rest on the one-protein-per-gene sets; the search input is the FCS-cleaned assemblies. "Regenerable" is true
  only with the exact rules and inputs, so these files are deposited, not described.

## Records and blocks (measured 2026-12-12 14:35 -05:00 by `build_deposit_manifest.py`; re-measure before upload)

| record | block | content (patterns: `workflow/repo_tools/deposit_blocks.tsv`) | core / optional | files | size | regenerable? |
|---|---|---|---|---:|---:|---|
| **Z1 library** | B1 | UniProt 2026_04 library FASTA + metadata (sequence sha1), nr100 groups, c50 production target, c90/c70/c50 members, self set, query plan, release record, **accession list of every query**, `manifests/library_*`, support clusters | core | 106 | 1.269 GB | **no** (UniProt 2026_04 cannot be re-queried) |
| Z1 | B1x | raw REST records, c70/c90/nr100 FASTA | optional | 15 | 2.353 GB | from B1 (minutes) |
| **Z2 search and loci** | B2 per assembly | `<ds>_c50/`, `<ds>_self/`: hits, alignments, saturation, run.params, MANIFEST, logs; mito contigs; driver timing | core | wbps 31, mex 31 | 0.771 + 0.793 GB | GPU, ~10-13 h per assembly |
| Z2 | B2x per assembly | MMseqs2 resultDB + ORF query DB (re-extract any column without a GPU) | optional | 20 + 20 | 0.841 + 0.881 GB | only by re-searching |
| Z2 | B3 per assembly | `data/loci/<ds>/` (loci, chains, QC, annotation) | core | wbps 17, mex 13 | 0.228 + 0.219 GB | 04_loci on a CPU (minutes) |
| Z2 | B3 validation | `results/loci/` (incl. `loci_validation/`), `results/loci_next/`, re-derived bit-score and E-value loci | core | 307 | 0.517 GB | 04_loci / 04_loci_next |
| Z2 | B2 / B2x / B3 `tsol_hua`, `tsol_pun` | **pending**: search running (`tsol_hua`) / not started (`tsol_pun`); one pending row per directory | — | — | — | re-run the manifest after the driver |
| **Z4 genome inputs and read data** | B9 | FCS-cleaned NCBI assemblies (`data/genomes/*.fcs_clean.fna.gz` + FCS actions), one-protein-per-gene proteomes (`data/proteomes/*.longest_isoform.faa`) with gene maps, flagged artefacts, tsol_gb/tsol_wbps crosswalk | core | 53 | 0.283 GB | 01_data (`fcs_clean.py` applies NCBI's FCS reports, no FCS-GX database needed; `build_proteomes.py`), but deposited because they define the search input and every denominator |
| Z4 | B10 | **read BAMs of the family loci** (7 runs, `data/reads/bam_family/`), family-locus VCFs and site tables, **callable masks** (per run and joint) and static masks, assembly identity alignments, mitochondrial BAMs/pileups | core | 195 | 1.701 GB | from SRA/ENA reads with 12_reads (~100 GB download, hours of mapping) |
| Z4 | B10x | genome-wide all-sites / raw-alt BCF chunks, depth arrays, logs | optional | 212 | 3.607 GB | as B10 |
| **Z3 results** | B4 | `results/{adhesome,domains,integrated (top level),host_interface,read_based,assembly_qc,conservation}`, InterProScan outputs, topology predictions | core | 564 | 0.497 GB | module re-runs (InterProScan ~5.5 h + 49 GB install) |
| Z3 | B5 | OrthoFinder results (selected), CAFE5, DIAMOND host tables, `results/orthology/` | core | 154 | 0.212 GB | OrthoFinder ~1.7 h |
| Z3 | B6 | `results/antigen_family/` (incl. `tsol_curated.{gff3,faa,cds.fna}`), profiles, alignments, trees, curation, loci, StringTie GTFs, HISAT2 summaries | core | 564 | 0.587 GB | partly (curated models and trees are results) |
| Z3 | B7 | `results/expression/`, `results/xspecies_expression/`, salmon per run (**33** *T. solium*, **26** cross-species), run reports, run tables with md5 | core | 1,262 | 0.321 GB | salmon from SRA/ENA reads |
| Z3 | B11 | `results/structure/`, ESMFold models, AlphaFold DB models used, comparison tables (ESMFold weights excluded) | core | 710 | 0.033 GB | GPU ESMFold + Foldseek |
| Z3 | B12 | `results/integrated/gene_models/` (without `work/`), `config/frozen/` (frozen membership + round-0 baseline) | core | 80 | 0.007 GB | partly; the membership freeze is the single source |
| **Z5 code** | B8 | `envs/`, `manifests/search_code_manifest.tsv`, `data_manifest.tsv`, `public_data_accessions.tsv` + the tagged git release (GitHub-Zenodo) | core | 44 | < 0.001 GB | git |

**Totals now:** core 7.44 GB (Z1 1.27, Z2 2.53, Z3 1.66, Z4 1.98), optional 7.68 GB; 4,402 files, 4,398 with sha256 (3
files > 500 MB are hashed at upload with `--hash-large`; the live `data/search/driver.log` is not hashed while the
driver runs). Each record stays far below Zenodo's 50 GB limit; Z2 will grow when `tsol_hua` and `tsol_pun` are
done (estimate from the two finished assemblies: about 1 GB core each; not measured).

Not deposited, by design: raw reads (SRA/ENA; run accessions with md5 in `manifests/public_data_accessions.tsv`),
full-genome BAMs, the downloaded genomes / annotations / proteomes as distributed (WBPS19, NCBI, UniProt; checksums in
`manifests/data_manifest.tsv`), the InterProScan installation, the PredGPI clone (GPL-3), ESMFold / ProtT5 weights,
Pfam HMMs, BUSCO lineages, MMseqs2 work databases, full-text papers. Versions and checksums: `envs/EXTERNAL_TOOLS.md`,
`manifests/public_data_accessions.tsv`.

## Licences and attribution

Per row in `manifests/deposit_manifest.tsv` (column `licence`); terms of every third-party input and what is still to
be confirmed: [`docs/DATA_LICENCES.md`](DATA_LICENCES.md). Data-product licence: TODO(owner) (proposal CC BY 4.0 with
reasons: [`LICENSE-DATA.md`](../LICENSE-DATA.md)). Record Z1 must carry the UniProt attribution (release 2026_04,
CC BY 4.0).

## Upload order and record contents

1. **Z1 library** first (irreplaceable).
2. Z3 results and Z4 genome inputs / read data after the final freeze (the integration lead's final run).
3. Z2 after the production driver has finished (or one version per finished assembly).
4. Z5 = the tagged GitHub release archived by Zenodo; its DOI goes into `CITATION.cff` (TODO(owner)).

Each record carries a README with its rows of the table above, `MANIFEST.sha256` (from `manifests/deposit_manifest.tsv`,
e.g. `awk -F'\t' '$1=="Z1_library" && $7!="" {print $7"  "$5}' manifests/deposit_manifest.tsv`), the licence and attribution statements, the git commit of the code that
produced it and the run records (`run.params`, `versions.txt`). Large tables are uploaded gzip-compressed (keep the
uncompressed sha256 in the manifest). After upload, record the DOIs (TODO(owner)) in `CITATION.cff`,
`docs/METHODS_STATEMENTS.md` (data-availability draft) and column `record_doi` (edit `deposit_blocks.tsv` or post-fill).

## Checks

* Spot check 2026-12-12: 6 manifest rows (4 freshly hashed, 2 from the round-1 cache) re-hashed with `sha256sum`:
  all equal (`reviews/round2/implementation/wp2d_parts/d2_docs_data.md`).
* Pending rows: `awk -F'\t' '$8 ~ /^pending/' manifests/deposit_manifest.tsv`.
