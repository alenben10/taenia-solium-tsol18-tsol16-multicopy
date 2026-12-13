# workflow/01_data — input data layer

Downloads, verifies and pre-processes every external input of the v2 study
(genomes, annotations, comparator proteomes, Pfam). Everything lands under
`data/{genomes,annotation,proteomes,pfam}/` (git-ignored; reproducible) and is
catalogued in `manifests/data_manifest.tsv`.

## Re-run

```bash
# once: create the environment (see workflow/00_env/)
conda env create -f workflow/00_env/environment.yml     # env name: adhesome
# then, from the repository root (activation not required):
bash workflow/01_data/run_all.sh
```

`run_all.sh` is idempotent and safe to interrupt:

1. `fetch.py sources.tsv --only wbps_candidate` – annotations of all WBPS19 BioProjects
   for species with more than one genome; `choose_bioprojects.py` summarises them into
   `manifests/data_bioproject_choice.tsv` and fails if the hard-coded plan disagrees.
2. `fetch.py sources.tsv` – every file in the plan. For each file the publisher's
   checksum list is fetched fresh (NCBI `md5checksums.txt`, WBPS19 `CHECKSUMS`,
   UniProt `RELEASE.metalink`, Pfam `md5_checksums`). Existing files are **re-hashed and
   compared**, never trusted because they exist. Missing / mismatching files are
   downloaded with `curl -C -` (resume, 8 retries, stall detection) to `*.part`, verified,
   then atomically renamed. Files without a published md5 (NCBI FCS reports of the two
   Peruvian assemblies, UniProt README, Pfam relnotes) are checked for remote size and
   gzip integrity instead. Every event is appended to `manifests/data_fetch_log.tsv`.
   Non-zero exit if any file cannot be verified.
3. `fcs_clean.py` – applies the NCBI FCS-GX reports: `EXCLUDE` sequences are dropped,
   `TRIM` spans trimmed at ends / N-masked internally (none present in current reports).
   Writes `data/genomes/<tag>.<acc>.fcs_clean.fna.gz` + `<tag>.<acc>.fcs_actions.tsv`
   (what was removed, and which GenBank genes sat on removed sequences) and
   `manifests/data_fcs_summary.tsv`. Originals stay in `data/genomes/raw/ncbi/`.
4. `build_proteomes.py proteomes.tsv` – one protein per gene (see below);
   `crosswalk_tsol.py` links the two T. solium gene sets.
5. `make_manifest.py` – `manifests/data_manifest.tsv` (path, URL, release, bytes, md5,
   published md5 + match, sha256, n sequences, residues/bases, retrieval time UTC).

All Python is run with `python -I` because it parses downloaded (untrusted) files.

## Files

| file | purpose |
|---|---|
| `sources.tsv` | download plan: group, species_tag, url, dest, checksum type/url, release |
| `proteomes.tsv` | proteome build plan: tag, kind (gff3/uniprot), protein FASTA, GFF3 / gene2acc |
| `fetch.py` | verified downloader |
| `choose_bioprojects.py` | BioProject choice for multi-genome species |
| `fcs_clean.py` | contamination filtering |
| `build_proteomes.py` | longest-isoform proteomes + gene↔transcript↔protein maps |
| `crosswalk_tsol.py` | `data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv` (GenBank TSMEX_ ↔ WBPS TsM_ via `geneTsM_…` transcript ids, sequence identity status) |
| `make_manifest.py` | data manifest |

## One-protein-per-gene proteomes (`data/proteomes/`)

* `<tag>.longest_isoform.faa` – headers `>tag|gene_id|protein_id`, no `*`.
* `<tag>.gene_map.tsv` – every input protein with gene, transcript, length, `selected`,
  stop-codon info, how it was mapped (`map_method`) and flags.
* `<tag>.flagged.tsv` – proteins with internal stops (never selected), non-standard
  residues (kept, flagged), not found in the GFF3, or genes with no clean isoform.

Gene↔transcript↔protein links come from the GFF3 (`CDS` → `Parent` transcript →
`Parent` gene; NCBI `protein_id`/`locus_tag`), not from FASTA headers. For UniProt the
canonical reference-proteome FASTA is already gene-centric; gene ids come from the
UniProt `*.gene2acc` file. The longest clean isoform is kept (ties: smallest protein id).

Species tags: `tsol_wbps` (WBPS19 PRJNA170813, primary), `tsol_gb` (NCBI GenBank
annotation of GCA_001870725.1; its transcript ids `geneTsM_…` link back to TsM ids),
`tsag tasi tmul htae emul egra hmic mcor sman smed mlig` (WBPS19 comparators),
`hsap sscr` (UniProt reference proteomes). Genome tags: `tsol_mex`, `tsol_hua`, `tsol_pun`.

## Release pinning

WBPS19, NCBI accessions and Pfam (`releases/Pfam39.0/`) URLs are version-pinned.
UniProt is fetched from `current_release` (2026_04 at time of retrieval; recorded in
`data/proteomes/raw/uniprot/README` and the manifest). When UniProt moves to a new
release the published md5 changes, so `fetch.py` will detect the difference and
download the new release — check `manifests/data_fetch_log.tsv` if exact
reproduction of 2026_04 is required.
