# 03_search — translated search, run once per genome, never repeated

MMseqs2-GPU translated search (genome nucleotides → protein library; BLASTX-like) whose hit list is
**not truncated by a cap**, with every intermediate needed to re-extract any column kept.

| file | purpose |
|---|---|
| `build_target_db.sh <library.fasta[.gz]> <out_prefix>` | createdb + `makepaddedseqdb --mask 0` (GPU DB, nothing masked), FASTA-vs-DB count check, unique-ID check, sha256 manifest, exact commands + `mmseqs version` in `<prefix>.build.log`, `.done` |
| `run_translated_search.sh <dataset_id> <genome.fna[.gz]> <target_db_prefix> <outdir>` | the search (two-pass, chunked, resumable) → `<outdir>/<dataset_id>/` (layout: `data/search/README.md`) |
| `reextract.sh <dataset_dir> <columns> <out.tsv.gz> [target_db]` | any `convertalis` column from the kept resultDB, no re-search; re-extracting the run's own columns reproduces `hits.tsv.gz` byte-for-byte (tested) |
| `identify_mito_contigs.py <genome> <mito_ref.fasta>` | mitochondrial contigs (25-mer containment vs e.g. NC_004022.1 + header regex) → `--mito-contigs` of 04_loci |
| `lib/common.sh`, `lib/search_tools.py` | shared shell helpers / MMseqs2 parameter sets; per-ORF saturation statistics, selection, report, TSV comparison (stdlib Python) |
| `bench/saturation_reference.sh`, `bench/simulate_caps.py` | validation of the cap/saturation rule against an uncapped reference (not needed for production) |

Requirements: `mmseqs` (tested: commit `ae60ef6964f3de689139bcfe290d9fad18f70b06`, GPU build), bash, coreutils,
gzip, `flock`, Python ≥ 3.8 (stdlib only), CUDA GPU (`GPU=0` runs the same pipeline on CPU, much slower).

## Full run (exact commands)

```bash
cd taenia-solium-adhesome-v2
export MMSEQS_BIN=/home/berg/bin/mmseqs THREADS=24
# 1. target DBs (once per library version)
workflow/03_search/build_target_db.sh data/library/clusters/library_c50.fasta.gz data/search/targetdb/library_c50
workflow/03_search/build_target_db.sh data/library/self_set.fasta               data/search/targetdb/self_set
# 2. one search per genome x library (defaults = the validated settings below)
for g in mex hua pun; do
  f=$(ls data/genomes/tsol_${g}.*.fcs_clean.fna.gz)
  workflow/03_search/run_translated_search.sh tsol_${g}_c50  "$f" data/search/targetdb/library_c50 data/search
  workflow/03_search/run_translated_search.sh tsol_${g}_self "$f" data/search/targetdb/self_set    data/search
  python3 workflow/03_search/identify_mito_contigs.py "$f" NC_004022.1.fasta > data/search/tsol_${g}.mito_contigs.tsv
done
# re-running any command after a crash/kill resumes; after success it is a no-op; with changed
# inputs/parameters it refuses (exit 3) instead of mixing results.
```

## Design and decisions

* **Explicit modules instead of `mmseqs search`**: `createdb` → `extractorfs` → per chunk
  `ungappedprefilter` (GPU) → `align -a` → `offsetalignment` → `convertalis`, with exactly the
  parameters the GPU `search --search-type 2 --translation-mode 0` workflow of this MMseqs2 version
  passes (copied from its `-v 3` log). Verified: identical rows to `mmseqs search` on the synthetic set.
  Every module logs its full effective parameter line/table at `-v 3` into `logs/search.log`
  (+ `versions.txt`, `nvidia-smi.txt`, `timing.tsv`).
* **Kept permanently**: query DB, ORF DB, ORF-level alignments of each pass, the merged ORF-level
  alignments and the contig-coordinate **alignment resultDB** (`result/aln`, with backtraces, `-a`).
  Deleted after success: chunk prefilter DBs (`work/`, `KEEP_WORK=1` keeps them).
* **Resumability**: one `steps/<step>.ok` per step (createdb, extractorfs, every chunk of every pass,
  merges, offset, exports, report); an unfinished step's outputs are deleted and redone. Scripts are
  wrapped in `main()` (editing them during a run cannot corrupt it), `flock` prevents two writers.
  `run.params` = all result-affecting parameters + sha256 of genome, target DB index/lookup and
  library FASTA, mmseqs version; a re-run with a different hash exits 3. TSVs are written to `work/`,
  gzipped deterministically (`gzip -n`), moved into place, then sha256'd; `.done` last. The run fails
  loudly on an empty table (`ALLOW_EMPTY=1` to accept), on TSV/resultDB row-count mismatch, and on
  duplicated (query, target, qstart, qend, tstart, tend) rows.
* **Bounded scratch**: ORFs are processed in chunks of `PREF_BUDGET / max-seqs` ORFs
  (default 4e8 prefilter entries ≈ 4.7 GB on disk, measured) — results are identical to one chunk.
* **Output columns** (`<dataset>.hits.tsv.gz`, all verified to exist in this binary's `convertalis`):
  `query,target,evalue,bits,raw,pident,fident,nident,alnlen,mismatch,gapopen,qstart,qend,qframe,
  qorfstart,qorfend,qlen,tstart,tend,tlen,qcov,tcov,cigar,qheader,theader`; `qaln,taln` go to the
  separate `<dataset>.alnseq.tsv.gz` (`WRITE_ALNSEQ=0` skips it; `reextract.sh` can always make it).

### Parameters

| parameter | value | why |
|---|---|---|
| `--search-type 2 --translation-mode 0` | translated, ORFs | verified correct (audit): qstart/qend on the original contig, minus strand qstart>qend |
| `--translation-table` | **1** | Cestode nuclear genes use the standard code: all 12,328 WBPS19 *T. solium* CDS translate with **0 internal stops and 0 internal TGA** under table 1 (checked). Table 9 (flatworm mito: TGA=W, AGA/AGG=S, AAA=N) applies only to the 13.7 kb mitogenome: those contigs are found with `identify_mito_contigs.py` (WBPS assembly: 3 contigs, 3.0–8.4 kb, 69–71 % 25-mer containment in NC_004022.1; Huancayo: 9 contigs, 12.1 kb, header-annotated) and flagged/excluded downstream instead of being searched with a second code |
| `makepaddedseqdb --mask` | **0** | nothing hidden at search time (default masking deleted a true collagen hit, audit); low complexity flagged in 04_loci |
| `-e` | **1e-3** | permissive; strict thresholds (E ≤ 1e-10, id ≥ 30 %, ≥ 50 aa; or bit score) applied in 04_loci. Note: the GPU ungapped prefilter does *not* apply `-e` (every ORF filled its prefilter list in all runs) — `-e` acts in `align` |
| `--min-length` | **30** codons (MMseqs2 default) | ORFs are stop-to-stop, so a short exon sits in a longer ORF that runs into the intron; a 30-codon ORF can at best give a ~30-aa alignment, far below the 50-aa anchor length (short exons are still recovered as chain *members*). Lowering it multiplies the number of ORFs (prefilter cost) for no anchor gain |
| `--alt-ali` | **0** | alternative alignments only add other target positions for the same genomic segment (target-side repeats); query-side repeats collapse regardless (one alignment per ORF–target). Locus calling uses genomic segments, so alt-ali adds rows but no loci |
| `--comp-bias-corr` | **1** (default) | score-level composition correction (does not hide sequence); with `--mask 0` low-complexity artefacts can still pass (audit: E = 6.6e-13) → flagged downstream |
| threads | all cores (`THREADS`) | not part of the run hash |
| `--max-seqs` | **pass 1: 4000; pass 2: = number of target sequences (uncapped)** | see below |

### The hit-list cap does not bind (two-pass scheme)

Facts measured on the real 5.1 Mb slice (WBPS *T. solium* contigs incl. the TSOL18-family contigs,
101,689 ORFs) vs Swiss-Prot 2025 (576,073 seqs, 209 M residues, proxy library):

* The GPU ungapped prefilter returns *exactly `--max-seqs` candidates for every ORF* (101,689/101,689
  at K = 300 and at K = 4000; `--min-ungapped-score 15` is passed by almost every target), so
  "prefilter list full" is always true and cannot by itself identify truncated ORFs.
* A truly uncapped single pass = every ORF × every target: 5.9e10 alignments for this slice
  (≈ 8 h at the measured 1.8–2 M alignments/s; ≈ 8 days per 120 Mb genome). **Not affordable**,
  hence two passes.

Rule: pass 1 with `--max-seqs K`; an ORF is **saturated** if its prefilter list is full (n_pref ≥ K)
**and** its accepted hits reach deep into the list: n_accepted ≥ 0.5·K **or** the lowest-ranked
accepted candidate has prefilter rank > 0.5·K (`SAT_ACC_FRAC`, `SAT_RANK_FRAC`). The prefilter rank of
each accepted alignment is computed per chunk before the prefilter DB is deleted. Saturated ORFs are
re-searched with `--max-seqs` = number of library sequences (cannot bind) and their pass-1
alignments are replaced (merge by ORF key; duplicates are checked). `<dataset>.saturation.tsv` reports
n ORFs searched, with ≥ 1 hit, prefilter-full, saturated/re-searched, alignments gained in pass 2,
max hits per ORF after pass 2, and the deepest accepted rank / most hits among ORFs not re-searched.

Validation
* **Synthetic** (3,001-member family > cap): two-pass with K = 100 (2 ORFs re-searched, +3,398
  alignments) is row-for-row identical to a single pass with K = 5,671 (= library size) and to
  `mmseqs search --max-seqs 5671` (3,754 rows; `tests/v2/test_search.py`, GPU and CPU variants).
* **Real slice**: two-pass K = 300 (238 ORFs re-searched; max 3,910 hits/ORF) and two-pass K = 4000
  (40 ORFs re-searched) give the **identical 29,367 anchor HSPs** (E ≤ 1e-10, id ≥ 30 %, ≥ 50 aa); they
  differ only by 4/52 weak HSPs (all E > 1e-8, gappy alignments with a low ungapped diagonal score).
* **Uncapped reference** (`bench/`): all 1,367 ORFs with a hit + 3,000 random hit-less ORFs re-searched
  uncapped (97,174 alignments; 4,367 ORFs; 75 min). Pass 1 at any K is simulated as the top-K of the ranked
  prefilter list (`bench/simulate_caps.py`); the simulation reproduces the real runs (238 and 40 ORFs
  flagged at K = 300 / 4000, identical to the runs; totals within 1 alignment).
  None of the 3,000 hit-less ORFs gained a hit when uncapped. Deepest prefilter rank of an anchor HSP:
  5,482 (99th pct 2,816); of any hit: 24,039.

  | K | single pass: anchor HSPs lost | single pass: all HSPs lost | two-pass (rule 0.5/0.5): ORFs re-searched | two-pass: anchor HSPs lost | two-pass: HSPs lost (best E) |
  |---|---|---|---|---|---|
  | 300 | 8,820 | 38,504 | 238 | **0** | 53 (4e-8) |
  | 1000 | 2,840 | 16,071 | 108 | **0** | 26 (6e-6) |
  | 2000 | 838 | 7,848 | 61 | **0** | 17 |
  | **4000** | 49 | 531 | 40 | **0** | 5 (4e-5, ≤ 46 bits) |
  | 8000 | 0 | 46 | 13 | **0** | 2 |
  | 16000 | 0 | 8 | 7 | **0** | 2 |

  A rule that only re-searches ORFs whose accepted hits *fill* the cap (n_acc ≥ K) loses 49–249
  anchor HSPs at every K ≤ 4000 — the fractional rule is required. Rules 0.25/0.25 and 0.75/0.75
  also lose no anchors (0.25 re-searches ~2× more ORFs). The residual misses are weak, gappy hits
  (E ≥ 4e-8) whose best ungapped diagonal ranks below thousands of unrelated targets; no pass-1 rule
  can see them and only a fully uncapped search (unaffordable, above) would. **Statement for the paper:**
  "no query ORF was truncated with respect to hits passing the reporting thresholds"; the
  per-dataset `saturation.tsv` gives the counts.
* **Chosen default K = 4000**: zero anchor losses after pass 2, only 40 ORFs re-searched per 5 Mb,
  ~6× fewer pass-2 re-searches than K = 1000 (pass-2 cost scales with library size, so this matters for
  a 1–3 M library), at +3.5 min pass-1 alignment per 5 Mb.

### Runtime and disk (measured; machine shared, see caveat)

5.1 Mb slice vs Swiss-Prot (0.58 M seqs), 24 threads, RTX 5090:

| K | prefilter (GPU) | pass-1 align | pass 2 | total wall | saturated ORFs | alignments |
|---|---|---|---|---|---|---|
| 300 | 280 s | 15 s (30.5 M aln) | 99 s (238 ORFs, 135 M aln) | 6 min 37 s | 238 | 97,120 |
| 4000 | 301 s | 222 s (400 M aln) | 83 s (40 long ORFs, 23 M aln) | ≈ 10.5 min | 40 | 97,168 |

Prefilter vs library size (10,000 ORFs, K = 4000): 0.58 M seqs/209 M res 57 s, 1.07 M/614 M 47 s,
3.2 M/1.85 G 85 s → fixed + per-query costs dominate below ~0.6 G residues. Kept disk: 55 MB per
5.1 Mb run (≈ 570 bytes per alignment + 15 MB ORF/query DBs); peak scratch ≈ 4.7 GB per chunk.
`hsp_to_loci` downstream: 1.94 M HSPs in 182 s, 1.1 GB RAM.

**Caveat**: all timings were taken while a GROMACS job (`gmx mdrun -ntomp 32 -nb gpu -pme gpu`, running
for > 1 day) and other agents shared the GPU and CPUs (load average 80–90 on 24 cores); expect
faster runs on an idle machine.

Projection per ~120 Mb genome (inferred, not measured). Assumptions: 2.4 M ORFs (×23.5 the slice);
library mean length 600 aa (0.3 M ≈ 0.18 G, 1 M ≈ 0.6 G, 3 M ≈ 1.8 G residues); prefilter time scales
like the 10k-ORF test (flat to 0.6 G residues, ×1.8 at 1.8 G); pass-1 align 1.8 M aln/s; saturated ORFs
≈ 3× the Swiss-Prot rate (≈ 3,000/genome, adhesion-enriched library); pass-2 0.34–2 M aln/s; kept
disk ≈ 570 B/alignment + 0.35 GB, with 5×/10×/25× the Swiss-Prot alignment count (12 M / 23 M / 58 M).

| library | prefilter | pass-1 align | pass 2 | total / genome | ×3 genomes | kept disk / genome | peak scratch |
|---|---|---|---|---|---|---|---|
| 0.3 M | ~1.9 h | ~1.5 h | 0.1–0.75 h | ~3.5–4 h | ~11–12 h | ~7 GB | ~10 GB |
| 1 M | ~1.9 h | ~1.5 h | 0.4–2.5 h | ~4–6 h | ~12–18 h | ~13 GB | ~10 GB |
| 3 M | ~3.4 h | ~1.5 h | 1.3–7.5 h | ~6–12 h | ~1–1.5 d | ~33 GB | ~10 GB |

Pass 2 is the uncertain term (number of saturated ORFs × library size); it is reported per dataset in
`timing.tsv`/`saturation.tsv`. Each genome also needs a self-set search (minutes).
