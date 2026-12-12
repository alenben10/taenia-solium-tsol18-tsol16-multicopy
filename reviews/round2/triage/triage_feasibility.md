# Round-2 triage by feasibility, cost, risk and dependencies

Scope: 114 points, one row each in `triage_feasibility.tsv`. They are the 77 round-2 points (S1 28, S2 20, S3 29;
counted from the three `points.tsv`) and the 37 round-1 points carried over (status "partly" 25 or "deferred to
round 2" 12 in `response_to_reviewers.tsv`; the 29 `implement_round2` rows of `triage_final.tsv` are all among them).

Checks were made on 2026-12-12 between 12:09 and 12:30 (−05): machine state, driver log, conda environments, ENA
portal API, HEAD requests on the NCBI SRA bucket, the Hugging Face model API and GenBank summaries. Nothing was
downloaded in bulk and nothing outside this directory was written.

This is the last round. The plan therefore accepts an analysis only if it can be finished and checked inside the
budget, and it gives each larger item a reduced form to fall back on.

## 1. Decisions

| decision | round-2 points | carried over | total |
|---|---|---|---|
| implement_round2 | 53 | 3 | 56 |
| writing_stage | 21 | 1 | 22 |
| figure_stage | 2 | 4 | 6 |
| superseded (replaced by a round-2 point, named in the row) | – | 25 | 25 |
| owner_decision | 1 (S3-06 commit and tag) | 1 (R2-20 family name) | 2 |
| reject | – | 2 (R1-30 RepeatModeler2, R2-49 host-interface loci) | 2 |
| limitation | – | 1 (R2-06 TsM_000308000 cannot be re-modelled) | 1 |

Of the 56 accepted points, 21 are accepted in a reduced form ("partly" in the table).

| work package | points | agent-hours | ids |
|---|---|---|---|
| WP2-A family boundary, specificity, structure | 9 | 44 | S1-08, S1-09, S1-10, S1-11, S1-12, S1-13, S1-19, S1-28, S3-15 |
| WP2-B TSOL18/TSOL16 locus and read-based copy number | 16 | 76 | S1-01, S1-02, S1-03, S1-04, S1-05, S1-07, S1-16, S1-17, S1-18, S1-20, S2-01, S2-05, S2-06, S3-13, S3-14, S3-20 |
| WP2-C gene models and nomenclature | 6 | 23 | S1-14, S2-03, S2-04, S2-09, S2-18, R2-44 |
| WP2-D single source of truth, reproducibility | 14 (+ S3-06 preparation) | 76 | S3-01, S3-02, S3-03, S3-04, S3-05, S3-12, S3-22 to S3-29 |
| WP2-E locus layer | 5 | 34 | S3-07, S3-08, S3-09, R1-29, R1-32 |
| WP2-F remaining comparative items | 6 | 16 | S1-23, S2-19, S3-10, S3-11, S3-17, S3-18 |

Total about 270 agent-hours. WP2-B and WP2-D are each too large for one lead with a few agents and should run as two
sub-teams (section 3).

## 2. What constrains this round

| resource | state at 12:09–12:27 | consequence |
|---|---|---|
| CPU | 24 cores. Two GROMACS runs use about 5 cores. The search uses 1 thread in GPU prefilter phases and 12 in alignment phases. | About 10 threads for round-2 jobs until the driver ends, all at `nice -n 10`. The plan needs about 50 thread-hours before the driver ends, so CPU is not the limit this time. |
| RAM | 62 GB; 4 GB used, 49 GB page cache, 57 GB available. | One job above 10 GB at a time (the k-mer spectra need 20–24 GB). WP2-B holds this token. |
| GPU | RTX 5090, 1.9 of 32.6 GB in use, 38 % utilisation (search, two GROMACS runs, a basecall server). | One burst of at most 20 minutes for structure prediction. ESMFold needs about 8–10 GB of GPU memory, which is more than "a few GB": the orchestrator must agree. |
| disk | 400 GB free of 3.7 TB (89 % used). | Enough without any deletion (section 6). |
| network | NCBI bucket: 18–31 MB/s measured on 11–12 December (`manifests/reads_runs.tsv`); the ENA portal API was slow today (one query timed out). | Download from the NCBI bucket with `prefetch`; plain HTTPS for metadata; no EDirect. |
| search | WBPS done 02:15; Mexico: search step done 11:47 (34,304 s; WBPS 34,484 s), self-set step running. | Section 5. |

Rules for every team until the driver has ended: `data/search/` and `data/loci/` are read-only; no edit in
`workflow/03_search`, `workflow/04_loci`, `workflow/07_run`; no change to the live `adhesome` conda environment (the
driver runs its Python from it); no branch switch, stash or checkout; `tests/v2` only.

## 3. Execution plan by work package

Times are relative to the start of the round (T0, assumed about 13:00 on 12 December).

### WP2-D, sub-team D1: membership and stale tables (starts first; everything else reads from it)

- **Scope.** S3-01, S3-02 (module 11 from an empty output directory; baseline files into the tracked folder), S3-04
  (one frozen membership table from module 10 with a loader; modules 06, 08, 09, 12, 13, 14 read it; per-gene tables
  and figure data regenerated; the label "TSO45-4B" removed in the same pass), S3-03 (documented two-pass order, every
  cross-module input declared, a test that a third pass changes nothing), S3-05 and S3-29 (final lint and claims).
- **Order.** S3-01 and S3-02 in the first two hours. **Freeze 1** of the membership table by T0 + 3 h, from the
  current module-10 output: from then on every team reads membership through the loader. **Freeze 2** at T0 + 12 to
  14 h, after WP2-C (S2-03) and WP2-A (S1-08, S1-28) have delivered. After freeze 2, D1 regenerates all per-gene
  tables once, runs module 11, runs the third pass and the lint (T0 + 14 to 18 h). From freeze 2 on, `results/` is
  written only through D1.
- **Compute.** Minutes per module (InterProScan, OrthoFinder and BAMs are cached); two passes about 1–2 h at
  2 threads. `data/rnaseq/fastq`, `index` and `screen` must stay on disk until the passes are done.
- **Risk.** Numbers change in five modules at once. Nothing that alters membership can be accepted after freeze 2.

### WP2-D, sub-team D2: documents, tests, data availability

- **Scope and order.** S3-25 (one generated accession table), S3-28 (delete or script the unscripted one-off runs),
  S3-12 (v2 README, `CITATION.cff`, data licence file, `tests/v2` decoupled from the legacy conftest; the move to
  `legacy/2024/` as a tested script for the owner to run after the commit), S3-22 (table-driven tests for the rules
  behind headline numbers), S3-27 (module-10 `run_all.sh`, stage times recorded on the final re-run), S3-24 (deposit
  manifest regenerated at the tag), S3-23 (environment names through the path helper now; the environment diffs only
  after the driver ends), S3-26 last.
- **Reduced forms.** S3-26 becomes a frozen module-11 input bundle with checksums and expected key numbers, run from
  an empty output directory by one make target. The requested laptop chain 05 → 10 → 08 → 11 needs three conda
  environments and input-root parameters that the modules do not have. S3-26 is dropped if it is not green at the
  end of the round. S3-22 covers family assignment, topology class, strict / permissive, the egg class rule and the
  new copy-number estimator; not modules 01, 02 and 13.
- **Compute.** 1–2 threads.

### WP2-B, sub-team B1: *T. solium* locus and copy number on reads already on disk

- **Scope.** S1-01 (junctions, flank copies, inverted junctions, per-junction k-mer copy number), S1-02 with S3-13
  (one estimator with a library term; "4–5 complete units"; GC diagnostic), S1-03 with S3-20 (targeted k-mers for
  every family locus and the control classes in five libraries; 21-mer spectra and GenomeScope2; read-versus-assembly
  spectrum), S1-18 and S3-14 (dosage re-joined to the round-1 loci; p-values removed), S2-01 (Y69 counts in the
  Zambian and second Peruvian material), S1-07 (collapsed sequence by annotation class), S1-20 (TSOL16 mate links;
  first to drop).
- **Inputs.** BAMs, trimmed reads and depth arrays on disk. `jellyfish` 2.3.1 and `genomescope2` are in
  `adhesome-reads`. The two Peruvian HiSeq runs are on disk only as 30 M-pair subsamples (21× and 15×); for the
  spectrum the full SRR646564 can be fetched again (14.4 GB, about 8 minutes). Reviewer 1's prototypes are in
  `reviews/round2/reviewer1/verification/`.
- **Compute.** Targeted counts 10–15 minutes per library at 4 threads; each full spectrum about 1 h at 4 threads and
  20–24 GB RAM, one at a time. Wall-clock about 8 h.
- **Risks.** GenomeScope2 may not fit at 21–32× with a GC-biased library; then only the read-versus-assembly table
  is reported. RepeatMasker is not installed, so S1-07 has no transposon classes.

### WP2-B, sub-team B2: cross-species reads

- **Scope.** S2-06 and S1-16 (18K, 16K, 45W and Tso31 copy number and summed family dosage in *T. saginata*,
  *T. asiatica*, *T. multiceps*), S1-05 and S2-05 (alignment of the *T. solium* unit and flank to the 18K loci of
  seven species; read test of the *T. multiceps* palindrome; period concordance; in-silico digest), S1-17
  (*T. hydatigena* duplication test), S1-04 (the two published TSA18 forms in the reads of one worm; GenBank entries
  against the variant table).
- **Order.** Start the downloads at T0. *T. multiceps* first: it is the positive control (does depth return 3 or
  12 To18 copies?), and its long reads test the array directly. Then *T. saginata*, *T. asiatica*, *T. hydatigena*.
- **Downloads** (accessions and sizes verified today; one BioSample per species, the one behind the assembly):

| species (assembly, size) | runs | platform | bases | SRA file size |
|---|---|---|---|---|
| *T. saginata* (PRJNA71493, 169.1 Mb) | SRR2890401, SRR2890402 | GA II, 2 × 80, inserts not recorded | 13.7 Gb, about 81× | 4.26 + 4.51 GB |
| *T. asiatica* (PRJNA299871, 168.7 Mb) | SRR2890209, SRR2890205 | HiSeq 2000, 2 × 101, 500-bp inserts | 11.3 Gb, about 67× | 3.87 + 4.07 GB |
| *T. multiceps* (PRJNA307624, 240.6 Mb) | SRR3103080 | HiSeq 2500, 2 × 250 | 13.3 Gb, about 55× | 6.83 GB |
| *T. multiceps*, long reads | SRR6902695, SRR6902696, SRR6902697 | PacBio Sequel, about 10 kb per read | 18.4 Gb, about 76× | 1.58 + 1.80 + 1.25 GB |
| *T. hydatigena* (PRJNA671790, 308.6 Mb) | SRR13396652 | HiSeq X Ten, 2 × 250 | 21.1 Gb, about 68× | 11.36 GB |
| total | 9 runs | | | 39.5 GB |

  Other runs exist and are not needed: *T. saginata* SRR2890403–05; *T. asiatica* mate-pair libraries of 2–5 kb and
  ERR126087 (another isolate, 36.7 Gb); *T. multiceps* 25 PacBio RS runs, three more HiSeq runs and one Hi-C run;
  *T. hydatigena* ten smaller HiSeq runs and twelve PacBio runs. *E. multilocularis* (106.9 GB) is left out.
  GenBank (kb scale): TSA18 records HQ318711.1, AJ319900.1, X98577.1, X95983.2.
- **Compute.** Download 25–40 minutes. Counting streamed from the SRA file, 15–25 minutes per run at 4 threads.
  Single-copy baseline per species with `compleasm`, about 15 minutes per genome. Long-read mapping 40–60 minutes at
  6 threads. Wall-clock 4–5 h of compute inside an 8–10 h working window.
- **Risks.** *T. saginata* has GA II reads only, the platform with the GC-linked excess at the *T. solium* locus;
  two libraries per species are included to see library effects. Only four *T. saginata* 18K records are in
  GenBank, so both published "genotypes" may not be available as sequence.
- **Reduced forms.** No genome-wide collapsed fraction in the comparators (it needs whole-genome mapping, 1.5–2 h
  per species). If *T. hydatigena* is late: self-alignment only, and no locus total is printed.

### WP2-A: family boundary, specificity and structure

- **Scope and order.** First the sequence items, which need no new tool: S1-28 (key number 3 → 2), S1-08 with S1-19
  (leave-one-bridge-out join levels, average linkage and MCL beside single linkage), S1-09 (leave-one-species-out
  and five unused outgroup gene sets), S1-10 with S3-15 (recall as a range; check whether the pooled rate row is a
  copy of the Tso31 row), S1-12 (stable bipartitions by composition). In parallel the structure job S1-13 with the
  interval genes of S1-11.
- **Structure job.** Write the decision rule before any prediction. Fetch the ESMFold weights (8.44 GB,
  `biohub/esmfold_v1`, MIT, not gated) and Foldseek (12 MB static binary; in no environment now). `adhesome-tmbed`
  has torch 2.15 with CUDA and transformers 4.57.6. Time 20 sequences first. Burst 1 (≤ 20 minutes, at about
  T0 + 3 h): about 300 units, namely the named types, all *T. solium* members, the 12 *M. corti* genes, the
  *H. microstoma* candidates and unannotated interval genes, TsM_000955400, the mixed genes and about 100 centroids
  of oncA-like and generic units. The other about 900 units run after the driver ends (20–30 minutes on a free GPU).
  Foldseek all-against-all takes minutes on 2 threads.
- **Rule on the frozen membership.** S1-08 adds a sensitivity table. It does not change the rule, because a new
  floor would move membership in every table the day before writing. The *M. corti* group is reported as undecided
  by sequence, and by structure if the models are poor.
- **Risks.** Low pLDDT for fast-evolving units; all FnIII units share a fold, so only relative similarity is tested.
  "Undecided" is an acceptable outcome and must be written as such.
- **Compute.** 2 CPU threads plus the GPU bursts.

### WP2-C: gene models and nomenclature

- **Scope and order.** S2-03 first and before freeze 2 (cross-contig evidence for every family unit: split EST
  alignments, RNA-seq pairs with mates on another contig, published cDNAs including GU338867.1; re-model L084 with
  TsM_000085200 and contig_08084; recount). Then S2-04 (gene number as a lower bound with the read-depth dosage
  beside it), S1-14 (spliced evidence for the 24 mixed gene models), S2-09 (three synonym entries; rule W2 of the
  wording table for S2-10), S2-18 and R2-44 (three columns of the member table).
- **Inputs.** 74,730 ESTs and their alignments, HISAT2 BAMs, module-13 comparator BAMs: all on disk. One GenBank
  record to fetch.
- **Compute.** 1 thread, minutes.
- **Reduced form of S2-03.** Mark the three units as fragments of one gene, withdraw the hybrid model and its
  secretion call, and scan only the named loci.

### WP2-F: remaining comparative items

- **Scope.** S3-10 and S3-11 in the reduced forms the referee offers: the E-value-based host-similarity counts and
  the strict cross-species range leave the main text; the zero-gene full-length identity statement and the
  topology-independent layer stay; the bit-score re-threshold table that already exists becomes a supplementary
  sensitivity table. S3-17 and S3-18 (p columns removed; one withdrawn table moved). S1-23 (*D. caninum*
  contamination table from existing alignments). S2-19 (identity of each *T. solium* member to its nearest
  *T. saginata* and *T. asiatica* locus and to TSOL18, TSOL16 and TSOL45-1A; presence in *T. hydatigena*), run on
  the final models after freeze 2.
- **Compute.** 1–2 threads, under one hour in all.

### WP2-E: locus layer — see section 5.

### Thread, memory and GPU budget until the driver ends

| team | threads | other |
|---|---|---|
| WP2-B (B1 + B2) | 4 | the single RAM token (≤ 24 GB); downloads are network-bound |
| WP2-A | 2 | GPU burst ≤ 20 minutes, 8–10 GB GPU memory |
| WP2-D (D1 + D2) | 2 | – |
| WP2-C, WP2-F | 1 between them | – |
| WP2-E preparation | 1 | ≤ 5 GB RAM |
| total | 10 | all jobs `nice -n 10`; downloads `ionice -c3` |

What contends for what: the search alignment phases and the round-2 jobs for cores (the driver keeps priority through
`nice`); the k-mer spectra and long-read mapping for memory; ESMFold, the search and GROMACS for the GPU; WP2-C,
WP2-A and WP2-D for the membership table (solved by the two freezes); WP2-E and WP2-D for
`workflow/11_integration/join_loci.py` (WP2-E owns that one file).

## 4. Schedule

| time | event |
|---|---|
| T0 | downloads start (B2); S3-01/S3-02 (D1); sequence items (A); S2-03 (C); owner asked for the commit and for the locus rules in writing |
| T0 + 3 h | freeze 1 of the membership table; GPU burst 1 |
| T0 + 8 h | S2-03 delivered; cross-species counts for *T. multiceps* and *T. saginata* available |
| T0 + 12 to 14 h | freeze 2; items not delivered take their reduced form |
| T0 + 14 to 18 h | D1 regenerates tables, runs module 11, third pass, lint; S2-19 on the final models |
| 13 December, about 07:15–09:30 | driver ends; WP2-E follow-up, remaining structures, environment diffs, path rewrite in the driver directories |
| 13 December, about 13:00–15:00 | final module-11 run with four assemblies; owner tag; deposit manifest |

## 5. The search and the locus layer

**Pace.** Each main search took 9.5 h (34,484 s for 122.4 Mb, 34,304 s for 129.6 Mb) and the WBPS self-set step
0.8 h. The Mexican assembly should be complete at about 12:37 today. The two Peruvian assemblies are smaller (114.4
and 116.4 Mb) but more fragmented. Projected end of the driver: between 07:15 and 09:30 on 13 December.

**What can be prepared now** (WP2-E, 1 thread, nothing in the driver directories touched):

1. The owner fixes the anchor rule and the support rule in writing before any locus table of the other assemblies
   is opened (S3-07). Proposal: bit-score anchors 63 / 43 and support rule v1, as recommended in
   `team_search_repo.md`; the production E-value rule is reported as a sensitivity row.
2. Domain-based family assignment in `workflow/04_loci_next` with tests (R1-32): Pfam domain on the translated
   locus, and the module-10 unit rule for the family, which has no Pfam signature.
3. `join_loci.py` reads `adhesome_set`, `family_confirmed`, `te_domain` and the three-state cross-assembly columns,
   and fails if `loci_final.tsv` is missing instead of falling back to an old rule.
4. Re-derivation with the frozen rule for WBPS and, from this afternoon, Mexico (`rerun_dataset.sh`, reading the
   finished hit tables; about 15 minutes per assembly at 1 thread and 5 GB without the anchor sweep). On these two:
   leave-taxon-out recall (S3-09), the stratified saturation bound, the benchmark against the GenBank models of the
   Mexican assembly, and the reciprocal WBPS–Mexico comparison (R1-29).
5. A shuffled-genome variant of `negative_control_gpu.sh` and a checked command list for the follow-up.

**What runs after the driver ends** (about 12 agent-hours, 4–5 h wall-clock):

| step | time | resources |
|---|---|---|
| check `.done` for four assemblies; code manifest check | 5 min | – |
| GPU negative control: 10.02 Mb reversed, then 10 Mb dinucleotide-shuffled | 60–70 min + about 60 min | GPU, 12 threads |
| re-derivation for the two Peruvian assemblies; final tables for all four | 15 min each (25–35 with the sweep) | 1 thread each |
| reciprocal cross-assembly comparison, four assemblies | minutes | 4 threads |
| path rewrite in `workflow/03_search` and `07_run`; environment diffs; code manifest | 30 min | – |
| `join_loci.py` and module 11; 27 pending keys fill in | 5 min | 1 thread |

`workflow/04_loci` stays as it is and the frozen rule runs from `04_loci_next`, as `MIGRATION.md` itself recommends
until the numbers are frozen. This avoids rewriting tests during the last hours.

**Negative control: size.** The referee's "1–2 GPU hours" for the whole reversed genome is too low. At the measured
pace the whole genome takes about 9.5 h. The scripted 10 Mb gives an upper 95 % bound of 45 false high-confidence
loci per genome if none is found, the same bound as the CPU design but at full sensitivity. 30 Mb (2.5–3 h) would
give about 15. The whole genome would give about 4. Recommended: 10 Mb reversed plus 10 Mb shuffled. The paper then
makes no statement about loci without a gene model beyond that bound.

**Stopping the search early: the trade-off.** The driver traps SIGTERM, every step is resumable and finished
assemblies are skipped, so a stop loses no finished work.

| option | gain | cost |
|---|---|---|
| A. Let it finish (recommended) | Four assemblies under one search; S3-07 and S3-09 answered in full; nothing to explain in Methods. | 12 threads in alignment phases and the GPU stay occupied for another 19–21 h; the locus layer is finished in the afternoon of 13 December. |
| B. Stop now, after the Mexican assembly | 12 threads and the GPU free about 20 h earlier; the whole locus layer for two assemblies, the full structure set and even a whole-genome negative control fit into the main day. | The two Peruvian assemblies are not searched. The remaining pair (WBPS and Mexico) is one isolate, so the cross-assembly comparison gives an assembly-discordance rate only. Resuming later (about 19 h of GPU) would deliver numbers after the round has closed. |
| C. Stop after the first Peruvian assembly (about 22:00–23:00 today) | GPU free overnight; follow-up done by the morning of 13 December. | The fourth assembly is missing. It is built on the same genotype as the third and its provenance label is disputed (C20), so the scientific loss is small, but "three of four" needs a sentence. Needs someone to send the signal at the right moment. |

Nothing on the critical path of WP2-A to WP2-D waits for the GPU or for the 12 threads, and both read-oriented
referees ask that the locus layer be a short methods paragraph that does not delay writing. Option A costs waiting,
not work. The orchestrator decides.

## 6. Disk plan (recommendation only; nothing was deleted)

Round 2 adds about 160 GB at its peak and keeps about 75 GB: SRA files 39.5 GB (plus 14.4 GB if SRR646564 is fetched
again), ESMFold weights 8.4 GB, k-mer databases 10–25 GB each (deleted after the histogram), BAMs of the comparator
reads about 15 GB, temporary FASTQ up to 60 GB unless reads are streamed from the SRA file. With 400 GB free,
**no deletion is needed**. The owner's simulations write to another volume, so they do not compete for this space.

If room is wanted, delete in this order (sizes from `manifests/integration_safe_deletion_candidates.tsv`):

| order | path | GB | condition |
|---|---|---|---|
| 1 | `data/interpro/dist` | 6.6 | redundant tarball; any time |
| 2 | `data/antigen_family/genome_search` | 5.7 | round-0 searches, superseded; any time |
| 3 | `data/xspecies_expression/fastq` | 33.5 | capped copies, md5 recorded; BAMs are kept; any time |
| 4 | `data/assembly_qc` work directories | 4.0 | summaries are in `results/`; any time |
| 5 | `data/rnaseq/fastq`, `index`, `screen`, `host_decoy` | 113.1 + 6.4 + 8.0 + 1.2 | only after the D1 passes (module 06 steps 16, 17, 19 read them) and after the tag |
| 6 | `data/reads/depth`, `data/reads/host` | 13.8 + 18.1 | only after WP2-B has finished (S1-07, S1-18 read the depth arrays) |

Steps 1–4 free 50 GB; steps 5–6 a further 161 GB. Never delete `data/search/`, `data/library/`, `data/reads/trimmed`
(the only copy; raw reads were deleted), `data/reads/bam`, the HISAT2 BAMs or `data/topology/hf_cache`. New SRA files
can be deleted after processing because accession, size and md5 go into the manifest.

## 7. Items that are infeasible or poor value, with the cheaper alternative

| item | why | alternative |
|---|---|---|
| Whole reversed genome as negative control (S3-08) | about 9.5 GPU hours, not 1–2 | 10 Mb reversed + 10 Mb shuffled, about 2 h |
| *E. multilocularis* dosage and genome-wide collapsed fraction in comparators (S1-16) | 106.9 GB of reads; whole-genome mapping per species | three *Taenia* species, 18K / 16K copy number and family dosage; loci table to the supplement with a caveat |
| Full structure set of about 1,250 units in one burst (S1-13) | more than 20 minutes on a shared GPU | priority set of about 300 now, the rest after the driver ends |
| Fixed-point change of the membership rule (S1-08 b) | moves the floor and membership the day before writing | sensitivity table; rule unchanged |
| Simulator calibration (S1-10 b) | could move the central estimate after the text is fixed | range and assumptions only |
| RepeatMasker classes (S1-07); RepeatModeler2 (R1-30) | neither tool is installed; 6–12 h per assembly; repeat libraries absorb the family | classes available on disk; TE-domain and copy-number filter |
| Bit-score presence class adopted in module 09; identity × coverage grid (S3-10, R3-39) | changes phyletic and host classes and a figure for one paragraph | keep the zero-gene statement; one sensitivity table |
| TMbed on four more gene sets (S3-11, R3-24) | every strict cross-species value replaced without review | topology-independent layer in the text |
| Laptop chain 05 → 10 → 08 → 11 (S3-26); full test suite (S3-22) | 2 days and 3–4 days | frozen module-11 bundle; rule tests for headline numbers |
| Restructuring modules to break every cycle (S3-03) | restructures three modules | documented two-pass order with a fixed-point test |
| Uncapped re-search and benchmarks for three more assemblies (S3-09 iv) | about 5 h of CPU for numbers in a methods paragraph | WBPS and the annotated Mexican assembly |
| Sensitivity of the variant calls by spike-in (S1-06) | a new number without review | quote the callable fraction |
| Selection tests (R1-19, R2-45); host-interface loci (R2-49); structure-guided tree (R2-23); T. crassiceps into the orthology set (R1-12) | withdrawn by the referees or without a sentence that depends on them | not done |

## 8. Decisions needed from the owner

1. Commit and tag the v2 tree (S3-06). It blocks the frozen tag (S3-05), the legacy relocation (S3-12) and the
   deposit manifest (S3-24). Safe while the driver runs if only `add` and `commit` are used.
2. Anchor rule and support rule for loci, in writing, before the driver ends (S3-07).
3. Family name, and one family or two (R2-20, S2-09).
4. GPU burst for ESMFold with 8–10 GB of GPU memory (orchestrator).
5. Report of the *D. caninum* contamination to NCBI (S1-23); deposit upload and licence (S3-24).

## 9. Not verified

- ESMFold speed and memory on this GPU while it is shared: estimated, not tested.
- Negative-control run time: inferred from the pilot and the production pace; the job has never run.
- End time of the driver: a projection from two assemblies.
- Download speed: measured on 11–12 December, not today.
- *T. saginata* insert sizes are absent from the metadata. Whether each read set comes from a single worm is not
  stated in the records.
- Which GenBank TSA18 record corresponds to which published "genotype".
- ENA lists 29 genomic runs for *T. multiceps*; reviewer 2 quotes 9 from NCBI. The counts for the other three
  species agree (5, 10, 23).
- `rerun_dataset.sh` has not been run on the Mexican hit tables.
- Literature statements quoted from the referees were not checked against the papers.
- The value triage (`triage_value.*`) was written in parallel and was not read: this assessment is independent of it.
