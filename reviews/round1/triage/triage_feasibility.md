# Round-1 triage by feasibility, cost, risk and dependencies

Scope: all 132 reviewer points (R1 39, R2 52, R3 41; count checked against the three `points.tsv`).
One row per point is in `triage_feasibility.tsv`. This brief gives the execution plan.
Checks were made on 2026-12-11 (machine state, conda environments, ENA / NCBI / UniProt / WormBase ParaSite / PRIDE
metadata). Nothing was downloaded in bulk and nothing outside this directory was changed.

## 1. Decisions

| decision | points |
|---|---|
| implement_round1 | 67 |
| implement_round2 | 32 |
| writing_stage | 27 |
| owner_decision | 4 (R3-01 commit and tag; R2-29 provenance of the Peruvian assemblies; R2-43 SignalP 6 / NetGPI web runs; R3-20 scolex / bladder-wall pairing) |
| reject | 2 (R1-36, R2-52) |

| WP | round 1 | round 2 | other | total |
|---|---|---|---|---|
| WP-A family definition | 14 | 1 | – | 15 |
| WP-B read-based copy number | 2 | 2 | – | 4 |
| WP-C phylogeny, synteny | 3 | 8 | – | 11 |
| WP-D expression | 8 | 3 | 1 owner, 1 reject | 13 |
| WP-E gene models, tiers | 8 | 2 | 1 owner | 11 |
| WP-F scope, outgroups | 5 | 1 | – | 6 |
| WP-G locus stage | 5 | 7 | – | 12 |
| WP-H cross-species statistics | 13 | 2 | 1 reject | 16 |
| WP-I reproducibility | 9 | 6 | 1 owner | 16 |
| WP-J writing | – | – | 27 writing, 1 owner | 28 |

32 points are only partly feasible as requested; none is wholly infeasible. For each, the row gives the part that can
be done and a cheaper alternative.

## 2. What constrains round 1

**CPU, not disk, is the limit.** The machine has 24 cores. Two GROMACS runs use about 6 of them. The MMseqs2 search
alternates between one thread (GPU prefilter) and 12 threads (alignment) in each ~20-minute chunk. That leaves about
11 cores on average and 6 at the worst moments. The round-1 jobs below need about 170 thread-hours
(about 200 if structure prediction runs on CPU). At 10 threads this is 17–20 hours, so round 1 fits in a day only
with a fixed schedule (section 4).

**The GPU is not available.** It is at 97 % utilisation (search plus GROMACS), although only 2.7 of 32 GB memory is
in use. The project's own TMbed guard refuses to start above 70 %. Round 1 therefore plans no GPU work, with one
optional exception that needs the owner's agreement (ESMFold, about 10–15 minutes; section 3, WP-A).

**The search is on schedule.** WBPS had finished 18 of about 25–27 pass-1 chunks at 22:38 (about 20 minutes per
chunk). WBPS loci should exist at about 04:00–05:00 on 12-12; all four assemblies about the evening of 12-13.

**The running search must be protected.** Four rules for every team:
- `data/search/` is read-only.
- Do not edit `workflow/03_search`, `workflow/04_loci` or `workflow/07_run` in place until the driver has finished
  all four assemblies. Bash reads the driver script as it goes and the Python modules are imported again for each
  assembly, so an edit would process the remaining assemblies with different code. Work on copies with a separate
  output directory.
- Do not switch branch, stash or check out files. A commit by the owner is safe.
- Do not run plain `pytest`: the legacy test starts a real GPU search (R3-37). Run `tests/v2` only.

**Downloads should go through NCBI, not ENA.** One measurement each: 0.7 MB/s from the ENA FASTQ server, 18 MB/s
from the NCBI SRA public bucket. `prefetch` and `fasterq-dump` are in `adhesome-quant`.

**Tools to install** (all on bioconda for linux-64; none installed here): bwa-mem2, mosdepth, bcftools, foldseek,
foldmason; for round 2 hyphy, generax, repeatmodeler, whatshap. Docker and Singularity are absent, so no container.

## 3. Round-1 plan by work package

Agent-hours are implementation effort; wall-clock is compute on the shared machine.

### WP-A — family definition and absence (14 points, about 60 agent-hours; the most loaded package)
Order:
1. **Domain-level membership** (R1-04, with R3-06 fixed Z / bit scores, R3-40 margin sweep, R1-39, R2-38). Publish a
   union locus list first (members, oncA-like, FnIII-less family-associated loci; R2-20) so that other teams do not
   wait for the final boundary. Deliver the new membership table by mid-round. About 1 h compute.
2. **One boundary criterion** and the oncA-like row (R1-01, R1-05).
3. **Seed-independent clustering** of FnIII units (R1-02): 2–4 h at 4 threads; run it during the first two hours,
   while the read downloads occupy nobody's CPU.
4. **Absence, with a sensitivity bound** (R1-03), on new cestodes (R2-22, R1-12). Download about 0.5 GB of genomes
   and proteomes; the module-10 genome search takes seconds to minutes per genome.
5. **Structures** (R1-20, R2-39): ESMFold for 250–400 units, Foldseek all-vs-all and against host models. This is
   the first item to slip to round 2. It needs either a 10–15 minute GPU burst (owner's call) or 6–10 h at 4 CPU
   threads overnight, and about 16 GB of downloads.

Risk: the membership change cascades into every count. Regenerate `key_numbers.tsv` once, at the end of the round.

### WP-B — read depth and isolate variation in *T. solium* (2 points, about 20 agent-hours)
- Download four runs (section 5), subsample the 100-Gb "Puno" run to about 40×, map to the WBPS assembly, compute
  depth at every OAF and oncA-like locus against single-copy loci (R1-08), and call variants (R2-24).
- Wall-clock: about 1.5 h download, 4–6 h mapping at 4 threads.
- Risks: the Mexican and Huancayo samples are cyst material, possibly pooled; 2×74-bp reads multi-map between
  near-identical copies, so family dosage must include MAPQ-0 reads; pseudo-heterozygous sites at collapsed copies
  must be read with depth; the Zambian run is only about 8×; run labels of the Peruvian data conflict with the paper
  (R2-29). Phasing is limited to variants within one fragment.
- Comparators are not mapped; R1-09 (round 2) covers them more cheaply.

### WP-C — tree robustness and synteny (3 points, about 22 agent-hours)
- Correct the To18 statement and count loci per tip (R1-13).
- De-replicate, then repeat the tree with a second aligner, two trimming regimes and a site-heterogeneous model
  (R1-16): 4–6 runs of about 1 h; run at 2 threads behind the heavier jobs. The round-1 tree is provisional.
- Array synteny across the chromosome-level genomes and the *H. microstoma* interval (R1-18): minutes of compute.
  Risk: *T. solium* contigs carrying TSOL18 / TSOL16 are 5–26 kb, so few anchors.

### WP-D — expression evidence (8 points, about 40 agent-hours; the largest compute user)
- Calibrate egg evidence on the existing BAMs and classify loci by evidence type (R2-07, R2-08, R3-17): under 1 h.
- Cross-species oncosphere and stage RNA-seq (R2-50): 18 runs, 96.9 GB; salmon on 684 M pairs, 8–10 h at 4 threads.
  Cap the *E. multilocularis* libraries at 30 M pairs to save about 3 h. Process run by run and delete the `.sra`.
- Spliced alignment of all 33 *T. solium* libraries and 74,730 ESTs to the family loci (R2-13). Full depth would be
  20–25 h; use the first 10 M pairs per library (6–8 h at 4 threads, about 25 GB of BAMs), overnight.
- Differential-expression fixes (R3-18, R3-19) and host decoys for the cyst-type contrast (R3-21, about 2 h).
- Risks: n = 1 per stage in *T. multiceps* and *E. granulosus*; ENA titles of the *T. multiceps* runs do not state
  the stage; comparator OAF models are as unreliable as those of *T. solium*; the ESTs are cysticercus and adult
  libraries only.

### WP-E — gene models and tiers (8 points, about 30 agent-hours; negligible compute)
- Evidence class for every curated model and the rule that a homology-only model never overrules a read-supported
  one (R2-12, R2-11); one rule for FnIII-less loci (R2-06); model-integrity criterion (R1-34).
- Tiers as a description, with the same architecture rule and the same expression evidence for all genes (R1-33,
  R3-16); rebuild the table (R2-10); naming and synonym table (R2-19).
- Depends on WP-A membership and WP-D evidence classes; first pass uses the egg BAMs on disk.

### WP-F — scope and outgroups (5 points, about 24 agent-hours; under 2 h compute)
- Host-interface comparator panel (R2-03) and egg-specific secreted table (R2-05) from tables already on disk.
- Family-list decisions (R2-04, R1-37): add as recorded decisions; put tetraspanins and innexins in "context" rows so
  that the 22-family census does not change silently.
- Outgroups for the depletion claims (R1-22), light version: GA-thresholded search with the HMMs of the six
  "depleted" families on three lophotrochozoans, a monogenean and a second trematode (under 0.2 GB, under 1 h).

### WP-G — locus stage on the real run (5 points, about 22 agent-hours; gated on WBPS)
- Write the scripts first; run them when WBPS loci exist: recall of the 356 genes and 52 OAF loci (R1-31),
  bit-score anchors from a patched copy (R3-04), uncapped re-search of a stratified ORF sample on CPU (R3-07, 15–45
  minutes at 4 threads), threshold sweep and pilot / non-pilot split (R3-10), independent-support rule (R3-11).
- If WBPS slips past the round, all five move to round 2 unchanged.

### WP-H — cross-species statistics (13 points, about 40 agent-hours; about 5 h compute at 2–4 threads)
- Fix the species policy first (R1-24), then the flatworm core set and denominators (R1-25, R1-27).
- Remove uninformative tests and wrong z-scores (R1-26, R3-12, R1-15, R3-13); stability of depletion calls (R3-14);
  like-for-like enrichment (R3-15); size-matched normalisation (R1-10); family-agnostic screen of lineage-restricted
  orthogroups (R1-06); prefilter recall (R3-23, InterProScan on 1,000 proteins, about 30 minutes); CAFE demoted to
  nomination only (R3-38).

### WP-I — reproducibility (9 points, about 13 agent-hours, plus end-of-round integration)
- Immediately: gate the GPU test (R3-37), `.gitignore` (R3-35), then prepare the commit for the owner (R3-01).
- Early: move template literals into `key_numbers.tsv` and add the lint (R3-27, R3-31), before other teams add
  numbers. Then R3-28, R3-30, R3-26, banners on superseded summaries (R3-29), ENA spot check (R3-33).
- Round-1 rules for all teams, so that round 2 is not made harder: new scripts take tools from `PATH` and paths from
  one config file; each new tool is added through an environment file; each new or changed rule ships with at least
  three hand-checked test cases; each analysis has a script and a fixed seed.

## 4. Schedule around the running search

Cap all round-1 jobs at about 10 threads, `nice -n 19`, in three lanes. Everything else stays at one thread.

| time from start | lane 1 (4 threads) | lane 2 (4 threads) | lane 3 (2 threads) |
|---|---|---|---|
| 0–2 h (downloads running) | WP-A clustering (R1-02) | WP-H InterProScan sample (R3-23), then WP-G re-search (R3-07) once WBPS loci exist | WP-F outgroup HMM search; WP-A profile reruns |
| 2–8 h | WP-D cross-species salmon (R2-50) | WP-B conversion, mapping, depth (R1-08, R2-24) | WP-C tree runs (R1-16) |
| 8–12 h | WP-D salmon (continues), then host-decoy run (R3-21) | WP-D HISAT2 of 33 libraries (R2-13) | WP-C tree runs (continue) |
| 12–20 h (overnight) | ESMFold on CPU, if no GPU burst was agreed | WP-D HISAT2 (continues) | spare |

Contention: WP-D and WP-B are the only heavy disk writers; both stream run by run and delete intermediates. Memory is
not limiting (54 GB available), except that ESMFold on CPU needs about 20 GB and should not overlap with another
large job. No lane uses the GPU.

Slip order if the day runs out: structures (R1-20), tree bootstrap variants (R1-16), HISAT2 beyond the egg and
high-expression cyst libraries (R2-13), InterProScan recall sample (R3-23).

## 5. Datasets to download (accessions and sizes verified in ENA / NCBI / UniProt / WBPS metadata)

| dataset | accession(s) | size | enables | round |
|---|---|---|---|---|
| *T. solium* Mexico, Illumina GA IIx paired | SRR524725 (PRJNA170813) | 9.29 Gb, about 76×; 7.6 GB FASTQ, 5.3 GB `.sra` | depth and variants in the reference isolate (R1-08, R2-24) | 1 |
| *T. solium* "Huancayo", HiSeq paired | SRR646564 (PRJNA183343) | 26.8 Gb; 19.7 GB FASTQ | same, Peru | 1 |
| *T. solium* "Puno", HiSeq paired | SRR650708 (PRJNA183343) | 100.1 Gb; 84 GB FASTQ, 65.4 GB `.sra`; keep about 25 M pairs (about 4 GB) | same, Peru | 1 |
| *T. solium* Zambia proglottid, MiSeq | SRR14668031 (PRJNA733169) | 1.03 Gb, about 8× | presence / absence only | 1 |
| *T. multiceps* stage RNA-seq | SRR5032912–SRR5032918 (PRJNA307624) | 7 runs, 20.5 GB | oncosphere and stage expression of orthologues (R2-50) | 1 |
| *E. multilocularis* egg / oncosphere / metacestode RNA-seq | DRR030365–DRR030369 (PRJDB3524) | 5 runs, 55.8 GB (cap at 30 M pairs per run) | same | 1 |
| *E. granulosus* oncosphere and adult RNA-seq | SRR15522578, SRR15522579 (PRJNA754835) | 2 runs, 13.9 GB | same | 1 |
| *H. microstoma* oncosphere RNA-seq | SRR11928941, SRR11928942, SRR11928949, SRR11928950 (PRJNA637398) | 4 runs, 6.7 GB | oncA-like and egg genes | 1 |
| *T. solium* ESTs | 74,730 records in NCBI (EL740221–EL763490 = 23,270) | about 50 MB | splice forms; cysticercus and adult libraries only (R2-13) | 1 |
| Unannotated cestode genomes | *D. caninum* GCA_017562135.1 (109 Mb), *M. expansa* GCA_019097775.1 (142 Mb), *T. pisiformis* GCA_023968675.1 (211 Mb), *T. hydatigena* GCA_036345935.2 (309 Mb) | about 0.25 GB | genome-level OAF search only (R2-22, R1-12) | 1 |
| Annotated cestodes | *T. crassiceps* GCA_023375655.1; *H. diminuta*, *H. nana* (WBPS19); round 2 also *A. perfoliata* GCA_054883415.1, *D. latus*, *S. solidus*, *S. erinaceieuropaei* (WBPS19) | under 0.5 GB | proteome-level search; orthology extension (R1-23) | 1 / 2 |
| Outgroup proteomes | UniProt UP000005408 (*M. gigas*), UP000030746 (*L. gigantea*), UP000014760 (*C. teleta*); WBPS19 *G. salaris* PRJNA244375, a second trematode | under 0.2 GB | loss vs gain for the depleted families (R1-22) | 1 |
| ESMFold weights; Foldseek databases | AFDB Swiss-Prot, AFDB human proteome | about 16 GB (sizes not verified) | structure comparison (R1-20) | 1 |
| Comparator WGS subsamples | *T. saginata* PRJNA71493 (29.8 GB in full), *T. asiatica* PRJNA299871 (44.2 GB), *T. multiceps* PRJNA307624 (32.5 GB Illumina), *E. granulosus* PRJNA754835 (21.1 GB), *E. multilocularis* PRJEB1778 (106.9 GB), *H. microstoma* PRJEB2107 (34.9 GB) | take about 4–5 GB each, 25–30 GB in all | assembly-free dosage (R1-09); haplotig test (R1-11) | 2 |

No long-read *T. solium* data exist: NCBI Assembly lists only the three 2016–2017 assemblies, and ENA lists no
long-read genomic run for the species.

## 6. Requests that are infeasible or not worth their cost

| point | request | why not | instead |
|---|---|---|---|
| R1-36 | phylogenetic nulls for the shared-peptide heuristic | half a day for a heuristic two reviewers want out of the main text | delete the 39-gene statement |
| R2-52 | re-search public proteomics | PRIDE has only cyst and excretion-secretion data (PXD005270, PRD000563, PXD003625); no search engine installed | cite the published oncosphere proteome |
| R1-08 (part) | map full read sets of six comparators | about 190 GB and 3–4 h mapping each | R1-09 on 20–30× subsamples |
| R1-28 | production pipeline on six more genomes | 3–4 days of the shared GPU and 12 threads | miniprot with one locus rule, 1–2 h per genome |
| R2-49 | re-run the search with a wider library | about 52 h | targeted miniprot / tblastn of the extra families |
| R1-22 (part) | full domain pipeline on outgroups; second planarian | about a day at 4 threads; *D. japonica* is unannotated (scaffold N50 1.7 kb) | HMM subset for the six families |
| R1-23 (part), R1-12 (part) | add all species to OrthoFinder | four of the requested genomes have no annotation; a full rerun renumbers orthogroups | genome-level search; `--assign` for annotated species |
| R1-30 | RepeatModeler2 on each assembly | 6–12 h at 8 threads each; calls gene families repeats | copy number, TE domains, read depth, ORF / RNA support; one assembly as confirmation |
| R1-17 | gene-tree / species-tree reconciliation | short alignments with gene conversion | synteny and species-overlap placement |
| R1-19, R2-45 | full selection analysis with branch-site tests | low power; known false-positive history | site models on the two one-to-one clades |
| R1-07, R3-38 | CAFE on the taeniid subtree; rigorous CAFE redo | soft counts on 7 tips; no claim needs it | counts and dosage on the tree; CAFE as nomination only |
| R1-26 (part) | phylogenetic regression | one origin of parasitism and of the family | counts on the tree, no test |
| R2-13 (part) | all 33 libraries at full depth | 20–25 h at 4 threads | 10 M pairs per library |
| R2-24 (part) | phasing of TSO45 variants | 74–100-bp reads | phase only within a fragment |
| R2-43 | SignalP 6 and NetGPI | licence-gated; only the owner can use the web servers | owner runs about 60 sequences by hand, or report three-tool concordance |
| R3-03 (part) | container | Docker and Singularity not installed | environment files with locks |
| R3-36 (part) | tests for every module (3–5 days) | rules change in round 1 | tests for the rules behind reported numbers, in round 2 |

## 7. Dependencies on the pending search

- **Needs WBPS loci only** (round 1 if the run holds): R1-31, R3-04, R3-07, R3-10, R3-11.
- **Needs all four assemblies** (round 2): three-state cross-assembly calls (R1-29), family from domains (R1-32),
  full benchmark (R3-08), TE filter for novel loci (R1-30), extra families (R2-49), and the wording of the pending
  section (R2-48).
- **Needs the GPU or the 12 threads the search holds** (round 2): reversed-genome control (R3-09), miniprot
  comparator panel (R1-28), TMbed on the missing species (R3-24), RepeatModeler2, OrthoFinder extension (R1-23).
- **Needs the code freeze lifted** (round 2): entry point and paths (R3-02), repository restructuring (R3-34),
  checksums of the code into the run parameters (R3-01, second part), deposit of hit tables (R3-32).

## 8. What waits for round 2, and why

- **Depends on round-1 results**: final tree with structure-guided alignment and bootstrap (R1-16 second part,
  R2-51), clade names and HMMs (R1-21), EG95-type result (R2-23), per-member descriptor table (R2-26, R2-44),
  figures (R2-33, R2-34, R2-36, R2-37), host-similarity sensitivity (R3-39).
- **Needs comparator reads**: dosage across species (R1-09), haplotigs and pseudogenes in comparators (R1-11).
- **Secondary analyses on the final tree**: duplication timing (R1-17), selection (R1-19, R2-45).
- **Engineering that is cheaper once rules stop changing**: R3-02, R3-03, R3-36, R3-41, R3-32, R3-34.
- **Lower priority**: R3-22, R2-18.

## 9. Budget

| | round 1 | round 2 |
|---|---|---|
| implementation | about 280 agent-hours | about 240 agent-hours |
| compute | about 170 thread-hours (200 with ESMFold on CPU); GPU none, or one 10–15 minute burst | about 250 thread-hours, most of it after the search frees 12 threads (RepeatModeler2 about 80, miniprot panel about 50, comparator mapping about 30); GPU about 3 h (reversed-genome search, TMbed) |
| downloads | about 200 GB transferred (91 GB WGS as `.sra`, about 97 GB RNA-seq, 17 GB models and genomes) | about 30 GB |
| disk, peak | about 230 GB if both read jobs overlap | about 65 GB more |
| disk, kept | about 150 GB (WGS reads and BAMs 42, oncosphere-stage reads 51, HISAT2 BAMs 25, structures and databases 20, genomes 2, search output 5–10) | plus about 75 GB (read subsamples 30, remaining search output 15, repeat scratch 10, deposit staging 20) |

Total kept is about 225 GB of the 590 GB free today (`df`), which leaves more than 350 GB for the owner's jobs.
Download time is about 3 h for round 1 if the NCBI rate holds.

## 10. Owner decisions needed before or during round 1

1. Commit and tag the v2 tree (R3-01), after the `.gitignore` fix.
2. A 10–15 minute GPU burst for ESMFold, or CPU overnight (R1-20).
3. Laboratory records for the Peruvian assemblies (R2-29); until then the two are treated as non-independent.
4. Manual SignalP 6 / NetGPI web runs for about 60 proteins (R2-43), or accept the three-tool concordance.
5. Scolex / bladder-wall pairing (R3-20); default is to drop the paired analysis.
6. A second copy of `data/library` (5 GB), which cannot be re-fetched after the next UniProt release (R3-32).

## 11. Not verified

- Download rates are one measurement each; no run was downloaded.
- Size of the ESMFold weights and of the Foldseek databases; whether pig is among the AFDB proteome archives.
- That the bioconda tools install cleanly into the existing environments; that OrthoFinder 3.2 `--assign` works on
  this run (the module is present, not test-run).
- Number of specimens behind each WGS run, and the stage of each *T. multiceps* RNA-seq run (ENA titles are generic).
- Whether the *E. granulosus* RNA-seq comes from the isolate of the assembly.
- Whether `data/library` has a copy elsewhere.
- Runtime estimates for mapping, salmon, HISAT2 and IQ-TREE are projections from tool throughput and from this
  project's logs, not measurements on these data.
