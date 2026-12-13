# Negative control for search + locus calling (R3-09 / M5 item 4) — CPU designs actually run

All runs CPU only (`--gpu 0`, `CUDA_VISIBLE_DEVICES=""`), MMseqs2 ae60ef69 (`$ADHESOME_TOOL_MMSEQS`, the GPU build of envs/EXTERNAL_TOOLS.md),
≤ 2 threads in total, while the production GPU driver was running. The definitive production-equivalent
control (GPU, full library) is scripted but NOT run: `workflow/03_search_next/negative_control_gpu.sh`.

## Control genome
`make_negative_control_genome.py --target-mb 10 --seed 20261211` → `data/search_validation/negctrl/genome/`:
906 WBPS19 contigs, 10,020,689 bp, 3 mito contigs excluded, 3 of the 15 pilot contigs included
(`contigs.tsv`), each sequence **reversed, not complemented**, names suffixed `_rev` (196,165 ORFs ≥ 30 codons,
9.39 M aa). Same contigs unchanged in `forward.fna` (203,452 ORFs) for calibration; a seeded
dinucleotide-shuffled copy (`dishuffled.fna`) was written but not searched (no budget).

## Measured CPU throughput (1 thread, shared machine, load 25–40 on 24 cores)
* exhaustive `ungappedprefilter --gpu 0` vs full c50 (268.9 M residues): 50 reversed ORFs (2,485 aa) in 24.7 s
  ≈ 27 GCUPS/thread → 196 k ORFs ≈ 93,000 thread-s (≈ 13 h at 2 threads): production-equivalent full search NOT affordable on CPU.
* `align` (production ALN_ARGS): ≈ 45–55 k alignments/s/thread on short ORFs; full-library SW (constructed
  all-target prefilter) ≈ 8 GCUPS at 2 threads (≈ 18–33 aa of query per s per thread).
* k-mer `prefilter -s 7.5 --max-seqs 300 --mask 0` vs full c50: 41 s index + ≈ 4 ms/ORF.

## Designs run
**(a) production-equivalent pipeline on a library sample** — copy of `run_translated_search.sh` (GPU=0,
identical parameters; K = 4000 cannot bind) against a seeded random sample of c50: f = 0.2 % (890 proteins,
541,451 residues = 0.201 % of residues; `sample_library.py`, padded DB built with the copied
`build_target_db.sh`). E-values rescaled to the full library (×496.6) before locus calling; nested sub-samples
f/2, f/4 (first n/2, n/4 of the random permutation) evaluated from the same hits. Runtime 31 min (reversed), 31 min
(forward), 1 thread each.
Result: reversed 125 HSPs (E ≤ 1e-3 at sample scale), **max 40 bits, 0 anchors, 0 loci** (all rules, all f).
Calibration (forward, same sample, 7.74 Mb of contigs covered by the production result `wbps_partial`): 38/18,398
production anchors found (0.21 % ≈ f; all 38 with identical bits, E ratio after rescaling 0.9997 → rescaling and the CPU
pipeline reproduce production), but 10/296 production loci (3.4 %; 5/53 strict). Loci scale strongly sub-linearly with f
(forward loci 8 → 11 → 13 at f/4 → f/2 → f), anchors linearly. The 1/f extrapolation of the reversed result
(0 loci → Poisson upper bound 3.7 × 500 × 12.2 ≈ 22,000 per genome) is therefore uninformative; design (a) at an
affordable f has no power. Reported for completeness only.

**(c) k-mer prefilter against the FULL library (lower bound) + calibration** — `negctrl_kmer_search.sh`: production
ORFs, `prefilter -s 7.5 --max-seqs 300 --mask 0`, then `align` with exactly the production ALN_ARGS, offsetalignment,
convertalis (25 production columns), against a plain `createdb` DB of the same FASTA
(`data/search_validation/targetdb_cpu/`). Reversed: 773 s prefilter + 1,336 s align (1 thread); forward: 1,079 + 1,225 s.
Self set: reversed genome vs the 318-protein self set with the production pipeline copy (exhaustive, 13 min): 93 HSPs,
none contributes an anchor.
Calibration on the forward contigs (`negctrl_calibration.tsv`): the reduced search finds 39 % of the production
anchor HSPs (7,200/18,398; all 7,200 with identical bits and E → CPU DB ≡ padded GPU DB), but **294/296 production loci,
280/280 clean and 53/53 strict (clean & E ≤ 1e-20 & tcov ≥ 0.30 & ≥ 3 non-self targets) loci**; none of its 295 loci
lies outside a production locus. The lower bound is therefore close for loci of real genes; it may be less sensitive
for weak/repetitive spurious hits (39 % of anchors), so the false-locus counts below are lower bounds (an
anchor-proportional correction would be ≤ ×2.6).

## False loci (design c, original `hsp_to_loci.py`, production defaults; `negctrl_summary.tsv`, `negctrl_loci.tsv`)
| anchor rule | loci | low-complexity | clean | high-confidence (ignoring LC flag) | per Mb all / clean | per 122.4 Mb genome all / clean / HC (Poisson 95 %) |
|---|---|---|---|---|---|---|
| E ≤ 1e-10 (production) | 9 | 6 | 3 | 0 (0) | 0.90 / 0.30 | 110 [50–209] / 37 [7.6–107] / 0 [0–45] |
| bits ≥ 60 | 10 | 6 | 4 | 0 (0) | 1.00 / 0.40 | 122 / 49 [13–125] / 0 [0–45] |
| bits ≥ 68 | 7 | 4 | 3 | 0 (0) | 0.70 / 0.30 | 86 / 37 / 0 |
| bits ≥ 75 | 6 | 3 | 3 | 0 (0) | 0.60 / 0.30 | 73 / 37 / 0 |
| 04_loci_next defaults (bits 63/43) | 8 | 5 | 3 | 0 | 0.80 / 0.30 | 98 / 37 / 0 |

For scale, production on the same 7.74 Mb forward contigs: 296 loci (38/Mb), 280 clean (36/Mb), 53 strict.
False/true ratio ≈ 2.4 % for all loci, ≈ 0.8 % for clean loci, 0 % for high-confidence.
Strongest false loci: best-chain E 5.6e-24 / 97 bits (`contig_02323_rev`, 4 targets, 75 % identity to *Ridgeia piscesae*
"Apple domain" proteins over 44–64 aa, lc_fraction 0.71 → flagged low-complexity); cadherin 89 bits (lc 1.0, flagged).
The 3 clean false loci (all would be "novel": no gene model on a reversed genome) are short single-exon hits:
`contig_00358_rev` 2–245 (both strands, contig edge; 12 targets incl. "Myelin protein P0", igsf/egf/adhesion_gpcr,
76–81 bits, tcov ≤ 0.11) and `contig_04810_rev` (tsp1, 81 bits, tcov 0.31, 3 targets, E 1.1e-17 — fails HC only on
E ≤ 1e-20). Several top targets (*Ridgeia*, *Dreissena* "uncharacterized"/lectin proteins) look like translated
repeats in those proteomes; reversed low-complexity/repeat sequence, not palindromic coding sequence, explains 6/9.

## Assumptions / caveats
* Design (c) is a lower bound (k-mer seeding, top-300 candidates) whose locus sensitivity was calibrated on forward
  contigs only for genuine loci; spurious repeat-driven hits could be seeded less efficiently than genuine homology.
* One 10 Mb draw; Poisson intervals ignore clustering of repeats across contigs.
* The definitive control is `negative_control_gpu.sh` (GPU, full c50 + self set, production pipeline, both locus
  callers), ≈ 60–70 min of GPU after the production driver has finished.
