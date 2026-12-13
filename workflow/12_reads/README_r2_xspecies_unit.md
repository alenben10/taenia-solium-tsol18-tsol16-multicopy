# Round 2, sub-team B2: the 18K (TSOL18-type) unit across species and the T. multiceps To18 array in long reads

Referee items: S1-05, S1-17 (T. multiceps part), S2-05, S2-06 (T. multiceps read test and downloads).
Number-first results: `results/read_based/r2_xspecies_unit_headlines.md`.
All scripts derive the repository root from their own location; run them from anywhere. Every compute command runs at
`nice -n 10` with at most 2 threads. Tools: conda env `adhesome-reads` (resolved by `_env.sh` / `_env.py`; override with
`ADHESOME_READS_BIN`). Nothing was installed.

## Versions

minimap2 2.31-r1302; samtools 1.24; BLAST+ blastn 2.17.0; seqkit 2.14.0; sra-tools 3.4.1 (fastq-dump, vdb-dump,
vdb-validate); Python 3.11 with Biopython 1.88 (Bio.Restriction), pysam 0.24.1, numpy 2.4.6, pandas 3.1.2,
matplotlib 3.11.2; curl 8.16.0.

## Commands in run order

```bash
PY=$(conda info --base)/envs/adhesome-reads/bin/python      # or: "$(conda info --base)/envs/adhesome-reads/bin/python"
bash workflow/12_reads/60_xspecies_download.sh                # 9 runs, ~20 min network; re-runnable, resumable (curl -C -)
$PY  workflow/12_reads/61_xsp_unit_align.py                   # Task 2a, < 1 min
XSP_THREADS=2 $PY workflow/12_reads/62_xsp_unit_other_genomes.py   # Task 2b, ~15-25 min (makeblastdb + minimap2 per genome)
$PY  workflow/12_reads/63_tsol18_insilico_digest.py           # Task 2c, seconds
$PY  workflow/12_reads/64_tmul_control_windows.py             # 40 single-copy control windows + probe FASTA, ~1 min
bash workflow/12_reads/65_tmul_pacbio_map.sh                  # Task 3 mapping: stats genome probe bait realign, ~35 min
$PY  workflow/12_reads/66_tmul_pacbio_units.py                # Task 3 analysis, ~2 min, ~6 GB RAM
```
`69_xsp_common.py` is the shared helper module (paths, FASTA/PAF parsing, CIGAR projection, identity definition).
Order matters: 66 reads outputs of 61 (unit catalogue, arm-difference sites), 64 and 65.

## Definitions used everywhere

* identity = matching alignment columns / all alignment columns (matches + mismatches + inserted + deleted bases);
  minimap2 PAF col10/col11 with `-c --eqx`; BLAST `nident/length`. N counts as a mismatch.
* T. solium unit = contig_01408:1-5,363; flank = 5,364-18,098; N bases at 4,610, 5,062, 5,364, 17,559 (the referee text
  says 5,061: base 5,061 is C, the N is 5,062).
* T. multiceps reference unit = LG5:18,184,033-18,189,398 (arm-1 unit 2, 5,366 bp). Its position 1 is the base
  homologous to T. solium unit position 1 (the T. solium unit aligns from position 36 at 18,184,068; the 35 bp before
  it close the 5,366-bp period). Unit copies are named A1-1..A1-5 (arm 1, direct, from the outer end), A2-1..A2-5
  (arm 2, inverted, from the outer = gap-2 end), X1..X5 (copies outside the arms; X1 = locus L357 LG5:15.44 Mb,
  X2/X3 LG5:18.10 Mb, X4 the inverted partial unit at LG5:18,177,141-18,178,752, X5 tig00000413_pilon).
* J segments: ~5-kb non-unit segments that follow the unit end at the inner arm ends and left of X4:
  J_arm1 LG5:18,205,497-18,210,544, J_arm2 LG5:18,229,660-18,234,753, J_left LG5:18,172,122-18,177,140.
* read = SRA spot = PacBio subread (BAM header READTYPE=SUBREAD; SRA replaced ZMW names by spot numbers). molecule =
  run of consecutive spot numbers among unit-carrying reads; consecutive spots are subreads of one ZMW (genome-wide test
  in `r2_tmul_pacbio_read_stats.tsv`: 340,344 of 1,588,072 consecutive mapped pairs overlap on opposite strands versus
  201 of 1,559,339 pairs 1,000 spots apart).

## Scripts, parameters, outputs

### 60_xspecies_download.sh
Metadata by plain HTTPS with user agent `curl`: NCBI SRA Data Locator (`sdl/2/retrieve`, size, md5, S3 link), ENA
portal `filereport`, SRA `runinfo` CSV (trace.ncbi.nlm.nih.gov/Traces/sra-db-be), NCBI Datasets v2 `genome/bioproject/<BP>/dataset_report`
(BioSample of the assembly). No EDirect, no e-mail. A run is downloaded only if organism, BioProject, BioSample (= the
assembly's BioSample), platform and layout match. Download: `curl -C - --retry 10` from the locator link, one run at a
time, `nice -n 10`; size + md5 against the locator; `vdb-validate`.
Outputs: `data/reads_xspecies/sra/<RUN>.sra` (kept for the k-mer agent), `data/reads_xspecies/meta/*`,
`data/reads_xspecies/logs/60_download.log`, `manifests/reads_xspecies_runs.tsv`:
run, species, assembly_bioproject, biosample, platform, layout, spots, bases, url, size_published, md5_published,
size_downloaded, md5_downloaded, match (size and md5 equal), vdb_validate, seconds (download wall time), date, status
(PASS/FAIL/META_MISMATCH), metadata_note, purpose.

### 61_xsp_unit_align.py (Task 2a)
minimap2 `-x asm20 -c --eqx` (`-N 50 -p 0.5`, the referee's preset, and `-N 100/1000 -p 0.1/0` for catalogues);
blastn megablast `-evalue 1e-10 -dust no` as check; blastn `-task blastn -word_size 11 -evalue 1e-5` for the T. solium
self-comparison; arm comparison minimap2 `-x asm5`.
* `r2_xsp_18K_tsol_vs_tmul_alignments.tsv`: query (contig / unit / flank), target, scope (referee region, wide window
  LG5:18.09-18.28 Mb, whole genome), method, preset, q_start, q_end (1-based), strand, t_start, t_end (genome coordinates),
  matches, aln_columns, identity, mapq, tp (P primary / S secondary), NM.
* `r2_xsp_18K_tmul_units.tsv`: unit_id, group, contig, aln_start, aln_end, strand, unit_start_extrap/unit_end_extrap
  (aligned interval extended linearly to the full reference unit), complete (>= 98 % of the reference unit), refunit_q_*,
  refunit_coverage, refunit_aln_columns, refunit_matches, identity_to_tmul_refunit, tsol_strand, tsol_unit_q_*,
  tsol_aln_columns, tsol_matches, identity_to_tsol_unit, anchor_refunit3000 (genome position of reference-unit base
  3,000), period_to_left_neighbour (difference of anchors, same arm), dist_to_nearest_gap_run, contig_length,
  dist_to_contig_end, gene_loci (round-1 18K loci overlapping the aligned interval).
* `r2_xsp_18K_tmul_unit_pairs.tsv`: unit_a, unit_b, comparison class, lengths, HSP coordinates, aln_columns, matches,
  mismatches, gap_opens, identity (blastn best same-orientation HSP).
* `r2_xsp_18K_tsol_self_hits.tsv`: off-diagonal self hits of contig_01408 (q/s coordinates, orientation, identity, part).
* `r2_xsp_18K_breakpoints_in_tmul.tsv`: tsol_pos (4,610; 5,061; 5,062; 5,363; 5,364; 9,204; 9,230; 10,749), tsol_base,
  tmul_contig, tmul_pos (projection through the CIGAR of every contig alignment), exact_column, alignment coordinates,
  identity, mapq, nearest_feature and second_feature (unit ends, arm ends, gaps, palindrome centre) with signed distance.
* `r2_xsp_18K_dotplot_segments.tsv` (query, target, q_start, q_end, t_start, t_end, strand, identity, aln_len) and
  `r2_xsp_18K_dotplot.png`.
* `data/reads_xspecies/unit_align/arm_differences_sites.tsv`: every difference of the mirror-register alignment of arm 2
  (LG5:18,229,660-18,260,103) to arm 1 (site_id, type, arm1_pos, arm1_allele, arm2_pos, alleles in arm-1 and genome
  orientation, segment, jleft_pos, jleft_allele = base of J_left at that position in J_left genome orientation, which is the
  arm-2 genome orientation; compare with arm2_allele_in_genome_orientation or revcomp(arm1_allele)).

### 62_xsp_unit_other_genomes.py (Task 2b)
Probes: T. solium unit, T. solium flank, T. multiceps reference unit. minimap2 `-x asm20 -c --eqx -N 1000 -p 0`
(hits >= 200 columns); blastn megablast (`-evalue 1e-20`) of the T. solium unit against a BLAST database per genome
(`data/reads_xspecies/unit_align/blastdb/`), plus dc-megablast (`-evalue 1e-10`) for E. granulosus, E. multilocularis and
H. taeniaeformis.
* `r2_xsp_18K_unit_hits.tsv`: genome, species, probe, method, contig, contig_length, t_start, t_end, strand, q_start,
  q_end, probe_coverage, aln_columns, matches, identity, mapq, tp, unit_class (unit-length >= 90 % of the probe / partial /
  flank segment), dist_to_contig_start/end, n_runs_within_1kb, anchor_pos3000, spacing_to_previous_same_strand_unit,
  flank_adjacent (flank hit starting <= 6 kb after the unit end, same orientation as in T. solium; gap reported), gene_loci_overlapping.
* `r2_xsp_18K_unit_summary.tsv`: one row per genome (counts of unit hits, unit-length hits, identity range, strands in
  contig order, spacings, edge/gap proximity, flank adjacency, flank hits, blastn counts, round-1 18K loci).

### 63_tsol18_insilico_digest.py (Task 2c)
Bio.Restriction (REBASE shipped with Biopython 1.88); 40 common 6-bp cutters (no enzyme of the older Southern-blot
literature is named in any repository file). The unit is digested as a circular sequence (= head-to-tail junction).
`r2_tsol18_unit_insilico_digest.tsv`: sequence (T. solium unit; T. multiceps reference unit for comparison),
unit_length, enzyme, site, cuts_per_unit, cut_positions (1-based first base after the cut), tandem_fragment_sizes_bp,
unit_length_band (one cut per unit), cds_carrying_fragment_bp (fragments overlapping the CDS span 1,843-2,986, with
CDS-span bases covered), cds_span, array_end_fragment_bp (last cut in the last unit to the first cut in the flank of
contig_01408), first_flank_cut_contig_pos, N_possible_extra_sites (sites that a base at an N position would create),
site_overlaps_N, biopython_version.

### 64_tmul_control_windows.py
40 windows of 5,366 bp centred on compleasm 'Single' BUSCO genes (metazoa_odb12) on LG1-LG7, no N, > 1 Mb from the 18K
loci, single hit in the assembly (asm20, no second alignment >= 500 columns), random order with seed 20261212.
Outputs `data/reads_xspecies/tmul_pacbio/ref/{control_windows.tsv,probes.fa,tmul.asm20.mmi}`.

### 65_tmul_pacbio_map.sh (Task 3 mapping)
Reads streamed from the .sra with `fastq-dump -Z` (never written as whole-run FASTQ).
`genome`: `minimap2 -x map-pb -t 2 --secondary=no` against the whole genome (PAF, chaining coordinates);
`probe`: `minimap2 -x map-pb -c -t 1` of every read (query) against probes.fa (2 unit probes + 40 controls);
`bait`: reads hitting a unit probe or aligned in LG5:17.90-18.46 Mb, LG5:15.24-15.66 Mb or tig00000413_pilon
(7,137 reads, 83.8 Mb); `realign`: `minimap2 -ax map-pb -t 2 --secondary=no -Y`, sorted BAM + region BAM.
Outputs under `data/reads_xspecies/tmul_pacbio/`: read_lengths/, paf/ (3 x genome PAF), probe/, baited/
(`tmul_18K_baited.fq.gz`, ids), bam/ (`baited_vs_genome.bam`, `region_LG5_17.90-18.46Mb.bam`), logs/.
No whole-genome BAM was made (depth comes from the PAF), so nothing large had to be deleted.

### 66_tmul_pacbio_units.py (Task 3 analysis)
* `r2_tmul_pacbio_read_stats.tsv`: per run and all: n_reads, total_bases, mean/median/N50/max/min length, counts >= 10/20/30/40 kb,
  coverage_x_of_assembly, n_reads_mapped, frac_mapped, consecutive-spot overlap test, read_type.
* `r2_tmul_pacbio_units_per_read.tsv` (one row per read with a T. multiceps unit-probe hit): read, molecule, run,
  read_len, n_unit_hits, n_complete_units (>= 95 % of the probe), n_partial_units, orientations (read order),
  both_orientations, max_head_to_tail_units, periods_on_read (raw read bp between probe-position-3,000 projections),
  unit_hits (read_start-read_end:strand:probe_start-probe_end:identity), inverted_junctions,
  inverted_junction_classes (X4-type / tail-to-tail / head-to-head / other, with the genome placement of the unit),
  artefact_flag (mirror-symmetric read = possible missed-adapter subread), unit_hit_locations, j_segments
  (read interval:J type:strand:score margin), nonunit_segments (read interval:genome label[contig:pos(strand,mapq)]{J}),
  tsol_probe_hits (combined probe pass; not used).
* `r2_tmul_pacbio_array_ends.tsv`: one row per unit-to-non-unit boundary (non-unit >= 1 kb): unit strand, probe
  coordinate at the boundary, side (5'/3' of the unit), non-unit read interval, genome label and location, J type,
  end_class.
* `r2_tmul_pacbio_array_summary.tsv`: key, value, definition (all headline numbers).
* `r2_tmul_array_arm_differences.tsv`: the arm-difference sites plus read support from the base-level BAM (pileup,
  base quality 0, MAPQ >= 0 and >= 1): depth and counts of the arm-1 and arm-2 allele at the arm-1 and at the arm-2
  position; both_arm_alleles_supported_mq1. Indel sites are listed, not assessed.
* `r2_tmul_array_depth.tsv`: feature, contig, start, end, length, mapq_class, mean_depth, ratio_to_baseline, note
  (baseline rows; every unit copy; every structural segment; unit dosage = sum(depth x length) / (5,366 x baseline)).
  `r2_tmul_array_depth_windows.tsv`: 1-kb windows over LG5:18.09-18.30 Mb.
* `r2_tmul_pacbio_gap_edges.tsv`: per gap edge a SUMMARY row (reads spanning the edge by one alignment) and one row
  per read whose alignment ends <= 10 kb before the edge with >= 1 kb clipped towards it (where the clipped part maps,
  unit hits and J type in it).
* `r2_fig_tmul_array_longreads.tsv` (read, read_rank, read_len, seg_start, seg_end, seg_type, detail) and
  `r2_fig_tmul_array_longreads.png`: the 30 most informative molecules plus one read per array-end class.
* `data/reads_xspecies/tmul_pacbio/jpanel/`: J panel FASTA and the baited-read alignments to it;
  `probe/baited_vs_tsol_unit.paf`: T. solium unit probe alone against the baited reads.

## Deletions
Logged in `data/reads_xspecies/logs/deleted_files.tsv` (only transient files of this work).
