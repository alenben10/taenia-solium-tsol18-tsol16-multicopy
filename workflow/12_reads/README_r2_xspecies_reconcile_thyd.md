# Round 2, sub-team B2-hydatigena+reconciliation: T. multiceps PacBio/Illumina reconciliation, 18K architecture across species, T. hydatigena haplotig test

Referee items: S1-05, S2-05 (architecture), S2-06 / S1-05 (T. multiceps reconciliation), S1-17 (T. hydatigena).
Number-first results: `results/read_based/r2_xspecies_reconcile_thyd_headlines.md`.
Builds on `README_r2_xspecies_unit.md` (scripts 60-66) and `README_r2_xspecies_copy_number.md` (70-75, 79).
No p-values, q-values or z-scores anywhere. Every compute command runs at `nice -n 10`; at most 2 threads at a time
(compleasm 1 thread + one 1-thread job). Nothing was installed; the conda env `adhesome` was used read-only
(compleasm / miniprot / hmmsearch); scripts 70, 71, 72 and 79 were NOT modified (md5 70 799d99b3..., 71 dde98174...,
72 cd3df31b (at the time of this analysis; after the 2026-12-13 repair of its T. solium reference lookup, which changes no estimate: 7d3fe28dd41c3a5442be465ffbb8798b)..., 79 a55293c7...; mtimes 15:05-16:47), so the outputs of the other species are unchanged by construction.

## Redone because of the restart (2026-12-12 17:53)
The first agent of this sub-team was killed by a host restart with every process it had started. On resumption:
* `76_tmul_reconcile.py` (last modified 17:52, compiled, but contained hard-coded numbers in the architecture part, e.g.
  junction counts and copy-number ranges typed into strings, and lacked the requested columns) was rewritten from
  scratch as three stages. All of its intermediates (`data/reads_xspecies/tmul_reconcile/*`, written 17:42-17:52) and
  its four outputs (`r2_tmul_array_reconciliation.tsv`, `r2_tmul_spacer_copies.tsv` 17:49,
  `r2_xsp_18K_architecture_comparison.tsv`, `r2_fig_xsp_18K_locus_alignment.tsv` 17:52) were deleted (logged with size
  and md5 in `data/reads_xspecies/logs/deleted_files.tsv`) and regenerated. The regenerated spacer/unit numbers agree with
  the deleted ones to the second decimal (e.g. spacer at the copy 0.54, family sum 2.79-2.83, 25-mers 3.49-3.50, unit
  segments identical), i.e. the killed run had computed them correctly; the architecture table changed (derived values,
  new columns, corrected orientation of the T. saginata flank, homology-based J boundaries).
* The compleasm genome-mode run on T. hydatigena (killed during miniprot after ~38 min) was deleted (logged) and redone
  detached under systemd; its old logs are kept as `logs/77_compleasm.killed_run.log`, `77_thyd.killed_run.log`;
  the old `76_run.log` as `76_run.killed_run.log`.
* `77_thyd_selfalign.sh` was rewritten as a staged driver (compleasm, selfalign); `77_thyd_selfalign.py`,
  `78_thyd_kmer.py`, `78_thyd_kmer_count.sh` are new.
* The .sra of SRR13396652 was re-checked before use: size 11,362,511,139 and md5 5e657b4cc8326c494ab98ccc9eb7278e =
  manifest (`logs/78_sra_check.log`); it is kept.

## Versions
conda env `adhesome-reads`: minimap2 2.31-r1302, jellyfish 2.3.1, sra-tools 3.x (fastq-dump), samtools 1.24, BLAST+
2.17.0 (blastn), Python 3.11 with pysam 0.24.1, numpy 2.4.6, pandas 3.1.2, matplotlib 3.11.2. conda env `adhesome`
(read-only): compleasm 0.2.10, miniprot 0.18-r281, HMMER 3.4 hmmsearch. Lineage metazoa_odb12 (2026-05-22) from the
local library `data/interpro/compleasm_lib` (nothing downloaded: compleasm's mandatory fetch of
`file_versions.tsv.hash` was blocked with http(s)_proxy=127.0.0.1:9, so it used the cached, md5-matching table; the
hash file's mtime stayed 17:15).

## Commands in run order (repo root)
```bash
R=$PWD; PY=/home/berg/anaconda3/envs/adhesome-reads/bin/python   # or "$(conda info --base)/envs/adhesome-reads/bin/python"
# --- Task 3a: compleasm genome mode (detached; RAM token inside the script) ---------------------------------------
systemd-run --user --unit=adhesome-reads-thyd-compleasm --working-directory=$R -E PATH="$PATH" -E HOME="$HOME" -E THREADS=1 \
  -p Nice=10 -p StandardOutput=append:$R/data/reads_xspecies/logs/77_thyd.log \
  -p StandardError=append:$R/data/reads_xspecies/logs/77_thyd.log -- bash workflow/12_reads/77_thyd_selfalign.sh compleasm
# --- Task 1: T. multiceps reconciliation ----------------------------------------------------------------------------
systemd-run --user --unit=adhesome-reads-tmul-probe2 --working-directory=$R -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 \
  -p StandardOutput=append:$R/data/reads_xspecies/logs/76_probe2.log -p StandardError=append:$R/data/reads_xspecies/logs/76_probe2.log \
  -- $PY workflow/12_reads/76_tmul_reconcile.py probe2           # all PacBio reads vs the J/R probe set, ~8 min
systemd-run --user --unit=adhesome-reads-tmul-main --working-directory=$R -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 \
  -p StandardOutput=append:$R/data/reads_xspecies/logs/76_main.log -p StandardError=append:$R/data/reads_xspecies/logs/76_main.log \
  -- $PY workflow/12_reads/76_tmul_reconcile.py main             # ~2 min (first run ~4 min incl. baited re-map)
# --- Task 2: architecture (needs the region PAF and main_summary.json of 'main') -------------------------------------
nice -n 10 $PY workflow/12_reads/76_tmul_reconcile.py architecture   # < 1 min
# --- Task 3a: self-alignment (detached; 145 s, 3.2 GB) and its analysis ------------------------------------------------
systemd-run --user --unit=adhesome-reads-thyd-selfalign --working-directory=$R -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 \
  -p MemoryMax=7G -p StandardOutput=append:$R/data/reads_xspecies/logs/77_thyd.log \
  -p StandardError=append:$R/data/reads_xspecies/logs/77_thyd.log -- bash workflow/12_reads/77_thyd_selfalign.sh selfalign
systemd-run --user --unit=adhesome-reads-thyd-selfalign-c --working-directory=$R -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 \
  -p MemoryMax=7G -p StandardOutput=append:$R/data/reads_xspecies/logs/77_thyd.log \
  -p StandardError=append:$R/data/reads_xspecies/logs/77_thyd.log -- bash workflow/12_reads/77_thyd_selfalign.sh selfalign_c  # 650 s, 3.5 GB
nice -n 10 $PY workflow/12_reads/77_thyd_selfalign.py selfalign   # needs both PAFs
nice -n 10 $PY workflow/12_reads/77_thyd_selfalign.py busco      # after compleasm.done
# --- Task 3b: k-mer copy number (after compleasm: the BUSCO baseline comes from its miniprot GFF) --------------------
nice -n 10 $PY workflow/12_reads/78_thyd_kmer.py targets          # targets + assembly counts
systemd-run --user --unit=adhesome-reads-thyd-kmer --working-directory=$R -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 \
  -p StandardOutput=append:$R/data/reads_xspecies/logs/78_SRR13396652.log \
  -p StandardError=append:$R/data/reads_xspecies/logs/78_SRR13396652.log -- bash workflow/12_reads/78_thyd_kmer_count.sh
nice -n 10 $PY workflow/12_reads/78_thyd_kmer.py analyse          # QC, null, loci, dosage, verdict
```
Every stage is resumable: outputs go to `*.tmp` and are renamed on success; `.done` markers (compleasm.done,
selfalign.done, probe2/<RUN>.probe2.done) or the existence of the final file skip a finished stage. Poll a detached
stage with `systemctl --user is-active <unit>` and its log. Unit names all start with `adhesome-reads-`.

## Task 1 - estimator definitions (76; also in its header)
* **PacBio genome depth**: per-base depth of the genome PAF (minimap2 map-pb --secondary=no, primary + supplementary,
  script 65) / 64.907 (median BUSCO-gene depth); MAPQ >= 0 / 1 / 20. Null: per-gene BUSCO 5-95 % 0.785-1.238.
* **Placements**: the baited reads (script 65) re-mapped with secondaries (minimap2 map-pb -N 20 -p 0.5, 1 thread):
  per base, reads with a tp:A:P alignment (primary or supplementary), reads whose only alignment there is secondary,
  reads with any alignment.
* **Family sum**: depth at the window + depth at every other assembled copy of the window at >= 0.97 identity over
  >= 500 columns (1-kb windows aligned with minimap2 asm20 to the whole assembly).
* **probe2 (assembly-independent)**: every PacBio subread (streamed from the .sra) aligned (minimap2 map-pb -c, 1 thread)
  only to: the inner J+spacer (LG5:18,205,497-18,229,559), the outer R + J_left (LG5:18,120,001-18,177,140), the J+R after
  X1 (LG5:15,446,416-15,466,000), LG5:15,405,001-15,420,000, tig00000413_pilon without X5 (1-61,554; 65,669-67,323), J_arm2,
  the X2/X3 region (LG5:18,090,001-18,119,999), unit A1-2 and the 40 single-copy control windows of script 64.
  Coverage = median per-base coverage by primary hits of >= 500 columns / median of the 40 control-window medians;
  family = own + the homologous intervals of the window's other copies in the other probes. Null: control windows 5-95 %.
* **PacBio unit aligned bases** (closest to the Illumina k-mer estimator): sum of unit-probe aligned target bases of the
  non-overlapping hits per read (script-66 rule, probe PAF of script 65, all reads, no bait, no genome mapping) / 5,366,
  divided by the aligned bases per bp of the 40 control windows after masking control positions above 2 x the window
  median (repeats; 3.2 % of control positions) = correction for the alignable fraction. Null: spread of the masked
  window means (5-95 %).
* **Array units by subtraction** (one definition for both technologies): whole-unit equivalents minus the single
  non-array copies the technology sees: PacBio minus X1 0.77 + X4 0.30 + X2 0.30 + X3 0.97 (unit-equivalents from
  `r2_xsp_18K_tmul_units.tsv`; X5 has 0 reads and is an assembly duplicate); Illumina (mean g of A1-2 25-mers) minus X1 +
  X4 only (X2 0.89 and X3 0.91 identical to the unit share few 25-mers).
* **Illumina**: g = read count / 39 (median of assembly-unique BUSCO-CDS 25-mers, script 72); all = median over all
  25-mers; own = median over c = 1 25-mers; mapping depth / 44.87 (MAPQ >= 0) or 44.63 (MAPQ >= 20).
* **Baseline offset**: PacBio depth and Illumina k-mer ratio on the 500 random 2-kb windows of script 72 relative to the
  BUSCO-CDS baselines.
* **Barrier model**: r(d) = sum(min(L, d)) / sum(L) over all 1,793,873 subread lengths: expected depth fraction at d bp
  before a point that no aligned molecule crosses.
* **Per-bin profile**: 100-bp bins of the reference unit: PacBio probe coverage / control median vs Illumina median g;
  GC of a 400-bp window; Illumina soft-clip points (>= 20 bp) and pairs with a mate outside LG5:18.09-18.27 Mb by unit
  position.
These definitions were written before the regenerated numbers were computed, but the killed first version had shown the
as-found values to its agent; they are therefore not blind (stated). The probe2, aligned-bases, subtraction, baseline,
profile and clip tests are new.

## Task 3 - verdict rule (fixed before any T. hydatigena read count existed; also in the header of 78)
half depth = per-locus estimate (72 'estimate', read copies per assembled copy) in [0.35, 0.65] x baseline.
* H1 >= 30 % of the 715 OAF loci at half depth AND < 10 % of the random 2-kb windows at half depth -> haplotig-inflated (OAF loci)
* H2 >= 30 % of the OAF loci at half depth AND >= 10 % of the random windows at half depth -> haplotig-inflated (assembly-wide)
* H3 >= 30 % of the OAF-bearing sequence duplicated WITH its flanks (inside a >= 97 %, >= 10-kb self-alignment block on
  a different sequence that extends >= 5 kb beyond the locus on both sides) -> haplotig-inflated (assembly)
* H4 compleasm Duplicated >= 10 % of complete AND >= 50 % of the duplicated BUSCO genes at half depth -> haplotig-inflated
* any of H1-H4: "haplotig-inflated" -> totals for T. hydatigena must not be quoted; otherwise "no evidence of haplotig
  inflation; the 715 loci are not halved by reads" -> totals may be quoted with the measured sequence dosage beside them.
* Applied only if the run passes QC Q1-Q4 of script 72 (unchanged).

## Task 3 - methods
* **compleasm** genome mode on `data/antigen_family/genomes_r1/thyd/thyd.fa` (GCA_036345935.2, 308,586,157 bp, 1,921
  sequences), lineage metazoa_odb12, 1 thread, from an empty working directory, `--hmmsearch_execute_path` and
  `--miniprot_execute_path` of env `adhesome`, under `flock data/reads/ram_token.lock`.
* **Self-alignment**: primary = `minimap2 -x asm10 -D -c -t 1 thyd.fa thyd.fa` (base-level; identity = matches / columns;
  default secondaries; both directions); cross-check = `minimap2 -x asm10 -D -P -t 1` (purge_dups recipe, all chains, no
  base-level alignment; identity = 1 - dv, approximate, an upper side). Definitions in the header of `77_thyd_selfalign.py`.
  **Correction made during this session (before any result was used):** the first analysis took column 10 of the -P PAF
  as matches; without -c that column is only minimap2's chaining estimate and understated identity (72 instead of 3,932
  inter-sequence >= 10-kb blocks at >= 0.97 by 1 - dv). Stage `selfalign_c` was added and the analysis redone.
* **k-mers** (78 = 70/72 estimators, 72 loaded unchanged and given a run-time species entry 'thyd'): baseline =
  assembly-unique 25-mers of the CDS (miniprot GFF of the compleasm run) of 'Single' BUSCO genes; 'Duplicated' genes are a
  separate class (prefix BUSCODUP| so that they never enter the baseline); loci = the 715 OAF_member + 318 oncA_like
  genome-level calls of `results/antigen_family/extra_species_family_calls.tsv` (span targets; the genome-level calls have
  no exon models); 3,000 random 2-kb windows drawn length-weighted over ALL sequences >= 2 kb (unlike 70, short unplaced
  sequences are included because haplotigs are usually short); 72 uses the first 500 with >= 90 % unique 25-mers as its
  window null; mito / rDNA controls from 70.control_targets. Counting: `78_thyd_kmer_count.sh` (= the 71 pipeline).
* Half / full depth of assembly-unique 25-mers: g in [0.35, 0.65) / [0.75, 1.35).
* **Post hoc (added after the counts; rows "POST HOC:" of r2_thyd_haplotig_verdict.tsv; they do not change the verdict):**
  most locus spans consist mainly of repeat-shared 25-mers (median fraction unique 0.19), so the subset of targets
  estimated from their own unique 25-mers is tabulated separately (half-depth fractions, estimate histograms, the H1/H2
  thresholds re-read on it); half-depth OAF loci are cross-tabulated with the self-alignment (partner is another
  half-depth family locus = allelic-pair signature); sequences whose unique-estimated OAF loci are all at half depth.
* Run times (2026-12-12): compleasm genome mode 6,541 s (1 thread; miniprot ~95 min, hmmsearch ~12 min); self-alignment
  -P 145 s, -c 650 s; targets + assembly counts ~10 min; streaming 2,681 s; analyse ~3 min. Kept under
  data/reads_xspecies/thyd/: ~1.0 GB (< 4 GB).

## Outputs and column dictionaries (results/read_based/)
**r2_tmul_spacer_copies.tsv** (one row per 1-kb window of J_arm1 + spacer, LG5:18,205,497-18,229,559, and of J_arm2):
window, segment (J_arm1 / J_arm1|spacer / spacer / J_arm2), start, end, length; n_assembled_copies_ge0_99 / ge0_97 /
ge0_90 (the window + other assembled copies at that identity over >= 500 columns); other_copies (class|location(strand)|
identity|columns|PacBio depth at that copy); pb_depth_mq0 / mq1 / mq20 (PacBio depth ratio at this copy);
pb_baited_reads_primary_or_suppl / secondary_only / any_alignment (placements, ratio to 64.907); dist_to_gap1 (bp, window
centre); pb_barrier_expected_fraction (r(d)); pb_depth_mq0_barrier_corrected; pb_copies_family_sum_ge0_97;
pb_copies_per_assembled_copy; pb_probe2_own / pb_probe2_family_ge0_97 / pb_probe2_family_ge0_90 (probe2 coverage
ratios); pb_probe2_all_copies_in_probe_set; pb_reads_covering, pb_molecule_ends_in_window, pb_end_fraction,
pb_end_fraction_control (molecule ends: alignment end in the window with < 300 read bp beyond; control = 40 windows);
il_n_kmers, il_kmer_c_median (assembly count), il_copies_all_kmers, il_n_unique_kmers, il_copies_unique_kmers (>= 20
unique), il_read_copies_per_asm_copy, il_map_depth_mq0 / mq20, il_map_family_sum_mq0_ge0_97.
**r2_tmul_array_reconciliation.tsv**: section (a. spacer / b. array units / c. reconciled), quantity, technology
(PacBio / Illumina / both / assembly), method, estimate, null_or_interval, definition, source (table the row is derived from).
**r2_xsp_18K_architecture_comparison.tsv** (one row per ordered segment; species 'comparison' = the four shared-feature
tests and the wording): species, evidence_level (T. multiceps: "long reads (PacBio molecules ...)" / "assembled, not
supported by reads" / "gap run (N)"; T. solium: "short reads; model M4: compatible, not resolved"; Mexico, T. saginata,
T. asiatica: "assembly only" with the read-based copy number), segment_order (along the array in the orientation of its
direct units; per scaffold for assembly-only species), segment_type (flank homolog / J / partial unit / unit / linker /
spacer / other / gap / scaffold start or end), orientation (genome strand; relative to the main unit where applicable),
contig, start, end, length, tsol_homologous_coords (contig_01408 coordinates of the homologous T. solium segment, with
the relative orientation), unit_positions_covered (T. solium unit frame; T. multiceps unit frame where known),
identity_to_tsol (matches / columns of the overlapping part, minimap2 asm20 --eqx; whole-hit identity for assembly-only
species), note (columns, read-spanning counts of the adjacency to the previous segment: reads with one alignment
covering the boundary +-500 bp, and at MAPQ >= 20; census of T. solium junctions; blastn hits).
**r2_fig_xsp_18K_locus_alignment.tsv** (figure data, panel "alignment to T. multiceps"): track (alignment / tmul_feature),
tsol_contig, tsol_start, tsol_end, tsol_part (unit / unit+flank / flank), tmul_contig, tmul_start, tmul_end, strand,
identity, aln_columns, tmul_feature, read_support ("supported by long reads" / "assembled, not supported by reads (arm 2)"
/ "gap"): draw arm 2 dashed or grey. Quick look: `r2_fig_xsp_18K_locus_alignment.png`.
**r2_thyd_busco_summary.tsv**: metric, value, definition (compleasm summary verbatim; Single / Duplicated / Fragmented /
Incomplete / Missing counts and %; duplicated_frac_of_complete; placement of the duplicated genes' copies).
**r2_thyd_selfalign_summary.tsv**: metric, value, definition (assembly fractions in inter- and intra-sequence blocks,
by length class; purge_dups-style candidates; per class (OAF / oncA-like) locus categories and bp fractions).
**r2_thyd_selfalign_oaf_blocks.tsv** (one row per OAF / oncA-like locus): locus, family_class, contig, start, end,
contig_len, on_sequence_lt_1Mb, contig_is_haplotig_candidate_ge50pct, n_alignments_ge0_90, category (see 77 header),
partner (sequence:start-end(strand) of the best alignment of that category), partner_len, partner_identity,
partner_aln_columns, left_flank_bp / right_flank_bp (bp the alignment extends beyond the locus).
**r2_thyd_kmer_qc.tsv**: the QC columns of r2_xsp_kmer_qc.tsv (script 72) for SRR13396652, plus
uniq_kmers_<group>_n / _frac_half / _frac_full for the groups BUSCO single (baseline), BUSCO duplicated, OAF loci,
oncA-like loci, random windows (all / on sequences < 1 Mb / >= 1 Mb), and hist_rows (0.05-bin histograms of g, 0-2).
**r2_thyd_kmer_copy_number_loci.tsv**: exactly the columns of r2_xsp_kmer_copy_number_loci.tsv (see
README_r2_xspecies_copy_number.md); target classes OAF_member, oncA_like (span), mito, rDNA.
**r2_thyd_family_dosage.tsv**: the columns of r2_xsp_family_dosage.tsv (without tsol_reference_dosage) plus
n_loci_half_depth and read_based_locus_equivalents (sum of per-locus estimates).
**r2_thyd_haplotig_verdict.tsv**: criterion, value, threshold, met (QC, H1-H4, depth classes per group, 25-mer
half/full fractions, VERDICT, consequence for the paper).

Work files: `data/reads_xspecies/tmul_reconcile/` (probe2/, region_reads.genome.paf.gz, unit_reads.genome.paf.gz,
genome_scan.json, baited_vs_genome.secondary.paf.gz, windows.fa, windows_vs_genome.paf, spacer_end_reads.tsv,
unit_segments.tsv, unit_profile_bins.tsv, unit_clip_profile.tsv, main_summary.json, arch_*.fa);
`data/reads_xspecies/thyd/` (compleasm/out, selfalign/thyd.self.asm10.paf.gz, kmer/). Logs: `data/reads_xspecies/logs/`
(76_probe2.log, 76_main.log, 77_thyd.log, 77_compleasm.log, 77_selfalign.log, 78_sra_check.log, 78_SRR13396652*.log).
