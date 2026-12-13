# Round 2, sub-team B1-dosage: family dosage on the final loci, p-values out, mapping-free copy number, whole-read k-mer spectra, composition of the collapsed sequence

Referee points: S1-18 (dosage re-joined to the final loci), S3-14 (no p-, q- or z-values in the module), S1-03 (a)
targeted k-mers per locus, (b, c) whole-read 21-mer spectra and read-versus-assembly spectrum, S3-20 (k-mer genome size;
superseded by S1-03 in the triage), S1-07 (published genome sizes, composition of the collapsed sequence). Binding
wording: `reviews/round2/triage/orchestrator_rulings.md` and the rows of these ids in `triage_final.tsv`.
Results, number first: `results/read_based/r2_dosage_kmer_headlines.md`.

This sub-team's job was interrupted at 17:53 on 2026-12-12 by a restart of the host application, which killed every
process it had started. Everything below was re-checked or redone after the restart; what was redone and why is listed
in the headlines note, section "Redone because of the restart".

## Membership
Read ONLY through `workflow/lib/family_membership.py` (freeze `freeze1`; the loader verifies
`config/frozen/SHA256SUMS`, sha256 of `family_loci_membership.tsv` = `59bfabf3...e5fe692`). T. solium WBPS
(`tsol_wbps`): 88 OAF loci (architectures OAF_only 81, OAF_plus_generic_FnIII 6, OAF_only_plus_unassigned 1; 71 miniprot
+ 17 ORF-only) and 38 oncA-like loci (architecture oncA_only). Checked: identical (locus ids, contig, start, end) to
`results/antigen_family/locus_membership_r1.tsv` rows `tag == tsol_wbps`, `family_class` OAF_member (88) / oncA_like (38).
Five loci lie in the three genes that carry both OAF and oncA-like units (gene-level `mixed` of the freeze: L042, L053,
L097 oncA-like; L096, O172 OAF); they get their own class. The read module's round-0 `targets.tsv` holds 71 "OAF loci":
66 of them are among the 88 (identical CDS unions), 5 are no longer OAF members, 22 of the 88 had no depth value before.

## Resources, versions, seeds
* Conda env `adhesome-reads` (resolved by `_env.sh` / `_env.py`; override `ADHESOME_READS_BIN`): jellyfish 2.3.1,
  GenomeScope 2.0 (bioconda genomescope2 2.0.1; R 4.4.3 Rscript of the env must be on PATH, 58 sets it), sra-tools 3.4.1
  (fastq-dump), BLAST+ 2.17.0, Python 3.11 with numpy 2.4.6, pandas 3.1.2, scipy 1.17.1, statsmodels 0.15.0,
  pysam 0.24.1. bubblewrap 0.9.0 (OS) for the read-only re-run of 56. systemd 255 (user manager) for detached jobs.
  Nothing was installed.
* Everything under `nice -n 10`; at most two CPU-bound processes at a time (jellyfish `-t 1` + one read producer, or
  one Python job). The detached job runs with `Nice=10`; while an interactive Python job of this sub-team ran beside a
  21-mer count the unit was frozen (`systemctl --user freeze/thaw adhesome-reads-k21`).
* RAM: every job that may exceed 8 GB RSS (21-mer counts and queries of the read hashes) runs under
  `flock data/reads/ram_token.lock` (one such job in the whole team). Bloom counter of SRR646564 `-s 6G` = 12.0 GB
  (measured), count hash `-s 2G -c 7` = 7.2 GB (`jellyfish mem`), so peak RSS <= ~20 GB; measured peak RSS of every
  jellyfish call is in `data/reads/r2_kmer/<RUN>.k21.rss.tsv` (`/usr/bin/time -v`).
* Seeds: 55 per-locus nulls 20261213 + library index (as before); 55 class dosage: one generator per (library, class),
  `default_rng([20261213, library index, crc32(class name), 1|2])`, draw cache emptied per class, so a class value does
  not depend on which other classes are computed; 55 cluster bootstrap 20261214; 57 random windows 20261212 (as 70);
  72's dosage null 20261212; 12's nulls 20261211 / 20261212 (unchanged).

## Commands in run order (repository root)
```bash
PY="${ADHESOME_READS_BIN:-$(conda info --base)/envs/adhesome-reads/bin}/python"
# 0. (already done) round-1 scripts 12, 13, 16, 32, 33 have run; 16_cross_library.py still writes the round-0
#    family_dosage.tsv, so 55 must run AFTER 16 (55 owns family_dosage.tsv now).
# 1. dosage on the final loci (S1-18): per-library depth ratios + nulls + class dosage (~45 s), tables (~3 s)
nice -n 10 $PY -I -B workflow/12_reads/55_dosage_final_loci.py compute
nice -n 10 $PY -I -B workflow/12_reads/55_dosage_final_loci.py summary
# 2. p-values out (S3-14)
nice -n 10 $PY -I -B workflow/12_reads/56_remove_pvalues.py apply     # tables from the superseded_round1/ copies (s)
nice -n 10 $PY -I -B workflow/12_reads/56_remove_pvalues.py verify    # re-runs 12,13,16,32,33,16_/37_headline in a
                                                                      # read-only bwrap sandbox, compares (~15 min)
nice -n 10 $PY -I -B workflow/12_reads/56_remove_pvalues.py scan      # pattern scan -> log (s)
# 3. targeted 25-mers on every final locus (S1-03 a)
nice -n 10 $PY -I -B workflow/12_reads/57_tsol_kmer_loci.py prepare   # targets, k-mers, assembly counts (~40 s)
nice -n 10 $PY -I -B workflow/12_reads/57_tsol_kmer_loci.py count     # 3 Illumina libraries (6.5-14 min each)
nice -n 10 $PY -I -B workflow/12_reads/57_tsol_kmer_loci.py count_extra --runs SRR646564 SRR650708   # see below
nice -n 10 $PY -I -B workflow/12_reads/57_tsol_kmer_loci.py analyse   # (~25 s)
nice -n 10 $PY -I -B workflow/12_reads/55_dosage_final_loci.py summary  # adds the k-mer estimate beside the depth tier
# 4. whole-read 21-mer spectra (S1-03 b, c; S3-20): detached, resumable (hours; see next section)
systemd-run --user --unit=adhesome-reads-k21 --working-directory="$PWD" -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 \
  -p StandardOutput=append:"$PWD/data/reads/r2_kmer/logs/58_all.log" \
  -p StandardError=append:"$PWD/data/reads/r2_kmer/logs/58_all.log" -- bash workflow/12_reads/58_kmer_spectra.sh all
nice -n 10 $PY -I -B workflow/12_reads/58_kmer_spectra_summary.py      # after data/reads/r2_kmer/stages/all.done
# 5. composition of the collapsed sequence (S1-07)
nice -n 10 $PY -I -B workflow/12_reads/59_collapsed_composition.py     # (~5 s)
```
The `.sra` of the full SRR646564 run was fetched by the first version of 58 (`fetch`, 17:14-17:22: SRA Data Locator
sdl/2 -> AWS ODP object, size 14,417,888,287 bytes, md5 bd466caf510aafc50f61be7409b1ceec, `vdb-validate` consistent;
record `data/reads/sra/SRR646564/SRR646564.r2.verified`, locator JSON `data/reads/r2_kmer/meta/sdl_SRR646564_s3.r2.json`).
The rewritten 58 does not download; it re-verifies size and md5 (stage `verify_sra`) before streaming. To repeat from
nothing: download with the same locator call as `02_download.sh` into `data/reads/sra/SRR646564/`.

`count_extra` (57): the oncA-like CDS targets (from `data/antigen_family/loci/all_loci.tsv`, the frozen table has no
model for oncA-like loci) and the O186 span were added to `targets.fa` (-> `targets_v1.fa` kept) after SRR646564 and
SRR650708 had been counted; SRR524725 was counted with the full list. The 1,493 added 25-mers (1,461 CDS exon-junction
k-mers, absent from the assembly, and 33 k-mers of the O186 span, present in it; one k-mer is in both sets) are counted in the same reads and appended
(exact: disjoint k-mer sets; a k-mer's count does not depend on the list). Atomic and resumable: `.tmp` + rename,
`<RUN>.counts_v1.gz` keeps the first dump, `<RUN>.counts_extra.done`; the extra pass must stream exactly the reads and
bases of the first pass (checked: 58,624,180 / 5,825,373,695 and 55,795,788 / 5,105,737,043).

## The detached, resumable 21-mer job (58_kmer_spectra.sh)
Started with the `systemd-run` line above (unit names of this sub-team start with `adhesome-reads-`; the production
`adhesome-search` unit and `data/search/`, `data/loci/` are never touched). Poll:
`systemctl --user is-active adhesome-reads-k21; ls data/reads/r2_kmer/stages/; tail data/reads/r2_kmer/logs/58_all.log`.
Every stage writes `<file>.tmp`, verifies, renames and writes `data/reads/r2_kmer/stages/<stage>.done`; `all` skips
finished stages. Resume after any interruption = the same `systemd-run` line (an unfinished stage restarts from its
beginning, its `.tmp` files are removed). Stages, in order:

| stage | what | verification before `.done` |
|---|---|---|
| `asm_count` | `jellyfish count -m 21 -C` of the WBPS19 assembly only (11,237 sequences; NC_004022.1 of the mapping reference left out so mito k-mers are not doubled) | histogram sums = `Distinct` / `Total` of `jellyfish stats` |
| `asm_dump` | all distinct assembly 21-mers: `asm.k21.kmers.txt` + `asm.k21.acount.txt` (same order) | line count = `Distinct` (116,174,933) |
| `ctl_sets` | distinct 21-mers of the controls: mito (NC_004022.1 + 3 WBPS mito contigs), rDNA (`rdna_units.tsv`: rDNA-class contigs whole + rRNA-annotated intervals of the rRNA-like contigs), PhiX174 (NC_001422.1) | - |
| `k25_extra` | 57 `count_extra` (above) | stream identical to first pass |
| `verify_sra` | size + md5 of the `.sra` | equal to the locator record |
| `count_<RUN>` | under the RAM token: pass 1 `jellyfish bc -m 21 -C -f 0.01 -s {3G,6G,2G}`, pass 2 `jellyfish count -m 21 -C -c 7 -s 2G --disk --bc` (k-mers seen >= 2 times counted exactly; singletons not stored: bin 1 incomplete, never used). Reads streamed through a FIFO, never written: SRR524725 all trimmed reads (`_1`, `_2`, `_unpaired`); SRR646564 the FULL run `fastq-dump -Z --split-spot --skip-technical` from the `.sra` (raw, untrimmed); SRR650708 the 30 M-pair trimmed subsample | both passes stream identical lines/characters; SRR646564: `fastq-dump` reports 128,919,879 spots read and written in both passes; trimmed runs: reads = 57's stream count (= fastp paired output + orphans) |
| `histo_<RUN>` | `jellyfish stats`, `histo -h <Max_count>` (a fixed ceiling of 10^6 lumped the highest-count k-mers into one bin) | histogram sums = `Distinct` / `Total` |
| `delete_sra` | delete `SRR646564.sra` (logged in `data/reads/logs/deleted_files.tsv`) | only after `count`/`histo` of SRR646564 passed |
| `query_<RUN>` | under the RAM token: read count of every distinct assembly 21-mer and of every control 21-mer (`jellyfish query -i`, same order) | line count = 116,174,933 |
| `gs_<RUN>` | GenomeScope2 `-k 21 -p 1` and `-p 2` on the histogram from multiplicity 2 -> `genomescope/<RUN>_p{1,2}/` (exit status kept; a failed fit is a result) | - |
| `cleanup_<RUN>` | delete `<RUN>.k21.jf` (logged) | after query and GenomeScope |

`asm.k21.jf` was deleted by hand after `asm_dump` (logged); to rebuild the assembly files remove
`stages/asm_count.done` and `stages/asm_dump.done`. Wall times of this run (jellyfish `-t 1`, ~6-11 MB/s of FASTQ text):
SRR524725 31 + 57 min, SRR646564 118 + 209 min (75 GB of FASTQ text per pass), SRR650708 17 + 32 min; queries 2 min,
GenomeScope seconds. The job waited 2 h 20 min for the team RAM token (another agent's compleasm and 25-mer count),
and was relaunched twice through the same command after two bugs found on the way (an unbound-variable error in
`_count_locked` before anything was counted; the histogram mass check failing because `histo -h 1000000` lumped the
k-mers above 10^6 - ceiling now `Max_count`); finished stages were skipped each time.

## 55_dosage_final_loci.py - estimator (identical to round 1) and what is new
* Targets of the final loci: `gene_span` = frozen locus start-end; `CDS_union` = frozen `model_exons` merged (OAF
  loci; ORF for ORF-only loci), for oncA-like loci the exons of the same locus id in `data/antigen_family/loci/all_loci.tsv`.
  GC, repeat fraction (WBPS soft-mask), mean mappability k74/k100 from the module arrays, rounded as `targets.tsv`.
* Per library (six with depth; ranges use the five interpretable libraries and, separately, the three Illumina
  libraries; SRR644531 is listed but never in a range): baseline (median BUSCO odb10 CDS depth) and LOWESS GC curves
  refitted by the code of `12_copy_number.py` on the same inputs. Checks (printed and in the tables): baselines equal
  `sample_baselines.tsv` to <= 4.5e-5 (its 4-decimal rounding); GC-corrected ratios of the 66 shared loci equal
  round 1 to <= 5e-5 in every library (`r2_family_loci_depth.tsv` columns `round1_norm_all_gc`,
  `round1_same_blocks`; per-locus five-library median vs `copy_number_cross_library.tsv`: column
  `abs_diff_median_5_vs_round1`).
* Matched null per locus and library: `12_copy_number.Sampler` (300 single-copy units of the target's length, GC
  +-0.03..0.10).
* Multi-mapping groups recomputed on the 126 final spans with the round-1 rule (blastn -task blastn -dust no,
  e <= 1e-5; link = HSP >= 90 % over >= 70 bp: `r2mmg90_NN`; >= 95 % / >= 100 bp: `r2mmg95_NN`): 14 groups, 40 loci.
* Locus-level tier `depth_tier` (first matching): "ge1.5x in all five interpretable libraries"; "ge1.5x in all three
  Illumina libraries (not all five)"; "single copy (inside the matched null) in all five"; "discordant between
  libraries" (non-overlapping per-library calibrated intervals AND log2(max/min) > q99 |d| of the Peru-pair technical
  model, `library_reproducibility.tsv`); "below 0.5x in at least one library"; "intermediate".
* NEW per-library tier `tier_<RUN>` (every library with depth; first matching): ">= 2.5x"; "1.5-2.5x"; "above the matched
  single-copy null, < 1.5x"; "single copy (inside the matched null)"; "< 0.5x"; "below the matched null, >= 0.5x"; or
  "not assessable: <reasons>".
* Not-assessable rules (fixed before the values were seen): CDS union < 100 bp; mean mappability < 0.10 for the
  library's read length (no unique sequence); member of an r2 multi-mapping group (only the group sum is identifiable:
  the reason carries the GROUP's union-CDS dosage in that library, `group_tier` its range); matched null < 20 units;
  NEW at the resume (before any value was looked at): contig edge = > 50 % of the target's bases within 100 bp of a
  contig end (`frac_bp_within_100bp_of_contig_end`). Such loci keep their own ratios and `depth_tier_if_assessed`.
* Dosage of a class (`family_dosage.tsv`, `r2_family_dosage_classes.tsv`): all-alignment depth over the UNION of the
  members' CDS / (baseline x GC-expected length), divided by the median of 1000 draws in which every member is replaced
  by a length- and GC-matched single-copy BUSCO CDS unit = `dosage_ratio_calibrated` = `sequence_dosage_rel_assembly`
  ("the sequence dosage of the class is about x times the assembled value"; NOT a gene number). Classes: all 88 OAF;
  OAF_only architecture (81); mixed architecture (7 = OAF_plus_generic_FnIII 6 + OAF_only_plus_unassigned 1);
  OAF_plus_generic_FnIII (6); loci in OAF + oncA-like (mixed) genes (5); 38 oncA-like; named core; complete models;
  miniprot-modelled; ORF-only fragments; the 66 loci shared with round 0; the 22 round-1 additions; each multi-mapping
  group; and the comparison classes on the same estimator: all WBPS genes and genes of orthogroups with >= 10 T. solium
  members, both without the 57 family genes. Each class three times: all loci; without loci whose CDS is >= 50 %
  repeat-annotated (`|excl_repeat_ge0.5`); without every locus with any repeat-annotated base in its CDS
  (`|excl_any_repeat`). `gene_equivalents` = dosage x CDS bp / 513 bp (median CDS of the 15 complete OAF models of
  round 1; kept for continuity, and also NOT a gene number).
* Proportions >= 1.5x (`r2_family_dosage_classes.tsv`, measure `proportion_ge1.5x`): per library and for "all three
  Illumina" / "all five interpretable" (>= 1.5x in every library of the set); comparison classes all WBPS genes and
  genes in orthogroups with >= 10 T. solium members (`_nonfamily` = without the 57 family genes; `_incl_family` for
  reference), CDS unions from `data/reads/depth/<RUN>/gene_ratios.tsv.gz` (same estimator). Effect sizes vs the
  `_nonfamily` classes: risk difference and ratio of proportions; interval = 2.5-97.5 % of 2000 cluster-bootstrap
  draws (family loci clustered by contig joined with r2 multi-mapping groups: 57 clusters for 88 OAF loci, 25 for 38
  oncA-like; genes clustered by contig), the two bootstraps independent. A proportion counts every locus with its own
  ratio, including members of multi-mapping groups (class `OAF_assessable_individually` without them). No p-values.

## 56_remove_pvalues.py
`apply` rewrites, from the round-1 copies in `superseded_round1/`, the tables whose p columns were removed without
re-running the generating script (seconds): `gene_ratio_context.tsv` (Fisher / Mann-Whitney -> risk difference and
ratio of proportions vs all genes), `psv_vs_depth.tsv` (Spearman p dropped, rho kept as an effect size),
`variants_family_loci.tsv` + `isolate_genotypes.tsv` + `named_antigen_site_matrix.tsv` (Fisher columns dropped; AF-shift
flag redefined without a test: |dAF| >= 0.25 against both Peru runs, same direction, >= 20 fragments in each of the three
Illumina libraries), `library_offset_checks.tsv` ('p=' strings dropped). `locus_depth_copy_number.tsv` is regenerated by
`12_copy_number.py` itself (see verify) and only checked here: `p_emp_*` (two-sided empirical p, (1 + k) / (1 + n),
doubled) and `z_*` are gone; NEW `null_quantile_all` / `null_quantile_unique` = mid-rank quantile of the ratio in its
300-unit matched null ((#null < ratio + 0.5 x #null == ratio) / n; 0 = below every null unit, 1 = above every one) - a
position, not a test (the first version of 56 had renamed p_emp to `null_tail_fraction_*`, which was still an empirical
p-value under another name; replaced at the resume).
Generating scripts edited (p-value removal only): `12_copy_number.py` (null_quantile instead of p_emp / z),
`13_genomewide_scan.py` (no Fisher / Mann-Whitney; edited by the first agent, reviewed, unchanged since),
`16_cross_library.py` (no Spearman p computed or written), `16_headline_tables.py` (column names), `32_classify_sites.py`
(AF-shift flag without Fisher), `33_summaries.py` (no Spearman p computed or written), `37_headline_tables.py` (heading).
`verify` re-runs 12, 13, 16, 32, 33, 16_headline_tables and 37_headline_tables unchanged inside
`bwrap --ro-bind / /` with only copies of `results/read_based/`, `data/reads/depth/` (the `*.npy` arrays as read-only
symlinks) and `data/reads/variants/family/` writable (`data/reads/r2_kmer/pvalue_rerun/`), and compares every output with
the file on disk (rows `r2_pvalue_rerun_check` of the log). `scan` searches `results/read_based/*.tsv` headers,
`results/read_based/*.md`, `workflow/12_reads/*.md` and `workflow/12_reads/*.py` for p / q / z values and the tests that
produce them; every hit is classified (allowed with a reason, listed for the lead in `SUMMARY.md`, or REMAINING) in
`results/read_based/r2_pvalue_removal_log.tsv`. Kept on purpose: per-site filter statistics inside the genome-wide
variant filter cascade (bcftools INFO/MQBZ, FORMAT/SP), which are not results.

## 57_tsol_kmer_loci.py - estimator = 72_xsp_kmer_copy_number.py (imported, unchanged)
`per_run`, `dosage` and `species_calls` of 72 run on T. solium files (72's `cn.kdir` pointed at
`data/reads/r2_kmer/tsol25/`; nothing in `data/reads_xspecies/` is read or written). Canonical 25-mers; g_k = read count
/ baseline (median read count of assembly-unique BUSCO odb10 CDS 25-mers); estimate = median g over assembly-unique
25-mers (>= 100 and >= 50 % of the target's 25-mers) else median g / assembly count over all 25-mers (read copies per
assembled copy); per-gene null 2.5-97.5 % (`null_lo`, `null_hi`); QC Q1-Q4 of 72 (Q1 for trimmed reads: streamed >=
fastp paired output). Targets: TSOL18 unit body (contig_01408:1-4609), read-defined unit 1-5363, flank 5365-18098;
TSOL16 contig_02541; Tso31 (L012), Tso31-like (L013, L111), TSO45-type (L011, L014, L047, L119, O185, O186 span); every
final OAF and oncA-like locus as span and CDS; mitochondrion, rDNA unit; 500 random 2-kb windows. 454 reads are not
counted (homopolymer indels break 25-mers; shown in round 2 `README_r2_locus.md`). Output columns: the 41 columns of
`r2_xsp_kmer_copy_number_loci.tsv` in the same order (the two tables concatenate), then `architecture`, `mmg90`,
`repeat_frac`, `depth_ratio` (55's ratio of the same target and library; named regions from the depth arrays with the
window GC curve; mito / rDNA raw), `depth_null_lo/hi`, `depth_source`, `log2_kmer_over_depth`,
`combined_null_halfwidth_log2`, `kmer_vs_depth_discordant`, `discordance_likely_reason`.
Discordant rule: |log2(k-mer / depth)| > sqrt(h_k^2 + h_d^2), h = half-width in log2 of each method's 95 % single-copy
null (k-mer: per-gene null of the run; depth: the locus's matched null; for named regions and controls the k-mer null
twice). Listed likely reasons: multi-mapping group; few assembly-unique 25-mers / mostly multi-copy in the assembly;
repeat-annotated; GC-rich target in the GA IIx library; scaffold end.
Family dosage by k-mers (`r2_family_dosage_kmer_all_species.tsv` = all rows of `r2_xsp_family_dosage.tsv` + T. solium
rows): 72's definition (spans of one class merged; length-weighted median of g / c per merged interval; BUSCO-gene null,
10,000 draws), all loci and without loci within 2 kb of a scaffold end, plus two OAF architecture subsets. Note: this
k-mer dosage is over SPANS; the depth dosage of 55 is over the CDS union - the two are not the same quantity.
Differences from the cross-species rows, stated: baseline gene set BUSCO odb10 (the depth module's 678 genes) instead of
compleasm odb12; random windows additionally contain no soft-masked base; reads are the fastp-trimmed reads on disk
(subsamples for the two Peru runs). SRR524725 fails 72's Q4 (GC fold change 1.60 > 1.5) and is therefore not used for
72's species calls; its values are reported.

## 58_kmer_spectra_summary.py
Definitions in its header (fixed before any read spectrum existed): error trough (first local minimum of the 3-point
moving average at multiplicity >= 3), single-copy peak lambda (largest h(c) above the trough, <= 1000), half-coverage
peak (local maximum in [0.35, 0.65] lambda), k-mer mass and genome size G = mass >= trough / lambda (all k-mers; without
mito / rDNA / PhiX k-mers; also <= 100 lambda), pig-read upper bound, mass fractions at 1x / 2x / 3x / >= 4x / >= 10x,
read-vs-assembly classes, mass absent from the assembly. Outputs and columns:
* `r2_kmer_spectrum_histo.tsv`: library, multiplicity, n_distinct, bin_complete (False for multiplicity 1 of the read
  libraries: Bloom pre-pass); the assembly histogram is included as library "assembly WBPS19 ...".
* `r2_kmer_spectrum_summary.tsv` (one row per library): reads / spots / bases streamed, mean read length, jellyfish
  Distinct / Total, peak RSS of both passes, error_trough, peak_lambda, expected lambda from the depth baseline with
  duplicates and from the 25-mer BUSCO baseline (scaled to the reads streamed), local maxima, half_coverage_peak_present,
  h_half_over_h_peak, kmer_mass_ge_trough, frac_total_kmer_mass_below_trough, genome_size_all_Mb,
  genome_size_excl_mito_rdna_phix_Mb, genome_size_excl_ctl_le100x_Mb, mito/rdna/phix distinct k-mers and mass
  (Mb-equivalents), frac_all_pig_reads, pig_coverage_x, pig_upper_bound_Mb_equiv, mass_frac_{1x,2x,3x,ge4x,ge10x} and
  Mb_equiv_*, asm_unique_kmers_frac_{absent,1x,ge1_5x}, mass_absent_from_assembly_{Mb_equiv,frac},
  distinct_absent_from_assembly_ge_half_lambda_Mb, depth_implied_nuclear_Mb_gc and depth_frac_assembly_ge1_5 of the same
  library (collapsed_summary.tsv), published_and_assembly (text), genomescope_p1 / _p2 (one-line summaries).
* `r2_genomescope_fits.tsv` (library x ploidy): exit_status, converged, status, homozygous / heterozygosity / haploid
  length / repeat length / unique length / model fit / error rate (min, max as printed by GenomeScope2), kmercov (+ se),
  d (repetitiveness), residual standard error, haploid_length_Mb_min/max, repeat_fraction_min/max, the summary text.
* `r2_read_vs_assembly_spectrum.tsv` (library x assembly-copy class x read-multiplicity class): n_distinct_kmers,
  n_class, fraction_of_class, Mb_distinct, error_trough, peak_lambda. Work file: `data/reads/r2_kmer/<RUN>.asm_vs_read.2d.tsv`
  (KAT-style 2-D histogram: assembly count capped at 5 x read count).

## 59_collapsed_composition.py
Window ratios of `13_genomewide_scan.py` (1-kb windows, >= 500 ACGT bases, NC_004022.1 excluded; totals reproduce
`collapsed_summary.tsv`: implied size, Mb >= 1.5x and excess identical in all six libraries) assigned base by base to
one exclusive class in a fixed priority (header of the script): mito-like/NUMT, rDNA/rRNA-like, OAF loci, oncA-like
loci, TE-domain (Pfam) genes, genes by orthogroup size (>= 10, 2-9, 1 T. solium member, no orthogroup), WBPS
soft-masked repeat, unannotated; plus non-exclusive rows for all soft-masked bases and for reference contigs flagged
host-like by `05_host_screen.sh refcheck`. Columns: Mb_in_class, frac_of_assembly, Mb_ge1_5, Mb_ge2, Mb_implied_by_depth
(whole class), Mb_implied_by_depth_ge1_5 (its part at >= 1.5x), excess_Mb_ge1_5 (sum of ratio - 1 over bases >= 1.5x),
share_of_assembly_ge1_5 (class share of all sequence at >= 1.5x), frac_of_class_ge1_5, share_of_genome_excess_ge1_5,
implied_over_assembled. No transposon / satellite classification: RepeatMasker / RepeatModeler are not installed and
RepeatModeler2 is excluded by ruling 7. A class smaller than a window (OAF loci, genes) carries the ratio of its
window(s), i.e. includes flanking sequence of the same window.
