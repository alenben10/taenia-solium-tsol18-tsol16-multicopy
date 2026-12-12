# Round-1 revision, work package A3: tip loci (R1-13), array synteny (R1-18), de-replicated tree matrix (R1-16)

Agent A3. Written for the lead, who integrates into `results/antigen_family/SUMMARY.md` and the module README.
Nothing in SUMMARY.md, README.md, scripts 01-39 or the round-0 result files was changed.
**All numbers below are on the FROZEN round-1 membership** (A1, `docs/r1_membership.md`, `r1_family_rule.tsv`):
locus classes from `results/antigen_family/locus_membership_r1.tsv`, gene classes from `family_union_genes.tsv`,
unit classes from `data/antigen_family/r1/classify/`, and ONE named-type rule: A1's `named_type_call`
(`oaf_unit_named_types.tsv` and the member/locus tables; phmmer >= 82 bits to a cDNA prototype unit with a 10-bit
margin; `45W_d1/_d2` and `Tso31_d1/_d2` merged into 45W / Tso31 in my tables; `divergent_unnamed` = "OAF_divergent").
The round-0 >= 100-bit prototype label is carried only as a comparison column (`*_r0*`).

## 1. Environment, versions, compute

* env `adhesome` (python run as `python3 -I`): pandas 3.1.2, biopython 1.88, matplotlib 3.11.2; miniprot 0.18-r281;
  HMMER 3.4 (hmmsearch, esl-translate); BLAST+; seqkit; MAFFT 7.526; FAMSA 2.4.1; trimAl 1.5.rev1; IQ-TREE 3.1.4.
* **MUSCLE 5.3** was installed for this work into env `adhesome-antigen` only:
  `conda install -n adhesome-antigen -c bioconda --freeze-installed "muscle=5.*"` (dry run first: the only change
  was the new package `bioconda/linux-64::muscle-5.3-h9948957_3`); called by path
  `$(conda info --base)/envs/adhesome-antigen/bin/muscle` (env `adhesome` has only MUSCLE 3.8.1551).
* minimap2 2.28 of env `adhesome-antigen` (read-only) for the DNA-alignment diagnostic only.
* Robinson-Foulds / bipartitions implemented with Bio.Phylo (no package installed for this).
* Every compute command: `nice -n 10`; thread budget 1 (phase 1), 2 then 3 (phase 2) threads in total, enforced
  by `43_run_tree_matrix.sh` (counts running iqtree3 and muscle processes). Where a short job had to run beside a
  full budget, one IQ-TREE run was suspended (`kill -STOP` / `kill -CONT`); IQ-TREE wall-clock may include such
  pauses - use `iqtree_cpu_s`.
* Disk: `data/antigen_family/synteny/` ~25 MB, `data/antigen_family/phylogeny_r1/` < 200 MB.

## 2. Scripts (workflow/10_antigen_family/) and exact re-run order (repository root)

| script | purpose | main outputs |
|---|---|---|
| `49_r1_lib.py` | shared helpers: assemblies, GFF gene parser (cache `data/antigen_family/synteny/annotation_genes/`), `loci_table()` (all_loci + FROZEN class + named type), clustering, identity | - |
| `41_tip_loci.py` | R1-13: round-0 tips -> genes/loci; 18K/16K copies; OAF genes/loci by named type | `phylogeny_tip_loci.tsv`, `type18_type16_*.tsv`, `oaf_named_type_counts_by_species.tsv` |
| `42_synteny.py` | arrays, anchors, projections, synteny groups | `synteny_{arrays,anchors,groups,type_positions}.tsv` + working tables |
| `44_outgroup_intervals.py` | H. microstoma / M. corti and cross-genus syntenic intervals and their contents | `synteny_outgroup_intervals.tsv`, `data/.../synteny/interval_contents.tsv` |
| `46_outgroup_fn3_gene_check.py` | where named outgroup FnIII genes lie relative to the synteny groups | `synteny_outgroup_fn3_genes.tsv` |
| `fig_synteny.py` | figure G | `figG_array_synteny.{pdf,png}`, `figG_array_synteny_data.tsv` |
| `45_phylogeny_r1_units_current.py` | phase-1 test unit set (round-0 membership) - superseded by 47, kept for the record | `data/.../phylogeny_r1/input_current/` |
| `47_phylogeny_r1_units_final.py` | FINAL unit set + metadata + reference clades | `data/.../phylogeny_r1/input_final/{units.faa,units_meta.tsv,reference_clades.tsv,excluded_units.tsv}` |
| `40_phylogeny_r1.py` | de-replication, alignments, IQ-TREE (serial), summary, promotion | `phylogeny_r1_*` |
| `43_run_tree_matrix.sh` | the IQ-TREE jobs of the matrix in parallel under a thread budget (same command lines as 40) | `data/.../phylogeny_r1/final/iqtree/` |
| `fig_tree_r1.py` | tree figure | `phylogeny_r1_tree_figure.{pdf,png}` + data |

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
W=workflow/10_antigen_family
# --- synteny / copies (frozen classes) ~4 min, 1 thread
nice -n 10 python3 -I $W/41_tip_loci.py
nice -n 10 python3 -I $W/42_synteny.py --threads 1
nice -n 10 python3 -I $W/44_outgroup_intervals.py
nice -n 10 python3 -I $W/46_outgroup_fn3_gene_check.py
nice -n 10 python3 -I $W/fig_synteny.py
# --- tree matrix
I=data/antigen_family/phylogeny_r1/input_final; D=data/antigen_family/phylogeny_r1/final
nice -n 10 python3 -I $W/47_phylogeny_r1_units_final.py
ARGS="--units $I/units.faa --meta $I/units_meta.tsv --ref-clades $I/reference_clades.tsv --outdir $D \
      --aligners mafft,muscle,famsa --trims gappyout,gt50 --mixture-on '' --threads 1 --status final_round1"
nice -n 10 python3 -I $W/40_phylogeny_r1.py $ARGS --stage derep
nice -n 10 python3 -I $W/40_phylogeny_r1.py $ARGS --stage align
$W/43_run_tree_matrix.sh $D 3 mafft_gappyout.mfp mafft_gt50.mfp famsa_gappyout.mfp mafft_gappyout.pmsf_C20 \
      famsa_gt50.mfp muscle_gappyout.mfp muscle_gt50.mfp
nice -n 10 python3 -I $W/40_phylogeny_r1.py $ARGS --stage summary --promote
nice -n 10 python3 -I $W/fig_tree_r1.py $D mafft_gappyout.mfp
```
(the matrix was in fact started as: mafft_gappyout.mfp by hand with the identical command line, then the scheduler
with the remaining six jobs; `iqtree/matrix.log` lists every command, exit code and wall-clock.)

## 3. R1-13: tip loci and 18K/16K copies (`41_tip_loci.py`)

18K / 16K locus = all_loci locus whose FROZEN class is OAF (or OAF_oncA_mixed) and whose `named_type_call` is 18K /
16K. Same array = same contig, gap <= 50 kb. Genomic identity: blastn (megablast, `-dust no`, plus strand, best
HSP) of the gene body and of gene +/- 2.5 kb (oriented to the gene); 'wide' = longest HSP of the +/- 20 kb windows
(either strand) containing the whole gene body (extent of identity). Array structure: N-runs (>= 10 N) in
array +/- 10 kb and longest inverted / direct non-self blastn hit (E <= 1e-50) of the region against itself.

Outputs (results/antigen_family/):
* `phylogeny_tip_loci.tsv` (348 rows = round-0 tips): tip, n_units (incl. collapsed exact duplicates), n_genes_or_loci,
  species, source_kinds, unit_ids, gene_or_locus_ids, coordinates (`tag:contig:start-end:strand`), n_contigs,
  tandem_within_50kb, span_bp, overlapping_genome_loci, locus_classes (FROZEN class), locus_named_types,
  tsol_isolate_orthogroups, r0_reference_clades.
* `type18_type16_copies_by_species.tsv` (assembly x type): n_annotated_genes_final (OAF genes with that named_type_call),
  n_genes_in_r0_tree_clade, n_genome_loci, n_genome_loci_r0_rule (round-0 >= 100-bit rule, comparison),
  n_genome_loci_complete (round-0 completeness; NA for loci new in round 1), n_genome_loci_contig_edge, n_contigs,
  n_arrays_50kb, largest_array_n_loci, n_loci_with_existing_model, protein / genomic(+-2.5 kb) identity min/max
  between copies, contig_lengths, loci.
* `type18_type16_copies_detail.tsv` (one row per locus): array_index, contig, contig_len, start, end, strand,
  distances to both contig ends, contig_edge, completeness, n_exons, protein_length, best_core_seed, best_core_bits,
  final_class, named_type_call, nearest_named_type_bits, architecture, round0_subfamily, existing_model,
  nearest_same_type_copy_bp, tsol_isolate_orthogroup.
* `type18_type16_copy_pairs.tsv`: every same-assembly pair (distance, strand, protein identity, gene-body and
  gene+flank identity/aligned fraction, wide-HSP identity/length/extent).
* `type18_type16_array_structure.tsv`: arrays with >= 2 copies (strands, spacing, N-gap runs, longest
  inverted/direct self-hits).
* `oaf_named_type_counts_by_species.tsv`: per assembly genes_<type> (annotated proteome, NA without one) and
  loci_<type> for 18K, 16K, 45W, Tso31, EG95, oncB, OAF_divergent; loci_class_{OAF, OAF_oncA_mixed, oncA_like, noFnIII}.

## 4. R1-18: array synteny (`42_synteny.py`, `44_*`, `46_*`, `fig_synteny.py`)

Parameters (options of 42): loci = FROZEN classes OAF, OAF_oncA_mixed, oncA_like, family_associated_noFnIII
(generic_FnIII, FnIII_ambiguous, none excluded); an array needs >= 1 OAF / mixed / oncA-like locus; `--gap 50000`;
`--nflank 10` anchors per side (+ anchors inside the array); anchor orthogroups (OrthoFinder Results_ultrasens)
`--anchor-max-copies 2` in each of tsol_wbps, tsag, tasi, tmul, htae, egra, emul, hmic, mcor and present in
`--anchor-min-species 4` (4,931 orthogroups) - a strict single-copy rule (2,929 orthogroups) leaves the gene-poor,
paralogue-rich family regions without anchors; family genes (annotated genes overlapping ANY all_loci locus, and
every gene of family_union_genes / proteome tables) are never anchors; `--k 3` shared anchors for a synteny edge.
* Anchor location: GFF3 + OrthoFinder ('annotation'); tsol_mex GenBank genes -> validated WBPS gene -> orthogroup
  ('annotation_crosswalk'); all four T. solium assemblies also by miniprot (`-t 1 -p 0.5 -N 3`; one protein per
  anchor orthogroup from T. multiceps / T. saginata / T. asiatica; hit kept at query coverage >= 0.4 and nt identity
  >= 0.5, best per 1-kb cluster, not overlapping a family locus, only where no annotated gene of that orthogroup is
  present) against every T. solium contig carrying an array ('miniprot').
* Projection of array A into assembly Y: A's anchors in Y, largest same-contig cluster (gap <= 1 Mb); 'bracketed'
  (anchors of both sides; interval between innermost left and right anchors); 'one_sided' (direction from the two
  innermost anchors: innermost anchor + its distance to the array + array length, +/- 25 kb);
  '_single_anchor' (+/- 100 kb), '_beyond_contig_end', '_below_k'.
* Synteny groups: arrays placed on T. multiceps coordinates (tmul arrays: own position; others: projection with
  >= 3 anchors and interval <= 1.5 Mb, else inherited via T. solium isolate orthogroup or >= 3 shared anchors with a
  placed array); groups = overlapping placed intervals on one tmul chromosome (tolerance 50 kb) `SGnnn`; unplaced
  arrays `Unnn`. Evidence per group x assembly: reference / strong (>= 5 shared anchors with the tmul array) /
  moderate (3-4) / projection_only / inherited / unplaced, overridden by **block_edge_only** when every array of that
  assembly in the group has no anchor inside it and its nearest (rank-1) anchor on every side that has anchors is
  > 1 Mb away (`BLOCK_EDGE` = 1,000,000 bp in 42): the shared anchors then only flank an anchor-free block containing
  the arrays, i.e. block-edge co-linearity, not positional orthology of the arrays. The distance is reported as
  `min_distance_array_to_nearest_anchor_bp`. Order concordance = fraction of concordant anchor pairs.
  All ties (miniprot hit de-duplication, cluster choice among equal-size anchor clusters, best partner) are broken on
  explicit sort keys; two runs with different PYTHONHASHSEED give byte-identical tables (the raw miniprot PAF can
  differ in order between runs).
* DNA-alignment placement (minimap2 asm20, array +/- 100 kb, all loci masked) is computed but NOT used (agreed with
  the anchors on the tmul chromosome for 5 of 21 arrays; see `placement_crossvalidation.tsv`).
* 44: interval of a synteny group in hmic / mcor = projection of its tmul arrays (else other arrays) with most
  anchors; contents = annotated genes (Pfam, DeepSig SP, CDS exons), all_loci loci of every class, genome-wide
  six-frame ORF hits (05_genome_search), a new interval-restricted six-frame search (`esl-translate -W -l 20` |
  `hmmsearch --cpu 0 -Z 1000000 --domZ 1000000 -E 1000 --domE 1000`, OAF_all.hmm + Pfam fn3); candidate = annotated
  gene <= 300 aa, signal peptide, <= 4 CDS exons, FnIII-like signal (Pfam fn3 or overlapping hit >= 10 bits).
  The same listing is made for the cross-genus intervals of every array with a named type / round-0 clade locus.
* 46: for named genes (default: 7 M. corti MCU genes + H. microstoma genes with FnIII signal in an interval) the
  10+10 nearest low-copy anchors are projected into T. multiceps and E. granulosus (reverse projection).

Output schemas (results/antigen_family/):
* `synteny_arrays.tsv`: array_id (`tag:Annn`), tag, species, contig, contig_len, start, end, n_loci,
  n_class_{OAF, OAF_oncA_mixed, oncA_like, noFnIII}, n_<type> (18K, 16K, 45W, Tso31, EG95, oncB, OAF_divergent,
  oncA_like, noFnIII), r0_tree_clades, dist_to_contig_start/end, member_loci, member_types, member_architectures,
  n_anchors(_left/_right), ref_contig/start/end (placement on tmul), placement, placement_detail, synteny_group,
  synteny_group_types, synteny_group_ref_interval.
* `synteny_anchors.tsv`: array_id, tag, side, rank, raw_gene_rank, gene (`mp:` = miniprot), orthogroup, contig,
  start, end, strand, distance_to_array, how_located, og_max_copies_9sp.
* `synteny_groups.tsv` (group x assembly): group_types, ref_interval, n_assemblies_in_group, array_ids, n_arrays,
  n_loci, types, placement, max_shared_anchors_with_ref_array, best_ref_partner, order_concordance, orientation,
  evidence_strength, min_distance_array_to_nearest_anchor_bp, n_anchors_total, span, genera_with_OAF,
  genera_with_oncA_like.
* `synteny_type_positions.tsv`: named_type (18K, 16K, 45W, Tso31, EG95, oncB, oncA_like, noFnIII, OAF_oncA_mixed and
  round-0 tree clades `r0clade:*`) x assembly: n_loci (in arrays), synteny_groups, placements, arrays, loci.
* `synteny_outgroup_intervals.tsv`: query (group or array), query_kind, query_types, source_arrays, target,
  interval_status, interval, interval_len, n_anchors, anchors_left_right, n_genes, genes,
  n_genes_with_signal_peptide, fnIII_domain_genes, n_all_loci_any_class, all_loci, n_genome_orf_hits,
  genome_orf_hits, interval_6frame_best, n_interval_6frame_hits_ge10bits, n_candidates, candidates,
  secreted_small_unknown, verdict.
* `synteny_outgroup_fn3_genes.tsv`: tag, gene, contig, contig_len, start, end, strand, protein_length, n_cds_exons,
  signal_peptide, pfam, tandem_query_genes_50kb, outgroup_intervals_same_contig, n_flank_anchors,
  flank_anchor_sides, tmul_position, tmul_n_anchors, tmul_anchor_sides, tmul_synteny_groups_within_200kb,
  egra_position, egra_n_anchors, egra_arrays_within_200kb.
* `figG_array_synteny.{pdf,png}` + `figG_array_synteny_data.tsv` (panel, row, row_label, row_kind, tag, contig,
  win_start, win_end, flipped, feature, id, start, end, type, x_kb).
Working tables in `data/antigen_family/synteny/`: array_loci, projections, array_pairs, array_edges,
synteny_group_intervals, miniprot_anchor_hits_tsol, dna_alignment_placements, placement_crossvalidation,
named_array_neighbourhoods, named_array_neighbour_pairs, interval_contents (.tsv).

## 5. R1-16: final tree matrix (`47_*`, `40_*`, `43_*`, `fig_tree_r1.py`)

Unit set (47): ingroup = OAF units (unit_class OAF, unit_coverage >= 0.7) of the proteomes of tsag, tasi, tmul,
htae, emul, egra and of the genome loci of the four T. solium assemblies; published named sequences (reference
units: To18, T. pisiformis 18 kDa, To16, To45W d1/d2, EG95, EM95, TSA-18, TSA-9 d1/d2, oncB, TSOL18, TSOL16A,
TSOL16B, TSO45-1A d1/d2, TSO45-4 gene record AF267124, Tso31a d1/d2; 45W-4/-6/-5/7 are not in the reference set); OAF units of
multi-domain proteins included and flagged (`multi_domain_protein:<architecture>` in the tip flags). Truncated units
(coverage < 0.7) excluded and counted (`excluded_units.tsv`). Context: oncA-like units (both subclasses, coverage
>= 0.7) of the same proteomes + T. solium loci, thinned at 60 % identity; 19 generic human FnIII units (12
receptor-type units nearest to oncA: PTPRD, PTPRS, PTPRF, DCC, INSR, IGF1R, ...; COL14A1 Q05707/536-621 = OAF
bottleneck unit; the human unit with the highest OAF score (HGNC:9672); FN1 x2, TNC x1, TTN x2). Named type =
`named_type_call` (published units: their own prototype type).
De-replication (40): T. solium = WBPS units; units of other assemblies attached to the WBPS unit of the same isolate
orthogroup or >= 98 % identical, else kept and flagged `tsol_non_primary_only`; within species and role greedy
clustering at >= 98 % identity over >= 90 % of the shorter unit; oncA-like context thinned at 60 %.
Matrix: MAFFT L-INS-i, MUSCLE 5.3 (`-align`), FAMSA x trimAl -gappyout / -gt 0.5 = 6 alignments; IQ-TREE ModelFinder
`-mset LG,WAG,JTT,Q.pfam -mrate G,R -cmax 5`, `-B 1000 -bnni -alrt 1000 -seed 20261211 -T 1`; site-heterogeneous:
PMSF `-m LG+C20+F+G4 -ft mafft_gappyout.mfp.treefile -B 1000 -bnni -alrt 1000 -T 2` on mafft_gappyout (PMSF
likelihoods are not directly comparable with the ModelFinder run).
Clade rules: reference clade in a run = smallest split side containing all its anchor tips; recovered = no tip of a
type outside the clade's allowed types (and none carrying an excluded tag: d1 vs d2); verdict = stable (recovered
in ALL runs, SH-aLRT >= 80 and UFBoot >= 95 in all) / recovered_in_all_runs_support_below_threshold /
not_recovered_in_k_of_n_runs. Bipartitions: every non-trivial split of any run; stable as above; stable splits with
>= 4 tips listed in `_clade_stability.tsv` (clade_kind bipartition). Flagged tips (multi-domain-protein OAF units):
sister group = smallest split side containing the tip, per run (`_flagged_tip_placement.tsv`).

Outputs (results/antigen_family/, prefix `phylogeny_r1_`):
* `_tips.tsv`: tip_id, representative, role, species, n_species, n_units, n_genes_or_loci, n_assemblies,
  named_types, classes, labels, ref_tags, flags, architectures, nearest_named (call:bits), member_units,
  member_genes_or_loci, status.
* `_runs.tsv`: run, aligner, trim, n_seq, columns, constant_columns, parsimony_informative_columns, gap_fraction,
  align_seconds, model, lnL, lnL_se, free_parameters, params_per_column, tree_length, internal_fraction_pct,
  iq_* site counts, n_seq_failed_composition_chi2, zero_length_terminals(+_fraction), n_splits,
  n_splits_sh80_ufb95, iqtree_wallclock_s, iqtree_cpu_s, tree_wallclock_s.
* `_rf.tsv`: run_a, run_b, rf, nrf (|A xor B| / (|A| + |B|), non-trivial splits), shared_splits.
* `_clade_stability.tsv`: clade_kind, clade, definition, allowed_types, n_anchor_tips, n_runs, n_runs_recovered,
  stable, verdict, min_sh, min_ufb, min_membership_jaccard, per_run.
* `_splits.tsv`: n_tips_smaller_side, n_genes_or_loci_represented, n_runs_present, n_runs, stable, min_sh, min_ufb,
  supports, species, named_types, tips.
* `_flagged_tip_placement.tsv`: tip_id, flags, members, run, sister_n_tips, sister_named_types, sister_species,
  sister_tips, sh, ufb, split_in_n_runs, split_stable.
* `_<run>.treefile`, `_<run>.contree` (UFBoot consensus), `_<aligner>_<trim>.afa`.
* `_tree_figure.{pdf,png}` + `_tree_figure_data.tsv`.
Superseded round-0 files (NOT deleted by A3; the lead moves them): `oaf_fn3.treefile`, `oaf_fn3_tree.iqtree`,
`oaf_fn3_alignment.mafft.fasta`, `oaf_fn3_alignment.trim.fasta`, `tree_supported_clades.tsv`,
`phylogeny_tip_duplicates.tsv`, `phylogeny_tip_metadata.tsv`, `phylogeny_alignment_stats.tsv`,
`figA_fn3_tree.{pdf,png}`, `figA_tree_tips_data.tsv`.

## 6. Results (frozen membership, 2026-12-12)

### 6.1 R1-13
* Round-0 tree: 348 tips = 422 units; 52 tips stood for > 1 gene/locus (41 x2, 10 x3, Tm5G011555 x4).
* 18K loci (named_type_call 18K): T. solium 1 per assembly; T. saginata 1; T. asiatica 2; **T. multiceps 12** (the round-0
  divergent L361 is no longer 18K; the unplaced-contig copy L423 is); H. taeniaeformis 2 partial; Echinococcus 0.
  16K loci: T. solium 1 per assembly; T. saginata 1; T. asiatica 1; T. multiceps 5 (LG6 10.05-10.32 Mb, 97-99.5 %
  protein identity); others 0. Annotated OAF genes with that call: 18K tsol 1, tsag 1, tasi 2, tmul 4; 16K 1/1/1/4.
* T. multiceps To18 structure (unchanged by the new classes): Tm5G011555 alone at LG5 15.44 Mb; 5 direct copies (period
  5,366 bp, >= 99.97 % over >= 20 kb) and 5 inverted copies in LG5:18,229,660-18,260,103, a 30.4-kb segment bounded
  exactly by two 100-N scaffold gaps that is a 99.63 % identical inverted copy of 18,180,142-18,210,544; L423 on the
  unplaced contig tig00000413_pilon (99.5 % to L357 over 17 kb). Identical proteins; 5 of 12 copies annotated.
* T. solium TSOL18 contigs 18,098 / 26,440 / 4,721 / 4,721 bp (gene 1.7-2.4 kb from one end); TSOL16 contigs
  6,665 / 19,585 / 5,830 / 5,887 bp (gene 0.84-0.92 kb from one end in 3 assemblies). Single-locus status cannot be
  inferred from these contigs; TSOL16B is not resolved in any assembly.

### 6.2 R1-18
* 1,102 arrays (tmul 124, tsag 159, tasi 150, htae 199, egra 52, emul 15, T. solium 89-119 per assembly); 239 placed on
  the tmul frame; 149 placed synteny groups, 23 with >= 2 assemblies; 863 unplaced groups (mostly H. taeniaeformis and
  T. solium single-contig arrays and anchor-less T. saginata / T. asiatica scaffolds).
* T. solium: 16 of 403 arrays (18 of 481 loci) placeable. TSOL18, TSOL16, the Tso31/TSO45 array and the round-0
  "EG95-type" loci L064/L076/L077/L122 are not placeable (no non-family gene on their contigs except one 31-67-copy
  gene on the TSOL18 contig).
* Groups with OAF loci in >= 2 genera: 3 (SG001 45W/Tso31 array, Taenia + Hydatigera [weak, 2 anchors];
  SG023 tmul LG1 68.6-69.0 Mb divergent OAF array, Taenia + Echinococcus, 12-14 shared anchors, order concordance 1.0;
  SG129 tmul LG5 14.64-15.52 Mb, Taenia + Echinococcus + Hydatigera). oncA-like in >= 2 genera: 1 (SG118, tmul
  LG5 4.39-4.74 Mb, Taenia + E. granulosus, 16 shared anchors). Both: 0. 22 of 1,102 arrays contain OAF and oncA-like
  loci; 7 of 149 placed groups contain both.
* 45W/Tso31 (SG001, tmul LG1 2.16-2.42 Mb): tmul array (39 loci) = T. saginata Scaffold00073 array (38 loci), 6
  shared anchors, same order; T. solium Mexico single 45W locus 5 shared anchors, WBPS L004 3; T. asiatica and H.
  taeniaeformis only inherited (2 anchors). Echinococcus (chr5 / scaffold_03) and H. microstoma (HMN_02 7.08-7.69 Mb)
  intervals: no locus of any class, no ORF hit.
* 18K: only T. multiceps arrays placeable (SG129 solo copy at 15.44 Mb; SG133 the 10-copy array at 18.18 Mb); TSA-18,
  T. asiatica, TSOL18 and H. taeniaeformis 18K loci have 0 anchors -> positional orthology of the named 18K genes
  is NOT testable.
* 16K: only T. multiceps (SG138-140); Echinococcus intervals (chr8 10.19-10.29 Mb; scaffold_06) empty; H. microstoma
  HMN_06 5.96-6.04 Mb: best 6-frame hit OAFhtB 12.8 bits, no candidate.
* E. granulosus chr9 4.43-4.66 Mb (round 0: O135, O136, O139, O140, L087 "generic FnIII", O134 "weak") are now OAF
  members (OAF_only; named_type_call divergent_unnamed; nearest 18K/16K at 47-63 bits). They form three arrays
  (egra:A046-A048) placed by 13 bracketing anchors in SG129 together with the T. multiceps arrays carrying the solo
  18K copy (Tm5G011555) and the round-0 "EG95-type" Taenia loci (14 shared anchors, concordance 1.0, inverted), plus
  T. saginata / T. asiatica arrays (7-8 anchors).
* E. granulosus EG95 genes: the chr4 EG95 array (egra:A017-A027, 14.0-17.2 Mb) lies in an anchor-free terminal block
  of chr4 from 12.33 Mb to the chromosome end (18.68 Mb; 6.35 Mb, 108 annotated genes, 0 low-copy anchors, 12 family
  arrays / 16 loci: 7 EG95, 9 unnamed OAF). Its only anchors are the left-edge genes at 12.10-12.33 Mb (1.7-4.9 Mb
  from the arrays), which in Taenia lie at tmul LG3 1.59-1.63 Mb, T. saginata Scaffold00048 0.60-0.64 Mb and T.
  asiatica Scaffold00127 (E. multilocularis: scaffold_05 11.5-11.7 Mb, 0.2 Mb from the scaffold end; the EM95 genes
  are on unplaced contigs). The nearest Taenia family loci to these edge anchors are oncA-like (tmul LG3 1.42-1.46
  Mb; T. saginata 0.71-0.77 Mb; T. asiatica), and no Taenia OAF array lies there. This is block-edge co-linearity,
  not positional orthology: the round-0/phase-1 statement "EG95 array <-> Taenia oncA-like loci" is withdrawn. In
  `synteny_groups.tsv` the E. granulosus rows of SG060 (and of SG007, SG009, SG011, SG012, SG058, SG077, all
  E. granulosus arrays whose nearest anchors are 1.0-6.3 Mb away) carry evidence_strength = block_edge_only.
* H. microstoma interval found for 140 of 149 groups (63 bracketed, 77 one-sided; 7 off a contig end, 2 not found).
  M. corti found for 15 (10 bracketed, 5 one-sided); 130 are predicted off a scaffold end (112 with >= 3 anchors + 18
  with < 3), 2 are below k, 2 not found. Candidates: 0. 16 H. microstoma intervals have a six-frame hit >= 10 bits
  (all Pfam fn3 inside large multi-domain genes or <= 22.9 bits). Small secreted genes of unknown function
  (annotated gene in a found H. microstoma synteny-group interval, <= 300 aa, DeepSig signal peptide, <= 4 CDS exons,
  no Pfam domain; column secreted_small_unknown): **20 distinct genes** (31 gene x interval rows, because several
  synteny groups share the same H. microstoma interval; 21 distinct if the cross-genus named-array intervals in
  H. microstoma are added). The best
  "near-candidates" remain HmN_003039290 / HmN_003039320 (418 aa, signal peptide, 6 exons, inverted pair; in the
  interval of the Echinococcus round-0 EG95-type region; Pfam fn3 22.9 bits; OAF HMMs <= 8.3 bits; blastp to
  ECG_08615-08620 <= 19 bits) - not family candidates.
* M. corti MCU_013283/013284 (tandem, 4.8-kb scaffold), MCU_013220 (5.1-kb scaffold), MCU_014664 (771-bp contig):
  0 anchors, untestable; MCU_005639/005641 (tandem, 68.8-kb scaffold) -> E. granulosus chr8 2.76 Mb (3 anchors), no
  family array; MCU_000941 (417 aa, 2 fn3, no SP) -> tmul LG5 14.57-14.65 Mb (3 one-sided anchors), within 200 kb of
  SG129 (weak).

### 6.3 R1-16: final tree matrix
* Unit set: 1,208 units (718 OAF ingroup incl. 20 published units, 471 oncA-like context, 19 generic) -> 518 tips
  (405 ingroup representing 705 genes/loci, 94 oncA-like, 19 generic). Excluded as truncated (coverage < 0.7): 90 OAF
  and 122 oncA-like units. T. solium OAF ingroup: 115 tips (347 units from the 4 assemblies and the T. solium cDNAs),
  27 flagged `tsol_non_primary_only`; including the T. solium oncA-like context: 119 T. solium-only tips / 367 units,
  and the flag on 29 tips (27 ingroup + 2 oncA-like context tips, one of which is a multi-species context cluster).
  `multi_domain_protein` flags in `phylogeny_r1_tips.tsv`: 97 tips = 70 OAF ingroup tips + 27 oncA-like context tips
  (oncA-like units of OAF_plus_oncA... proteins); `phylogeny_r1_flagged_tip_placement.tsv` lists all 97, the summary
  below is for the 70 ingroup tips: `multi_domain_protein` (42 OAF_plus_generic_FnIII, 8 OAF_plus_oncA, 8 OAF_plus_oncA_plus_generic_FnIII, 2 OAF_only_plus_unassigned, 1 OAF_plus_oncA[+generic], 9 tips flagged (also) through the architecture of the overlapping WBPS gene of a T. solium locus).
* Alignments (518 seqs): columns / gap fraction: MAFFT gappyout 101 / 0.084, MAFFT gt50 97 / 0.055, MUSCLE gappyout 96
  / 0.050, MUSCLE gt50 97 / 0.052, FAMSA gappyout 91 / 0.030, FAMSA gt50 97 / 0.046; 0 constant columns in all.
  Alignment time: MAFFT L-INS-i 35 s, MUSCLE 5 -align 40 min, FAMSA < 1 s (1 thread).
* Runs (all JTT+R5 by BIC; 1,041 free parameters = 10.3-11.4 per column; tree length 187-200; zero-length terminals
  48-58 (9-11 %); 9-12 sequences fail the composition chi2 test; CPU 33-44 min per MFP run at 1 thread):
  mafft_gappyout lnL -56,710.3, mafft_gt50 -55,978.7, muscle_gappyout -56,994.7, muscle_gt50 -57,569.1,
  famsa_gappyout -54,431.8, famsa_gt50 -57,366.4; PMSF LG+C20+F+G4 (mafft_gappyout, guide = its MFP tree; 1,053
  parameters) lnL -57,443.1 (BIC 119,746 vs 118,225 for JTT+R5; PMSF likelihood not directly comparable), 97 min CPU
  at 2 threads (77 min wall).
* nRF between runs 0.146-0.278 (median 0.231); closest pair mafft_gappyout MFP vs PMSF (0.146).
* Splits: 932 distinct, 319 in all 7 runs, 152 stable (SH >= 80 and UFB >= 95 in all 7), 56 stable with >= 4 tips.
* Reference clades: 16K stable (7 tips = 13 genes/loci incl. To16, TSOL16A, TSOL16B); round-0 "EG95-type" clade stable
  (26 tips: ECG_08615/08616/08618/08620, EmuJ_000515900/564900, 3 H. taeniaeformis, 13 Taenia incl. T. solium
  L064/L076/L077/L122; min SH 99.5 / UFB 99); round-0 T. solium-only partial clade stable (6 tips); 18K recovered in
  all 7 runs (6 tips = 15 genes/loci: TSOL18, To18, T. pisiformis, TSA-18, T. asiatica, T. multiceps) but one run below
  threshold (FAMSA gappyout SH 93.8 / UFB 92) -> not stable by the rule; oncB recovered in all 7, support below
  threshold (min SH 63.8 / UFB 78); EG95/EM95 vaccine-gene clade recovered in 6/7 (broken in MUSCLE gt50);
  45W/Tso31 two-domain clade recovered in 5/7 (both FAMSA runs nest 2 oncA-M context units of OAF_plus_oncA
  proteins inside), support below threshold (UFB 76-84); d1 subclade 5/7 (UFB 63-77); d2 7/7 but support far below
  (min SH 17.5 / UFB 31); Tso31 subclade 5/7; OAF as a whole monophyletic w.r.t. context in 4/7 runs (not in the two
  FAMSA runs (2 oncA-M units inside) and MUSCLE gt50 (27 context units incl. TTN inside)); oncA N/C and M subclasses
  5/7, not stable.
* Species-restricted stable clades with >= 3 loci: T. solium 6 clades (3-6 tips, 5-15 loci), H. taeniaeformis 2
  (6 and 3 loci), E. granulosus 1 (5 tips, 6 loci), E. multilocularis 1 (3 tips, 5 loci). Not interpreted as expansions
  (no synteny support; the T. solium ones contain partial / multi-assembly loci).
* Multi-domain-protein OAF units: 70 flagged ingroup tips; all 70 fall inside OAF clades in every run (no sister group
  contains a context unit); 34 have a sister split stable in all runs (mostly orthologues of other multi-domain OAF
  units). TsM_000955400 (OAF unit = locus tsol_wbps:O167): sister = TASs00375g10204, TASs00723g11229, Tm5G011556,
  Tm5G011744, TSAs00136g09226 in 5/7 runs (UFB 99-100; not stable). TsM_001066600 (= O170): sister = TASs00937g11650,
  Tm5G011557, TSAs00802g12218, TSAs01121g12599 in all 7 runs (UFB 100, stable). TsM_000495600: its OAF unit
  (TsM_000495600/1-97) has no T. solium genome-locus unit in the set (its locus L042 is the oncA part) and is
  therefore not in the tree; nearest tip O172 (86 % identity).
* Paper sentence set: "Across six alignments (three aligners x two trimming regimes) and a PMSF C20 mixture model,
  the 16-kDa orthogroup, the EG95-type clade (Echinococcus, Hydatigera and Taenia units, including four T. solium
  loci) and a T. solium-restricted clade of partial models are stable (recovered in all runs, SH-aLRT >= 80, UFBoot
  >= 95). The 18-kDa orthogroup and the oncB clade are recovered in every run with lower support; the 45W/Tso31
  two-domain clade and its d1/d2 subclades are not recovered in every run. The backbone (relationships among types,
  and of the OAF to oncA-like and generic FnIII units) is unresolved. We make no statement on the order or timing of
  duplications or on independent expansions beyond these stable clades."
