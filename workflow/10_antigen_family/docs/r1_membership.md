# Module 10, revision round 1: domain-level membership rule (WP-A)

Referee points: R1-01, R1-02, R1-04, R1-05, R1-39, R2-06 (membership part), R2-20, R2-38, R2-39, R3-06, R3-40.
Scripts 20-27 supersede `04_search_proteomes.py` and `04b_family_members.py` for membership. 04 is still run
(its hmmsearch part builds OAF_all.hmm for 05/06); 04b now writes the round-0 rule only as candidate nomination
(data/antigen_family/search/round0_rule/, guarded family_queries.fa; integration round, see the table at the end).
`06_call_loci.py` is not edited: its loci and
locus proteins are re-classified by 25_*. All parameters live in ONE file: `workflow/10_antigen_family/r1_family_rule.tsv`.
"Round 0" = the pre-revision module (`data/antigen_family/round0_snapshot/`); "final" = this rule. Columns named
`old_*` / `round0_*` refer to round 0.

## Re-run (repository root, env `adhesome`, at most 2 threads)

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# optional: run into another working root (default data/antigen_family/r1 and results/antigen_family)
# export R1_WORKDIR=$PWD/data/antigen_family/r1_clean R1_RESULTS=$PWD/data/antigen_family/r1_clean/results
W=workflow/10_antigen_family
nice -n 10 python3 -I $W/20_build_unit_detectors.py     # detector HMM library
nice -n 10 python3 -I $W/21_unit_catalogue.py           # FnIII-unit catalogue + homology sweep
nice -n 10 python3 -I $W/23_unit_clustering.py          # all-vs-all phmmer, MCL, SL/UPGMA, bottlenecks, t-SNE
nice -n 10 python3 -I $W/24_build_reference_classes.py  # outgroup-free reference components, L_G
nice -n 10 python3 -I $W/25_apply_rule.py               # 15 proteomes + 13-genome loci, sweeps, tables
nice -n 10 python3 -I $W/26_named_cases.py              # named cases, mixed architectures, non-taeniid candidates
nice -n 10 python3 -I $W/27_fig_unit_clustering.py      # figure E
nice -n 10 python3 -I $W/28_locus_tables_r1.py          # named-type labels, family_copy_number / family_loci (r1)  (~1 min)
nice -n 10 python3 -I $W/29_noFnIII_context.py          # R2-06 genomic context of the no-FnIII genes          (~1 min)
nice -n 10 python3 -I -m pytest -q -p no:cacheprovider $W/tests/test_r1_family_rule.py   # 19 tests (~1 min)
```
Wall-clock of a complete run from an empty working root: see "Clean re-run" below. Re-usable classifier (needs 20-24 run once):
```bash
nice -n 10 python3 -I workflow/10_antigen_family/22_classify_units.py --faa <proteins.faa> --tag <tag> --out <prefix> [--species "Genus species"] [--cpu 2]
```
`--tag` selects the species whose reference units are excluded (tags in `SPECIES` of 22_*; for a new species give
`--species`; a species absent from the reference excludes nothing). Outputs `<prefix>.units.tsv`,
`<prefix>.proteins.tsv`, `<prefix>.units.faa`, `<prefix>.work/` (cached searches; delete to force re-run).
Every search writes its output only on success and is re-used only if a sidecar `<out>.inputs_md5` matches the
md5 of its input files (otherwise it is recomputed). Deterministic: t-SNE `random_state=1` (1 thread); MCL
deterministic; every tie (equal bit scores) is broken by stable sorts on explicit keys (MMseqs2 writes hits in a
thread-dependent order, which before this fix changed 12 sweep-unit envelopes between runs).

Tool versions: HMMER 3.4, MMseqs2 20.ae60e (CPU, `--threads 2`), mcl 22-282, MAFFT 7.526 (L-INS-i), miniprot 0.18,
BLAST+ 2.17, samtools 1.21 (env adhesome-antigen), Python 3.11.18, pandas 3.1.2, numpy 2.4.6, scipy 1.17.1,
scikit-learn 1.9.1, matplotlib 3.11.2; Pfam-A 39.0. No package installed.

## Step 1 - FnIII-like unit catalogue (20_, 21_)

* Targets: 15 proteomes + 166 UniProt family-component sequences (`ref_uniprot|ACC|ACC`) + 96 published GenBank
  CDS translations (`ref_genbank|CDS|CDS`).
* Detectors (`r1/detectors/detector_models.tsv`): 55 Pfam-A 39.0 models = every CL0159 (E-set) family whose
  name/description matches `fn3|fn-?iii|fibronectin`, minus Fn3_assoc (linker) and FP-Ig-like (Ig domain); the
  module's OAF_FN3; per-type unit HMMs U_OAF18/16/45W/31/95, U_oncB, U_oncA (OAF_FN3 envelopes >= 10 bits in the
  labelled seeds, MAFFT L-INS-i, hmmbuild). Full-length prototype HMMs are not unit detectors.
* hmmsearch `-Z 250000 --domZ 250000`; domain score >= 15 bits for every detector; envelopes overlapping > 50 % of
  the shorter are one unit (envelope of the best detector, all detectors recorded); units < 40 aa dropped.
  Evidence: `r1/units/detector_threshold_check.tsv` (units overlapping a non-FnIII Pfam-GA domain: 5-8 % below
  15 bits, 0.7 % at 15-20, 0 above 20).
* One homology sweep: MMseqs2 `-s 7.5 --max-seqs 2000 -e 10`, queries = HMM units >= 20 bits, targets = all
  sequences; uncovered region with a hit >= 40 bits, >= 40 aa = new unit. Evidence: `r1/units/sweep_threshold_check.tsv`.
* 6,068 units in 2,347 proteins (5,326 HMM + 742 sweep). All 13 named prototypes found. TSOL18 (O96346 22-118):
  U_OAF18 173.9, OAF_FN3 82.5, U_OAF45W 19.8, Pfam fn3 17.5 bits (below Pfam GA 25). TSOL16A/To16 have no Pfam fn3
  hit >= 15 bits. **Seed independence holds for the clustering step, not for unit detection.**

## Step 2 - family-agnostic clustering (23_)

* Identical unit sequences collapsed (4,846 representatives); all-vs-all phmmer (`-Z 250000 --domZ 250000 -T 10`);
  undirected weight = max of the two directed bit scores (1.13 M edges).
* MCL (edges >= 15 bits, weight = bits) at I = 1.4 / 2.0 / 4.0; single-linkage components at 15-150 bits; UPGMA on
  d = 1 - S_ab/min(S_aa, S_bb) cut at 0.5-0.95; t-SNE of d (perplexity 30, seed 1). **Substitution:** a CLANS-like
  Fruchterman-Reingold layout collapsed into one blob and was replaced by t-SNE.
* Bottleneck = minimax path on the maximum spanning tree (= single-linkage join level); also on the round-0
  whole-protein seed graph (`ava.tbl`): reproduces the reviewer's oncA 1.1e-12 and TSOL18 1.8e-14.
* These outputs are the family-agnostic DESCRIPTION; they are not used directly as reference classes.

## Step 3 - reference classes: prototype-anchored outgroup-free components (24_)

ONE definition for every group G. Prototypes: G = OAF -> all named OAF-type prototype units together (18K, 16K,
45W d1/d2, Tso31 d1/d2, EG95/EM95, oncB); G = oncA_N / oncA_M / oncA_C -> each unit of H. taeniaeformis oncA
P22080 separately (1-93 / 141-204 / 206-298). **L_G** = bottleneck score from the prototype(s) to the nearest
non-cestode unit (hsap, sscr, sman, smed, mlig); **component(G)** = units joined to the prototypes through paths
whose weakest edge is > L_G, i.e. the maximal single-linkage component with the prototypes and no non-cestode unit.
L_G is a measured property of each group ("discreteness level": the lower, the more discrete); non-taeniid
cestode units inside the component are an outcome, never a criterion (`fn3_group_discreteness.tsv`):

| group | L_G (bits) | bottleneck edge to the outgroup | component | taeniid | H. microstoma / M. corti | non-cestode |
|---|---|---|---|---|---|---|
| OAF | 31.8 | htae TTAC_0001142401 3-93 -- human COL14A1 Q05707 536-621 (E 1.7e-6) | 756 units | 498 (+258 reference seq.) | 0 / 0 | 0 |
| oncA_N = oncA_C (same component) | 53.3 | tsag TSAs00034g05190 26-110 -- human PTPRD P23468 419-510 (E 3.4e-13) | 369 | 341 | 0 / 0 | 0 |
| oncA_M | 39.5 | weakest edge inside Taeniidae (tasi TASs00073g06522 -- tmul Tm2G006939) | 140 | 114 | 0 / 7 | 0 |

What the data say: the OAF is the most discrete group (separates from everything at 31.8 bits; its own types join
each other at 55-81 bits). The oncA N/C-type units form a taeniid-only branch only above 53.3 bits; below that they
join receptor-type FnIII units (PTPRD/F/S, INSR/INSRR/IGF1R, DCC; MCL I=2.0 cluster 3), i.e. one oncA unit type is a
taeniid-expanded branch of a pan-metazoan receptor-type FnIII cluster and is markedly less discrete than the OAF.
The oncA M-type (partial middle unit) forms a cestode-wide group (Taeniidae + 7 M. corti units, L = 39.5).
OAF and oncA components do not overlap. Classes: OAF = component(OAF); oncA_like = component(oncA_N/C) ∪
component(oncA_M) (sub-classes `oncA_N+oncA_C`, `oncA_M`); every other unit = generic_FnIII, with
`generic_subtype` (MCL I=2.0, descriptive): receptor_type_oncA_related / OAF_cluster_peripheral / other.
Reference = all catalogue units, one copy per (sequence, species).
Concordance of these reference classes with every MCL/SL/UPGMA partition: `fn3_reference_vs_clusters.tsv`.

## Step 4 - the unit rule and protein classes (22_)

1. Units as in Step 1 (HMM detectors + sweep with `r1/units/sweep_queries.faa`).
2. phmmer of each unit vs the reference units (`-Z 250000`); for each reference subclass the best bit score, the
   unit itself, identical sequences and (production) reference units of the same species excluded; class score =
   max over its subclasses.
3. ONE test for every class: top class C is assigned if best(C) >= min_bits of the subclass giving best(C)
   AND best(C) - best(second class) > 10 bits; else `unassigned`. min_bits = ceil(L_G): OAF 32, oncA_N/C 54,
   oncA_M 40 (checked against the measurement by 24_ and a test); generic_FnIII 25 (no L_G; affects only
   generic vs unassigned). Calls without same-species exclusion are kept (`*_incl_same_species`); per gene
   `call_depends_on_same_species_exclusion`.
4. `family_class`: `OAF_member` (>= 1 OAF unit, no oncA_like unit), `oncA_like`, `OAF_oncA_mixed`,
   `FnIII_ambiguous` (no assigned family unit, >= 1 unassigned unit whose top class is OAF/oncA_like),
   `generic_FnIII`, `family_associated_noFnIII` (NO FnIII-like unit and full-length prototype-HMM full-sequence score
   >= 18 bits; null maximum in the 7 non-taeniid proteomes 16.4 bits), `none`.
5. Architecture (model integrity): `architecture` from the unit classes (`OAF_only`, `OAF_plus_generic_FnIII`,
   `OAF_plus_oncA`, `OAF_plus_oncA_plus_generic_FnIII`, `oncA_only`, `oncA_plus_generic_FnIII`,
   `generic_FnIII_only`, `unassigned_only`, `noFnIII`; suffix `_plus_unassigned`), `unit_order` (N->C, e.g.
   `OAF-gen-oncA-oncA`), `canonical_small_antigen` = all FnIII units OAF, 1-2 units, length <= 300 aa (signal
   peptide reported separately in `signal_peptide_deepsig`).
6. `integrity_flags`: `unit_truncated` (family unit covers < 70 % of its detector model / sweep query),
   `mixed_group_units`, `possible_merged_model` (family unit + generic unit, or > 480 aa), `possible_split_model`
   (truncated family unit within 5 aa of a protein end), `no_start_met`, `fragment` (FnIII-bearing family protein
   < 100 aa), `short_unit_fragment_below_min_len`, `has_unassigned_unit`.

Margin (R3-40): `unit_margin_distribution.tsv`: of units whose top class is OAF, taeniid 485 have margin >= 20 and 13
< 20 bits; all 8 non-taeniid ones < 20; oncA_like top class: taeniid 455 >= 20, 13 < 20; non-taeniid 23, all < 20.
10 bits removes the near-zero mass while leaving taeniid counts unchanged between 0 and 10 bits except H.
taeniaeformis (37 -> 36). Production margin 10 bits (strict `>`), enforced in `call_units` and tested.
Minimum score: `membership_minscore_sweep.tsv` (flat 25/30/40/50 bits vs per-class ceil(L_G)); the 2 M. corti OAF
calls of a flat 25-bit floor vanish at 30 bits and at L_OAF; taeniid OAF counts are identical at 25, 30 and L_G.
Z (R3-06): no decision uses an E-value; Z = 250,000 only for reported E-values. `membership_Z_effect.tsv` re-runs
the round-0 rule at `-Z 250000`.

## Output files (results/antigen_family/; TSV, one header, NA = missing)

| file | content / key columns |
|---|---|
| `fn3_units.tsv` | unit catalogue: unit_id (protein/start-end), protein, tag, source, species, protein_len, unit_index, n_units_in_protein, unit_start, unit_end, unit_len, detected_by, best_detector, best_detector_bits, best_detector_ievalue_fixedZ, hmm_from, hmm_to, model_len, hmm_coverage, n_detectors, detector_classes, detectors, named_prototype, named_type, ref_name, seed_subfamily_round0, unit_md5. FASTA `r1/units/fn3_units.faa` |
| `fn3_unit_clusters.tsv` | unit_id, rep_unit, protein, tag, source, species, named_prototype, named_type, mcl_I1.4/2.0/4.0, single_linkage_{15..150}bits, average_linkage_d{0.5..0.95} |
| `fn3_cluster_summary.tsv` | granularity, cluster_id, n_units, n_unique_sequences, n_proteome_units, n_reference_units, n_<tag>, n_taeniid_proteome_units, n_nontaeniid_cestode_units, n_noncestode_units, named_types, named_prototypes |
| `fn3_type_bottlenecks.tsv` | type_a, type_b, bottleneck_bits, bottleneck_edge, bottleneck_edge_evalue_fixedZ, connected_for_thresholds, nearest_unit_in_b |
| `seed_graph_bottlenecks.tsv` | graph, metric, set_definition, type_a, type_b, bottleneck |
| `fn3_group_discreteness.tsv` | group, n_prototype_units, L_G_bits, min_score_bits, nearest_noncestode_unit, bottleneck_edge, bottleneck_edge_evalue_fixedZ, n_component_units, n_component_unique_sequences, n_reference_units, n_<tag>, n_taeniid, n_nontaeniid_cestode, n_noncestode, named_types_inside, overlap_with_<group> |
| `fn3_reference_vs_clusters.tsv` | granularity, reference_class, cluster_derived_class, n_units (all catalogue units) |
| `fn3_rule_cluster_concordance.tsv` | granularity, same_species_reference_excluded, rule_unit_class, cluster_derived_class, n_units (classifier calls on the 15 proteomes vs every MCL/SL/UPGMA partition) |
| `figE_fn3_unit_clustering.{pdf,png}`, `figE_fn3_unit_clustering_data.tsv` (unit_id, rep_unit, tag, species, source, named_prototype, named_type, mcl_I2.0, x, y), `figE_panelC_data.tsv` | figure E (A: final reference classes on the t-SNE map; B: bottlenecks; C: SL threshold series) |
| `profile_specificity.tsv` | **replaced** (round-0 version in round0_snapshot): all proteins of the 15 proteomes with >= 1 unit or a full-length prototype-HMM hit; columns below |
| `proteome_family_members.tsv` / `proteome_oncA_like.tsv` | rows family_class in {OAF_member, OAF_oncA_mixed} / {oncA_like, OAF_oncA_mixed}; protein, tag, gene_id, length (kept), family_class, family_class_incl_same_species, call_depends_on_same_species_exclusion, architecture, canonical_small_antigen, unit_order, n_units, n_OAF_units, n_oncA_like_units, n_generic_units, n_unassigned_units, unit_classes, units (start-end:class:margin), unit_coverages, best_OAF_unit_margin, best_oncA_like_unit_margin, full_hmm_best, full_hmm_seq_bits, full_hmm_hit, signal_peptide_deepsig, integrity_flags, old_class, old_best_subfamily_hmm, old_core_minus_background_bits, old_confidence |
| `family_union_genes.tsv` | union for other teams: OAF_member + oncA_like + OAF_oncA_mixed + family_associated_noFnIII, all species; gene_id, tag, species, protein + columns above |
| `membership_old_vs_new.tsv` | round 0 -> final: every protein whose class changed; old_class (round 0), family_class (final), margins, units, flags, reason |
| `family_counts_by_species_r1.tsv` | per tag: genes_in_proteome; round0_OAF_members, round0_oncA_like; final_<class>; OAF_genes_total, OAF_only, OAF_canonical_small_antigen, OAF_with_generic_FnIII_units, OAF_oncA_mixed, oncA_like_genes_total, oncA_only, oncA_like_with_generic_FnIII_units, family_associated_noFnIII (each also _per_10k_genes); OAF_/oncA_like_ artefact checks (n_exact_duplicate_proteins, n_in_tandem_arrays [<= 1 intervening gene, GFF gene order; NA without GFF], n_with_gene_position, n_possible_split_model, n_possible_merged_model, n_unit_truncated) |
| `membership_margin_sweep.tsv` | tag, margin_bits (0/5/10/20), same_species_reference_excluded, production, n_<class>, n_OAF_sensu_stricto_incl_mixed, n_oncA_like_incl_mixed, n_union_OAF_oncA |
| `membership_minscore_sweep.tsv` | tag, min_score (25/30/40/50 flat or per-class ceil(L_G)), same_species_reference_excluded, production, same counts |
| `unit_margin_distribution.tsv` | top_class, group, margin_bin_left (2-bit bins), n_units |
| `membership_Z_effect.tsv` | round-0 calls that differ between per-proteome Z and Z = 250,000 |
| `membership_wbps_gb_concordance.tsv` | WBPS/GenBank validated pairs involving a family class |
| `locus_membership_r1.tsv` | 13-genome loci: locus, tag, source, coordinates, old_class (round-0 06_call_loci), old_subfamily, best_query, contig_edge + final columns incl. architecture, canonical_small_antigen, unit_order |
| `membership_named_cases.tsv` | case, gene_id, tag, length, old class/margin, final class (+ incl. same species), units_detail, full_hmm, integrity_flags, evidence |
| `oaf_oncA_mixed_architecture.tsv` | every OAF_oncA_mixed gene: unit_order, units, flags, orthogroup_N0, best blastp hit (E <= 1e-10) in each cestode proteome with its final class and unit order, n_other_species_best_hit_mixed |
| `nontaeniid_OAF_like_candidates.tsv` | every unit of hmic, mcor, sman, smed, mlig, hsap, sscr with top class OAF or best OAF score >= 20 bits: protein, length, unit, detector(s), best OAF/oncA/generic scores and references with and without same-species exclusion, top_class, unit classes, family_class, signal peptide, MCL/SL cluster ids, same-species paralogues > 50 bits, gene neighbours within 1 gene (GFF), nearest named OAF prototype, blastp alignment to the best OAF reference unit, candidate_status (never a call) |
| `oaf_orthogroup_OG0000011_r1.tsv` | of_id, hog_N0, tag, new_family_class, old_category |

Also `data/antigen_family/r1/new_members_not_in_old_miniprot_queries.tsv`, `r1/named_cases/`,
`r1/classify/<tag>.{units,proteins}.tsv`, `loci_<tag>.*`, `r1/reference/{reference_units,catalogue_unit_classes,cluster_derived_classes}.tsv`.

## Phase 2: locus-level deliverables, named-type labels, R2-06 (28_, 29_; rule frozen)

**Nearest named type (28_).** For every OAF unit, `nearest_named_type` = named OAF type (18K, 16K, 45W_d1,
45W_d2, Tso31_d1, Tso31_d2, EG95, oncB) of the best-scoring cDNA-derived prototype unit (UniProt anchors), from the
stored unit-vs-reference phmmer hits (fixed Z; same-species and identical-sequence hits INCLUDED, so the TSOL18 gene
is labelled 18K). `named_type_call` = that type if the score is >= 82 bits (the smallest integer above 81.0 bits,
the highest single-linkage join level between two different named types) and > 10 bits above the second-best
type; otherwise `divergent_unnamed`. Parameters: `workflow/10_antigen_family/r1_named_type_label.tsv` (checked
against fn3_type_bottlenecks.tsv). Gene/locus label = label of its OAF unit with the highest prototype score.
**These are similarity labels, not clades; clade-based names are a round-2 item (R1-21).** Columns
`nearest_named_type, nearest_named_type_bits, second_named_type, second_named_type_bits, named_type_call` are added
(idempotently) to proteome_family_members.tsv, proteome_oncA_like.tsv, family_union_genes.tsv,
locus_membership_r1.tsv; unit level in `oaf_unit_named_types.tsv`.

**Genome-locus completeness.** Round-0 curated completeness (`data/antigen_family/curation/tsol_models.tsv`) for the
197 T. solium loci curated in round 0 (all round-0 "core" miniprot loci); for every other locus (all non-T. solium
loci and every T. solium locus that was not "core" in round 0) the round-0 automated rule of 15_compile_tables.py is
applied to all_loci.tsv fields: ORF_fragment (orf_only) / complete_alignment (miniprot, qcov >= 0.8, no frameshift,
no internal stop, stop codon present, not at a contig edge) / partial_contig_edge / disrupted / incomplete_alignment.
`complete` (curated) and `complete_alignment` are both counted as complete. Counts per row record how many loci
used each source (`n_loci_completeness_curated_round0`, `n_loci_completeness_derived`).

**R2-06 genomic context (29_).** Rules stated in the script header (part of a same-strand OAF locus / probable
terminal exon(s) of a neighbouring locus / independent gene / unresolved); spliced reads only for WBPS genes (the
BAMs are aligned to the WBPS assembly). Results in `noFnIII_genomic_context.tsv` and as case
`R2-06 genomic context` in membership_named_cases.tsv.

| file | content / key columns |
|---|---|
| `family_copy_number.tsv` | **regenerated, same name**: species, assembly_tag, group (OAF_all, OAF_canonical_small_antigen, OAF_with_generic_or_mixed, oncA_like [incl. mixed], family_associated_noFnIII, OAF_named_<type>, OAF_divergent_unnamed; OAF_named_* rows only where non-zero), annotation_proteome (tsol_mex -> tsol_gb; none for tsol_hua/tsol_pun/ssol), annotation_genes (NA without annotation), genome_loci_total (miniprot loci), genome_loci_complete, genome_loci_partial_contig_edge, genome_loci_disrupted, genome_loci_incomplete_alignment, genome_orf_only_fragments, n_loci_completeness_curated_round0, n_loci_completeness_derived. Round-0 schema (columns subfamily, annotation_core_members, annotation_core_high_confidence, genome_core_loci_*) is replaced |
| `family_copy_number_old_vs_new.tsv` | per round-0 row (assembly x round-0 subfamily): round0_* numbers next to final_* numbers of the mapped final group(s) (ALL -> OAF_all; OAF18 -> 18K; OAF16 -> 16K; OAF45W -> 45W_d1+45W_d2; OAF31 -> Tso31_d1+d2; OAF95 -> EG95; OAFhtB -> oncB; divergent -> divergent_unnamed; not one-to-one, see note column) |
| `family_loci.tsv` | all 954 round-0 rows and 55 round-0 columns kept byte-identical; added: family_class_r1, architecture_r1, canonical_small_antigen_r1, unit_order_r1, nearest_named_type_r1, nearest_named_type_bits_r1, named_type_call_r1, in_final_OAF_set, in_final_oncA_like_set |
| `family_loci_r1_additions.tsv` | final-OAF loci (OAF_member / OAF_oncA_mixed) that are not rows of family_loci.tsv: tag, locus, source, contig, contig_len, start, end, strand, n_exons, exons, best_query, qcov, contig_edge, round0_class, completeness, completeness_source, family_class, architecture, unit_order, canonical_small_antigen, named_type_call, nearest_named_type, nearest_named_type_bits |
| `family_loci_r1_not_OAF.tsv` | rows of family_loci.tsv that are not OAF under the final rule, with family_class_r1 (= reason) |
| `oaf_unit_named_types.tsv` | input, protein, unit_id, unit_start, unit_end, nearest_named_type, nearest_named_type_bits, nearest_named_prototype_unit, second_named_type, second_named_type_bits, named_type_call |
| `noFnIII_genomic_context.tsv` | gene_id, tag, assembly, contig, strand, start, end, cds_exons, length, nearest_OAF_locus, nearest_OAF_locus_distance_bp, nearest_OAF_locus_strand_position, compatible_neighbour, geometry, spliced_reads, exon_read_counts, own_intron_reads_total, gene_locus_link_reads_total, loci_within_20kb, verdict |

Order dependency: 28 and 29 modify tables written by 25/26 (idempotently); re-run 28 and 29 after any re-run of
25/26. `15_compile_tables.py` writes family_loci.tsv with its 55 round-0 columns only (and no longer
family_copy_number.tsv); run 28 after every run of 15 to add the r1 columns back.

## Superseded round-0 scripts and files

| round-0 item | replaced by | status if re-run now |
|---|---|---|
| `04_search_proteomes.py` RBH part (rbh_ref.fa, whole-protein blastp/phmmer test, per-proteome Z) and `proteome_profile_scores.tsv` | 21_ (units) + 22_ (unit-level rule, fixed Z, bit scores) | runs, but writes only data/antigen_family/search/ and the old jackhmmer_drift.tsv; harmless; its hmmsearch part (OAF_all.hmm) is still used by 05/06 |
| `04b_family_members.py` (as membership rule) | 25_apply_rule.py | **fixed in the integration round**: kept as candidate nomination only; writes `data/antigen_family/search/round0_rule/{proteome_candidates_round0,proteome_oncA_like_round0,profile_specificity_round0}.tsv` (byte-identical to the round-0 tables), never results/; rewrites family_queries.fa only if unchanged (else exits 2); safe to run |
| `fig_specificity.py` / `figS_family_specificity.*` / `fig_specificity_data.tsv` | membership_margin_sweep.tsv, membership_minscore_sweep.tsv, unit_margin_distribution.tsv, figE | script moved to `superseded_round0/` (needed the round-0 columns best_subfamily_E, fn3dom_seq_E, category, ...) |
| round-0 schema of `profile_specificity.tsv` | final schema (this doc) | round-0 table now `data/antigen_family/search/round0_rule/profile_specificity_round0.tsv`; readers of the old columns: see results/antigen_family/r1_schema_changes.tsv |
| UniProt-based seed labels (family_seed_set.tsv subfamilies; "subfamily = best core seed >= 100 bits") | cluster-derived reference classes (24_) + named-type labels (28_) | family_seed_set.tsv still describes the seeds; subfamily labels are no longer used for membership |
| `15_compile_tables.py` | 28_locus_tables_r1.py (family_copy_number.tsv, family_loci.tsv r1 columns) | **fixed in the integration round**: reads the round-0 candidates from search/round0_rule/, no longer writes family_copy_number.tsv, `--outdir`; reproduces the 55 round-0 columns of family_loci.tsv byte-identically; 28 must run after it |
| `12_phylogeny.py`, `fig_tree.py` | 40_phylogeny_r1.py, fig_tree_r1.py | moved to `superseded_round0/` (read best_subfamily_hmm, confidence); their round-0 outputs stay as frozen inputs of 41/45 |
| `fig_maps.py` | - | **fixed in the integration round**: figure B drawn from the final classes (in_final_OAF_set + family_loci_r1_additions.tsv; colour = named_type_call_r1); figures C/D do not depend on membership |
| `06_call_loci.py`, `05_genome_search.sh` | loci re-classified by 25_ (locus_membership_r1.tsv) | run unchanged (do not read the changed tables); their `class` column is the round-0 classification |

Readers of the changed tables outside my scripts (teammates' 3x/4x and other modules; not edited, not checked
here): 31b, 32, 33, 36, 37, 39, 41, 42, 45, 49 in this module; 08_adhesome, 09_orthology, 11_integration,
12_reads, 13_xspecies_expression, 14_host_interface, 06_expression read some of proteome_family_members.tsv /
proteome_oncA_like.tsv / profile_specificity.tsv / family_copy_number.tsv / family_loci.tsv (grep list in the
round-1 report); they must be checked against the new schemas.

## Clean re-run (proof of re-runnability)

The complete chain 20 -> 27 was run twice on 2026-12-12 with the final code: (1) in the production root
(`data/antigen_family/r1`, all searches recomputed because their caches had no input checksum), (2) from an EMPTY
root (`R1_WORKDIR=data/antigen_family/r1_clean`, `R1_RESULTS=.../r1_clean/results`). All 86 compared files are
byte-identical: every results TSV written by 20-27 (26), the reference and catalogue tables/FASTA, and the
classifier `*.units.tsv` / `*.proteins.tsv` of the 15 proteomes and 13 locus sets; the figure PNG is identical
too. The duplicate root was deleted afterwards. Wall-clock per step of the empty-root run (shared host, load 35-50
on 24 cores, 2 threads): 20 27 s; 21 432 s; 23 401 s; 24 4 s; 25 955 s; 26 37 s; 27 1 s (total 31 min).
28 and 29 were added afterwards; they run no search, and a second run of both reproduced all 12 tables they write
(md5-identical). An earlier empty-root run (before the tie-breaking fix) differed in 12 sweep-unit envelopes and everything
downstream of them; that is the nondeterminism fixed above.

## Known limitations
* Same-species exclusion removes all in-species paralogues; 28 genes change class with/without it (flagged).
* Unit detection is not seed-independent (Step 1). The sweep runs once.
* Tandem arrays use annotated gene order only (NA without a GFF).
* `generic_subtype` of classifier units = subtype of the nearest generic reference unit.
