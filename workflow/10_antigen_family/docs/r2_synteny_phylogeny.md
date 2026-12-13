# Round-2 revision: synteny count (S1-28), positional absence in the outgroup (S1-11), stable bipartitions (S1-12)

Written for the lead, who integrates into `results/antigen_family/SUMMARY.md` and the paper. Nothing existing was
modified or regenerated; everything here is tabulation of results already on disk (the 7 trees of round 1, the
synteny tables of `42`/`44`/`46`, the unit catalogue, the structure tables of module 15). No new search, alignment,
tree or structure prediction. The pre-set stability criterion of the tree matrix is not changed.

## 1. Environment, commands, runtime

* env `adhesome` (`$(conda info --base)`), python 3.11, pandas, numpy, matplotlib, biopython 1.88 (Bio.Phylo, used for
  the trees; dendropy 5.1.3 is also present but not used). One thread, `nice -n 10`.
* Re-run from the repository root (all three deterministic; a second run gave byte-identical tables):

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
W=workflow/10_antigen_family
nice -n 10 python3 -I $W/55_r2_synteny_positional.py      # Task 1 + 2 (~45 s)
nice -n 10 python3 -I $W/56_r2_stable_bipartitions.py     # Task 3 (~5 s)
nice -n 10 python3 -I $W/fig_r2_positional_absence.py     # figure H (needs the output of 55)
```

## 2. Methods

### 2.1 Task 1 (S1-28): positional evidence per synteny group (`55`)
* Rule (the module's own, `42_synteny.py`): a row of `synteny_groups.tsv` (group x assembly) is positional evidence
  only if `evidence_strength` is `reference` (the T. multiceps array itself), `strong` (>= 5 anchors shared with the
  T. multiceps array) or `moderate` (3-4). `inherited`, `projection_only`, `block_edge_only`, `unplaced` are not.
  Consequence of the rule: in the 29 placed groups without a T. multiceps array no row can be positional.
* Classes from the `types` column: OAF-class = `18K, 16K, 45W, Tso31, EG95, oncB, OAF_divergent` (OAF and
  OAF_oncA_mixed loci carry their `named_type_call` there); oncA-like = `oncA_like`; `noFnIII` counts for neither
  (a row with only noFnIII loci is not OAF evidence). Cross-check against the class columns of `synteny_arrays.tsv`
  (OAF_oncA_mixed counted as both, as 42 did): 0 rows differ.
* Genus from the assembly tag (tsol_* / tsag / tasi / tmul = Taenia; htae = Hydatigera; egra / emul = Echinococcus).
* Old definition reproduced two ways: genera over all rows of the `types` column, and the `genera_with_OAF` column
  of `synteny_groups.tsv` (the published count). Both give 3.

### 2.2 Task 2 (S1-11): outgroup intervals (`55`)
* Positions: SG001 (45W/Tso31 array), SG023, SG129. Targets: H. microstoma (hmic, chromosome-level) and M. corti
  (mcor) for the group rows; E. granulosus / E. multilocularis for the SG001 T. multiceps array (tmul:A001), as
  requested; the SG129 Echinococcus intervals (tmul:A104) are added as `row_kind = additional`.
* Independent re-derivation of every interval (not reading the interval from the table): anchor orthogroups of the
  source arrays (`synteny_anchors.tsv`); anchor orthogroups recomputed from `Orthogroups.GeneCount.tsv` (<= 2 copies
  in each of the 9 cestode proteomes, present in >= 4); target genes of these orthogroups (`data/orthology/gene2hog.tsv`;
  family genes excluded); largest same-contig cluster (gap <= 1 Mb); bracketed interval = between the innermost left
  and right anchors (by query rank) - the algorithm of `42_synteny.py`, re-implemented. Genes inside: parsed from the
  raw WBPS19 GFF3 (`data/annotation/raw/wbps/...gff3.gz`, protein-coding, overlap), not from the cache.
* Contents per gene: DeepSig signal peptide (`data/topology/deepsig/<tag>.deepsig.gff3`), protein length
  (`data/proteomes/<tag>.gene_map.tsv`), CDS exons (GFF3), Pfam (GA-filtered `results/domains/<tag>.pfam.tsv`; Pfam
  fn3 = name matching fn3/fibronectin; E-set clan CL0159 reported separately), units in `fn3_units.tsv`, `all_loci`
  loci of any class, genome-wide six-frame ORF hits (`genome_search/<tag>.orf.domtbl`), the interval six-frame
  search of `44` (read from `data/antigen_family/synteny/interval_contents.tsv`; NOT re-run), the candidate rule of 44
  (<= 300 aa, signal peptide, <= 4 CDS exons, Pfam fn3 or an overlapping hit >= 10 bits), every mention of the gene id
  in any other table of `results/antigen_family/` (incl. `superseded_round0/`; synteny_/figG_/figH_/r2_synteny_
  tables excluded) - `blast_presence_bitscore_rethreshold.tsv` is a genome-wide best-hit table of all 12,356 T. solium
  genes and is reported separately: the T. solium genes whose best hit is the interval gene are checked against the
  family gene sets (`proteome_family_members`, `proteome_oncA_like`, `family_union_genes` of the four family classes).
* Structures (read-only, module 15): `results/structure/structure_set.tsv` set `context_hmic_interval` +
  `model_quality.tsv` + `unit_structure_scores.tsv`; confident = mean pLDDT (envelope) >= 70; OAF-like = outcome
  `OAF-like`.
* Generalisation over all groups: from `synteny_outgroup_intervals.tsv` (rows with `query_kind = synteny_group` are
  the 149 groups; the 96 `named_array` rows per target are cross-genus intervals of single arrays carrying named
  types / round-0 clade loci - a different query kind).
* M. corti sub-threshold genes: coordinates from the raw GFF3, number of anchor-orthogroup genes on the same
  scaffold, every M. corti synteny interval on the same scaffold, reverse projections of `synteny_outgroup_fn3_genes.tsv`.

### 2.3 Task 3 (S1-12): stable bipartitions (`56`)
* All non-trivial splits re-derived from the seven `phylogeny_r1_*.treefile` (Bio.Phylo; labels `SH/UFB`); stable =
  present in all 7 runs with SH-aLRT >= 80 and UFBoot >= 95 in every run (pre-set rule, unchanged). The smaller side
  of an unrooted split is the clade.
* Species of a tip = all species of the units it stands for (`phylogeny_r1_tips.tsv`; PUB_* reference sequences with
  their own species: T. ovis To16/To18/To45W, T. pisiformis 18 kDa count as Taenia). All 405 OAF tips are
  single-species; 56 oncA-like context tips are multi-species (thinning across species at 60 %), so composition of
  oncA-like clades partly reflects the thinning (flag `has_multispecies_tip`).
* Composition class (exactly one, in this order): `other_with_non_taeniid` (any human context unit);
  `species_specific` (one taeniid species); `within_Taenia_ge2_species`; `Echinococcus_ge2_species`; otherwise the exact
  genus set `Taenia+Echinococcus`, `Taenia+Hydatigera`, `Echinococcus+Hydatigera`, `Taenia+Echinococcus+Hydatigera`.
* Role set: OAF (all tips ingroup) / oncA-like / generic / mixed. No stable split is mixed.
* Synteny: tip member -> loci of `synteny/array_loci.tsv` (T. solium locus ids directly; proteome genes by overlap with
  the 42 gene cache `synteny/annotation_genes/`) -> array -> group (SGnnn placed, Unnn unplaced) -> evidence of that
  (group, assembly) row. Cross-genus synteny is evaluated pairwise between genera.
* Nesting: parent = smallest stable split strictly containing the split; maximal = no parent (identical whether
  computed over all stable splits or within the same role set).
* Reference clades re-checked from the trees with the rule of `40_phylogeny_r1.py` (smallest split side containing all
  anchor tips; foreign = tip without an allowed type), with the full list of foreign tips (the round-1 table truncates
  at 15).

## 3. Outputs and column definitions

`results/antigen_family/`:
* `r2_synteny_groups_positional.tsv` (149 rows, one per placed group): `synteny_group`, `ref_interval`, `group_types`,
  `n_assemblies`; for each genus G in Taenia/Echinococcus/Hydatigera: `G_positional_OAF` and `G_positional_oncA_like`
  (assemblies with a positional row carrying that class, as `tag(evidence;shared anchors)`), `G_all_rows`
  (`tag:evidence:shared_anchors:types` for every row), `G_max_shared_anchors_all_rows`,
  `G_max_shared_anchors_positional_rows`; `genera_positional_OAF`/`n_`, `genera_OAF_all_rows`/`n_` (old definition,
  types column), `genera_with_OAF_42`/`n_genera_OAF_42` (published column); the same three for oncA-like;
  `has_reference_row`; `taenia_species_positional_OAF`; `hydatigera_rows_evidence`; `hydatigera_only_inherited`
  (Hydatigera rows exist and all are `inherited`); `hydatigera_positional`; `block_edge_only_rows`;
  `n_rows_types_vs_class_mismatch`.
* `r2_synteny_key_numbers.tsv`, `r2_phylogeny_key_numbers.tsv`: name, value, definition, source_file.
* `r2_synteny_positional_absence.tsv` (10 rows: 3 positions x hmic/mcor; SG001 x egra/emul; additional SG129 x
  egra/emul): `group`, `row_kind`, `query` (group or source array of 44), `target`, `target_species`;
  taeniid side: `taeniid_genera_positional_OAF`, `taeniid_positional_rows`, `reference_arrays`, `reference_span`,
  `n_loci_reference`, `n_OAF_class_loci_reference`, `reference_types`, `n_anchors_reference_left_right_inside`;
  table interval: `interval_status`, `interval`, `interval_len`, `n_anchors`, `anchors_left_right`;
  `interval_rederived_agrees` (re-derived status, coordinates, anchor counts = table; for one-sided rows contig and
  anchor counts only); re-derived interval: `contig`, `start`, `end`, `length_bp`, `n_anchors_left`, `n_anchors_right`;
  content: `n_genes_overlapping` (genes overlapping the interval incl. the two bracketing anchors), `n_genes_table`,
  `gene_list_agrees_with_table`, `n_genes_strictly_inside_non_anchor`, `n_anchor_genes_in_interval`,
  `n_genes_signal_peptide`(+`_table`), `n_genes_with_fn3_unit` (fn3_units.tsv), `n_genes_pfam_fn3`,
  `n_genes_pfam_Eset_clan`, `n_genes_fnIII_like_signal` (any of the three or an overlapping six-frame/ORF hit >= 10
  bits), `n_family_loci_any_class`, `family_loci`, `n_genome_orf_hits`, `best_genome_orf_bits`,
  `n_interval_6frame_hits`, `n_interval_6frame_hits_ge10bits`, `best_interval_6frame_bits`, `best_interval_6frame_hit`,
  `n_candidates`(+`_table`), `n_genes_mentioned_in_family_or_candidate_tables`,
  `n_genes_best_blast_hit_of_tsol_family_gene`, `n_genes_no_pfam`, `n_genes_no_pfam_le250aa`, `structure_n_predicted`,
  `structure_n_plddt_ge70`, `structure_n_OAF_like` (hmic only), `verdict`.
* `r2_synteny_interval_genes.tsv` (159 rows, one per gene x interval of the absence table): `group`, `query`, `target`,
  `interval`, `gene_id`, `start`, `end`, `strand`, `position` (bracketing_anchor / anchor_inside / overlaps_boundary /
  inside), `protein_length`, `n_cds_exons`, `signal_peptide`, `pfam` (name(score) list), `pfam_fn3`,
  `pfam_Eset_clan_CL0159`, `fn3_units` (unit range:best detector:bits), `overlaps_hit_ge10bits`, `fnIII_like_signal`,
  `candidate_rule`, `no_pfam`, `no_pfam_le250aa`, `in_table_gene_list`, `structure_model`, `structure_mean_plddt`,
  `structure_outcome`, `family_or_candidate_tables_mentioning`, `n_tsol_genes_with_this_best_blast_hit`,
  `tsol_family_genes_with_this_best_blast_hit`.
* `r2_synteny_outgroup_summary.tsv` (12 rows = scope x target; scopes all_placed_groups,
  groups_positional_OAF_ge1_genus, groups_positional_OAF_ge2_genera, groups_positional_oncA_like_ge1_genus,
  groups_no_positional_OAF, named_array_queries): `n_queries`, `n_interval_found` (bracketed + one_sided),
  `n_bracketed`, `n_one_sided`, `n_beyond_contig_end`, `n_below_k_or_single_anchor`, `n_not_found`,
  `n_distinct_bracketed_intervals` (several neighbouring groups share one interval), bracketed rows with a candidate /
  family locus / genome ORF hit / six-frame hit >= 10 bits / > 11 bits / FnIII-domain gene, the same per distinct
  interval (`distinct_*`), `max_6frame_bits_bracketed`, `fnIII_domain_genes_in_bracketed`,
  `n_signal_peptide_genes_bracketed_distinct`, found (bracketed + one-sided) rows with candidate / family locus /
  six-frame >= 10 bits, and the lists `bracketed_queries`, `bracketed_with_family_locus`, `bracketed_with_6frame_ge10`.
* `r2_synteny_mcorti_gene_positions.tsv` (7 rows: the 6 sub-threshold genes + the oncA-like neighbour MCU_013284):
  `gene`, `in_six_subthreshold`, `contig`, `start`, `end`, `contig_len`, `n_anchor_genes_on_contig`,
  `mcor_intervals_on_same_contig`, `tmul_position`, `tmul_n_anchors`, `tmul_synteny_groups_within_200kb`,
  `egra_position`, `egra_n_anchors`, `egra_arrays_within_200kb` (from `synteny_outgroup_fn3_genes.tsv`),
  `position_class`.
* `figH_positional_absence_data.tsv` (286 rows): `panel` (group), `track` (taeniid_reference = T. multiceps / hmic),
  `tag`, `contig`, `feature` (anchor / family_locus / array / interval_gene / interval), `id`, `orthogroup`, `start`,
  `end`, `strand`, `side`, `rank` (anchor side and rank in the T. multiceps array), `label`, `matched_in_outgroup`,
  `flag` (interval genes: fnIII_like_signal / signal_peptide / no_pfam_le250aa / other), `win_start`, `win_end`,
  `flipped` (hmic track reversed to the T. multiceps orientation), `x_start_kb`, `x_end_kb`.
* `figH_positional_absence.{pdf,png}`: 3 panels (SG001, SG023, SG129), figstyle palette (blue #257de0 / orange
  #f2a600 / greys; CVD check passed, orange has low contrast and is always explained in the legend and the data table).
* `r2_phylogeny_stable_bipartitions.tsv` (152 rows, one per stable split; `split_id` S001.. ordered by size):
  `n_tips`, `ge4_tips`, `n_genes_or_loci`, `species_tip_counts` (tips carrying each species), `n_species`, `genera`,
  `composition_class`, `role_set`, `roles`, `mixed_roles`, `has_multispecies_tip`, `has_published_tip`,
  `named_types_units` (units per named type), `named_types_tips` (tips per type), `named_types_present` (named types
  other than OAF_divergent), `synteny_groups` (`group[tag:evidence:shared anchors,...]`), `n_placed_groups`,
  `placed_groups_by_genus`, `positional_groups_by_genus`, `cross_genus_synteny` (pairwise: same_group_positional /
  same_group_non_positional / different_groups / not_testable), `min_sh`, `min_ufb`, `parent_split`, `maximal`,
  `parent_split_same_roleset`, `maximal_within_roleset`, `tips`.
* `r2_phylogeny_stable_bipartition_counts.tsv` (180 rows): `subset` (all_stable_ge2_tips / stable_ge4_tips /
  maximal_any_role / maximal_within_roleset), `role_set` (all / OAF / oncA-like / generic / mixed),
  `composition_class` (+ total), `n_splits`.
* `r2_phylogeny_reference_clade_checks.tsv` (13 reference clades x 7 runs): `clade`, `run`, `n_anchor_tips`, `n_side`,
  `recovered`, `sh`, `ufb`, `meets_threshold`, `n_foreign`, `foreign_roles`, `foreign_tips` (complete list).

`data/antigen_family/r2/synteny/`: `group_rows_classified.tsv` (one row per group x assembly with genus, positional,
classes), `rederived_anchor_hits.tsv` (anchor cluster genes in each target), `rederived_intervals.tsv` (re-derived vs
table). `data/antigen_family/r2/phylogeny/`: `tip_synteny.tsv` (tip -> array loci -> groups with evidence; members
without an array locus), `tree_splits_rederived.tsv` (all 932 splits from the trees).

## 4. Results

### 4.1 Synteny count (S1-28)
* OAF-class loci at positional rows of >= 2 genera: **2 groups (SG023, SG129)**; old definition (all rows): **3**
  (SG001, SG023, SG129; both reproductions). SG023: E. granulosus strong (12 shared anchors), E. multilocularis strong
  (14); SG129: E. granulosus strong (14), no E. multilocularis row; order concordance 1.0 for all three.
* oncA-like at positional rows of >= 2 genera: **1 (SG118)**: T. multiceps reference (16), E. granulosus strong (16),
  T. saginata / T. asiatica strong, T. solium moderate. Holds under the strict rule. Both OAF and oncA-like: 0.
* Hydatigera: positional rows in **0 of 149 groups**. Only 3 groups have a Hydatigera row at all: SG001 and SG129
  `inherited` (2 shared anchors each), SG049 `projection_only` (0).
* SG001 (45W/Tso31 array): positional rows only in Taenia: T. multiceps (reference; 39 loci), T. saginata (strong, 6;
  38 loci), T. solium GCA Mexico (strong, 5; one 45W locus) and T. solium WBPS (moderate, 3; one unnamed OAF locus).
  T. asiatica (2 loci) and H. taeniaeformis (1 locus) are `inherited` (2 anchors).
* 64 groups have positional OAF evidence in >= 1 genus, 59 positional oncA-like evidence; 29 groups have no T. multiceps
  array (no positional row possible by construction). `block_edge_only` rows: 7, all E. granulosus (as published).

### 4.2 The three positions in H. microstoma (S1-11a); all re-derived values agree with `synteny_outgroup_intervals.tsv` (10/10 intervals, 7/7 gene lists)

| | SG001 (45W/Tso31; Taenia) | SG023 (Taenia + Echinococcus) | SG129 (Taenia + Echinococcus) |
|---|---|---|---|
| T. multiceps reference | tmul:A001, 39 loci (27 OAF-class, 12 noFnIII) | tmul:A012, 17 OAF loci | tmul:A103-A105, 23 OAF loci (1 18K) |
| H. microstoma interval | HMN_02_pilon:7,081,768-7,685,618 | HMN_04_pilon:24,241,219-24,381,344 | HMN_01_pilon:1,729,952-2,081,668 |
| length; anchors L+R | 604 kb; 9+6 = 15 | 140 kb; 9+3 = 12 | 352 kb; 2+8 = 10 |
| genes (strictly inside, non-anchor) | 60 (55) | 13 (9) | 30 (26) |
| signal peptide | 2 (HmN_003018230 196 aa, ML-domain Pfam E1_DerP2_DerF2, 4 exons; HmN_001020800 277 aa, no Pfam, 6 exons) | 0 | 0 |
| FnIII-like: catalogue unit / Pfam fn3 / E-set clan / hit >= 10 bits | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
| family loci of any class | 0 | 0 | 0 |
| genome-wide ORF hits; interval six-frame hits | 0; 0 | 0; 0 | 0; 1 (OAFhtA 11.1 bits, i-E 6.1, intergenic 2,069,768-2,070,004) |
| candidates | 0 | 0 | 0 |
| Pfam-less genes (<= 250 aa) | 21 (10) | 2 (0) | 9 (2) |
| structures (context_hmic_interval) | 10 predicted, 0 pLDDT >= 70, 0 OAF-like | none needed | 2 predicted, 0 pLDDT >= 70, 0 OAF-like |
| mentions in family/candidate tables; best BLAST hit of a T. solium family gene | 0; 0 | 0; 0 | 0; 0 |

* The 12 Pfam-less genes <= 250 aa are exactly the 12 `context_hmic_interval` models (mean pLDDT 33.6-68.1, all
  `undecided (no confident model)`): structure excludes nothing.
* The only table outside the synteny tables naming any of the 103 hmic interval genes is
  `blast_presence_bitscore_rethreshold.tsv` (64 genes as best hits of T. solium genes); none of those T. solium genes
  is a family gene.
* M. corti: no interval for any of the three positions (predicted beyond a scaffold end: SG001 3 anchors, SG023 6,
  SG129 4).
* Echinococcus at SG001 (tmul:A001): E. granulosus 5:13,248,077-13,349,544 (101 kb, 8+8 anchors, 6 genes) and
  E. multilocularis scaffold_03:12,730,465-12,840,999 (111 kb, 8+8, 5 genes): no FnIII-like gene, no family locus,
  no ORF or six-frame hit. Additional: at SG129 E. granulosus has the 6 OAF loci (expected), but the bracketed
  E. multilocularis interval (scaffold_08:4,009,759-4,151,226; 141 kb, 9+9 anchors, 21 genes) has no family locus
  (two Pfam fn3 genes, best six-frame hit fn3 29.3 bits): the Echinococcus evidence at SG129 is E. granulosus only.

### 4.3 Generalisation (S1-11b; `r2_synteny_outgroup_summary.tsv`)
* All 149 groups, H. microstoma: interval found 140 (63 bracketed, 77 one-sided), 7 beyond a contig end, 2 not found.
  The 63 bracketed group rows are **27 distinct intervals**. The "70 bracketed hmic rows" = 63 group rows + 7
  `named_array` rows (4 distinct intervals). No bracketed interval contains a candidate or a family locus of any
  class; 12 bracketed rows (4 distinct intervals) and 16 found rows have a six-frame hit >= 10 bits (max 22.1 bits).
* The 64 groups with positional OAF evidence in >= 1 genus: 61 found, **34 bracketed = 14 distinct intervals**;
  0 with a candidate, 0 with a family locus; **11 rows = 3 distinct intervals** with a six-frame hit >= 10 bits:
  SG122-SG128 (Pfam fn3 22.1 bits inside HmN_000522900, 584 aa, 17 exons, no signal peptide), SG129 (11.1 bits,
  intergenic), SG138-SG140 (OAFhtB 12.8 bits inside HmN_000202500, 738 aa, SAM_1 domain). No hit is in a gene that
  could be a candidate.
* M. corti, all groups: found 15 (10 bracketed = **5 distinct intervals**: SG024-SG029 shared, SG030, SG061, SG119,
  SG130; 5 one-sided), 130 beyond a scaffold end, 2 below k, 2 not found; every found interval: 0 signal-peptide
  gene, 0 FnIII-like gene, 0 family locus, 0 hits. Groups with positional OAF evidence: 7 bracketed rows (2 distinct).
* M. corti sub-threshold genes (`r2_synteny_mcorti_gene_positions.tsv`): none lies on a scaffold carrying any
  M. corti synteny interval. MCU_013283 (4.8-kb scaffold), MCU_013220 (5.1 kb), MCU_014664 (771-bp contig): no anchor
  gene, untestable. MCU_005639 / MCU_005641 (68.8-kb scaffold, 4 anchor genes): T. multiceps LG7 7.28 Mb (1 anchor),
  E. granulosus chr8 2.76 Mb (3 anchors), no family array within 200 kb. MCU_000941 (211-kb scaffold, 3 anchors):
  T. multiceps LG5 14.57-14.65 Mb by 3 one-sided anchors, overlapping the left end of the SG129 group interval
  (first SG129 T. multiceps array at 14.70 Mb; weak). So 3 of 6 lie on scaffolds without anchors, not all 6.

### 4.4 Stable bipartitions (S1-12)
* Re-derived from the trees: 932 distinct splits and 152 stable, identical sets to `phylogeny_r1_splits.tsv`;
  all 152 have >= 2 tips, 56 have >= 4 tips; 72 are maximal.
* By role: 140 OAF-only, 10 oncA-like-only (8 contain multi-species tips), 2 human generic, 0 mixed.

| composition (OAF-only) | all stable (140) | >= 4 tips (54) | maximal (60) |
|---|---|---|---|
| species_specific | 33 (T. solium 16, H. taeniaeformis 12, E. granulosus 4, E. multilocularis 1) | 6 | 17 |
| within_Taenia_ge2_species | 98 | 42 | 36 |
| Taenia+Hydatigera | 3 | 3 | 3 |
| Taenia+Echinococcus (only) | 0 | 0 | 0 |
| Taenia+Echinococcus+Hydatigera | 2 | 2 | 2 |
| Echinococcus_ge2_species | 4 | 1 | 2 |
| Echinococcus+Hydatigera | 0 | 0 | 0 |

  oncA-like only (10): 9 within Taenia, 1 H. taeniaeformis; >= 4 tips: 2 (within Taenia). OAF-only stable splits with
  >= 2 Taenia species (any genus composition): 103.
* Cross-genus OAF clades (5): S004 = clade E (26 tips, 39 genes/loci; min SH 99.5 / UFB 99), S005 (21 tips; 97.4/96;
  E. multilocularis, H. taeniaeformis and Taenia units incl. the OAF units of OAF_plus_oncA proteins TASs00209g09138/9,
  Tm4G010475-8), S014 (9 tips), S028 (5), S029 (5) (Taenia + Hydatigera). In none are members of two genera in the same
  synteny group: Hydatigera members are all unplaced; S004 Taenia SG129 (T. multiceps) vs Echinococcus SG077
  (block_edge_only) / SG078 (projection_only); S005 Taenia SG103 vs E. multilocularis SG100 (projection_only).
  Conversely, the Echinococcus loci of the two positional cross-genus groups are in no cross-genus stable clade
  (SG129 E. granulosus tips: one species-specific pair S092 or no stable split; SG023: the only Echinococcus tip,
  EmuJ_000940200, is in no stable split).
* Named-type subfamilies nameable from stable splits (rule: only stable ones):
  * **16-kDa type**: S017, all 7 16K tips (13 genes/loci; T. solium L079 + TSOL16B cDNA, T. ovis To16, T. saginata,
    T. asiatica, T. multiceps x2), 5 Taenia species, min 99.7 / 99.
  * **45W second units (d2)**: S001, 35 tips = the d2 units of To45W, TSA-9, TSO45-1A, TSO45-4B and 31 Taenia d2 units
    (T. saginata 14, T. asiatica 10, T. solium 6, T. multiceps 4, T. ovis 1 tip counts incl. published), min 98.0 / 99.
    (The round-1 reference clade "45W/Tso31 d2" includes the Tso31 d2 units and is below threshold; without them the
    45W d2 units are stable.)
  * **Tso31 first units** S037 (5 tips, 4 Taenia species; 99.9/100) and **Tso31 second units** S049 (4 tips,
    4 species; 100/100).
  * Not nameable: 18K (only S105, T. multiceps Tm5G011555 + T. pisiformis 18 kDa, 2 tips), 45W first units (S010 holds
    11 tips, a part of them), EG95/EM95 (no stable split contains any of the 5 EG95/EM95 tips), oncB (S096 = published
    oncB + H. taeniaeformis TTAC_0000196601, one species). Clade E carries no named type.
* Verified statements (`r2_phylogeny_reference_clade_checks.tsv`):
  * 18K: recovered 7/7 (6 tips, 15 genes/loci), meets the threshold in 6/7; minimum SH-aLRT 93.8 / UFBoot 92 in FAMSA
    gappyout -> not stable; criterion unchanged.
  * OAF as a whole vs context: no foreign tip in 4/7 runs. FAMSA gappyout and FAMSA gt50: 2 foreign tips = the oncA-like
    units of two OAF_plus_oncA proteins (Tasi__TASs00209g09139_158-224 [also standing for TSAs00068g07497],
    Tmul__Tm4G010476_335-397). MUSCLE gt50: 27 foreign = 25 oncA-like context units + 2 human titin (TTN, HGNC:12403)
    FnIII units. Supports the replacement "the tree does not resolve the position of the family among FnIII domains".
  * Clade E (S004): no EG95/EM95 unit (named types: OAF_divergent only); Taenia and Echinococcus members in different
    synteny groups, the Echinococcus placement itself non-positional - "not syntenic" holds in the sense "not at the
    same position"; the Echinococcus position of clade E is not determined positionally.

## 5. Exact sentences for the paper

S1-28 (synteny count; key `synteny_groups_OAF_in_ge2_genera_positional = 2`):
> "Two synteny groups carry OAF loci at the same position in Taenia and Echinococcus (12-14 anchors shared with the
> T. multiceps array, conserved order), so part of the family's arrays predates the split of the two genera. There is
> no positional evidence yet for Hydatigera; the 45W/Tso31 array is shared among Taenia species (T. multiceps,
> T. saginata and T. solium)."

S1-11 (corrected from the ruled wording: "above 11 bits" is false - the SG129 hit is 11.1 bits; "the M. corti
candidates lie on scaffolds without anchors" is true for 3 of 6):
> "At the three array positions tested - two shared by Taenia and Echinococcus (SG023, SG129) and the 45W/Tso31 array
> shared among Taenia species (SG001) - the bracketed H. microstoma interval (10-15 anchors; 140-604 kb; 13-60 genes)
> contains no family locus, no gene with an FnIII-like signal and no six-frame hit above 11.1 bits (E = 6.1). A
> dispersed, diverged homologue cannot be excluded: the 12 short interval genes without a Pfam domain gave no
> confident structure model. In M. corti these positions fall beyond scaffold ends; of the six sub-threshold M. corti
> genes, three lie on scaffolds without anchors and three map to other positions (one, weakly, next to SG129)."

Generalisation (optional, if a broader statement is wanted):
> "Of the 64 synteny groups with positional OAF evidence in at least one taeniid genus, 34 have a bracketed
> H. microstoma interval (14 distinct intervals); none contains a candidate or a family locus, and three contain a
> six-frame hit of 11.1-22.1 bits, two of them inside large multi-exon genes without a signal peptide."

S1-12 (phylogeny):
> "Of 932 distinct splits in seven runs, 152 are stable (all runs, SH-aLRT >= 80 and UFBoot >= 95); 140 contain OAF
> units only. Of these, 33 are restricted to one species, 98 contain two or more Taenia species and no other genus,
> 3 contain Taenia and Hydatigera units, 2 contain Taenia, Echinococcus and Hydatigera units, and 4 contain the two
> Echinococcus species only (counting only clades not nested in another stable clade: 17, 36, 3, 2 and 2 of 60). No
> stable clade unites members of two genera that lie in the same synteny group. Named-type subfamilies supported by
> stable clades are the 16-kDa type (all 16-kDa units, five Taenia species), the second units of the 45W type, and the
> first and second units of Tso31 (four Taenia species each); the 18-kDa clade is recovered in 7 of 7 runs (minimum
> UFBoot 92) and the EG95/EM95 units are in no stable clade. The tree does not resolve the position of the family
> among FnIII domains."
> Clade E: "a stable clade of 26 unnamed OAF units of Echinococcus, Hydatigera and four Taenia species, which contains
> neither EG95 nor EM95 and whose Taenia and Echinococcus members lie at different genomic positions." (never
> "EG95-type").

## 6. Superseded statements in `SUMMARY.md` (text as it stands on 2026-12-12) and replacements

1. Headline row "Synteny groups shared across genera": "of 149 groups ... 3 contain OAF loci of >= 2 genera
   (45W/Tso31 array, Taenia + Hydatigera, weak; ...; the T. multiceps solitary-18K region, Taenia + Echinococcus,
   Hydatigera weak) and 1 contains oncA-like loci of 2 genera" -> "of 149 groups placed on T. multiceps coordinates,
   2 carry OAF loci at a positionally supported site in two genera (Taenia + Echinococcus: an unnamed OAF array, 12-14
   anchors; the T. multiceps solitary-18K region, 14 anchors, E. granulosus only); none in Hydatigera; the 45W/Tso31
   array is shared among Taenia species; 1 group carries oncA-like loci in Taenia and E. granulosus
   (`r2_synteny_groups_positional.tsv`)".
2. Headline row "Stable clades of the 7-run tree matrix" -> "152 of 932 splits stable (140 OAF-only: 33 one species,
   98 >= 2 Taenia species only, 3 Taenia + Hydatigera, 2 Taenia + Echinococcus + Hydatigera, 4 Echinococcus only);
   stable named-type clades: 16-kDa, 45W second units, Tso31 first and second units; 18-kDa recovered in 7/7 runs
   (minimum UFBoot 92); EG95/EM95 in no stable clade; position of the family among FnIII domains unresolved
   (`r2_phylogeny_stable_bipartitions.tsv`)".
3. §6 "Groups with OAF loci in >= 2 genera: 3 (SG001, SG023, SG129); with oncA-like loci in >= 2 genera: 1 (SG118 ...)"
   -> "Groups with OAF loci at positional rows (reference/strong/moderate) of >= 2 genera: 2 (SG023, SG129; Taenia +
   Echinococcus); counted over all rows 3 (SG001 adds H. taeniaeformis, inherited, 2 anchors). No group has a
   positional Hydatigera row. oncA-like: 1 (SG118), unchanged under the strict rule."
4. §6 45W/Tso31 bullet "T. asiatica and H. taeniaeformis join only through 2 shared anchors" -> add "(inherited; no
   positional evidence outside Taenia: the array is shared among T. multiceps, T. saginata and T. solium)".
5. §6 SG129 bullet: add "the H. taeniaeformis row is inherited (2 anchors); the E. multilocularis interval
   (scaffold_08, 141 kb, bracketed by 18 anchors) contains no family locus".
6. §6 "Outgroup intervals": "an interval was found for 140 of the 149 groups in H. microstoma (63 bracketed by
   anchors)" -> "... (63 bracketed group rows = 27 distinct intervals)"; "and for 15 in M. corti (10 bracketed ...)" ->
   "(10 bracketed = 5 distinct intervals, all without signal-peptide gene, FnIII-like gene, locus or hit)"; add the
   S1-11 sentence of §5 above. The M. corti clause there is already correct.
7. §7 "Not recovered in every run: ... the OAF as a whole versus the context units (4 of 7) ..." -> delete "the OAF as
   a whole versus the context units (4 of 7)" and add "The tree does not resolve the position of the family among
   FnIII domains (in three runs the smallest group containing all OAF units also contains 2 or 27 context units)."
8. §7 "Stable: ... clade E (the round-0 "EG95-type" clade; ...)" -> drop "the round-0 "EG95-type" clade"; keep
   "clade E (26 unnamed OAF units of ...; contains neither EG95 nor EM95; Taenia and Echinococcus members at different
   genomic positions)". Add a bullet "Stable bipartitions by composition" with the table of §4.4 and the nameable
   subfamilies.
9. §7 "Recovered in all 7 runs, support below the threshold: ... the 45W/Tso31 second-unit (d2) clade (min 17.5 / 31)"
   -> keep, add "without the four Tso31 second units the 45W second units form a stable clade (35 tips, min 98.0 / 99),
   and the Tso31 first and second units each form a stable clade".
10. "What the data support" 7: "... and the 45W/Tso31 array at one position in T. multiceps and T. saginata; the
    corresponding H. microstoma intervals contain no family locus (§6)" -> "Two OAF arrays sit at one anchor-defined
    position in Taenia and Echinococcus (12-14 shared anchors, conserved order), so part of the arrays predates the
    split of the two genera; the 45W/Tso31 array is shared among T. multiceps, T. saginata and T. solium. At these three
    positions the bracketed H. microstoma interval (10-15 anchors, 140-604 kb) has no family locus, no FnIII-like gene
    and no six-frame hit above 11.1 bits. No positional evidence for Hydatigera."
11. "What the data support" 8: "Three stable clades in a 7-run tree matrix: the 16-kDa orthogroup, clade E ... and a
    T. solium-only clade of partial models" -> "152 stable bipartitions (140 OAF-only): 98 span >= 2 Taenia species
    only, 5 span genera (3 Taenia + Hydatigera, 2 with all three genera), 33 are species-specific; stable named-type
    clades: 16-kDa, 45W second units, Tso31 first and second units."
12. "What the data do NOT allow": add "Cross-genus orthology of arrays from the tree: no stable cross-genus clade has
    members of two genera at the same synteny position" and "Absence from H. microstoma at a position other than the
    three tested / absence from H. diminuta (not tested)".

## 7. Discrepancies with the brief, limitations, not done

* Interval sizes per group: SG001 = 604 kb / 60 genes / 15 anchors / 2 signal-peptide genes / best hit 0 bits;
  SG023 = 140 kb / 13 / 12 / 0 / 0; SG129 = 352 kb / 30 / 10 / 0 / 11.1 bits. The brief listed 604/140/352 against the
  order SG023, SG129, SG001 (and "0, 0 and 2" signal-peptide genes / "0 / 0 / 11.1" bits in that order); the ranges
  10-15 anchors, 140-604 kb are correct.
* "no six-frame hit above 11 bits" is false (11.1 bits); use "above 11.1 bits" or "the best hit 11.1 bits, E = 6.1".
* "the M. corti candidates lie on scaffolds without anchors": 3 of 6; the other 3 map to other positions
  (MCU_005639/5641) or next to SG129 (MCU_000941, weak).
* 63 vs 70 bracketed hmic rows: 63 group rows + 7 named-array rows; 63 group rows = 27 distinct intervals.
* Taenia + Echinococcus stable bipartitions without Hydatigera: 0; both clades with Taenia and Echinococcus units also
  contain Hydatigera units.
* All other expectations confirmed (2 / 3 groups; SG118 = 1 oncA-like; 0 Hydatigera positional over all 149 groups;
  12 predicted, 0 confident structures; 152 / 56 stable splits; 18K 7/7 with min UFBoot 92; 2 and 27 foreign tips).
* Not done: H. diminuta as a second outgroup interval (not in the orthology set; round 3); new structure predictions
  (none needed: all 12 eligible genes were already predicted; the two signal-peptide genes of SG001 were not
  eligible: one has a Pfam domain, one is 277 aa). The interval six-frame search of 44 was not re-run (read from its
  output). Hydatigera members cannot be placed (fragmented assembly), so cross-genus synteny of the Taenia +
  Hydatigera clades is untestable.
* The SG023 T. multiceps track in figure H spans 3.9 Mb because its tenth right anchor is 3.5 Mb from the array; the
  figure draws all 20 anchors as in `synteny_anchors.tsv`.

## 8. Key numbers (name, value, definition, source file)

```
synteny_groups_OAF_in_ge2_genera_positional	2	groups with OAF-class loci at rows with evidence reference/strong/moderate in >= 2 genera: SG023;SG129	results/antigen_family/r2_synteny_groups_positional.tsv
synteny_groups_OAF_in_ge2_genera_all_rows	3	old definition (genera over all rows): SG001;SG023;SG129	results/antigen_family/r2_synteny_groups_positional.tsv
synteny_groups_oncA_like_in_ge2_genera_positional	1	SG118 (Taenia + E. granulosus, 16 anchors)	results/antigen_family/r2_synteny_groups_positional.tsv
synteny_groups_hydatigera_positional	0	groups (of 149) with any positional H. taeniaeformis row	results/antigen_family/r2_synteny_groups_positional.tsv
SG001_taenia_species_positional	T. multiceps;T. saginata;T. solium	Taenia species with positional rows in SG001	results/antigen_family/r2_synteny_groups_positional.tsv
synteny_groups_with_positional_OAF_ge1_genus	64	groups with >= 1 positional row carrying OAF-class loci	results/antigen_family/r2_synteny_groups_positional.tsv
hmic_interval_anchors_range	10-15	anchors bracketing the H. microstoma interval at SG001/SG023/SG129 (15/12/10)	results/antigen_family/r2_synteny_positional_absence.tsv
hmic_interval_length_range_kb	140-604	SG023 140, SG129 352, SG001 604 kb	results/antigen_family/r2_synteny_positional_absence.tsv
hmic_interval_genes	60/13/30	genes overlapping the SG001/SG023/SG129 interval	results/antigen_family/r2_synteny_positional_absence.tsv
hmic_interval_fnIII_like_genes	0	genes with an FnIII-like unit, Pfam fn3/E-set domain or overlapping hit >= 10 bits, 3 intervals	results/antigen_family/r2_synteny_interval_genes.tsv
hmic_interval_best_6frame_bits	11.1	best interval six-frame hit (SG129, OAFhtA, E 6.1, intergenic); SG001, SG023: none	results/antigen_family/r2_synteny_positional_absence.tsv
hmic_interval_structures	12 predicted / 0 pLDDT>=70 / 0 OAF-like	Pfam-less interval genes <= 250 aa (SG001 10, SG129 2)	results/antigen_family/r2_synteny_positional_absence.tsv
hmic_bracketed_groups_all	63 (27 distinct)	bracketed H. microstoma group intervals (of 140 found)	results/antigen_family/r2_synteny_outgroup_summary.tsv
hmic_bracketed_groups_positional_OAF	34 (14 distinct)	of the 64 groups with positional OAF evidence; candidate 0, family locus 0, six-frame >= 10 bits 11 (3 distinct)	results/antigen_family/r2_synteny_outgroup_summary.tsv
mcor_bracketed_groups	10 (5 distinct)	all empty	results/antigen_family/r2_synteny_outgroup_summary.tsv
mcorti_six_subthreshold_without_anchor	3	MCU_013283, MCU_013220, MCU_014664	results/antigen_family/r2_synteny_mcorti_gene_positions.tsv
stable_splits	152	stable splits (all >= 2 tips); 56 >= 4 tips; 72 maximal	results/antigen_family/r2_phylogeny_stable_bipartitions.tsv
stable_OAF_only	140	of which OAF units only	results/antigen_family/r2_phylogeny_stable_bipartitions.tsv
stable_OAF_species_specific	33	OAF-only, one species (maximal 17)	results/antigen_family/r2_phylogeny_stable_bipartition_counts.tsv
stable_OAF_within_Taenia_ge2_species	98	OAF-only, >= 2 Taenia species, no other genus (maximal 36)	results/antigen_family/r2_phylogeny_stable_bipartition_counts.tsv
stable_OAF_ge2_Taenia_species	103	OAF-only, >= 2 Taenia species, any composition	results/antigen_family/r2_phylogeny_key_numbers.tsv
stable_OAF_Taenia_Hydatigera	3	OAF-only, Taenia + Hydatigera	results/antigen_family/r2_phylogeny_stable_bipartition_counts.tsv
stable_OAF_Taenia_Echinococcus_only	0	OAF-only, Taenia + Echinococcus without Hydatigera	results/antigen_family/r2_phylogeny_stable_bipartition_counts.tsv
stable_OAF_Taenia_Echinococcus_Hydatigera	2	S004 (clade E), S005	results/antigen_family/r2_phylogeny_stable_bipartition_counts.tsv
stable_OAF_Echinococcus_ge2_species	4	OAF-only, E. granulosus + E. multilocularis only	results/antigen_family/r2_phylogeny_stable_bipartition_counts.tsv
stable_cross_genus_same_synteny_group	0	stable cross-genus clades with members of two genera in one synteny group	results/antigen_family/r2_phylogeny_stable_bipartitions.tsv
refclade_18K	7/7 recovered, 6/7 above threshold, min SH 93.8 / UFB 92	not stable by the pre-set rule	results/antigen_family/r2_phylogeny_reference_clade_checks.tsv
refclade_OAF_all	4/7; foreign 2 (FAMSA x2, oncA units of OAF_plus_oncA proteins), 27 (MUSCLE gt50: 25 oncA-like + 2 TTN)	OAF vs context	results/antigen_family/r2_phylogeny_reference_clade_checks.tsv
```
(Full machine-written lists: `r2_synteny_key_numbers.tsv`, `r2_phylogeny_key_numbers.tsv`.)
