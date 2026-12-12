<!-- Rendered by workflow/11_integration/10_render_synthesis.py from synthesis_template.md.
     Do not edit SYNTHESIS.md by hand: every number comes from results/integrated/key_numbers.tsv. -->
# The *Taenia solium* adhesome, rebuilt around genes and loci: integrated results brief

Status: integration of modules 01–10 (data, library, domains, adhesome, orthology, antigen family, expression).
The genome-wide translated search and locus calling (modules 03/04/07) are still running; every locus-level
result below is marked **pending**. All numbers are taken from `results/integrated/key_numbers.tsv`, which records
for each number its definition, source file and producing script.

## 1. Question

Which adhesion-related proteins does *T. solium* encode? Which of them are surface-exposed, lineage-specific,
lacking host homologues, and expressed in the invasive (egg/oncosphere) or activating larval stages? And which
claims of the 2024 draft survive when genes, rather than BLAST high-scoring segment pairs, are counted?

The 2024 draft counted BLASTX HSPs against a keyword-defined UniProt library (about 1,066,030 sequences;
228,995 filtered HSPs across three assemblies). HSP counts scale with how many proteins a family has
in the database and with how many segments a gene produces, so they cannot measure gene content. This brief
reports genes and loci instead.

## 2. Data and methods (enough to judge validity)

**Genomes and gene sets.** The primary gene set is WormBase ParaSite 19 *T. solium* PRJNA170813 (2013 Mexican
isolate): 12,356 protein-coding genes on a 122.4 Mb assembly (N50
68 kb). Three further assemblies are used: GCA_001870725.1 (Mexico, same isolate; its
GenBank annotation has 11,854 genes; NCBI FCS-GX removed 297 contaminant sequences, mostly pig),
GCA_002082475.1 (Huancayo, Peru; N50 39.8 kb) and GCA_002221735.1 (Peru; N50
44 kb; see C20 below for its inconsistent provenance labels). Genome completeness (compleasm,
metazoa_odb12) is 68.3–70.83 % for all four.
For comparison there are 15 one-protein-per-gene sets: 6 other Taeniidae, *Hymenolepis microstoma*,
*Mesocestoides corti*, *Schistosoma mansoni*, *Schmidtea mediterranea*, *Macrostomum lignano*, human and pig
(UniProt 2026_04). Protein-mode completeness is 56-76 % in the Taeniidae
(*T. solium* 69.05 %). The *M. lignano* set is 78.72 % duplicated.

**Reference library** (module 02; used by the pending genome search). It was rebuilt from UniProtKB 2026_04 by logged
REST queries, combining corrected name queries continuous with the 2024 keywords, Pfam 39.0 signatures of 22
adhesion families, and 37 curated positive controls. It holds 2,024,983 accessions
(1,966,162 unique sequences), clustered to 1,013,880 / 627,922 / 444,769 representatives at
90/70/50 % identity. The production search uses the 50 % set. *T. solium* entries (318) are searched
separately as a positive control. Families are defined in `config/adhesion_families.tsv`. In this integration,
integrin-α Ig-like domains 2/3 (PF20805/PF20806) were added there: they had been missing, and flatworm α chains carry
only these domains. The library was not rebuilt, because 19,848 of
20,460 UniProt proteins carrying these domains are already in it and labelled integrin.

**Domain-defined adhesome** (module 08). Domains were called with Pfam 39.0 GA cut-offs on all proteomes, plus
InterProScan 5.78-109.0 (SMART, PROSITE, CDD, PANTHER) on a uniformly selected candidate set. Topology combines DeepSig
1.2.5 and TMbed 1.0.2 signal peptides, TMbed transmembrane helices, and PredGPI (≥ 0.70, only with a signal peptide);
cross-species counts use a uniform DeepSig + hydropathy topology. Two sets are defined:
- *Permissive*: at least one adhesion family at any evidence level.
- *Strict*: a high-confidence family (Pfam GA, an InterPro member database, or canonical antigen-family membership)
  **and** an adhesion architecture class (classical CAM, ECM component, lectin, junction-cytoplasmic, adhesion GPCR,
  oncosphere-antigen family).

A gene is a *surface candidate* when its adhesion-type domain is predicted to lie outside the cell.

**Oncosphere-antigen family (OAF)** (module 10; canonical definition, §4). A protein is a member when it hits a
prototype-group HMM at E ≤ 1e-5 **and** scores higher against curated family seeds than against 457 generic FnIII
proteins from human, pig and three non-cestode flatworms (reciprocal margin > 5 bits). Loci were also called on the
genomes independently of gene models (miniprot plus a six-frame HMM search), and gene models were curated with egg
RNA-seq (HISAT2).

**Orthology and host similarity** (module 09). OrthoFinder 3.2 was run on 14 species
(93.7 % of genes placed in orthogroups). Phyletic classes are called by orthogroup and
independently by DIAMOND presence/absence; the "robust" class is the older of the two. Host similarity uses DIAMOND
`--ultra-sensitive` against human and pig: *none* means no hit at E ≤ 1e-5, and *high identity* means ≥ 60 % identity
over ≥ 70 % of both proteins. The shared-peptide heuristic is calibrated against shuffled proteomes.

**Expression** (module 06). All 33 public *T. solium* RNA-seq runs were quantified with salmon 1.10.3
against WBPS19 transcripts with genome decoys:
- egg: 2 runs;
- cyst activation time course: 21 runs;
- scolex / vesicular / racemose bladder wall: 9 runs;
- Chinese cysticercus: 1 run.

DESeq2 1.42 with ashr shrinkage was used, always within a single study. The egg libraries map at
1.4-1.6 % (stool bacteria dominate), and no oncosphere-only or adult sample exists.

**Integration** (this module).
- **One canonical OAF definition.** The module-08 class and strict/surface rules were re-applied by importing their
  code verbatim. Every gene whose family labels did not change reproduced module 08 exactly (7,896/7,896).
- **Sequence-validated crosswalk** between the two *T. solium* annotations, using DIAMOND plus minimap2 placement of
  each GenBank CDS on the WBPS genome.
- **Curated module-10 models** replace mis-annotated WBPS models wherever the curated model is complete.
- **A cross-module audit** (`consistency_issues.tsv`, 34 items).

## 3. Findings

### F1. The adhesome is modest and not expanded in Taeniidae or *T. solium* (evidence: moderate)
*T. solium* has 356 permissive and 163 strict adhesome genes
(288.1 and 131.9 per 10,000 genes). Strict classes:
- classical CAM: 91 (cadherins 42, protocadherins
  11, integrins 5);
- oncosphere-antigen family: 34;
- ECM: 22;
- junction-cytoplasmic: 9;
- lectin: 6;
- adhesion GPCR: 1.

Strict-adhesome rates span 121.9-164.0 per 10k in the Taeniidae and
97.9-172.9 in the other flatworms. log2(Taeniidae / other flatworms) is
0.04 (strict) and 0.13
(permissive). The *T. solium* z-score against the 11 other flatworm sets is -0.74. Against the
hosts the log2 ratio is -1.35, i.e. the taeniid adhesome is about 2.5× smaller.

Of these, 217 permissive and 131 strict genes are surface candidates
(182 / 108 under the conservative signal-peptide rule;
14 genes cannot be called because their model is N-terminally incomplete or disputed). Using the
curated module-10 models where available gives the same totals (217 / 131)
but a slightly different set (two OAF genes gain a signal peptide from the curated model and two lose one; item C05 in §9).

*Caveats*: domain presence is not adhesive function, since Ig, FnIII, EGF, VWA and CUB modules are promiscuous.
Gene-set completeness differs between species (56–86 % among flatworms), so differences under twofold are not
interpreted. Files: `comparative_stats_canonical.tsv`, `family_counts_by_species_canonical.tsv`.

### F2. The only Taeniidae-specific expansion is the oncosphere-antigen family (evidence: strong for presence/absence, weak for copy number)
The table below gives canonical OAF members per gene set. The "Oncosphere antigen A"-like FnIII proteins are counted
separately because they are not members.

| gene set | OAF members (canonical) | oncA-like FnIII | module-08 label (old) |
|---|---|---|---|
| T. solium (WBPS) | 34 | 18 | 55 |
| T. solium (GenBank annot.) | 31 | 17 | 51 |
| T. saginata | 45 | 49 | 96 |
| T. asiatica | 51 | 40 | 99 |
| T. multiceps | 67 | 64 | 132 |
| H. taeniaeformis | 28 | 19 | 48 |
| E. multilocularis | 15 | 2 | 16 |
| E. granulosus | 23 | 13 | 35 |
| H. microstoma | 0 | 0 | 0 |
| M. corti | 0 | 3 | 5 |
| S. mansoni | 0 | 0 | 0 |
| S. mediterranea | 0 | 0 | 0 |
| M. lignano | 0 | 0 | 0 |
| human | 0 | 0 | 0 |
| pig | 0 | 0 | 0 |

OAF rates are 14.1-53.6 per 10k genes in the 7 taeniid sets and 0.0-0.0 in
every non-taeniid set (Cliff's δ = 1.0; exploratory Mann–Whitney BH q = 0.051).

*T. solium* is not an outlier among the Taeniidae (z = 0.55). The core-locus counts per *T. solium* assembly,
called independently of gene models, are:

| assembly | core loci | complete ORFs |
|---|---|---|
| WBPS | 52 | 15 |
| GCA Mexico | 57 | 19 |
| Huancayo | 43 | 14 |
| Peru (GCA_002221735.1) | 45 | 16 |

Most members are divergent paralogues. The named vaccine-antigen groups are few in WBPS:

| group | loci |
|---|---|
| OAF18 (TSOL18) | 1 (1 complete) |
| OAF16 (TSOL16) | 1 (1 complete) |
| OAF31 (Tso31) | 3 (1 complete) |
| OAF45W (TSO45) | 4 (1 complete) |
| divergent | 43 (11 complete) |

The "Oncosphere antigen A"-like group is a separate FnIII group. It numbers 18 in *T. solium*
(1.9-51.2 per 10k in Taeniidae) and also occurs in *M. corti*, so it is cestode-wide rather
than taeniid-specific.

FnIII genes outside the OAF number 78 and are not expanded (log2 0.84,
call: unremarkable).

*Caveats*:
- The family is homology-defined from taeniid seeds, so detection is biased toward Taeniidae. It is absent only from
  the genomes searched (one per non-taeniid family).
- The *T. solium* copy number is unresolved. The assemblies are contig-level, near-identical paralogues collapse (most
  published TSO45 genes and TSOL16B are not assembled), and 10–20 loci per assembly lie at contig edges.

Files: `results/antigen_family/`, `antigen_family_reconciliation.tsv`.

### F3. Lectins and adhesion GPCRs are depleted, and the depletion is parasitic-flatworm-wide (evidence: moderate)
*T. solium* has:
- 6 high-confidence lectin genes;
- 1 complete adhesion GPCR (GAIN/GPS + 7TM).

C-type lectins occur at 1.7-6.0 per 10k in the Taeniidae against a host mean of
40.8. Families called depleted relative to both free-living flatworms and hosts:
- strict: adhesion_gpcr, claudin, lectin_ctype, tsp1, cub, ldla;
- permissive: claudin, lectin_ctype, cub, vwa.

In each case *H. microstoma*, *M. corti* and *S. mansoni* are equally low. *Caveat*: 7 vs 5 gene sets, and the
statistics are exploratory.

### F4. No adhesion gene is a near-copy of a host protein; parasite-specific adhesion genes are essentially the OAF (evidence: strong)
Host-similarity classes in the permissive adhesome:

| class | genes |
|---|---|
| no detectable host homologue | 111 |
| remote / domain-level | 196 |
| moderate | 49 |
| high identity, full length | 0 |

Genome-wide, 4998 (40.4 %) genes have no detectable host homologue. 32 / 34 OAF members have no
detectable host homologue. The two exceptions, TsM_000655300, TsM_001163500, are borderline members.

Applying module 09's own rule to the canonical set (robustly cestode-or-narrower and no host homologue) gives
47 genes:
- 32 OAF members;
- 8 oncA-like FnIII proteins;
- 7 others: TsM_000497000 (fn3), TsM_000593100 (fn3), TsM_000869800 (fn3), TsM_000925100 (collagen), TsM_001007500 (fn3), TsM_001038000 (fn3), TsM_001169900 (fn3).

With the OAF and the oncA-like group excluded, adhesion genes are **not** enriched among lineage-specific genes when
compared with other Pfam-annotated genes (7/305 vs 1.6 %; OR 1.427; p = 0.35). The apparent excess with only the OAF
excluded (15/322 vs 1.6 %; OR 2.968; p = 0.00047) comes from the oncA-like group. Including the OAF (47/356 vs 1.6 %; OR 9.24; p = 4e-25)
is circular.

39 adhesome genes exceed the shared-peptide null, mostly through collagen
Gly-X-Y repeats. This is a crude indicator, not an epitope prediction.

### F5. Stage expression: TSOL18 is egg-specific; the family as a whole is not uniformly oncosphere-restricted (evidence: weak beyond TSOL18)
TSOL18 has 2766 TPM in the eggs, and at most 0.13 TPM in any cyst group. Its exon-RPM
on the curated model is 240 / 254. Spliced reads support the curated 3-exon,
130-aa model, not the 151-aa WBPS model.

Of the 34 OAF members, 16 / 34 have egg transcript evidence. Of the WBPS core loci,
18 have > 1 exon-RPM in at least one egg library, but only
9 do in both, and 7 are expressed only in cysts.

Among surface candidates, 96 / 217 are egg-detected, close to the genome-wide background of
42.8 %, so there is no enrichment. 29 / 217 respond to cyst activation.

*Caveats*:
- The two egg libraries are made from 2 stool-derived eggs each, with ~1.5 % parasite reads, and the replicates
  disagree (TSOL16 0.15 vs 82 exon-RPM).
- Zero egg reads is not evidence of absence.
- 23 adhesome genes have salmon TPMs that are unreliable because of their gene model;
  these are flagged in the master table.

### F6. Annotation quality limits gene-level claims at the antigen loci (evidence: strong)
At the 15 WBPS OAF loci with a complete curated model, the WBPS19 model is:
- correct: 3;
- correct introns but different ends: 2;
- wrong exon boundaries: 9;
- merged with a neighbour: 1.

22 OAF loci have no gene model at all. The master table uses curated models for
12 genes.

The locus-tag crosswalk between the two annotations is wrong or incomplete for 15
of 11,805 links (0.13 %). One of these is
TSOL18: GenBank TSMEX_007196 is a 434-aa fusion model whose residues 1–119 are identical to TSOL18 (exons 1–2 of
TsM_000390400) and whose residues 130–434 are identical to TsM_000955400, 8 kb downstream on the same contig. The
identifier route linked it to the downstream gene only, so module 08 reported TSOL18 as having no GenBank counterpart,
and module 10 described the GenBank model as carrying the same 3'-UTR error as WBPS; neither is correct.

12 further links are paralogue-ambiguous. A sequence-validated crosswalk
replaces the original (table below).

Variation between isolates cannot be resolved. Complete OAF models give 2 SNVs in 14,318 bp of CDS (26/28 comparisons identical) between
Mexican and Peruvian assemblies, against 2 SNVs in 8,082 bp between two assemblies of the same isolate.

| metric | n | fraction |
|---|---|---|
| relation:ambiguous_paralog | 12 | 0.1 % |
| relation:confirmed_variant | 2211 | 18.65 % |
| relation:gb_spans_multiple_wbps_genes | 8 | 0.07 % |
| relation:identical | 9566 | 80.7 % |
| relation:locus_tag_only | 1 | 0.01 % |
| relation:new_link | 37 | 0.31 % |
| relation:no_wbps_counterpart | 10 | 0.08 % |
| relation:relinked | 9 | 0.08 % |
| gb_genes_total | 11854 | 100.0 % |
| locus_tag_links_to_existing_wbps_gene | 11805 | 99.59 % |
| locus_tag_links_wrong_or_incomplete | 15 | 0.13 % |
| locus_tag_links_wrong | 10 | 0.08 % |
| locus_tag_links_partial_gb_spans_multiple_wbps_genes | 5 | 0.04 % |
| locus_tag_links_unverified | 1 | 0.01 % |
| locus_tag_links_uncertain_paralog | 12 | 0.1 % |
| locus_tag_links_confirmed | 11777 | 99.76 % |
| gb_genes_cds_mapped_to_wbps_genome | 11848 | 99.95 % |
| wbps_genes_with_validated_gb_counterpart | 11820 | 95.66 % |
| wbps_genes_counterpart_changed_vs_original | 63 | 0.51 % |

### F7. Transparent candidate tiers: Tier 1 is the oncosphere-antigen family and nothing else (evidence: as strong as the weakest criterion, the egg data)
Each gene is tested against five criteria:
- **C1**: strict adhesome.
- **C2**: predicted extracellular or surface (curated models where used).
- **C3**: no detectable host homologue.
- **C4**: robustly cestode-or-narrower.
- **C5**: egg transcript evidence (salmon TPM ≥ 1 or module-10 exon-RPM ≥ 1 in ≥ 1 egg library) **or** induction on
  cyst activation.

Tiers:
- **Tier 1**: all five criteria, **14 genes, of which 14 are OAF members**.
- **Tier 2**: exactly one criterion failed, 21 genes (13 OAF).
- **Tier 3**: two failed, with C3 or C4 met, 32 genes (5 OAF).

Tier 1 genes:

| gene_id | named_antigen | group | architecture | aa (curated if used) | egg_detected | egg RPM r1 | egg RPM r2 | activation_direction | caveats |
|---|---|---|---|---|---|---|---|---|---|
| TsM_000120000 |  | divergent | OncoAg | 160 | yes | 91.33 | 73.28 | ns | salmon TPM unreliable (wrong model) |
| TsM_000130200 | TSOL16A | OAF16 | SP-OncoAg | 133 | no | 0.146 | 81.938 | ns |  |
| TsM_000308000 |  |  | SP-OncoAg-GPI | 58 | yes |  |  | ns |  |
| TsM_000334200 |  | divergent | OncoAg-TM | 180 | yes | 3.692 | 42.316 | ns | salmon TPM unreliable (wrong model) |
| TsM_000390400 | TSOL18 | OAF18 | SP-OncoAg-fn3? | 130 | yes | 240.032 | 254.383 | ns | salmon TPM unreliable (wrong model) |
| TsM_000406700 |  |  | SP-OncoAg-fn3?-FN3*-GPI | 149 | yes |  |  | ns |  |
| TsM_000621200 |  |  | SP-OncoAg-GPI | 155 | yes |  |  | ns |  |
| TsM_000778800 |  | divergent | SP-OncoAg | 127 | yes | 0.194 | 136.666 | down | salmon TPM unreliable (wrong model) |
| TsM_000794200 | TSO45-like (probable pseudogene) | OAF45W | SP-OncoAg-FN3*-fn3?-FN3*-GPI | 239 | yes | 22.347 | 0.442 | ns | probable pseudogene / disrupted ORF (module 10); salmon TPM unreliable (wrong model) |
| TsM_000819700 |  | OAF31 | SP-OncoAg-fn3 | 124 | yes | 0.146 | 0.044 | ns | probable pseudogene / disrupted ORF (module 10); locus at contig edge (model may be partial); salmon TPM unreliable (wrong model) |
| TsM_000885400 |  | divergent | SP-OncoAg-GPI | 177 | yes | 44.305 | 1.281 | ns |  |
| TsM_001033500 |  | divergent | SP-OncoAg-fn3?-FN3*-GPI | 208 | no | 0.0 | 0.0 | mixed | salmon TPM unreliable (wrong model) |
| TsM_001089500 | TSO45-4B (contig edge) | OAF45W | SP-OncoAg | 180 | yes | 0.049 | 0.0 | ns | locus at contig edge (model may be partial) |
| TsM_001089600 | TSO45-like (contig_01377) | OAF45W | SP-OncoAg-FN3*-fn3-GPI | 253 | yes | 0.0 | 63.828 | ns |  |

Tier 1 therefore consists of the known vaccine antigens TSOL18, TSOL16A and three TSO45-type genes, plus 9 uncharacterised
OAF paralogues. Two of the 14 (TsM_000794200, TsM_000819700) are probable pseudogenes according to module 10.
Tso31 drops to Tier 2 because it has no egg reads.

The non-OAF genes in Tier 2, listed below, fail exactly one criterion. Three are cestode-specific secreted FnIII
proteins outside the strict architecture classes, one is a taeniid-specific collagen predicted intracellular, and
four are widespread.

| gene_id | failed_criteria | architecture | architecture_class | protein_length | phyletic_class_robust | max_stage_group_CROSS_STUDY |
|---|---|---|---|---|---|---|
| TsM_000148100 | C4_lineage | FN3*-fn3-FN3*x2-TM | classical_cam | 893.0 | widespread | cyst_noncultured_china |
| TsM_000593100 | C1_strict | SP-fn3?-FN3* | secreted_with_adhesion_module | 186.0 | cestode_specific | cyst_activated_6h_nonevaginated |
| TsM_000869800 | C1_strict | SP-FN3*x2 | secreted_with_adhesion_module | 795.0 | cestode_specific | cyst_noncultured |
| TsM_001038000 | C1_strict | SP-fn3?x2-FN3* | secreted_with_adhesion_module | 277.0 | cestode_specific | egg |
| TsM_000554300 | C4_lineage | SP-VWC-Collagenx5-IPR000885* | ecm_component | 1308.0 | widespread | cyst_noncultured |
| TsM_000925100 | C2_surface | Collagenx5-collagen?-Collagenx7 | ecm_component | 1168.0 | taeniid_specific | egg |
| TsM_001131300 | C4_lineage | SP-Ig_2-Ldl_recept_a | ecm_component | 269.0 | widespread | egg |
| TsM_001172100 | C4_lineage | CA*-TM | classical_cam | 313.0 | flatworm_specific | egg |

Sensitivity of Tier 1 to each criterion and to known data weaknesses:

| variant | description | n_tier1 | n_OAF | n_non_OAF | lost_vs_baseline | gained_vs_baseline |
|---|---|---|---|---|---|---|
| baseline | as defined | 14 | 14 | 0 | 0 | 0 |
| drop_C1_strict | criterion C1_strict not required | 17 | 14 | 3 | 0 | 3 |
| drop_C2_surface | criterion C2_surface not required | 18 | 17 | 1 | 0 | 4 |
| drop_C3_no_host | criterion C3_no_host not required | 14 | 14 | 0 | 0 | 0 |
| drop_C4_lineage | criterion C4_lineage not required | 18 | 14 | 4 | 0 | 4 |
| drop_C5_stage | criterion C5_stage not required | 24 | 24 | 0 | 0 | 10 |
| C5_salmon_only | egg evidence from salmon TPM only (ignore module-10 exon RPM of mis-modelled genes) | 13 | 13 | 0 | 1 | 0 |
| C5_egg_both_libraries | egg TPM >= 1 in BOTH egg libraries (or activation-induced) | 8 | 8 | 0 | 6 | 0 |
| C5_egg_only | egg evidence only (activation induction not accepted) | 13 | 13 | 0 | 1 | 0 |
| C5_activation_only | activation induction only (egg libraries ignored) | 1 | 1 | 0 | 13 | 0 |
| C2_unknown_as_yes | surface 'unknown' (N-terminally incomplete or disputed models) counted as surface | 15 | 15 | 0 | 0 | 1 |
| C2_conservative_sp | conservative SP rule (both local tools, or one + UniProt SignalP) | 11 | 11 | 0 | 3 | 0 |
| C2_wbps_models_only | WBPS19 models only (curated module-10 models ignored) | 13 | 13 | 0 | 1 | 0 |
| C1_strict_uniform | strict call with the uniform cross-species topology | 14 | 14 | 0 | 0 | 0 |
| C1_permissive | permissive adhesome instead of strict | 17 | 14 | 3 | 0 | 3 |
| C3_allow_remote | remote / domain-level host similarity allowed | 14 | 14 | 0 | 0 | 0 |
| C4_orthogroup_only | lineage-specific by orthogroup only | 14 | 14 | 0 | 0 | 0 |
| C4_diamond_only | lineage-specific by DIAMOND presence/absence only | 14 | 14 | 0 | 0 | 0 |
| C4_neodermata | lineage up to Neodermata accepted | 14 | 14 | 0 | 0 | 0 |
| C4_taeniid_or_narrower | only Taeniidae-or-narrower lineages | 12 | 12 | 0 | 2 | 0 |
| module08_definitions | module-08 strict/surface calls (old OAF definition, WBPS models) | 13 | 13 | 0 | 1 | 0 |
| exclude_moderate_OAF | OAF members of moderate confidence (5-20 bits over background) excluded | 14 | 14 | 0 | 0 | 0 |

How Tier 1 responds to each change:
- **Insensitive** to the host and lineage definitions and to the strict-call topology.
- **Most sensitive to the stage criterion**: 8 genes if both egg libraries must agree, 24 if the criterion is
  dropped, 1 if only activation counts.
- **Sensitive to signal-peptide calls on truncated models**: the conservative signal-peptide rule removes 3 genes.

No variant admits a non-OAF gene unless the strict, surface or lineage criterion itself is removed. The criteria
favour antigen-like features (secreted, lineage-restricted, egg-expressed). Tier 1 should therefore be read as
"the OAF members with the best support", not as an independent discovery of adhesins.

## 4. Reconciliation of module disagreements (old → new)

Canonical OAF definition = module 10. It is the most rigorous: it has an explicit negative set and a reciprocal test,
it was applied to genomes as well as proteomes, and it separates the oncA-like group. Of the 60
*T. solium* genes called by any module:
- 34 are members;
- 18 are oncA-like FnIII;
- 6 are generic FnIII;
- 2 are other.

Only 32 were called by all three modules.

Two concrete weaknesses of the canonical rule were found and are flagged, not fixed:
- **The reciprocal test is whole-protein**, so membership flips with gene-model extent: TSMEX_008042 vs TsM_001169900,
  and TSMEX_011772 vs TsM_001221200, are the same loci in two annotations.
- **Prototype-group labels are not orthology.** Module 10 reports 13 "OAF18-type" loci in *T. multiceps* as an
  expansion of the TSOL18 type, while its own supported 18-kDa clade contains exactly one *T. multiceps* protein. Such
  labels come from the best prototype HMM, which is unreliable for divergent members, so only the tree clades are used
  here for type assignments (item C27).
- **Within module 10**, 8 protein members have no overlapping genomic core locus, and 4 core loci overlap models that
  fail the protein test. One of these is TsM_000955400, whose N-terminal FnIII is only ~29 % identical to TSOL18 over 126 aa (so it is a paralogue, not a duplicate TSOL18 model).

Every number that changed:

| name | old (module) | new (canonical) | definition |
|---|---|---|---|
| oaf_members__tsol_wbps | 55 | 34 | canonical OAF proteins (module 10) |
| oaf_members__tsol_gb | 51 | 31 | canonical OAF proteins (module 10) |
| oaf_members__tsag | 96 | 45 | canonical OAF proteins (module 10) |
| oaf_members__tasi | 99 | 51 | canonical OAF proteins (module 10) |
| oaf_members__tmul | 132 | 67 | canonical OAF proteins (module 10) |
| oaf_members__htae | 48 | 28 | canonical OAF proteins (module 10) |
| oaf_members__emul | 16 | 15 | canonical OAF proteins (module 10) |
| oaf_members__egra | 35 | 23 | canonical OAF proteins (module 10) |
| oaf_members__mcor | 5 | 0 | canonical OAF proteins (module 10) |
| adhesome_strict | 167 | 163 | strict adhesome (high-confidence family AND adhesion architecture class) |
| adhesome_strict_uniform | 160 | 155 | strict, uniform cross-species topology (DeepSig + KD) |
| adhesome_surface_strict | 132 | 131 | surface candidates, strict |
| adhesome_onco_class | 40 | 34 | genes in the OAF architecture class |
| adhesome_surface_conservative_strict | 109 | 108 | as above, strict |
| fn3_outside_oaf_tsol | 57 | 78 | FnIII-carrying genes outside the OAF (permissive) |
| parasite_specific_tier1 | 43 | 47 | adhesome genes robustly cestode-or-narrower AND no host homologue (module-09 Tier 1 rule) |
| parasite_specific_tier1__OAF_member | 40 | 32 | of these, OAF_member |

## 5. The 2024 draft, claim by claim

| 2024 claim | verdict | evidence (this study) |
|---|---|---|
| Title: genome/transcriptome-scale mapping reveals "a redundant fibronectin-like arsenal" | supported in modified form | One taeniid-restricted family of small secreted/GPI FnIII-like antigens (34 genes in WBPS; 52 genomic loci) is multi-copy; FnIII proteins in general are not expanded (78 genes, unremarkable). F2 |
| Title: "potentially driving early host attachment" | untestable | No functional or localisation data; adhesive function of OAF proteins is not shown (TSOL18 antibodies are protective, which is not evidence of adhesion) |
| "Three assemblies and one larval transcriptome (PRJNA170813)" | not supported | PRJNA170813 is the 2013 genome project; the "transcriptome" CDS/mRNA sets are predicted gene models, not RNA-seq. Real RNA-seq (33 runs) is now used; no oncosphere-only sample exists |
| Library of 1,066,030 sequences "built from Pfam clans and InterPro entries" | not supported / irreproducible | Archived 2024 scripts and the keyword list show name queries; no query or release recorded; several keywords matched nothing ('Adhesion GPCr', 'Plekstrin Homology Domain'); the validated vaccine antigens were absent. Rebuilt library: 2,024,983 accessions, all queries logged |
| Methods: qcovhsp & scovhsp ≥ 70 %; best HSP = highest bitscore | not supported | The executed scripts (legacy/notion_2024) applied no coverage filter, ran BLASTX at default E = 10 with 500 targets per contig, and the "best HSP" step picked the shortest alignment |
| "228,995 filtered HSPs, 50.84 % fibronectin, lectin, cadherin, adhesion" | not meaningful | HSPs count alignment segments, not genes; per-gene counts: FnIII-carrying 78 + 34 OAF, high-confidence lectins 6; F1 |
| Dystrophin/integrins/protocadherins have the highest "normalised densities" | not supported | Dystrophin is not an adhesion family; dividing hits by database family size is not a gene-content measure; integrins = 5 genes, unremarkable among flatworms |
| Abstract: "secreted FN-III paralogues ... as priority vaccine or drug targets" | supported in modified form | The secreted/GPI FnIII paralogues are the OAF (25 / 34 predicted secreted/surface; 32 / 34 without host homologue); the known vaccine antigens belong to it; Tier 1 = 14 OAF genes. Priority status of uncharacterised paralogues is a hypothesis; "drug target" untested. F2, F7 |
| Abstract: "abundant lectins" | not supported | 6 high-confidence lectin genes; C-type lectins depleted (1.7-6.0 per 10k vs hosts 40.8). F3 |
| Abstract: "adhesion GPCRs as priority targets" | not supported | 1 complete aGPCR, conserved in hosts, low expression, family depleted. F3 |
| Fibronectin-like sequences "display both abundance and alignment robustness" across assemblies; shared patterns indicate intraspecific diversity | not supported / untestable | Abundance is a database-size artefact; isolate differences at OAF loci are at the assembly-error floor (2 SNVs in 14,318 bp of CDS (26/28 comparisons identical) vs 2 SNVs in 8,082 bp same-isolate); genome-wide cross-assembly comparison **pending** |
| Transcriptomic data "also contained alignments to these categories" | not meaningful | Gene models of the same genome are not independent evidence; stage expression now from RNA-seq (F5) |

## 6. Proposed headline and supporting claims

**Headline.** A gene-level census of the *T. solium* adhesome finds a modest, typical flatworm repertoire with
parasitic-flatworm-wide losses. The one lineage-specific innovation is the taeniid oncosphere-antigen FnIII family.
Its members, which include the TSOL18/TSOL16/TSO45 vaccine antigens, are the only adhesion-type genes that are
predicted secreted or surface, lack host homologues, are lineage-restricted and are expressed in the egg.

Supporting claims, each with its main caveat:

1. **The adhesome is not expanded in Taeniidae** (F1).
   - Caveat: gene-set completeness varies (56–86 %); domain-defined families are promiscuous.
2. **The OAF is the only Taeniidae-specific expansion**: 14.1-53.6 vs 0.0-0.0
   per 10k genes; it is absent from the non-taeniid genomes searched; the oncA-like group is separate (F2).
   - Caveat: the family is homology-defined from taeniid seeds; *T. solium* copy number is unresolved.
3. **Lectins and adhesion GPCRs are depleted, not abundant, and the depletion is shared with other parasitic
   flatworms** (F3).
   - Caveat: few gene sets; the statistics are exploratory.
4. **No adhesion gene is a near-copy of a host protein; the parasite-specific adhesion genes are the OAF (plus the
   oncA-like group)** (F4).
   - Caveat: "no detectable homologue" is a sensitivity-limited call, and short or fragmentary models inflate it.
5. **Prioritisation with explicit criteria returns only OAF members** (14 Tier 1), anchored by
   TSOL18, whose egg-specific expression and curated 130-aa structure are directly supported by spliced reads (F5–F7).
   - Caveat: the egg libraries are poor; Tier 1 changes from 8 to 24 genes with the stage criterion.

## 7. Limitations
- **Assemblies.** All four *T. solium* assemblies are contig-level (N50 39.8–166 kb,
  ~70 % complete). Near-identical paralogues are collapsed or fragmented, so OAF copy numbers are lower bounds with
  unknown error. Provenance labels of the Peruvian assemblies are inconsistent between sources.
- **Annotation.** The WBPS19 models are CDS-only 2013 models, frequently wrong at antigen loci (F6). "No signal
  peptide" on an N-terminally incomplete model is *unknown* (14 genes).
- **Egg RNA-seq.** There are 2 libraries from stool-derived eggs with ~1.5 % parasite reads and 3' bias, with poor
  replicate agreement. There is no oncosphere-only, activated-oncosphere or adult sample. Cross-study comparisons are
  confounded by study, platform, library chemistry and host.
- **Detection bias.** Homology-defined families find what resembles known proteins. The OAF is defined from taeniid
  seeds, so its taeniid restriction is partly circular; its absence outside Taeniidae rests on one genome per
  non-taeniid family. Divergent, genuinely novel adhesins would be missed by every method used here.
- **Prediction, not measurement.** Signal peptides, transmembrane segments and GPI anchors are predictions from two
  tools each (SignalP 6, Phobius, TMHMM, DeepTMHMM and NetGPI require licences and were not used). Architecture
  classes are rule-based, not curated gene by gene.
- **No experimental validation.** No localisation, binding, knockdown or immunological experiment is part of this
  study. "Surface candidate" and "adhesion family" are computational labels.
- **Isolate variation is not resolvable.** Differences between Mexican and Peruvian assemblies at OAF loci are at or
  below the same-isolate assembly-error floor, heterozygosity cannot be called from consensus assemblies, and one
  Peruvian assembly pools two worms.
- **Statistics.** Cross-species tests use 7 taeniid against 5 other flatworm gene sets, which are phylogenetically
  non-independent; p-values are exploratory and the effect sizes and ranges carry the inference.

## 8. Pending

The genome-wide translated search (MMseqs2-GPU against the 50 %-identity library) and locus calling for all four
assemblies are still running (`workflow/07_run`; expected to finish about 1.5 days after this brief). Until then:

- **Genome-wide loci per assembly** (annotated / partially annotated / novel, per family, with QC flags) are not
  available, so the brief reports only gene-level results for the WBPS annotation.
- **Novel, unannotated adhesion loci** — regions with adhesion-family support but no gene model — are unknown. Module
  10 already shows that this category is real at the antigen loci: 22 OAF core loci have
  no WBPS gene model.
- **Cross-assembly locus comparison** (presence/absence of each locus in the four assemblies, which bears on copy
  number and on the 2024 draft's between-isolate claims) is not available.

The master table already carries the columns these results will fill (`locus_ids__<ds>`, `locus_family__<ds>`,
`locus_annotation_status__<ds>`, `locus_high_confidence__<ds>`, `locus_present__<ds>`, `locus_n_assemblies_present`),
with every value currently `pending`, and each row has been placed on the other three assemblies already
(`cds_maps_to__<ds>`: 356 / 346 / 347
of 356 adhesome genes align to Mexico / Huancayo / Peru). Running
`workflow/11_integration/join_loci.py` then `08_key_numbers.py` and `10_render_synthesis.py` fills them, updates
`key_numbers.tsv` and regenerates this brief.

| dataset | status |
|---|---|
| tsol_wbps | pending |
| tsol_mex | pending |
| tsol_hua | pending |
| tsol_pun | pending |

## 9. Cross-module consistency audit

34 items were checked: 20 resolved here, 4 explained, 2 consistent, 2 superseded, 2 recorded not fixable, 1 recorded docstring error, 1 recorded module text error, 1 recorded method limitation, 1 recorded over interpretation. The resolutions are abbreviated below;
`results/integrated/consistency_issues.tsv` carries the full text, both conflicting values and their sources.

| id | topic | status | resolution |
|---|---|---|---|
| C01 | WBPS19 T. solium gene count | explained | GFF3 has 12467 genes = 12356 protein_coding + 111 nontranslating_CDS; salmon quantified all transcripts (12459 rows after collapsing 8 identical genes). Use 12,356 protein-coding genes as the gene-set size everywhere. |
| C02 | public RNA-seq runs | consistent | 36 manifest rows, 3 excluded (proglottid WGS run + 2 BS-seq runs). |
| C03 | oncosphere-antigen family (OAF) size, T. solium WBPS | resolved_here | Canonical = module 10 (profile E <= 1e-5 AND reciprocal margin over 457 generic FnIII). Module-08/09 extra calls are oncA-like FnIII or generic FnIII; all downstream numbers recomputed (03/05/06). |
| C04 | adhesome size (T. solium) | superseded | module-08 numbers reproduce from its table; canonical values: permissive 356, strict 163 (uniform 155) |
| C05 | surface candidates (T. solium) | superseded | canonical: 217 / 131; with curated OAF models also 217 / 131, but a different set: 2 OAF genes gain a signal peptide from the curated model (TsM_000120000, TsM_000912200) and 2 lose one, becoming 'unknown' (TsM_000704700, TsM_001003000) |
| C06 | egg-detected surface candidates | recorded_docstring_error | definition = TPM >= 1 in >= 1 of 2 egg libraries (code), whereas the docstring of workflow/08_adhesome/60_expression_join.py says 'in each of the 2 egg libraries'. The code is used; the docstring is wrong (cannot edit module 08). |
| C07 | adhesion gene set used by the orthology layer | resolved_here | Module 09 never swapped in the final adhesome (--adhesome); its pfam_membership also lacks PF20805/PF20806 (integrin 1 instead of 5). All module-09 adhesion results recomputed on the canonical set (05_orthology_recompute.py). |
| C08 | integrin genes in T. solium | resolved_here | integrin-alpha Pfams merged into config/adhesion_families.tsv (this module). |
| C09 | parasite-specific adhesion genes without host homologue (module-09 Tier 1) | resolved_here | recomputed with the canonical adhesome; the module-09 'antigen family' count included oncA-like FnIII genes |
| C10 | orthogroup OG0000011 | resolved_here | OG0000011 is mostly the oncA-like FnIII group (cestode-wide, incl. M. corti), not the vaccine-antigen family; its 31 T. solium copies must not be quoted as OAF copies. |
| C11 | OAF outside Taeniidae | resolved_here | consistent once oncA-like proteins are separated: the vaccine-antigen family is Taeniidae-restricted, the oncA-like group is cestode-wide |
| C12 | TSOL18 GenBank counterpart | resolved_here | locus-tag link is partial; validated crosswalk lists both partners. Genome-wide: 15/11805 locus-tag links wrong or incomplete (0.13 %). |
| C13 | GenBank TSOL18 model error | recorded_module_text_error | module-10 statement inaccurate; the curated 130-aa TSOL18 model (module 10) stands; GenBank has no correct TSOL18 model. |
| C14 | OAF membership, GenBank vs WBPS annotation of the same genome | recorded_method_limitation | model-extent dependence of the whole-protein reciprocal test: TSMEX_008042 (169 aa) is a 100 %-identical N-terminal fragment of TsM_001169900 (314 aa) - the fragment is a member (margin 5.4 bits), the full protein is closer to generic FnIII (-70.9); TSMEX_011772 (233 aa) extends TsM_001221200 (144 aa, member, +63.2) into sequence closer to generic FnIII (-249.9). A domain-level reciprocal test wou |
| C15 | module 10: protein members vs genomic core loci (WBPS) | recorded_not_fixable | not resolvable here (needs module-10 rerun). Members without a locus are kept; loci whose model fails the protein test are typed rows/flags in the master table. Genome locus counts (52/57/43/45) and protein counts (34/31) are therefore not two views of one gene set. |
| C16 | TSOL16 egg expression | resolved_here | module-10 HISAT2 evidence used; master flags TSOL16 TPM as unreliable and carries exon-RPM |
| C17 | Tso31 egg expression | resolved_here | Tso31 has no egg evidence in these data (it fails C5 in the candidate tiers) |
| C18 | T. solium completeness | consistent | proteome and genome modes agree (~69-70 %); quote both with mode and lineage |
| C19 | assembly sequence counts | resolved_here | draft Peruvian counts differ by 4-8 sequences from the deposited FASTA; Mexico lost 297 contaminant sequences (mostly pig) in FCS. Use manifests/data_fcs_summary.tsv and results/assembly_qc. |
| C20 | label of GCA_002221735.1 | recorded_not_fixable | isolate provenance not verified here; refer to assemblies by accession only and make no geographic claim |
| C21 | orthology enrichment tests | explained | robust lineage-specificity already implies no DIAMOND hit in hosts at E <= 1e-5; the second test is redundant and not reported |
| C22 | FnIII genes outside the antigen family (T. solium) | resolved_here | oncA-like and generic FnIII proteins move out of the family; still not expanded by the module-08 rule |
| C23 | positive controls (module 08 table) | resolved_here | master table carries curated models and validated counterparts |
| C24 | OAF genomic loci vs annotated proteins per assembly | explained | quote complete-ORF loci and annotated members separately; neither is a copy number |
| C25 | number of species / gene sets | explained | consistent |
| C26 | TsM_000847900 label | resolved_here | not an oncosphere antigen; not in the OAF |
| C27 | T. multiceps OAF18-type copy number | recorded_over_interpretation | internal tension in module 10: the 'OAF18-type' locus label comes from the best prototype HMM, which the module itself calls unreliable for divergent members, while the phylogeny supports one TSOL18-type gene per Taenia species. The expansion claim should not be made on HMM labels alone; not re-testable here (needs a module-10 re-run restricted to the supported clade). |

## 10. Figures and tables: inventory and proposed plan

| slot | files | content | status | files_exist |
|---|---|---|---|---|
| Fig. 1 (main) | (new) | study design: data sets, family definitions, strict/permissive rules, canonical OAF definition, criteria for candidate tiers | to draw; no existing figure | new |
| Fig. 2 (main) | results/adhesome/figures/fig1_family_species_heatmap_strict.* | family x gene-set rates with completeness strip | REGENERATE: shows module-08 OAF counts (T. solium 55 ...); use results/integrated/family_counts_by_species_canonical.tsv and add the oncA-like row | yes |
| Fig. 3 (main) | results/antigen_family/figA_fn3_tree.* + results/antigen_family/figB_tsol_locus_map.* | OAF phylogeny (supported orthogroups) and T. solium array / copy numbers | usable; panel B must state that T. solium copy number is unresolved | yes |
| Fig. 4 (main) | results/antigen_family/figC_gene_structure_rnaseq.* | TSOL18/TSOL16/Tso31/TSO45 gene structures with egg spliced reads; WBPS vs curated models | usable | yes |
| Fig. 5 (main) | (new) from results/integrated/candidate_tiers.tsv + candidate_tier_sensitivity.tsv | criteria matrix of candidate tiers and Tier-1 sensitivity | to draw | new |
| Fig. S1 | results/orthology/figures/fig_species_tree_gains.* | species tree, gains | usable | yes |
| Fig. S2 | results/orthology/figures/fig_host_identity.* | best-host-hit identity distribution, class cut-offs | usable | yes |
| Fig. S3 | results/antigen_family/figS_family_specificity.* | OAF vs generic FnIII separation, jackhmmer drift | usable | yes |
| Fig. S4 | results/adhesome/figures/fig2_tsol_adhesome_composition.* | T. solium adhesome composition | REGENERATE with canonical classes (OAF 34, classical CAM 91) | yes |
| Fig. S5 | results/adhesome/figures/fig3_architecture_schematics.* | architecture schematics | check OAF examples; otherwise usable | yes |
| Fig. S6 | results/adhesome/figures/fig4_tsol_adhesome_expression.* | expression heatmap of the strict adhesome | REGENERATE: strict set changed (163) and mis-modelled OAF genes need the expression_reliability_flag | yes |
| Fig. S7 | results/antigen_family/figD_variant_map.* | isolate variation at OAF loci vs same-isolate control | usable (supports 'not resolvable') | yes |
| Fig. S8 | results/expression/sample_pca_correlation.png | RNA-seq QC (PCA, correlation) | usable | yes |
| Fig. S9 | results/orthology/figures/fig_adhesion_composition.* | phyletic x host composition | REGENERATE: interim 275-gene set; use adhesion_phyletic_x_host_canonical.tsv | yes |
| Table 1 (main) | manifests/data_manifest.tsv, results/assembly_qc/completeness.tsv, manifests/rnaseq_samples.tsv | data sources, versions, completeness | to assemble | yes |
| Table 2 (main) | config/adhesion_families.tsv | family definitions (incl. PF20805/6 amendment) | usable | yes |
| Table 3 (main) | results/integrated/SYNTHESIS.md (claims section) | 2024 claims vs evidence | usable | yes |
| Table 4 (main) | results/integrated/candidate_tiers.tsv (Tier 1-2) | candidates with criteria | usable | yes |
| Table S1 | results/integrated/tsol_adhesome_master.tsv + results/integrated/tsol_adhesome_master.data_dictionary.tsv | master gene table | locus columns pending | yes |
| Table S2 | results/integrated/key_numbers.tsv | every quoted number with source | locus numbers pending | yes |
| Table S3 | results/integrated/comparative_stats_canonical.tsv | per-family comparative statistics | usable | yes |
| Table S4 | results/integrated/antigen_family_reconciliation.tsv + results/antigen_family/family_loci.tsv | OAF membership and loci | usable | yes |
| Table S5 | data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv | validated annotation crosswalk | usable | yes |
| Table S6 | results/integrated/consistency_issues.tsv | cross-module audit | usable | yes |
| Table S7 | results/expression/de_results.tsv | differential expression | usable | yes |

Five existing figures must be regenerated because they were drawn with the module-08 antigen-family definition or the
interim orthology membership; the underlying canonical tables are in `results/integrated/`.

## 11. Files

| file | content |
|---|---|
| `results/integrated/tsol_adhesome_master.tsv` | one row per adhesome gene and per OAF locus without a gene model (392 rows, 196 columns) |
| `results/integrated/tsol_adhesome_master.data_dictionary.tsv` | every column: meaning, source module, source file |
| `results/integrated/key_numbers.tsv` | every number quoted here, with definition, source file and script |
| `results/integrated/candidate_tiers.tsv`, `candidate_tier_counts.tsv`, `candidate_tier_sensitivity.tsv` | candidate tiers, criteria and sensitivity |
| `results/integrated/antigen_family_reconciliation.tsv` | every gene called OAF by any module, with its canonical status |
| `results/integrated/antigen_family_counts_by_species.tsv` | canonical OAF and oncA-like counts per gene set |
| `results/integrated/adhesome_counts_canonical.tsv`, `family_counts_by_species_canonical.tsv`, `comparative_stats_canonical.tsv` | adhesome sizes and comparative statistics under the canonical definition |
| `results/integrated/parasite_specific_adhesion_canonical.tsv` (+ `_dropped_vs_module09.tsv`) | recomputed parasite-specific candidate tiers |
| `results/integrated/adhesion_phyletic_x_host_canonical.tsv`, `adhesion_enrichment_tests_canonical.tsv` | phyletic/host composition and enrichment tests |
| `results/integrated/oaf_orthogroup_composition.tsv` | how the module-09 antigen orthogroups split by canonical status |
| `results/integrated/crosswalk_validation_summary.tsv`, `crosswalk_wbps_side.tsv` | crosswalk validation |
| `data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv` | sequence- and position-validated crosswalk (the original file is unchanged) |
| `results/integrated/consistency_issues.tsv`, `old_vs_new.tsv` | cross-module audit, and every number that changed |
| `results/integrated/figure_table_plan.tsv` | figure/table inventory and plan |
| `results/integrated/loci_join_summary.tsv` | locus join status per assembly (pending) |
| `manifests/integration_outputs.tsv`, `manifests/integration_versions.tsv` | checksums of the outputs, tool versions |

Re-run: `workflow/11_integration/run_all.sh` (see `workflow/11_integration/README.md`).
