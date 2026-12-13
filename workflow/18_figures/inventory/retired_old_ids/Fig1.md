# Fig 1 — Study design and material: data inventory

Registry rows are in `workflow/18_figures/inputs.tsv` (load with `figio.load(name)`). Status today: **PENDING** (concept spec
not written; S3-25 accession table not delivered) — panels B and C can be built now from manifests (draft).

## Panel A — schematic (status: new)
(a) Copies of a gene collapse to one assembled locus; reads show it as extra depth, minority variants and an end-to-start junction.
(b) `fig1_concept_spec` (pending; `figures/data/fig1_concept_spec.tsv`, written by the figure team; columns element, track, x0, x1, label).
No result data. ~20 rows; tracks genome | assembly | reads; x in arbitrary units.
(c) No existing script. (d) Prints no number: "n copies", "schematic, not data".
(e) Never an integer, never a real locus order, never "tandem array"; one bent arc for "joined head to tail".

## Panel B — species x evidence-layer matrix (status: new)
(a) Which of the 28 species (consistency_rules section 1, canonical order, 7 groups) enter which analysis.
(b) Inputs and how each column is filled (no family counts may appear):

| column | source (registry name) | rule |
|---|---|---|
| published antigen sequences | `published_antigen_sequences` (organism), `uniprot_seed_set` (organism) | marker if >= 1 record; T. ovis appears ONLY here (10 GenBank + 9 UniProt records); Echinococcus/Hydatigera only in the UniProt seed set |
| gene set in census | `proteome_summary` (15 rows; T. solium twice) | number beside marker = genes searched (`family_counts_by_species.genes_or_loci_searched`) |
| family search, gene set | `family_counts_by_species` rows row_kind in (gene_set, extra_species_r1 with level starting 'proteome') | adds tcra, hdim (2 annotations), hnan |
| family search, genome | `genome_fetch_r0` (9 tags incl. ssol), `genome_fetch_extra` role=='genome' (dcan, mexp, tpis, thyd, tcra, hdim, hnan), the 4 T. solium assemblies | marker only |
| positional comparison | `synteny_groups` distinct tag (assemblies in synteny groups) + hmic (outgroup interval) | marker only |
| genomic short reads (n) | `reads_runs` (7 T. solium runs) + `reads_xspecies_runs` platform not PACBIO | n = runs per species |
| long reads | `reads_xspecies_runs` platform starts 'PACBIO' (3 T. multiceps runs) | |
| RNA-seq (n) | `rnaseq_samples` included=='yes' (33 T. solium) + `xspecies_rnaseq_qc` per species_tag (tmul 7, emul 5, egra 2, hmic 12) | count runs; excluded_from_calls rows (1) still counted as data, say so |
| held-out specificity only | `outgroup_manifest` (ctel, lgig, mgig, fhep, gsal) | label these five rows "held-out specificity only" |
| data level | `absence_statement` data_level | proteome / genome / proteome+genome for the 12 species without a call + tcra/tpis/thyd |

Example rows:
```
 tag                species      data_level  annotated
hmic Hymenolepis microstoma proteome+genome       True
hdim   Hymenolepis diminuta proteome+genome       True
hnan       Hymenolepis nana proteome+genome       True
dcan     Dipylidium caninum          genome      False
mexp       Moniezia expansa          genome      False
```
```
       run          species                     platform layout status
SRR6902695 Taenia multiceps           PACBIO_SMRT Sequel SINGLE   PASS
SRR6902696 Taenia multiceps           PACBIO_SMRT Sequel SINGLE   PASS
SRR6902697 Taenia multiceps           PACBIO_SMRT Sequel SINGLE   PASS
SRR3103080 Taenia multiceps ILLUMINA Illumina HiSeq 2500 PAIRED   PASS
```
```
       run species_tag             stage stage_group exclude_from_calls
SRR5032912        tmul adult_scolex_neck       adult                 no
SRR5032913        tmul       adult_whole       adult                 no
SRR5032914        tmul        oncosphere  oncosphere                 no
```
(c) No old script; species order idea from `workflow/08_adhesome/82_fig_counts_on_tree.py` (`layout()` 37-56, tip order; reuse the
ORDER only, not the Dollo labels).
(d) Counts printed (all derived at draw time; keys exist only for some): `n_gene_sets` = 15 (key_numbers), `read_libraries_total` = 7,
`rnaseq_runs` = 33, `xspecies_runs` = 26, `xspecies_species_n` = 4. No key for: 4 assemblies, 9 stage groups, 4 studies,
5 held-out gene sets, 9 cross-species read runs, 28 species — derive from the manifests (allowed: "counts are read from manifests at
draw time"). Note key_numbers is pre-freeze (registry draft) — these particular keys do not depend on membership.
(e) Pitfalls: tags only (`tsol_wbps`, `hdim_wbps`) — print display names; hdim has two gene sets (GCA and WBPS) — one row,
"2 gene sets"; T. solium sub-rows: WBPS19 gene set, GenBank annotation, then GCA_001870725.1, GCA_002082475.1, GCA_002221735.1;
completeness is NOT drawn here. The 12 "other species" = rows 12-19, 22, 23, 27, 28; they are drawn, not omitted.
"Magallana gigas (Crassostrea gigas)" and "Hymenolepis nana (Rodentolepis nana)" strings in manifests must be shortened.
(f) Pending: `accession_table` (WP2-D D2, S3-25) replaces all manifests. Test now on the manifests.
(g) Derive `derive/fig1_species_layers.py` -> `fig1_species_layers.tsv` (species_tag x layer, used 0/1, n), from=published_antigen_sequences,
uniprot_seed_set,proteome_summary,family_counts_by_species,genome_fetch_r0,genome_fetch_extra,synteny_groups,reads_runs,
reads_xspecies_runs,rnaseq_samples,xspecies_rnaseq_qc,outgroup_manifest. Species strings -> tags via a fixed map in figstyle.

## Panel C — T. solium material (status: new)
(a) Four assemblies; genomic libraries by genotype with single-copy depth and what each is used for; RNA-seq by stage group.
(b) Inputs: `collapsed_summary` / `sample_baselines` (7 libraries; baseline_all = single-copy depth, x; usable_for_depth),
`reads_provenance` (run, platform, instrument, avg_read_length, assembly_linked, used_in_this_study), `sample_identity`
(genotype grouping), `assembly_completeness_tsol` (4 assemblies x 2 lineages; total_bp, n50), `rnaseq_samples` (included=='yes'),
`egg_background_composition` (egg_rep1/egg_rep2 'mostly genomic DNA').
```
  sample_id                        platform                                  usable_for_depth  baseline_all  baseline_all_boot_lo  baseline_all_boot_hi
SRR14668031                  Illumina MiSeq                                             False        0.4293                0.3916                0.4641
  SRR524725                 Illumina GA IIx                                              True       32.2258               31.7079               32.8354
  SRR646564             Illumina HiSeq 2000                                              True       21.4323               21.2062               21.5853
  SRR650708             Illumina HiSeq 2000                                              True       15.4335               15.2308               15.5784
  SRR522869             454 GS FLX Titanium                                              True        9.2510                9.1209                9.4326
  SRR522868                        454 GS20                                              True        5.3460                5.2853                5.4086
  SRR644531 454 GS FLX (Titanium chemistry) ratios reported; too uneven for locus copy number        4.1066                3.6242                4.8526
```
```
   genome  total_bp    n50       lineage  complete_pct
tsol_wbps 122393951  68027 metazoa_odb10         71.91
 tsol_mex 129649264 165960 metazoa_odb10         72.53
 tsol_hua 114435280  39820 metazoa_odb10         71.17
 tsol_pun 116377769  44046 metazoa_odb10         70.65
```
Row mapping: one row per library in consistency_rules section 2 order (SRR522869, SRR524725, SRR522868, SRR646564, SRR650708,
SRR644531, SRR14668031, then the Zambian egg libraries SRR14668032/33 from `rnaseq_samples`); bar = baseline_all (log x);
ticks: "used for depth" = usable_for_depth (5 yes), "read counts at variant sites" = all 7 genomic + 2 egg libraries (S2-01),
"assembly built from it" = reads_provenance.assembly_linked (SRR524725/SRR522868/SRR522869 -> GCA_001870725.1;
SRR646564/SRR650708 -> GCA_002082475.1; SRR644531 -> GCA_002221735.1; WBPS19 = same Mexican genotype as GCA_001870725.1).
Block 2: count of included RNA-seq runs per stage_group, grouped by study.
(c) No old script. (d) Printed: 4 assemblies, 7 genomic libraries / 5 interpretable (`read_libraries_total`, `read_libraries_interpretable`),
33 runs in 9 groups from 4 studies (`rnaseq_runs`, `rnaseq_runs__<stage>`), per-library depth (column baseline_all).
(e) Pitfalls: genotype_group / isolate columns hold retired labels ("TsM genotype A", "Peru genotype 1 (HiSeq...)", "Huancayo",
"Puno", "Zambia (unusable for depth)") — map run -> canonical genotype label; the GA IIx baseline 32.2x, Peru2 4.1x and Zambia 0.43x:
hollow grey for not interpretable; assemblies by accession only; completeness has odb10 and odb12 rows — pick one and say which.
(f) Pending: accession table (S3-25); test now on the files above.
(g) Derive `derive/fig1_material.py` (library table with canonical label, genotype, flags) from=sample_baselines,reads_provenance,rnaseq_samples.

## Data issues to report
- `reads_provenance.used_in_this_study` and the module tables use "Mexico TsM", "Zambia", "Peru" wording; no canonical genotype column exists in any file.
- Gene-set completeness (for Fig 2C) is absent for tcra/hdim/hnan; not needed here.
- No key numbers for 4 assemblies / 9 stage groups / 4 studies / 5 held-out gene sets / 9 cross-species runs.
