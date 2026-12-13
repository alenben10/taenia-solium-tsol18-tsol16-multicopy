# WP-E: gene models and per-member description (revision round 1)

Referee points R2-11, R2-12, R1-34/R2-10, R2-06, R1-33/R2-25/R3-16, R2-19. Report: `results/integrated/gene_models/WPE_REPORT.md`
(rendered from the tables); rules: `results/integrated/gene_models/definitions.tsv`.

## Re-run

```bash
bash workflow/11_integration/gene_models/run_all.sh --clean   # all outputs except the tool cache work/ (~1 min)
rm -rf results/integrated/gene_models/work && bash workflow/11_integration/gene_models/run_all.sh   # incl. tools (~8 min, CPU)
python -m pytest -q -p no:cacheprovider workflow/11_integration/gene_models/tests
```
`workflow/11_integration/run_all.sh` (the whole module) calls `run_all.sh` WITHOUT `--clean` before step 01, i.e. with the
tool cache `work/`, and stops with a message if one of the three envs below is missing.
Envs: `adhesome` (driver, pandas, biopython, HMMER/MMseqs2 for the module-10 classifier), `adhesome-deepsig` (DeepSig, PredGPI),
`adhesome-tmbed` (TMbed on CPU, `CUDA_VISIBLE_DEVICES=""`, ProtT5 from `data/topology/hf_cache`, offline). Env names and tool
locations from `config/paths.yml` (`workflow/lib/adhesome_paths.py`); no absolute paths. One CPU thread, `nice -n 10`.
`e00_freeze_round0.py` is NOT part of the run: it froze (once, with md5) the round-0 integration tables this work replaces
(`inputs_round0/`), because other agents regenerate `results/integrated/*` in this round.

## Steps

| script | does | writes (results/integrated/gene_models/) |
|---|---|---|
| e01_models.py | catalogue: WBPS19 CDS of the 60 tsol_wbps family genes, 52 module-10 curated models, 19 locus models; translation vs stored proteins; gene <-> locus links; units (60 genes + 35 gene-less loci) | intermediate/models.tsv, units.tsv, gene_locus_links.tsv, final_family_loci_status.tsv |
| e02_intron_evidence.py | hybrid and read-corrected candidate models; every intron graded (RNA-seq junction table, ESTs, published cDNA); model classes; start/stop vs reads; recount check | model_intron_evidence.tsv, model_evidence.tsv, intermediate/models_all.tsv, junction_context.tsv, checks/check_intron_recount_vs_expression_team.tsv |
| e03_select_models.py | selection rule (gmlib.select_model); revised model set; named-antigen ORF checks; short-intron check; manual-review list; changes vs phase 1 | model_selection.tsv, alternative_models_not_selected.tsv, models_for_manual_review.tsv, selection_changes_after_lead_review.tsv, revised_models.{gff3,faa,cds.fna}, hybrid_model_tests.tsv, named_model_checks.tsv, checks/check_translation_selected_models.tsv, checks/short_intron_check.tsv |
| e04_features.py | DeepSig, TMbed (CPU), PredGPI, module-08 topology rule (imported), module-10 unit classifier + named-type rule on every model; validation on the unchanged WBPS proteins | model_features_all.tsv, revised_model_features.tsv, checks/check_feature_rederivation*.tsv, checks/feature_tool_provenance.tsv |
| e05_integrity.py | integrity criterion | model_integrity.tsv, named_integrity_checks.tsv |
| e06_wbps_vs_curated.py | WBPS vs curated relation and RNA verdict | wbps_vs_curated_models.tsv, wbps_vs_curated_summary.tsv |
| e07_nomenclature.py | synonyms (local accessions only), TsM_001089500 label evidence, wording rules, label occurrences in other files | nomenclature_synonyms.tsv, label_TsM_001089500.tsv, nomenclature_wording_rules.tsv, nomenclature_label_occurrences.tsv |
| e08_member_table.py (+ e08_dictionary.py) | descriptive member table (no tier / score / rank), dictionary (build fails on an undocumented column), summaries, old Tier-1 fate | family_member_table.tsv, family_member_table.data_dictionary.tsv, family_member_summary.tsv, family_member_unrowed_loci.tsv, old_tier1_fate.tsv |
| e09_report.py | definitions, independent junction spot check, report | definitions.tsv, checks/spot_check_junctions_independent.tsv, WPE_REPORT.md |

## Inputs (read only)
`results/antigen_family/` (family_union_genes, locus_membership_r1(+supplement), family_loci, family_loci_r1_additions,
members_without_locus, tsol_curated.*, fn3_units, oaf_named_type_counts_by_species), `results/expression/splice_evidence/`
(junctions_genomewide, est_junctions, intron_support_by_stage, model_exons, libraries, wbps_introns_genomewide),
`results/expression/` (egg_evidence_genes, egg_evidence_family_loci, egg_detection_power, gene_stage_summary, activation_response),
`results/xspecies_expression/tsol_stage_evidence_digest.tsv`, `results/read_based/` (copy_number_cross_library,
af_depth_compatibility, isolate_genotypes, structural_family_loci), `results/orthology/` (tsol_gene_orthology, tsol_host_similarity),
`results/adhesome/tsol_adhesome_genes.tsv` and `results/orthology/tsol_gene_annotation_genomewide.tsv` (validation only),
`data/antigen_family/` (genomes_tsol/tsol_wbps.fa, loci, published_map, refseqs, r1 detector/reference sets),
`data/proteomes/tsol_wbps.*`, WBPS19 GFF3 (config key gff_tsol_wbps), manifests (published sequences, UniProt seeds, ESTs),
code of `workflow/08_adhesome/40_topology_classify.py` and `workflow/10_antigen_family/22_classify_units.py` (imported / called).

## Rules (full text in definitions.tsv)
* Intron RNA_supported = >= 2 unique spliced fragments in >= 1 library, or exact EST splice, or exact published-cDNA splice;
  contradicted = expression team's competing-junction rule (reproduced for 321/321 of their introns); marginal flagged.
* Selection (revised after the lead review, phase 2): the round-0 / annotated model is kept unless a QUALIFIED candidate
  (eligible, RNA_supported or RNA_partially_supported, no contradicted intron, no read conflict, >= 1 intron with
  NON-marginal support) may replace it: (i) the round-0 model is contradicted by RNA, or (ii) the candidate has strictly
  more introns with non-marginal RNA support and keeps every RNA-supported intron of the round-0 model. Marginal-only
  support (exactly 2 fragments, or caveat-library ESTs only) never triggers a replacement. Ties: more non-marginal support,
  more support, full before partial, complete ORF, agreement with the homology model, model id. Kept contradicted /
  conflicting models are flagged model_unresolved. Every non-selected candidate and the reason:
  `alternative_models_not_selected.tsv`. Revised models (hybrids, read-corrected) need a complete ORF, canonical splice
  sites and no premature stop, and are labelled `hybrid_automatic` / `read_corrected_automatic` (automatic constructions).
* `model_support_strength` (robust / includes_marginal / marginal_only / none / not_assessable) and `model_evidence_sources`
  (RNAseq / EST / EST_caveat_library_only / published_cDNA) per model; `needs_manual_review` = automatic model, unresolved
  or marginal-only support -> `models_for_manual_review.tsv` (round-2 work list).
* Phase-2 fix-backs are compared with the frozen phase-1 selection (`inputs_phase1/`): `selection_changes_after_lead_review.tsv`
  (one change: TsM_000085200 back to its WBPS19 model).
* Integrity: complete ORF, no frameshift/stop at a curated module-10 locus, defining FnIII unit present and >= 70 % complete,
  not contig-edge partial, not a probable pseudogene.

## Reproducibility (phase 2, 2026-12-12)
After the fix-backs: two runs of `run_all.sh --clean` (tool cache `work/` kept; the tool input protein set is unchanged, so
DeepSig / PredGPI / TMbed / classifier results are cache hits) gave byte-identical sha256 for all 42 output files outside
`work/`; 17/17 tests pass.

## Reproducibility (phase 1, checked 2026-12-12)
Two runs of `run_all.sh --clean`, the second with the tool cache `work/` deleted (DeepSig, PredGPI, TMbed on CPU and the
module-10 classifier recomputed), gave byte-identical md5 for all 39 output files outside `work/`; the tool outputs in
`work/tools/` were also identical. 13/13 tests pass.

## Round 2 (S2-03 / S2-04 / S2-18): gene models graded with cross-contig evidence and assembly colinearity

Report: `results/integrated/gene_models/R2_GENE_MODELS_REPORT.md` (rendered from the tables); rules:
`results/integrated/gene_models/r2_definitions.tsv`. Round-2 outputs start with `r2_` (plus `membership_change_requests.tsv`,
`R2_GENE_MODELS_REPORT.md`, `intermediate/r2_*`). Since the round-2 fix-back the member table (e08) carries the round-2
columns and takes the model / prediction columns of changed units from the r2 tables; WPE_REPORT.md (e09) has a round-2
banner and marks superseded statements.

Two layers:

| layer | scripts | needs | writes |
|---|---|---|---|
| (a) evidence collection | `run_r2_evidence.sh` -> `r2a_01_genbank.py` (NCBI E-utilities: esearch `"Taenia solium"[Organism] AND biomol_mrna[PROP] NOT gbdiv_est[PROP]`, efetch GenBank; module-10 published set on disk), `r2a_02_align.py` (family features; ESTs within 1 kb of a family feature; minimap2 -x splice -G 20000 -c --cs --secondary=yes -N 5 -t 1 to tsol_wbps / mex / hua / pun; blastn -task blastn-short -word_size 11 for unaligned query pieces >= 15 nt), `r2a_03_rnaseq.py` (pysam over 33 pass-1 BAMs + 2 full-depth egg BAMs: mates on other contigs, soft clips >= 15 nt -> blastn-short, junction-spanning reads of every proposed cross-contig junction), `r2a_04_bundle.py`, **`r2a_05_colinearity.py`** (fix-back: whole tsol_wbps contigs that carry a family unit / locus or appear as a partner of a junction, read-pair group or clipped part, aligned with `minimap2 -x asm10 -c --cs --secondary=no -t 1` (env adhesome-quant) to tsol_mex / tsol_hua / tsol_pun, and the hit contigs back to tsol_wbps; ~30 s) | network, BAMs, ESTs, 4 assemblies (~20 min, 1 thread) | `data/gene_models_r2/` (working files, ~170 MB incl. `colinearity/`) and the frozen bundle `inputs_round2/` (MANIFEST.tsv with md5, tool_versions.tsv, genbank_search.txt with retrieval dates; `contig_colinearity.tsv` = one row per contig alignment with its cs tag, `other_assembly_segments.fa` = sequence of the other-assembly contigs a contig-edge family contig aligns to at >= 99 % over >= 300 bp) |
| (b) grading | `e10_r2_evidence.py` (evidence items + verdicts, incl. the colinearity test per contig pair: a transcript split between tsol_wbps contigs links them only if no other assembly carries it on one contig at >= 98.5 %, or both blocks +- 150 bp are colinear with that contig at >= 99 %; read pairs / soft clips = `contig_link_only` with the tsol_mex order), `e11_r2_joined_models.py` (joined / partial / fragment models; models completed from another assembly when an mRNA / EST on it extends the open 3' end with canonical splice sites, `r2_completion_attempts.tsv`; withdrawn models), `e12_r2_features.py` (DeepSig, PredGPI, TMbed CPU 1 thread, module-08 rule, module-10 classifier via e04 functions and the `work/` cache), `e13_r2_grade.py` (six classes, fragment flags with override_basis and partner_status, colinearity_check / contig_link_note / assembly_discordance per unit, gene groups from passing links only, complement statement with row-by-row reasoning, contig-edge reconciliation, cDNA records with annotated vs transcript form and start check, membership requests, downstream list, key numbers), `e14_r2_report.py` (L084 decisions, report) | bundle + round-1 tables + frozen membership (read only) | `r2_*` tables, `membership_change_requests.tsv`, `R2_GENE_MODELS_REPORT.md` |

Order in `run_all.sh`: e01-e06, e10-e14 (they read nothing that e07-e09 write), e07, e08, e09, pytest. (a) is run separately:

```bash
bash workflow/11_integration/gene_models/run_r2_evidence.sh --no-fetch   # re-use the fetched GenBank files; omit --no-fetch to re-query NCBI
# only the colinearity step (fix-back) on an existing data/gene_models_r2/ + bundle:
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate adhesome
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 nice -n 10 python3 workflow/11_integration/gene_models/r2a_05_colinearity.py
bash workflow/11_integration/gene_models/run_all.sh                       # round 1 + round-2 grading + member table + tests
# reproducibility check into a scratch directory (copy the tool cache first)
cp -r results/integrated/gene_models/work /tmp/wpe_work
WPE_OUT=/tmp/wpe_out WPE_WORK=/tmp/wpe_work bash workflow/11_integration/gene_models/run_all.sh --clean
```

Tool versions (inputs_round2/tool_versions.tsv): minimap2 2.31-r1302 (env adhesome-quant; also for r2a_05), BLAST+ 2.17.0 /
samtools 1.24 / pysam 0.24.1 / biopython 1.88 (env adhesome-reads), DeepSig 1.2.5 / PredGPI (adhesome-deepsig), TMbed 1.0.2 CPU
(adhesome-tmbed). All compute at one CPU thread (`OMP_NUM_THREADS=1`, DeepSig `-t 1`, TMbed `-t 1 --no-use-gpu`), `nice -n 10`,
`CUDA_VISIBLE_DEVICES=""`.
Inputs of (a): `data/rnaseq/est/tsol_est.fa` + `tsol_est.minimap2.paf.gz`, `manifests/rnaseq_est_records.tsv`,
`data/antigen_family/genomes_tsol/tsol_{wbps,mex,hua,pun}.fa`, `data/rnaseq/hisat2/pass1/*.bam`,
`data/antigen_family/refseqs/published_nuccore.gb`, `data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam`,
`results/expression/splice_evidence/{libraries,est_libraries}.tsv`, round-1 tables of this directory.
Member-table join (e08): `config/published_experimental_results.tsv` (curated by another agent; key `gene_id` = unit_id; absent
file or gene -> NA). `secretion_prediction` keeps the round-1 vocabulary (workflow/11_integration/10_render_synthesis.py maps it by
substring); `secretion_prediction_wording` carries the round-2 wording.
Tests: `tests/test_r2_gene_models.py` (six-class vocabulary, one row per unit, partners / partner_status / evidence exist, read
links never link units, gene groups only from links passing the colinearity test, withdrawn model selected nowhere,
TsM_000120000 without signal-peptide / GPI call in the member table, member-table round-2 columns and unchanged rows, joined /
completed CDS translates to its protein and equals the genome exons of both assemblies, key numbers recomputed, key cDNA
records, cs parsing, wording).

## Round 2, triage S1-14: gene models that combine an OAF unit with oncA-like units

Question: are the 24 models of `results/antigen_family/oaf_oncA_mixed_architecture.tsv` (the only link between the OAF and
the oncA-like group) single transcripts, or adjacent array genes fused by the annotation? Rule:
`results/integrated/gene_models/r2_mixed_architecture_definitions.tsv` (constants at the top of `e15_r2_mixed_architecture.py`).

| layer | script | needs | writes |
|---|---|---|---|
| (a) evidence | `r2a_06_mixed_architecture.py` (last step of `run_r2_evidence.sh`; env adhesome-reads, pysam, 1 thread, ~10 s) | GFF3 of each gene set (WBPS19; NCBI GFF of GCA_001870725.1 for tsol_gb), genomes, proteomes, the 35 T. solium BAMs, the module-13 tmul / emul genome BAMs (`data/xspecies_expression/hisat2/*.genome.bam`), EST alignments, bundle colinearity / alignment blocks, `data/gene_models_r2/uniprot/A0ACN2YQD6.json` and `data/gene_models_r2/mixed/ena/` (fetched once, see below) | bundle `inputs_round2/mixed_models_exons.tsv` (exons / introns, units per exon, bridge flags, tsol_gb lifted to tsol_wbps), `mixed_intron_counts.tsv` (model introns and competing junctions x library; EST/cDNA rows; `jgw_fragments_unique` = expression-team count), `mixed_exon_coverage.tsv`, `mixed_bridge_links.tsv` (fragments / ESTs touching OAF-side and oncA-side exons), `mixed_softclips.tsv` (>= 3 reads; consensus, class, acceptor AG, leader candidate), `mixed_libraries.tsv`, `mixed_uniprot_A0ACN2YQD6.json`, `mixed_ena_tsag_tasi_rnaseq.tsv`; MANIFEST rows replaced in place (`(mixed_frozen_utc)`) |
| (b) grading | `e15_r2_mixed_architecture.py` (in `run_all.sh` directly after e14; pure Python, no BAM) | bundle + frozen mixed table, phylogeny tips / stable bipartitions, tsol_gb crosswalk | `r2_mixed_architecture_definitions.tsv`, `r2_mixed_architecture_evidence.tsv` (24 rows), `r2_mixed_architecture_introns.tsv` (model intron x library, with BAM path), `r2_mixed_architecture_summary.tsv` (counts per gene set / species / overall, allowed wording, UniProt A0ACN2YQD6, notes), `r2_mixed_architecture_clades.tsv` (stable clades of the OAF units of verified models), rows `mixed_*` of `r2_key_numbers.tsv` (replaced in place; all other rows untouched) |

Counting convention = `workflow/06_expression/22_junctions.py` (primary, anchors >= 8, fragment once per intron, unique =
NH:i:1 on every supporting mate; MAPQ >= 10 counts alongside). The T. solium recount equals `junctions_genomewide.tsv.gz` for
910 / 910 model-intron x library cells. Amendment A1 (bridge intron re-routed through an unannotated exon) was added after the
bundle tables were first inspected and before any class was assigned; it is written into the definitions.
One-time network calls (plain HTTPS, generic user agent; files kept): `https://rest.uniprot.org/uniprotkb/A0ACN2YQD6.json` ->
`data/gene_models_r2/uniprot/`; ENA portal `read_run` search `(tax_tree(6206) OR tax_tree(60517)) AND
library_source="TRANSCRIPTOMIC"` -> `data/gene_models_r2/mixed/ena/` (public T. saginata / T. asiatica RNA-seq exists; not
downloaded, so their 12 models are `untested_no_transcript_data`).

```bash
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate adhesome-reads
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 PYTHONHASHSEED=0 nice -n 10 python3 workflow/11_integration/gene_models/r2a_06_mixed_architecture.py
conda activate adhesome
nice -n 10 python3 workflow/11_integration/gene_models/e15_r2_mixed_architecture.py     # after e13 / e14 (run_all.sh does this)
python -m pytest -q -p no:cacheprovider workflow/11_integration/gene_models/tests/test_r2_mixed_architecture.py
```
Tests (`tests/test_r2_mixed_architecture.py`): 24 rows, class vocabulary, summary and key numbers equal the table, a bridge
for every model and tsol_gb = tsol_wbps loci, spot recount of the Tm4G010478 bridge intron from the bundle (and from its BAM
where pysam is installed: env adhesome-reads; skipped in env adhesome), definitions and clade rows.

### e16 (round 2, added by the team lead): annotation file for the second membership freeze
`e16_r2_freeze_annotation.py` (runs after e15, before e07) writes `r2_fragment_flags_for_freeze.tsv`: one row per frozen
tsol_wbps family gene (60) with `fragment_flag`, `fragment_partner_status`, `fragment_partners`, `gene_group_id_r2`,
`model_evidence_class_r2`, `protein_prediction_status_r2`. It is the `--annotation` input of
`workflow/lib/freeze_membership.py --new-freeze freeze2` (final-integration team); only new column names, the sets and
the count of annotated gene models do not change (checked in a scratch `--out-dir` with `--require-same-sets`).
The directory reads membership through `gmlib.family_union()` (frozen table `config/frozen/family_membership.tsv`;
patch `reviews/round2/implementation/wp2d_parts/patches/gene_models_membership_loader.patch` applied 2026-12-12;
all outputs identical before / after except text in `definitions.tsv` and the data dictionary).

### Final integration (membership freeze 2, 2026-12-13): e16 annotation files, e17 plug-in tables
* `e16_r2_freeze_annotation.py` now writes four `--annotation` / `--locus-annotation` inputs of
  `workflow/lib/freeze_membership.py`: `r2_fragment_flags_for_freeze.tsv` (unchanged), `r2_gene_annotation_for_freeze.tsv`
  (decided membership change requests: `canonical_small_antigen_r2`, the gene-level reading `gene_level_*_r2`,
  `sp_gpi_topology_call_r2` read by module 14), `r2_mixed_architecture_for_freeze.tsv` (S1-14 status of the 24 mixed
  models, every tag) and `r2_locus_annotation_for_freeze.tsv` (gene models linked to each tsol_wbps locus by coordinate
  overlap or self-map; the gene-model team's status of the locus). Rules in the script docstring. Freeze 2 records their
  sha256; re-running e16 after the freeze reproduces them byte for byte.
* `e17_r2_plugin_tables.py` (LAST step) makes the four module-11 plug-in tables (model_selection, model_integrity,
  model_features_all, intermediate/models_all) agree with the member table: the 7 units whose model changed in round 2
  take the round-2 model (fragments / unresolved models carry `not_called_fragment` / `not_presented_unresolved` in every
  signal-peptide / GPI / TM / topology cell). Byte copies of the round-1 versions: `intermediate/round1__*`; every script
  of this directory reads the round-1 versions through `gmlib.read_round1()`, so single-step re-runs stay correct.
* e08: for those 7 units the model-describing member-table columns describe the round-2 model (definitions:
  `r2_definitions.tsv` E5_round2_model_columns). e13: membership is read through the frozen-membership loader;
  `membership_change_requests.tsv` keeps all 32 requests with `status_after_final_integration`.
* Module 11 needs one reader change to consume the plug-in (non-numeric `n_tm` of fragments; see
  `reviews/round2/implementation/final_integration_parts/REPORT_B.md`).
