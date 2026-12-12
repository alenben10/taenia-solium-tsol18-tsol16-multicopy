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
locations from `config/paths.yml` (`workflow/lib/adhesome_paths.py`); no absolute paths. At most 2 threads, `nice -n 10`.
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
