# WP-8 report — Fig 6 `gene_models`, Fig S20 `s_other_gene_structures`

2026-12-13. Scripts `fig6_gene_models.py`, `figS_other_gene_structures.py`, helper `gene_model_draw.py` (revised).
Retired: `fig5_gene_models.py`, `figS14_other_gene_structures.py` (-> `retired/`); old legend fragments Fig5.md / FigS14.md
-> `figures/legends/retired/` (renamed *_gene_models / *_other_gene_structures). Manifest: rows Fig6 (fig6_stage.py) and FigS20
(figS20_adhesion_expression.py) replaced by WP-8 rows (WP-9 brief: replaced by the owners of the new ids); Fig5/FigS14 rows were
already WP-6's. `figio.supersede` Fig6, FigS20 before the first render.

## Status
| id | key | size | strict | lint | validate |
|---|---|---|---|---|---|
| Fig6 | gene_models | 170 x 175 mm (content 174.4) | FINAL (all 17 inputs fresh, freeze2 = final freeze) | 0 findings | all PASS incl. collisions |
| FigS20 | s_other_gene_structures | 170 x 125 mm (content 118) | FINAL | 0 findings | all PASS |

## Helper `gene_model_draw.py` (the module's ONE gene-model convention)
`GeneStructure` is not called: it draws one contig on one kb axis with the model row as arc baseline, and cannot hold contig
windows side by side on one bp scale (6B), stage arc rows above the models (6A, S20) or a zero bracket under a rival model.
The helper REPRODUCES its primitives, constants taken from the module: supported = `fs.family_cell` fill of the type colour,
rival = white with 0.75-pt (LW_CTX) ink edge; CDS 3 mm / UTR half; introns 0.5 pt with 0.35-pt chevrons (module formula);
arcs 0.75 pt, control points 1.33 x apex, levels `GeneStructure.ARC_LEVEL_MM` (3/6.2/9 mm, never > 9); zero = flat dashed
bracket 1.5 mm (dash 2/1.5) with "0" 1 pt above; evidence never a fill (tiles of 6C). Additions (A-044): an arc rises a level
when a nested count would touch it; a nested count that clears no level, and a nested "0", stands beside the outer arc's
nearer foot with a 0.35-pt n500 leader. Shared data helpers moved there (type_class, intron_calls, pooled counts).

## Data and assertions
- A: stage rows from junctions_genomewide (egg = 2 full-depth libraries, others first 10 M pairs); per-intron sums over all
  stage groups == model_intron_evidence `pooled_unique` (asserted, every intron on the contig); curated = selected model
  (model_selection) and its CDS / 130 aa == key number tsol18_curated_length. Score = introns with `supported_by_rnaseq`
  (>= 2 unique fragments in one library) / introns of the model; GenBank intron 2 (2414-12617) is in no team table: asserted 0 in
  every library. Curated score 2/2 == ts_gene_models `introns` (asserted). Inset counts pooled (mie / model_selection
  utr_junctions_3p): 3,265 / 0 / 4,010 / 440.
- B: selected models from model_selection/joined_models; one colour (divergent, nearest 45W/Tso31) asserted for the three
  units; transcripts/joins from cross_contig_evidence (verdict supports_cross_contig_transcript); 56-bp block = the transcripts'
  block on contig_01079 (asserted unique); junction counts == mie where the intron exists.
- C: counts asserted against frozen membership (freeze 2: 39/3/15, gene sets equal), n_OAF = 42 (key number and frozen in_OAF),
  fragment flags of freeze 2 == r2 table (all 57 gene rows), proven/probable among the 42 == key numbers (4, 1).
  Evidence class per tile == ts_gene_models `evidence`, fragment flag == its `fragment` column: no disagreement (TableS21.tsv of
  06:30, i.e. before the 07:04 regeneration, still agrees).
- `fragment_flags_freeze2` stays pathless in the registry: the freeze-2 flags are read from `family_membership` (freeze_id
  freeze2, column fragment_flag). inputs.tsv `used_by` still names Fig5/FigS14 for these inputs (generated column; not edited).

## HANDOVER spots
fig6: `# HANDOVER: splice counts on the selected models` (data_a), `# HANDOVER: freeze-2 fragment flags` and
`# HANDOVER: model-evidence composition` (data_c); figS: `# HANDOVER: splice counts on the selected models` (data_blocks).

## Messages (ruling 10)
- Fig6: "Spliced reads support the curated 130-aa TSOL18 model: the intron-2 acceptor it uses carries 3,265 fragments, the WBPS19
  acceptor 5 bp downstream none; TsM_000085200 and TsM_000120000 are probable fragments of one gene joined by transcripts; for
  the 42 annotated gene models carrying OAF units the evidence classes are a mix (11 RNA-supported, 10 in part, 6 contradicted,
  11 homology only, 4 single exon; 5 probable fragments)." (map: "RNA support differs between models" — keep, add the counts.)
- FigS20: as the map; TSOL16A's 3'-UTR intron carries 185 egg fragments (194 over all libraries).

## Points for the lead / not satisfied
- Wording check refuses "amplified libraries" (S-023's sentence; rule `duplicated`: "amplified" -> "collapsed"); the legend says
  "oligo-dT primed libraries with whole-transcriptome amplification" (same meaning). False positive in this context (ruling 11).
- Score uses RNA-seq reads only: GenBank intron 5 (= TsM_000955400 intron 14197-15007) is supported by an EST in the team's
  table; the legend defines the rule. WBPS19 intron 3 counts as supported (it is the curated transcript's 3'-UTR intron).
- C fill is the within-contig class: the reviewer's 10/6/6/11/4/5 (fragment as a sixth class) become 11/10/6/11/4 with 5
  outlined. Model-evidence composition is a handover item: if the handover names r2_evidence_class as THE class, the fill and
  the legend sentence change (data_c, one line).
- The C key is set inside the panel (table right of rows 2–3, marks above row 1, right of the names) — no room below at 175 mm.
- B rival WBPS19 models omitted; the 1-fragment junction 1810-2222 on contig_02710 (curated L084 intron, contradicted) is below
  the support rule and not drawn. Fig 6 at 175 mm exceeds the 172 budget by 3 mm (ruling 9: 175).
- FigS20 has no panel letter (one panel); RESPONSE rows still say "FigS20.A".
