# WP-8: Fig 6 `gene_models` and its supplement `s_other_gene_structures`

Read first: `CONTRIBUTING.md` section 7, `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`, `figures/STYLE_AMENDMENTS.md`,
`figures/FIGURE_SET_FINAL.md` (Fig 6 budget), `redesign/PLAN_NOTES.md`, `results/integrated/gene_models/R2_GENE_MODELS_REPORT.md`,
STYLE_GUIDE 7.3, `consistency_rules.md` section 6 (model evidence words; TSO45-4B rule).

## (a) Products
| new id | key | size (mm) | scale | script |
|---|---|---|---|---|
| Fig6 | `gene_models` | 170 x 172 | FAMILY | `fig6_gene_models.py` (new; from `fig5_gene_models.py`) |
| FigS20 | `s_other_gene_structures` | 170 x 125 | FAMILY | `figS_other_gene_structures.py` (from `figS14_other_gene_structures.py`, panel A only) |

You also own `gene_model_draw.py` (shared drawing helpers): arc height cap and flat zero-read bracket are implemented there
(rule in STYLE_AMENDMENTS by WP-STYLE). Fig 6 budget: A 56 (three stage rows x 13 + three model rows x 4.5 with scores + axis);
inset row 20; B 44; C 42; gaps 10 = 172.

## (b) Panels
**A (old 5A; A-044, A-045, S-022, S-023).** TSOL18 curated (130 aa), WBPS19 (151 aa) and GenBank (434 aa) models as exon tracks, the
curated (selected) model filled in the 18K colour, the others open with 0.75-pt ink (A-011). Splice arcs per stage group row (egg,
stool-derived; cysticercus, evaginated, 24-48 h; cysticercus, evaginated, 120 h) with unique spliced fragments at the apex; arc
height capped at 9 mm; a model junction without reads is a flat dashed bracket 1.5 mm above the baseline with "0". Under each row
label: "n = 2 libraries, full depth" / "n = 6, 10 million pairs each". At the right of each model track one line: introns supported
/ introns of the model (e.g. curated: 2 of 2; WBPS19: intron 2 not supported, 0 fragments; GenBank: 1 of 5), computed from data.
NEW inset row (2,940-3,090 bp of contig_01408, joined to A by two 0.35-pt connectors): both acceptors (2,951 curated; 2,956
WBPS19), the true stop codon, the two 3'-UTR junctions, each arc labelled with the model that contains it; this also separates the
"4,008" and "440" arcs (A-044). True stop and "3'-UTR introns" marks kept.
**B (old 5B; A-043, S-024).** The TsM_000085200 / TsM_000120000 fragment pair and TsM_000334200: one horizontal scale for the whole
panel, ONE scale bar; row 1 = the two fragment pairs side by side (contig_01079 + contig_02710; contig_08084 + contig_02710), row 2
= contig_01878; all block heads on one baseline. Blocks labelled by gene model and contig (e.g. "TsM_000120000 (Tsol15),
contig_02710"; "TsM_000334200, contig_01878"); no locus IDs (L084, L060). Supported models filled FAMILY colour, other models open
0.75-pt ink; transcripts as ink boxes labelled consistently "EST GT..." / "mRNA GU..."; "Tsol15" at GU338867.1. The bracket "probable
fragments of the same gene" spans only the aligned 56-bp block on contig_01079 (25,066-25,121). "no RNA-seq read spans the join"
kept.
**C (old 5C; A-046, S-025).** One tile per annotated gene model or locus, rows OAF only / OAF and oncA-like / oncA-like only / OAF
loci without a gene model, tile fill = evidence class, outline = probable fragment, markers for contig edge and transcript proof.
Named genes first in their row at the regular pitch, each name at 45 degrees over its tile (pitch >= 5.1 mm for the named tiles),
gene names italic, protein names roman, one class per label row. Key gives the class counts for the 42 OAF models beside the tile
totals (S-025).
**FigS20 `s_other_gene_structures` (old S14A; A-082, A-083, A-084).** Splice-arc structures for TSOL16A (TsM_000130200), the 45W-type
model TsM_000794200 and the unnamed OAF model TsM_001033600: selected model filled FAMILY colour, rival open ink (A-011); heads name
gene and type, no locus IDs; stage labels two lines under a bracket "cysticercus" (or row pitch + 2 mm). Old panel B is removed;
its content is the table `ts_mixed_architecture` (WP-TABLES). TSOL16A's 3'-UTR junction (185 egg fragments) stays visible: Fig 7
cites it.

## (c) Start from / retire
`fig5_gene_models.py` (`wrap`, `row_label`, `data_a`, `draw_a`, `block_list`, `b_inputs_complete`, `data_b`, `draw_b`, `data_c`,
`draw_c`, `key_c`, `place`), `gene_model_draw.py` (`arc`, `arc_heights`, `label_xs`, `_inset`, `clear_nested`, `bar_scale`,
`connector`), `figS14_other_gene_structures.py` (`data_a`, `draw_block`). Retire `fig5_gene_models.py` and
`figS14_other_gene_structures.py`. Manifest: replace rows Fig6, FigS20; `figio.supersede` both before the first render.

## (d) Registry inputs
Existing: `tsol_curated_gff`, `wbps19_gff_tsol`, `gb_cds_alignments`, `tsol_gb_crosswalk`, `junctions_genomewide`,
`splice_libraries`, `model_intron_evidence`, `joined_models`, `cross_contig_evidence`, `l084_decisions`, `est_alignments`,
`model_selection`, `model_evidence_classes_r2`, `family_member_table`, `family_membership`, `key_numbers_r2_gene_models`,
`nomenclature_synonyms`, `mixed_architecture_check_r2`, `mixed_architecture_introns_r2` (the last two now feed the table, not the
figure). `fragment_flags_freeze2` is pending (freeze 2): C outlines wait for it.

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-043** (blocking; old Fig5 B -> Fig6.B [gene_models]; crop: `figures/review/art_editor/crops/Fig5_B_layout.png`)
  - Problem (reviewer): Three blocks on three vertical positions, four scale bars of three lengths ('200 bp' three times, one of them 60 mm from the block it belongs to; '500 bp'), empty area top right and under the right block; open boxes with a thin grey edge; navy exons (EVIDENCE colour) one panel below orange exons (FAMILY colour); 'EST' prefix on one accession only.
  - Fix (reviewer): One horizontal scale for the whole panel and one scale bar; two rows: row 1 = the two fragment pairs side by side (contig_01079 + contig_02710; contig_08084 + contig_02710), row 2 = contig_01878, all block heads on a common baseline; models open with 0.75-pt ink edge (database) or filled FAMILY colour (supported); transcripts as ink boxes labelled 'EST GT...' / 'mRNA GU...' consistently.
  - Instruction: One scale and one scale bar; two rows on common baselines; models filled FAMILY (supported) or open 0.75-pt ink; transcripts labelled 'EST ...'/'mRNA ...'.
- **A-044** (should; old Fig5 A -> Fig6.A [gene_models]; crop: `figures/review/art_editor/crops/Fig5_A_arc_labels.png`)
  - Problem (reviewer): '440' stands between the 4,008 arc and the 440 arc and touches both.
  - Fix (reviewer): Inner label below the baseline of the row (under the arc), or give the inner arc a leader to the right.
  - Instruction: Inner arc label below the baseline or with a leader; the inset (S-022) separates the 3' junctions.
- **A-045** (should; old Fig5 A -> Fig6.A [gene_models]; crop: `figures/review/art_editor/crops/Fig5_A_arc_labels.png`)
  - Problem (reviewer): The largest marks of the panel are three dashed arcs 25 mm high that mean 'no read'. Arc height grows with span, so absence of evidence dominates the picture and the panel takes 43% of the figure.
  - Fix (reviewer): Cap arc height at 9 mm (height = min(9 mm, k x span)); junctions without a read are drawn as a flat dashed bracket 1.5 mm above the baseline with '0'. Panel A then needs 55 mm instead of 78 mm.
  - Instruction: Arc height capped at 9 mm; zero-read junction as flat dashed bracket with '0' (gene_model_draw.py); panel A <= 56 mm.
- **A-046** (should; old Fig5 C -> Fig6.C [gene_models]; crop: `figures/review/art_editor/crops/Fig5_C_names.png`)
  - Problem (reviewer): 'TSOL18 TSOL16A TSO45-4 Tso31' are set as one line and tied to tiles by three crossing leaders; the tile pitch is irregular at the left to make room. 'Tsol15' is roman while the other four are italic.
  - Fix (reviewer): Named genes first in the row at the regular pitch, each name at 45 degrees directly over its tile (pitch 5.1 mm for the named tiles only); gene names italic, or all roman if they are proteins.
  - Instruction: Named genes first at regular pitch, names at 45 degrees over their tiles (>= 5.1 mm); one typographic class per label row.
- **A-082** (blocking; old FigS14 B -> FigS20.A [s_other_gene_structures]; TableS22 [ts_mixed_architecture]; crop: none)
  - Problem (reviewer): A typeset table (rules, 20 rows, 6 columns, hatch for 'not assessed') inside a figure file. Journals set tables from text; in a TIFF it cannot be edited, searched or read aloud.
  - Fix (reviewer): Move to a supplementary table (it is the per-model part of Table S16). Fig S14 then is panel A alone, 170 x 125 mm.
  - Instruction: Remove old panel B; its content becomes ts_mixed_architecture (built by WP-TABLES); the figure is panel A alone, 170 x 125 mm. [tables: WP-TABLES builds ts_mixed_architecture]
- **A-083** (should; old FigS14 A -> FigS20.A [s_other_gene_structures]; crop: `figures/review/art_editor/crops/FigS14_vs_Fig5_models_S14.png`)
  - Problem (reviewer): WBPS19 model filled, curated model open: the reverse of Fig 5A.
  - Fix (reviewer): See cross-figure row.
  - Instruction: Selected model filled in FAMILY colour, rivals open 0.75-pt ink (A-011).
- **A-084** (should; old FigS14 A -> FigS20.A [s_other_gene_structures]; crop: none)
  - Problem (reviewer): Three-line stage labels at a row pitch equal to three lines: rows 2-4 read as one paragraph of nine lines.
  - Fix (reviewer): Two-line labels ('6 h in culture, / not evaginated'; 'evaginated, / 24-48 h') under one bracket 'cysticercus'; or row pitch + 2 mm.
  - Instruction: Two-line labels under a bracket 'cysticercus', or row pitch + 2 mm.
- **S-022** (should; old Fig 5 A -> Fig6.A [gene_models]; crop: none)
  - Problem (reviewer): The corrected gene model is one of the strongest results and the figure does not show it. The curated and the WBPS19 model differ by a 5-bp shift of one acceptor (2,951 against 2,956): 3,264 fragments against 0. At this scale the two arcs lie on top of each other, no arc is tied to a model, and the reader cannot see which model the reads support or where the true stop lies relative to the WBPS19 exons.
  - Fix (reviewer): Add an inset of positions 2,940-3,090 with the two acceptors, the stop codon and the two 3'-UTR junctions, arcs labelled by the model that contains them. Print a one-line score per model at the right of each track (curated: 2 of 2 introns supported; WBPS19: intron 2 not supported, 0 fragments; GenBank: 1 of 5).
  - Instruction: Inset 2,940-3,090 with both acceptors, stop and 3'-UTR junctions, arcs tied to models; one-line score per model track.
- **S-023** (should; old Fig 5 A -> Fig6.A [gene_models]; crop: none)
  - Problem (reviewer): The egg row is two libraries at full depth, the cysticercus rows six libraries each cut to 10 million pairs; the panel shows 3,264 against 1 without saying so. The counts along the transcript rise from 271 (intron 1) to 3,264 and 4,008 (3' end), a 12- to 15-fold gradient that the legend does not mention and that a reader may take for alternative transcripts.
  - Fix (reviewer): Print 'n = 2 libraries, full depth' and 'n = 6, 10 million pairs each' under the row labels. Legend: 'counts rise towards the 3' end, as expected of oligo-dT primed, amplified libraries; rows are not normalised and are not compared'.
  - Instruction: 'n = 2 libraries, full depth' and 'n = 6, 10 million pairs each' under row labels; gradient sentence in the legend.
- **S-024** (should; old Fig 5 B -> Fig6.B [gene_models]; crop: none)
  - Problem (reviewer): The legend calls this 'the L084 / L060 pair' but no label on the panel carries L084 or L060, and the legend does not say which contig is which. The join of TsM_000085200 to TsM_000120000 rests on a 56-bp block of the cDNA and of one EST on contig_01079 (25,066-25,121); the bracket 'probable fragments of the same gene' spans the whole two-exon model.
  - Fix (reviewer): Label the blocks 'L084 (TsM_000120000, contig_02710)' and 'L060 (TsM_000334200, contig_01878)'; label Tsol15 at GU338867.1. State the 56 bp in the legend and draw the bracket over the aligned block only.
  - Instruction: Label blocks by gene model and contig (no locus IDs; resolves conflict with 7.4); Tsol15 at GU338867.1; bracket over the 56-bp block; legend states 56 bp.
- **S-025** (should; old Fig 5 C; figure plan -> Fig6.C [gene_models]; crop: none)
  - Problem (reviewer): The data do not say 'most'. Of the 42 annotated models with OAF units, 10 are RNA-supported, 6 in part, 6 are contradicted by RNA, 11 rest on homology only, 4 are single-exon and 5 are probable fragments. Over all 92 tiles homology only is 33.
  - Fix (reviewer): Writers: use the counts, not 'most'. Legend: add the six numbers for the 42 models (the key gives them for the 92 tiles only). Correct 'One tile per unit' to 'One tile per annotated gene model or locus'.
  - Instruction: Key gives the classes for the 42 OAF models beside the tile totals; 'one tile per annotated gene model or locus'. [legends]

Issues on these products owned by another package (read them; do not mark them): S-051 (WP-LEGENDS).
<!-- ISSUES:END -->

Module rules that bite here: A-002, A-005, A-006, A-009 (no L-numbers), A-011, A-015, A-016.

## (f) Wording
- "Supported by spliced reads"; the WBPS19 and GenBank models are "not supported" only for TSOL18; no "restored" or "corrected"
  models without RNA; "probable fragment of the same gene"; "42 annotated gene models carry OAF units", never "42 genes"; no
  ranking, tiers or "candidates"; "TSO45-4B" only for the 152-aa transcript; "predicted" before any topology term.
- Evidence classes exactly: RNA-supported; RNA-supported in part; contradicted by RNA; homology only; single exon, not assessable.

## (g) Data handover
`# HANDOVER: splice counts on the selected models` (the inset and scores read `model_intron_evidence`; the egg-count composition is
WP-9's); `# HANDOVER: freeze-2 fragment flags` (C outlines; until then `model_evidence_classes_r2`); identifier renames, if the
handover renames models, through `nomenclature_synonyms`.

## (h) Acceptance
- Sizes as in (a); strict lint; validator PASS for Fig6 and FigS20. Arcs <= 9 mm; named tiles at >= 5.1 mm; one scale bar in B.
- Re-make `Fig5_A_arc_labels.png`, `Fig5_B_layout.png`, `Fig5_C_names.png`, `FigS14_vs_Fig5_models_*.png` regions from the new
  figures (`figures/review/recheck/Fig6_A-044.png`, `Fig6_A-043.png`, `Fig6_A-046.png`, `FigS20_A-083.png`) and compare; crops for
  S-022 (inset), S-023, S-024.
- Draft legend notes per key in `figures/legends/drafts/`; RESPONSE rows; QA_LOG.
