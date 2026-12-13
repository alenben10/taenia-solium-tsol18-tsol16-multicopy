# WP-2 report: Fig 2 `locus`, Fig S1 `s_contigs`, Fig S2 `s_depth_other_loci`

2026-12-13. Brief: `redesign/WP-2.md`. All three render FINAL in strict mode (inputs fresh, freeze 2 = final freeze) and pass
`python -m figstyle.validate` 14/14; lint json without errors or warnings.

## 1. Products
| id | key | script | size (mm) | status |
|---|---|---|---|---|
| Fig2 | `locus` | `fig2_tsol18_locus.py` | 170 x 180 | FINAL, strict lint clean, validator PASS |
| FigS1 | `s_contigs` | `figS_contigs.py` | 132 x 85 | FINAL, strict lint clean, validator PASS |
| FigS2 | `s_depth_other_loci` | `figS_depth_other_loci.py` | 170 x 200 | FINAL, strict lint clean, validator PASS |

Legends: `figures/legends/locus.md` (236 words incl. title), `s_contigs.md`, `s_depth_other_loci.md` ({ref:} and {num:}
resolve; wording check clean). Old fragments `Fig3.md`, `FigS7.md`, `FigS8.md` moved to `figures/legends/retired/`.
Retired scripts (plain `mv`): `retired/fig3_tsol18_locus.py`, `retired/figS7_assembly_contigs.py`,
`retired/figS8_depth_other_loci.py`. Manifest: rows of Fig2/FigS1/FigS2 (old fig2_family, figS1_unit_embedding,
figS2_boundary_band) and of the retired Fig3/FigS7/FigS8 scripts removed by targeted `sed`; three new rows appended. Old
exports of Fig2, FigS1, FigS2, Fig3, FigS7, FigS8 moved by `figio.supersede` to `figures/superseded/20261213T_WP2_retire/`
(all dated 2026-12-12 22:22, i.e. old products; no new export of another package was touched). No inputs.tsv row added
(every input was registered). No figstyle edit.

## 2. What the figures show
- Fig2.A: the contig carrying the one 18K locus of each assembly (registry order), oriented with TSOL18 forward and
  aligned on its start: unit-length hit (grey arrow), partial unit (white arrow), flank (hatched arrow) of the T. solium
  unit / flank probes (minimap2 rows of `xsp18k_unit_hits`), TSOL18 exons (membership table) in 18K colour, contig ends,
  length at the right; head "Contigs with TSOL18 (assembled loci, not copy numbers)"; key at the right. Checked: one 18K
  locus per assembly in `type18_16_copies` and in the membership table (the script raises otherwise).
- Fig2.B: depth (`ratio_gc_corrected`, 200-bp windows) of the five interpretable libraries, 12.0-mm rows, labels outside
  right, one y range 0-10 (ticks 0, 4, 8), single-copy line over the fill; unit band (n100) "5.36-kb unit"; flank bracket
  "flank: 1.8–2.7 times single-copy depth (four libraries other than GA IIx)" (range from the flank row of
  `copy_number_named_loci`, the Table 2 input: 1.85, 2.01, 2.19, 2.66; GA IIx 3.01 recorded, not in the range); GA IIx
  row note "GC-linked excess at this locus"; GC row; a row of its own with the four N positions and the H69Y site; gene
  row with the exon-intron glyphs of the selected models of TSOL18 (curated, = the locus-feature CDS, asserted) and
  TsM_000955400 (six exons), the latter labelled "divergent, nearest type 18K" under its ID.
- Fig2.C: split-read junction copies of SRR646564 (heading + library in the label column); every junction class of the
  census drawn (HT, EF, two inverted, two spacer ends, two contig ends at 18,098; the clip clusters judged noise and
  the CENTER_PAIRS read-pair row are not drawn, as before). All five libraries' values, k-mer copies and the HT read-pair
  value are in the plotted data. Key of the four line styles under the panel.
- Fig2.D: model families M4 ("compatible; arm sizes and order not resolved") and M2a ("fits the junction counts;
  excluded by read linkage") from `tsol18_models_schematic`, one drawing per family (median N; N never drawn); key under
  the rows.
- FigS1: as old S7 without the TSOL18 block; divergent loci in the tint of their nearest Taenia type (consistent with
  FigS2), hatching = not a canonical small antigen; teal loci named above the WBPS19 row; the GCA_001870725.1-only 45W
  locus named "45W type" under its glyph; min glyph 1.5 mm; lengths in one column.
- FigS2: as old S8 in the Fig2.B form (12-mm rows, labels outside, ticks 0-6), exon-intron glyphs of the selected models,
  labels right of each glyph except the last of a row; deletion band in the two Peruvian genotype 1 rows plus a bracket
  "4,582-bp deletion in Peruvian genotype 1".

## 3. Messages checked against the drawn data (ruling 10)
- Fig2 (map: "... a flank at about two copies, arrangement compatible, not resolved"): holds. Proposed: "TSOL18 is one
  collapsed locus in each of four assemblies; reads show a 5,363-bp unit joined head to tail and a flank at 1.8–2.7
  times single-copy depth; two inverted arms are compatible, arm sizes and order not resolved."
- FigS1 (map: "the Tso31/TSO45 array each lie on single contigs"): proposed "TSOL16, and Tso31 with the TSO45 genes, each
  lie on one contig in each of the four T. solium assemblies; assembled loci, not copy numbers." ("array" avoided.)
- FigS2 (map: "the 45W/Tso31 contig is single copy with a deletion"): the right end of contig_00794 rises to 2-4 times in
  four libraries. Proposed: "Depth along the TSOL16 contig is about four times single-copy depth over its whole length;
  the Tso31/TSO45 contig is at single-copy depth over most of its length, with the Tso31-like locus deleted in Peruvian
  genotype 1."

## 4. HANDOVER spots
- `fig2_tsol18_locus.py` `flank_range`: `# HANDOVER: flank range key` (until then `copy_number_named_loci`, flank row).
- `fig2_tsol18_locus.py` `junction_values`: `# HANDOVER: junction copies canonical` (until then `tsol18_junction_arcs`).
- Freeze-2 gene colours: read from `family_member_table` / `family_loci_membership` (freeze2 now current; the member
  table and model selection were regenerated at 07:04 during this work and the figures re-rendered on them).
- Legend: the HT range 2.52–5.29 and the read-pair value 7.28 (4.79–11.87) are typed from the plotted data
  (`r2read_tsol18_split_HT_copies__*` keys exist but are non-numeric strings; no key for the read-pair value).

## 5. RESPONSE rows (WP-2)
fixed: A-030, A-032, A-034, A-036, A-067, A-068, S-014, S-034, S-040 (9); fixed differently: A-031 (1); deferred to data
handover: S-015 (1; drawn and labelled, canonical flank-range key pending). Recheck crops (600-dpi, from the TIFF):
`figures/review/recheck/Fig2_{A-030,A-031,A-034,S-014,S-015,S-034,A-036,S-040}.png`, `FigS1_A-067.png`, `FigS2_A-068.png`.
Compared with `Fig3_A_label_collision.png` (trace through 'GA IIx': gone, labels outside) and `Fig3_B_junction_arcs.png`
(no word for the numbers, leaders across arcs, pale box, N tick on a label: all gone).

## 6. Deviations (also in figures/DEVIATIONS.md)
Fig2 at 180 mm (5 mm over the budget, at the limit); rows stacked with explicit gaps after one constrained pass (layout
engine off before the letters); depth y range 0-10; C drawn by the script (not `LocusFigure.junctions(pairs)`), arcs at
6 and 14 mm (10 mm unused); unit band n100; bracket label lifted 1 pt; D spacer dotted / contig light grey; S1 divergent
tints; S2 deletion 4,582 bp (integrated key `read_l013_deletion_bp_report` still says 4,585).

## 7. For the lead / module
- `LocusFigure.junctions(pairs)` cannot hold the TSOL18 census (two nested arcs of one class at one depth; stubs next to
  arc ends; two junctions at one position). Suggest optional per-pair depth level and label side.
- `LocusFigure.bracket` label at 1 pt above its line touches by the raster rule (descenders).
- Constrained layout's 1.3-mm per-axes pad (`PAGE_PAD_IN` used as h_pad) makes 12-mm depth stacks ~4.6 mm apart; the
  176-mm budget assumed abutting rows.
- Multi-line labels with an underscore at 1.05 line spacing touch the next line (one text artist; invisible to the lint).
- Fig2.A draws TSOL18 exons, WP-3's Fig3.A draws 18K models as spans: one convention to agree.

## 8. Not satisfied with
- 180 mm instead of 175; D and A are compact (status labels two lines, A key beside the strip).
- C: the spacer stub at 9,235 is longer than the others (it must clear the outer inverted arc) and the outer inverted
  value sits off its apex (centred between the unit-to-flank line and that stub).
- FigS2 still uses the round-1 depth tracks (not superseded, but not regenerated in round 2).
