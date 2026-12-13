# Figure style guide

*Taenia solium* oncosphere-antigen family paper. Written 2026-12-12 by the art editor.
This guide decides **how** every figure looks. Which figures and panels exist is decided in `figures/plan/`.

Everything here is meant to be implemented once, in `workflow/18_figures/figstyle/` (specification:
`module_spec.md`), and imported by every figure script. A figure script chooses a width class, a height, the
data and the plot primitives. It does not choose fonts, sizes, colours, line weights or export settings.
Where this guide says "never", the exporter refuses the figure (section 9.3).

Companion files in this directory:

| file | content |
|---|---|
| `palette.tsv` | every colour: hex, role, semantic assignment, lightness, contrast, greyscale value |
| `palette_validation.txt` | colour-vision and contrast checks, as run |
| `build_palette.py` | writes the two files above |
| `existing_figures_critique.tsv` | the 27 existing figures: score, problems, fixes, form change |
| `module_spec.md` | the shared style module: layout and function signatures |
| `samples/*.png` | rendered samples (synthetic values); `samples/make_samples.py` draws them |

## 1. Journal requirements

Looked up on 2026-12-12.

| requirement | PLOS Negl Trop Dis | Int J Parasitol (Elsevier) | Parasites & Vectors (BMC) | **this paper** |
|---|---|---|---|---|
| width | 6.68–19.05 cm; ≤ 13.2 cm to align with the text column | 90 mm, 140 mm, 190 mm (minimum 30 mm) | 85 mm (half page), 170 mm (full page) | **85, 132 or 170 mm** |
| height | ≤ 22.23 cm, caption excluded | not stated | ≤ 225 mm for figure **and** legend | **≤ 215 mm; main figures ≤ 180 mm** |
| fonts | Arial, Times or Symbol only | Arial/Helvetica, Courier, Symbol, Times | "all fonts must be embedded" | **Arial metrics, one sans family** |
| text size | 8–12 pt | about 7 pt at final size; sub/superscript ≥ 6 pt | "legible" at final size | **8 pt; panel letters 12 pt** |
| line weight | none stated (0.2 mm in one software note) | 0.10–1.5 pt for vector art | > 0.25 pt at final size | **0.35–1.5 pt** |
| formats | TIFF or EPS only | EPS or PDF for vector; TIFF/JPG/PNG for raster | PDF, EPS, TIFF, PNG and others | **PDF master, 600-dpi TIFF, SVG, PNG preview** |
| resolution | 300–600 dpi, not above 600 | photographs ≥ 300 dpi; bitmapped line art ≥ 1000 dpi | about 300 dpi at final size | **vector; raster copy at 600 dpi** |
| colour | RGB 8 bit or greyscale; no alpha channel; flattened; LZW | RGB preferred; accessible to readers with impaired colour vision | not stated | **sRGB, no transparency anywhere** |
| file size | ≤ 10 MB | not stated | ≤ 10 MB | **≤ 10 MB** |
| title / legend | not in the figure file | title "not displayed on the figure itself" | in the manuscript, not the graphic; keys **in** the graphic | **no titles; key in the figure** |
| panels | one file per figure; lettered labels, cited "Fig 1A" | separate file per figure | one composite file; parts a, b, c | **capital bold letters (switchable)** |
| file names | `Fig1.tif` | `Figure_1` or similar | upload order | **`Fig1.pdf`, `FigS3.pdf`** |

Sources:

- PLOS NTDs, "Figures": <https://journals.plos.org/plosntds/s/figures> (read directly).
- IJP guide for authors: <https://www.sciencedirect.com/journal/international-journal-for-parasitology/publish/guide-for-authors>
  (read directly), with the Elsevier artwork pages it points to:
  <https://www.elsevier.com/about/policies-and-standards/author/artwork-and-media-instructions/artwork-sizing> and
  `.../artwork-types`, `.../artwork-overview`.
- Parasites & Vectors, "Preparing figures". The live page
  (<https://parasitesandvectors.biomedcentral.com/submission-guidelines/preparing-your-manuscript>) now redirects to
  `link.springer.com`, which answered both of my fetch attempts with a browser challenge. The values above are
  from the Internet Archive copy of 2025-05-26
  (<https://web.archive.org/web/2025/https://parasitesandvectors.biomedcentral.com/submission-guidelines/preparing-your-manuscript>).
  **The current page is not verified.**

The strictest common denominator, and how conflicts are settled:

1. **Width.** 85 mm satisfies BMC's half page, lies inside the PLOS range and under Elsevier's 90 mm. 170 mm
   satisfies BMC's full page and lies under Elsevier's 190 mm and PLOS's 190.5 mm. 132 mm is the PLOS text
   column and lies under Elsevier's 140 mm; at BMC it is placed as a full-width figure with margins.
2. **Height.** PLOS allows 222 mm, BMC 225 mm including the legend. Hard limit 215 mm. A main figure stays at
   or under 180 mm so that a legend fits beneath it under the BMC rule.
3. **Text.** PLOS is strictest: nothing under 8 pt, nothing over 12 pt. Elsevier's 6-pt floor for
   sub/superscripts is met by not using sub/superscripts (section 3.5).
4. **Lines.** Over BMC's 0.25 pt and at or under Elsevier's 1.5 pt.
5. **Resolution.** PLOS caps raster files at 600 dpi; Elsevier wants 1000 dpi for bitmapped line art. The
   conflict disappears with vector files: PDF goes to Elsevier and BMC, the 600-dpi TIFF only to PLOS.
6. **Transparency.** PLOS forbids alpha channels and layers. No artist in any figure has alpha below 1
   (section 4.8 gives the opaque replacement).
7. **Panel letters.** PLOS and IJP print capitals, BMC lower case. Capitals by default; one profile switch
   changes all figures (section 2.4).

One point to confirm with the IJP editorial office if IJP is chosen: the current guide carries Elsevier's
template sentence "do not submit multiple images or graphs combined into one file". IJP prints multi-panel
figures, so I read the sentence as aimed at photographs, but I have not verified that.

## 2. Page geometry

### 2.1 Widths and heights

| class | name in code | width | use |
|---|---|---|---|
| single column | `W1` | 85 mm = 3.346 in | one panel, or two stacked |
| 1.5 column | `W15` | 132 mm = 5.197 in | two panels side by side, a matrix with long row labels |
| double column | `W2` | 170 mm = 6.693 in | everything with three or more panels, tracks, trees |

Height is a multiple of 5 mm, from 40 mm to 215 mm. Preferred heights: 60, 85 and 120 mm at `W1`; 80 and
120 mm at `W15`; 70, 110, 150 and 180 mm at `W2`. A supplementary figure may use 215 mm. A figure that needs
more than 215 mm is split into `FigS3`, `FigS4`, … or becomes a table.

The figure is created at its final size and saved at that size. `bbox_inches="tight"` is forbidden: all 27
existing figures use it, which is why none has a defined width.

### 2.2 Margins and gaps

- Layout engine: `constrained`, with `w_pad = h_pad = 1.5 pt`, `wspace = hspace = 0.05`.
- The outermost ink is at least 0.5 mm from the page edge (the 1.5-pt pad), which also gives the white border
  PLOS recommends.
- Panels whose tick labels differ a lot in length go into separate sub-figures (`fig.subfigures`), one per
  row, so that one panel's long labels do not shrink its neighbours. The rendered samples show why: before
  this rule the layout engine squeezed a panel to a third of its width.
- A legend is attached to the figure or sub-figure with `loc="outside lower center"` (or `outside right
  upper`), never with `bbox_to_anchor`, so that the layout engine reserves its space.

### 2.3 Panel grids

Allowed grids at `W2`: 1×2, 1×3, 2×2, 2×3, and "one tall panel left, two stacked right" (width ratio 0.8 : 1.2).
At `W15`: 1×2 and 2×1. At `W1`: 1×1, 2×1, 3×1. Width ratios come from {1 : 1, 1.3 : 1, 2 : 1}. Panels in a
row share their top edge; panels in a column share their left axis line.

### 2.4 Panel letters

- Capital letter, bold, 12 pt, ink. No parentheses, no full stop: **A**, **B**, **C**.
- Position: left edge of the letter on the left edge of the panel's bounding box (tick labels and axis title
  included), baseline 4 pt above the top of the axes.
- Order: left to right, then top to bottom.
- Sub-panels are not lettered "B1, B2": a set of tracks or small multiples is one panel with row labels.
- `profile="bmc"` switches all letters to lower case; nothing else changes.

## 3. Typography

### 3.1 Font

`fc-list` on the build machine: **Arial is not installed. Liberation Sans is**, in regular, bold, italic and
bold italic, as TrueType. Liberation Sans has the metrics of Arial, so line breaks and label widths are the
same with either font.

- Font chain: `Arial`, then `Liberation Sans`. If neither is found the module raises an error; it does not
  fall back.
- Not allowed as fallback: DejaVu Sans (what all 27 existing figures use; a typical label measures 19 %
  wider than in Liberation Sans, so every layout changes) and Nimbus Sans (OpenType/CFF outlines, embedding
  not tested here; it lacks the thin-space glyphs).
- One family for everything, including mathematical text: `mathtext.fontset = custom`, `mathtext.rm = sans`,
  `mathtext.it = sans:italic`, `mathtext.bf = sans:bold`, `mathtext.default = regular`.
- No serif, no monospace, no condensed face.
- Embedding: `pdf.fonttype = 42`, `ps.fonttype = 42`, `svg.fonttype = none`. Three existing PDFs embed
  Type 3 fonts; that is refused.

PLOS names Arial. The PLOS file is a TIFF, in which a font has no name, and Liberation Sans is drawn with
Arial's metrics. For the PDF, the embedded font is called LiberationSans; whether a journal's preflight
objects to that name is not verified. Installing Arial on the build machine (`ttf-mscorefonts-installer`)
removes the question and changes no layout; that is the owner's decision.

Glyphs checked in Liberation Sans: − × ≥ ≤ ± · – ′ ° … Δ α β Γ ψ µ → ≈ and thin spaces are present. ◆ is
not: symbols are always drawn as markers, never typed as text.

### 3.2 Sizes at final size

| element | size | weight, style | colour |
|---|---|---|---|
| tick labels | 8 pt | regular | ink |
| axis titles | 8 pt | regular | ink |
| legend text, direct labels, annotations, cell values | 8 pt | regular | ink |
| secondary annotation (reference-line labels, "n = ", units, notes) | 8 pt | regular | `n700` |
| row or facet heading inside a panel (species name over a block, locus name over a track) | 8 pt | bold | ink |
| panel letter | 12 pt | bold | ink |

There are exactly two sizes. There is no 6-pt or 7-pt text in any figure, main or supplementary. If a label
does not fit at 8 pt, the design is wrong: collapse, label a subset, or move the content to a table
(sections 5.6, 7.1).

Line spacing 1.05 for two-line labels. Sentence case everywhere: "Depth relative to single-copy depth", not
Title Case, and not all lower case as in several existing figures.

### 3.3 Italics, and gene versus protein names

| what | style | examples |
|---|---|---|
| genus and species | italic | *T. solium*, *Echinococcus granulosus* |
| higher taxa | roman | Taeniidae, cestodes, taeniid |
| protein, antigen | roman, as in `nomenclature_synonyms.tsv` | TSOL18, TSOL16A, TSOL16B, TSOL45-1A, Tso31a, EG95, To18, TSA-18 |
| gene, locus, transcript | italic, same spelling and capitals as the protein or transcript name | *TSOL18*, *TSOL16*, *TSO45-1A*, *Tso31* |
| type names | roman | 18K type, 16K type, 45W type, EG95 type, oncA-like group |
| family | roman | OAF; FnIII-like oncosphere-antigen family |
| WormBase ParaSite gene IDs, accessions | roman | TsM_000390400, AF017788.1 |
| amino-acid changes | roman | H69Y, T37M, Y69 |
| *n* in "n = 5" | roman in figures (kept plain so that it never mixes with gene italics) | n = 5 |

The rule for the two vaccine antigens: a label that names the **molecule** (antigen, protein model, domain
drawing, structure prediction) is roman, TSOL18. A label that names the **gene or its locus** (gene models,
locus tracks, copy number, read depth, transcripts) is italic, *TSOL18*. The lower-case symbol *tsol16* of
Gauci & Lightowlers 2003 appears only where the text quotes that paper, never in a figure. Wording rule W5
of `nomenclature_wording_rules.tsv` holds: TSOL for the vaccine-antigen proteins, TSO45-*n* plus splice
letter for genes and transcripts, Tso31a–d as published; no mixing. Rule W4 holds: "TSO45-4B" labels only the
152-aa transcript. Two existing figures break it.

The triage brief itself writes the gene names in roman in the title direction ("Multi-copy TSOL18 and TSOL16
vaccine-antigen genes"). If the owner prefers roman gene names throughout, `figstyle.text.gene()` is the one
place to change.

Internal identifiers are not text for readers. Not in a main figure: L050, SG001, A001, SE041, O158, N7,
"round-0", "frozen rule", "LOTO", snake_case keys, file names, variable names (S_OAF, t_hi). In a
supplementary figure a locus ID may appear in roman if the supplementary table uses the same ID.

### 3.4 Species names

Each species has one short and one long form in the registry (`module_spec.md`, section 4). The genus
initial is ambiguous in this species set (three genera in H, three in S, two in M), so the short forms are:

*T. solium*, *T. saginata*, *T. asiatica*, *T. multiceps*, *T. ovis*, *T. pisiformis*, *Hyd. taeniaeformis*,
*E. granulosus*, *E. multilocularis*, *Hym. microstoma*, *Mes. corti*, *Sch. mansoni*, *Schm. mediterranea*,
*Mac. lignano*, *Homo sapiens*, *Sus scrofa*.

The focal species, *T. solium*, is bold italic in row and column labels. Assembly or genotype qualifiers follow
in roman: *T. solium* (WBPS19), *T. solium* (GCA_001870725.1).

### 3.5 Numbers and units

- Thousands separator: comma from 1,000 (5,363 bp; 12,356). Decimal point.
- Decimals: copy ratios one decimal (2.2), fractions as whole per cent, scores and TM-scores two decimals,
  bit scores whole numbers. No value is printed with more digits than its source table justifies
  ("RPM 240.032" in an existing figure is refused).
- Per cent: "25%" on tick labels with the unit in the axis title ("Reads with Y69 (%)", ticks 0, 20, 40).
- Ranges: en dash without spaces (4–5, 28–32 bits). Minus: U+2212. Multiplication: ×.
- Units in the axis title in parentheses, SI spacing: (kb), (aa), (bits), (%). A hyphen in compound
  modifiers: 5.36-kb unit.
- Genomic positions in kb, or Mb when the span exceeds 1,000 kb. Never raw base pairs on an axis.
- No scientific notation on ticks and no "×10³" multiplier: rescale the unit.
- Logarithmic axes carry plain numbers (0.5, 1, 2, 5, 10; 1, 10, 100, 1,000), never 10ⁿ.
- No sub- or superscripts: write log2 and log10. This keeps every glyph at 8 pt.
- Sample size: "n = 26" with spaces.

## 4. Colour

Method: the `dataviz` skill (form first, colour by job, validate by computation, never by eye), adapted to
print: every mark colour has at least 3 : 1 contrast against white, there is no dark mode, and transparency
is replaced by opaque tints.

### 4.1 What colour may encode

| job | what | how |
|---|---|---|
| identity | family and type; genotype | categorical hues, fixed assignment (4.3, 4.4) |
| order | evidence class; species group; stage | one-hue or neutral ordinal ramps (4.5) |
| magnitude | expression, counts, scores | sequential map, one hue, light to dark (4.6) |
| polarity | above or below a stated reference | diverging map with a neutral midpoint (4.6) |
| emphasis | the focal species or series | ink and weight against grey; not a hue (4.7) |

Everything else is ink and grey. The default colour cycle of the style is a single ink, so colour never
appears by accident: it has to be requested from the registry by its semantic key.

### 4.2 Master palette

Seven hues in a fixed slot order, plus neutrals. Hex codes are in `palette.tsv`; sample
`samples/sample_1_palette_sheet_170mm.png`.

| slot | name | hex | OKLCH L | contrast on white |
|---|---|---|---|---|
| 1 | blue | `#1f5fbf` | 0.50 | 6.1 |
| 2 | orange | `#e4762c` | 0.68 | 3.0 |
| 3 | plum | `#80257b` | 0.44 | 8.5 |
| 4 | teal | `#03999f` | 0.62 | 3.5 |
| 5 | olive | `#516009` | 0.46 | 6.9 |
| 6 | lavender | `#a67ef0` | 0.68 | 3.1 |
| 7 | brick | `#b3261e` | 0.50 | 6.5 |

| neutral | hex | use |
|---|---|---|
| ink | `#1a1a1a` | text, axes, ticks, tree branches, gene-model lines, emphasis |
| n700 | `#4d4d4d` | secondary text, hatch lines, swatch edges |
| n500 | `#808080` | reference lines, context marks; never text |
| n300 | `#b3b3b3` | context fills, range bars, generic FnIII |
| n200 | `#d9d9d9` | "no support" cells, collapsed-clade wedges, grid where allowed |
| n100 | `#ededed` | reference bands |
| white | `#ffffff` | surface; 0.5–1 pt gaps between touching fills |

### 4.3 FAMILY scale

Used wherever a mark stands for a domain unit, gene, locus or clade of the family: tree strips, gene glyphs,
locus blocks, row strips of heat maps, points in score and structure plots.

| key | meaning | colour |
|---|---|---|
| `fam.oaf` | OAF member without a named type; also the family as a whole | blue |
| `fam.18k` | 18K type (TSOL18, To18, TSA-18) | orange |
| `fam.16k` | 16K type (TSOL16, To16, TSA16) | brick |
| `fam.45w` | 45W type (TSOL45/TSO45, To45W, TSA-9); Tso31 has the same colour and a direct label | teal |
| `fam.eg95` | EG95 type (EG95, EM95); oncB has the same colour and a direct label | plum |
| `fam.onca` | oncA-like FnIII group | lavender |
| `fam.generic` | generic FnIII domain | n300, 0.35-pt n700 edge |
| `fam.undecided` | undecided by sequence (the *M. corti* group) | white, 0.75-pt ink edge, `//////` hatch; as a point: open diamond |

The two vaccine-antigen types have the two warm colours. "Undecided" has no hue on purpose: it is a third
state, not a class.

### 4.4 GENOTYPE scale

Used in read-based figures. Hue is the genotype; marker shape and fill are the library.

| key | genotype | colour | libraries (marker) |
|---|---|---|---|
| `gt.mex_ref` | Mexico reference genotype (the assembly genotype) | ink | 454 Titanium SRR522869 (▲ filled); 454 GS20 pool SRR522868 (▽ open) |
| `gt.mex_a` | Mexico genotype A | olive | GA IIx SRR524725 (● filled) |
| `gt.peru_1` | Peru genotype 1 | plum | HiSeq paired-end SRR646564 (● filled); mate-pair SRR650708 (□ open) |
| `gt.peru_2` | Peru genotype 2 | n500 | 454 SRR644531 (◇ open) |
| `gt.zambia` | Zambian material | n500 | genomic run (○ open); egg RNA (□ open) |

Display labels come from the registry in two parts, "Mexico genotype A" and "GA IIx"; accession numbers go to
the legend text and Methods. "Genotype", never "isolate" (triage). The colour is the genotype, not the
country: there is no Mexico colour and no Peru colour.

### 4.5 Ordinal scales

**EVIDENCE** (one hue, darker = more support): `#002966`, `#1551a8`, `#4f80cc`, `#90afe1`; "no support" is
n200; "not assessable" is white with n500 `//////` hatch. Used for egg-RNA evidence classes, gene-model status
(complete … ORF fragment; disrupted = hatch) and any other graded support. The class names shown are words
("spliced reads in both libraries"), never codes.

**SPECIES GROUP** (neutral ramp, ordered by relatedness to *T. solium*): Taeniidae ink, other cestodes n700,
trematodes n500, free-living flatworms n300, mammalian hosts white. Every swatch has a 0.35-pt n700 edge.
Always with a text label or bracket.

**STAGE** (neutral ramp, life-cycle order): egg ink ●, oncosphere n700 ▲, metacestode n500 ■, adult n300 ◆.
Stages are encoded first by position (columns in life-cycle order) and label; the ramp and markers are for
sample-level scatter plots and strips.

Tree support uses the same grammar: a filled ink dot is a stable split, no dot is not.

### 4.6 Maps for heat maps

- **Sequential `seq_blue`**: ten anchors from `#f1f5fc` to `#012357`, interpolated in OKLab. Steps between
  anchors differ by at most a factor 1.19 in OKLab distance; lightness falls monotonically also under
  simulated protanopia, deuteranopia and tritanopia, and in greyscale. Low is light. The scale starts at
  zero or at a stated value, and the colour bar says which.
- **Diverging `div_blue_orange`**: eleven anchors, blue `#10448f` … neutral `#f2f2f2` … orange `#713406`,
  both arms with identical lightness steps. Limits are symmetric about the reference. Blue is below, orange
  above. In greyscale the two arms are identical, so a diverging heat map also prints the sign: the cell
  value with its − or +, or a dot in every cell of the negative arm.
- **Context `seq_grey`**: white to ink, for background densities (hexbin under highlighted points).
- No rainbow, no viridis (one existing figure uses it on a matrix that is 80 % zeros, which turns the page
  dark purple and inverts the paper's "dark = more"), no jet, no red–green.
- Zero is drawn with anchor 0 and prints "0" in n700 if cells are annotated. The legend says "0 = not
  detected". Missing or not assessable is hatch on white. The two never share a colour.

### 4.7 Emphasis

The focal species or series is ink, 1.5-pt line or bold label; the others are n500 at 0.75 pt (n300 for a
third tier), each labelled directly. Seven species in seven hues, as in the existing family-share figure, is
replaced by this.

### 4.8 Rules

1. **One categorical scale per figure**: FAMILY or GENOTYPE, never both. In a read-based figure gene models
   are ink, or carry their FAMILY colour only if the figure has no GENOTYPE marks.
2. **No categorical hue outside the two scales.** "Curated" versus "annotated" model, "observed" versus
   "expected", "strict" versus "permissive": filled versus open, ink versus n300, or position.
3. **At most six hues in a panel.** More classes means the wrong form: use small multiples, direct labels or
   a table.
4. **Colour is never the only encoding** (section 10).
5. **No status colours.** Nothing is red because it is "wrong" or green because it is "good".
6. **Text is ink or n700**, never a series colour. A label inside a fill is white on all seven hues, on n700
   and on sequential anchors 5–9; ink on n300 and lighter and on anchors 0–4.
7. **No transparency.** A lighter version of a hue is `tint(colour, 0.25)`, the opaque equivalent of 25 %
   opacity on white. Overlap is handled by white marker edges, open markers or binning (section 5.5).
8. **No fill-only borders.** Touching fills are separated by a white gap, not by a dark outline. Outlines
   are for white and near-white fills only.
9. A hue of the master palette is never used for decoration (panel backgrounds, boxes, arrows).

### 4.9 Validation

Run: `python build_palette.py <dataviz skill>/scripts`; result in `palette_validation.txt`. The checks are
those of the skill's `validate_palette.py` (OKLCH lightness band, chroma floor, OKLab ΔE × 100 under
Machado-2009 protan and deutan simulation, normal-vision floor, WCAG contrast). The skill's JavaScript twin
does not start under the Node 18 on this machine (ES-module syntax); the Python twin was used.

| set | check | result |
|---|---|---|
| master palette, slot order, adjacent pairs | all five checks | pass; worst adjacent CVD ΔE 17.9, normal 21.0; all seven ≥ 3 : 1 |
| FAMILY scale, six hues, **all pairs** | all five checks | pass; worst CVD ΔE 11.4 (blue–plum), normal 17.7 |
| FAMILY scale with generic grey and ink | pairwise | worst 11.0 (teal–n300) |
| GENOTYPE scale: ink, olive, plum, n500, all pairs | pairwise | worst 15.8 (olive–plum) |
| master palette, **all 21 pairs** | CVD separation | **fail as expected**: brick–olive ΔE 5.3 under deuteranopia; every other pair ≥ 11.4 |
| EVIDENCE ramp | ordinal checks | pass (monotone, gaps ≥ 0.06, light end 2.2 : 1, one hue) |
| neutral ramp | lightness checks | monotone, smallest gap 0.17, light end 2.1 : 1 |
| `seq_blue` | monotone lightness; uniformity | pass, also under three CVD simulations |
| `div_blue_orange` | arm symmetry; opposite arms under CVD | symmetric to 0.001 L; ΔE 9.3–24.3 |

The one failing pair, brick and olive, is the 16K type and Mexico genotype A. They belong to different
scales, and rule 4.8.1 keeps the two scales out of the same figure. A grid search over OKLCH colours with
≥ 3 : 1 contrast (36 hues × 6 lightness × 4 chroma levels) did find seven-colour sets that pass all pairs
(worst ΔE 12.4), but only by pairing two shades of one hue (two blues, two oranges), which read as an order
and not as categories. With distinct hues I did not find a set of seven that passes all pairs; that search
was not exhaustive.

Known compromises, stated so that nobody is surprised:

- **Plum** is the EG95 type in family figures and Peru genotype 1 in read figures. EG95-type genes are not
  *T. solium* genes and do not occur in read figures.
- **Blue** is the family (OAF), the evidence ramp and the sequential map. I treat blue as the paper's
  "quantity of family signal" hue. Where a FAMILY strip sits beside a blue heat map, a 1.5-mm white gap and a
  strip heading separate them.
- **The neutral ramp** serves species groups and stages. They are distinguished by position and are always
  labelled.

### 4.10 Greyscale

Luma (0 black, 100 white): plum 25, brick 26, olive 34, blue 35, teal 48, orange 53, lavender 56. In
greyscale the hues fall into two groups and merge within each. The sequential map and both ramps survive
greyscale; the categorical scales do not, which is one more reason for section 10, rule 1.

## 5. Marks and lines

### 5.1 Line weights (pt, at final size)

| name | weight | use |
|---|---|---|
| hair | 0.35 | leader lines, minor ticks, hatch, swatch edges, synteny links, strand chevrons |
| axis | 0.5 | spines, major ticks, tree branches, reference lines, step outlines of depth |
| context | 0.75 | context series, interval lines, junction arcs, open-marker edges |
| data | 1.0 | data lines |
| emphasis | 1.5 | the focal series, median bars |

Nothing under 0.35 pt and nothing over 1.5 pt. Round joins, butt caps on data lines and bars.

### 5.2 Markers

- Diameter 4 pt (`markersize = 4`); 3 pt for strip plots with more than 20 points per group; 4.5 pt for open
  markers and for the single emphasised point. Never under 2.5 pt.
- Filled markers have a 0.5-pt white edge, so that overlapping points stay countable. Open markers have a
  white face and a 0.75-pt edge in the series colour.
- Shapes: ● ▲ ▼ ■ ◆ only, assigned by the registries. A shape never encodes what an axis already encodes
  (the existing structure figure uses four shapes for four x categories).

### 5.3 Bars or dots

| data | form |
|---|---|
| counts with a true zero, few categories | horizontal bars, thickness ≤ 4 mm, gap ≥ 40 % of the slot, ink or one scale colour, square ends |
| proportions, ratios, anything on a log axis, anything with an interval | dots (with interval or range), never bars |
| two nested sets (strict within permissive) | nested bar: narrow ink bar inside a wide n300 bar |
| before/after or observed/expected per item | dumbbell |
| part-to-whole across several rows | stacked bar only with ≤ 4 classes; otherwise a matrix of shares |
| ranking of many items | ranked horizontal dots, top 15 at most, the rest in a table |
| a distribution with n < 50 per group | every point (strip plot) plus a 1.5-pt median bar |
| a distribution with n ≥ 50 | step histogram, or box (0.5 pt, open) with outliers; no violin without points |

Bars start at zero. A bar on a log axis is refused. Bars are not coloured by category when the category is
already on the axis. Values are printed at the bar end only when there are eight bars or fewer; otherwise
the axis carries them.

No pie, donut, 3-D, radar, or dual-axis chart. Two measures of different scale get two panels that share
the other axis.

### 5.4 Intervals and ranges

Two things that look alike in the existing figures are drawn differently here:

| what | primitive | look |
|---|---|---|
| **range across libraries** (minimum to maximum of the libraries shown) | `range_bar` | an n300 filled rectangle as wide as the dodged points, with **every library drawn as its own marker** on top; key entry "range across the 5 libraries" |
| **computed interval** (binomial interval of a read fraction, bootstrap interval) | `interval` | 0.75-pt ink line with 2-pt caps through the point; the legend text names the method and level |
| **interquartile range of a reference set** | `range_bar` in n200 with a 1.5-pt median tick | key entry names the set ("IQR of 50 size-matched families") |

A range across libraries is never drawn with caps and never called a confidence interval: the libraries are
not replicates of one population. With three genotypes, no mean ± SD and no box plot.

### 5.5 Overplotting

- Up to about 300 points per panel: individual markers with white edges; horizontal jitter of at most
  ± 0.2 category widths with a fixed seed (`figstyle.RNG_SEED`); never vertical jitter on a value axis.
- Integer-valued data: no jitter that moves a point to a non-existent value. Zero is its own position after
  a marked axis break, not "value + 1" on a log axis.
- More than about 300 points: 2-D binning (`hexbin`, `seq_grey`, with a colour bar "genes per bin") for the
  background class; only the highlighted class is drawn as points.
- No alpha.

### 5.6 Heat maps

- Cells are drawn as vector rectangles with a 1-pt white gap, not as a smoothed image.
- **Cell annotation** only when every cell is at least 6.5 mm wide and 3.6 mm high and the value has at most
  four characters. One value per cell, one line. Text colour by the rule in 4.8.6. Otherwise no numbers: the
  values are in the plotted-data table.
- Rows and columns have a stated order: tree order for species, life-cycle order for stages, type order
  (18K, 16K, 45W, EG95, unnamed, oncA-like) then a data-driven order within type. Alphabetical order of
  internal keys is not an order.
- Equal cell size across all panels of one figure.
- Colour bar: 2.5 mm wide, at most 30 mm long, to the right or below, with at most six ticks and a title that
  names quantity and unit. Drawn as 64 vector steps (the stock matplotlib colour bar puts a raster image into
  the PDF, which the validator reports).
- Row labels at 8 pt need 3.6 mm per row, so a 215-mm page holds about 50 labelled rows. More rows: label
  only named genes with leader lines, or split the figure.

### 5.7 Grid, spines, ticks

- Spines left and bottom only, 0.5 pt, ink. No box. Matrices, trees and gene tracks have no spines.
- Ticks point outward, 2.5 pt long (minor 1.5 pt, log axes only). At most six labelled ticks per axis.
- No grid. Exception: a ranked dot plot may carry 0.35-pt n200 guide lines along the rows.
- A category axis has no tick marks, only labels.
- Category labels are horizontal. If they do not fit: turn the chart so that categories are on the y axis;
  or break the label over two lines; column heads of a matrix may be turned 45°, anchored at their start.
  Text at 90° is allowed only for y-axis titles and strip headings.

### 5.8 Reference lines and bands

- Reference line (single-copy depth, threshold, expected ratio): n500, 0.5 pt, dashed (4, 2). A second
  reference in the same panel is dotted (1, 1.5). The label sits at the line's end, outside the data, in
  n700, in words ("upper threshold", "1 copy in 4"). Variable names and three-decimal values go to the
  legend.
- Band (single-copy band, undecided band, bracketed interval): n100, or `tint(colour, 0.25)` when it belongs
  to a FAMILY class; labelled directly.
- A zero line where zero has meaning: solid n500, 0.5 pt.
- Dashing is reserved for reference lines and for the second of two series in one hue. Grid and axes are
  never dashed.

## 6. Axes

- Axis title: what was measured, then the unit in parentheses. Sentence case. No abbreviations that are not in
  the manuscript's abbreviation list.
- A value axis of counts, depths or proportions starts at zero unless it is logarithmic. A truncated linear
  axis needs a break mark (two short oblique strokes, 0.5 pt) and the word "break" is not enough.
- Log axis: major ticks at 1–2–5 steps when the range is under two decades, decades otherwise; plain numbers.
- Panels that are compared share the axis range, and only the outer panels carry tick labels.
- Categorical axes follow the fixed orders of the registries.
- No secondary y axis. A secondary x axis is allowed for the same quantity in another unit (aa and codon
  position), not for a second quantity.
- Embeddings (t-SNE, UMAP) are not used to support a claim. If one is shown as an overview it has no ticks, a
  10-mm corner key "t-SNE 1 / t-SNE 2", and its perplexity and seed in the legend.

## 7. Specialised plot types

One canonical look each. Sample: `samples/sample_3_specialised_170mm.png` (tree, locus tracks with enlarged
gene structure, species × family matrix).

### 7.1 Phylogenetic trees

The family tree has more than 500 tips. The existing drawing is 575 mm tall and its tip labels overprint.

- **Main figure: collapsed tree.** Every clade that meets the paper's stability criterion (as fixed by the
  authors; the criterion is not changed for the figure) and has a name is collapsed to a wedge: n200 fill,
  0.5-pt ink edge, apex at the clade's stem, wedge length = median root-to-tip length of the clade, wedge
  height from 2 mm (n ≤ 5) to 7 mm (n ≥ 1,000) on a log scale. Label at the right of the wedge: name (roman,
  8 pt) over "n = 125" (n700).
- Tips outside named clades stay as leaves without labels, or are collapsed to "OAF, no named type" wedges
  per stable clade.
- **Strips replace tip labels and tip colours.** First strip, 2.5 mm wide: FAMILY colour of the clade.
  Second strip: species groups present in the clade as 1.5-mm cells of the neutral ramp, in fixed order.
  A third, optional: an ink cell where the clade contains *T. solium* units. Each strip has an 8-pt heading
  turned 90°.
- **Support.** A filled 3-pt ink dot on every split that is stable by the paper's criterion. No numbers on
  branches, no branch colouring, no grey-versus-black branches. The criterion is in the legend. The values
  per split are a supplementary table.
- Branches 0.5 pt ink, rectangular layout, root at the left. The tree is unrooted: the legend says "drawn
  with midpoint rooting; the tree is unrooted", and no root edge is drawn.
- Scale bar bottom left: 1.0-pt ink line with "0.5 substitutions per site" under it. No axis.
- No species colours. Ten species cannot be told apart by hue; the species-group strip and the supplementary
  tip table carry that information.
- **Supplement.** The full tree as a Newick file and as PDF pages of at most 60 tips each (8-pt tip labels at
  3.6-mm pitch), one named clade per page, same strips.

### 7.2 Locus tracks

A locus figure is one panel: a stack of rows over one shared position axis.

- **x axis:** position on the contig in kb (Mb above 1,000 kb), starting at the window start, ticks at round
  numbers, the unit on the last tick label ("12 kb") or as an axis title. The contig name goes to the legend,
  or once as a bold row heading if several contigs are shown.
- **Depth rows:** one row per library, never overlaid lines. Depth relative to single-copy depth as an n300
  filled step with a 0.5-pt ink outline, window size stated in the legend; all rows share one y range with
  ticks 0, 2, 4, 6; reference line at 1. Row label top right inside the row, two lines: genotype, platform.
  One y-axis title for the stack. Row height 12–16 mm. Libraries that cannot be interpreted are left out and
  named in the legend, not drawn in pale dots.
- **GC row** (when shown): same form, n300 step, y from 20 to 60 %, 8 mm high, reference line at the genome
  mean.
- **Feature bands:** a repeat unit or deletion is a `tint` band behind all depth rows, with one label above
  the top row ("5.36-kb unit").
- **Gene row:** genes as boxes 2.5 mm high (FAMILY colour where the figure's scale is FAMILY, ink otherwise),
  intron as a 0.5-pt ink line, strand by chevrons on the intron line, name in italics beside or under the
  glyph. No "(L050) >".
- **Junctions between repeat units or to flanks:** arcs **below** the position axis (splice arcs are above
  gene models, structural junctions below the axis), 0.75 pt ink, the supporting read count at the apex;
  inverted junctions dashed.
- **Allele-fraction lollipops:** stem 0.5 pt ink from 0 to the fraction, head = the library's GENOTYPE marker;
  y axis 0–100 %, ticks 0, 50, 100; libraries with 0/n get an open marker on the baseline and are not
  omitted. Position labels (H69Y) above the group of stems, horizontal.
- **Enlargement:** a gene-scale region is shown in a second axis below, joined to the locus axis by two
  0.35-pt n500 connectors that leave the axis below the tick labels. Both axes are in kb of the same contig.

### 7.3 Gene structures with spliced-read support

- One row per gene model, at gene scale (windows of 1–3 kb), 5′ at the left; minus-strand genes are flipped
  and marked "(− strand)" after the name.
- Exons: boxes 3 mm high in the FAMILY colour of the type. Coding sequence full height; untranslated regions
  half height. Introns: 0.5-pt ink line with chevrons.
- The model under test and a rival model: the supported model filled, the rival directly beneath as white
  boxes with a 0.75-pt ink edge. Row labels at the left in words: "curated", "WBPS19", "GenBank".
- **Splice arcs** above the model, one per junction, 0.75 pt ink, from donor to acceptor; the number of
  unique spliced fragments printed at the apex with thousands separator. Two libraries: library 1 above the
  model, library 2 below it, each labelled once at the left. A junction of the model with no spliced read
  is a dashed arc with "0".
- Coverage, if shown: n300 filled step above the arcs with its own y axis (fragments), same y range for both
  libraries.
- No sentence of evidence under the panel.

### 7.4 Synteny and array plots

- Rows are species in tree order, italic names at the left (with chromosome or scaffold in roman after the
  name), *T. solium* bold. One Mb or kb scale bar per panel instead of an axis when rows have different
  window starts; "reversed" is a small ← after the row label, explained once in the legend.
- Chromosome line 0.5 pt n500. Anchor genes: ink ticks 2.5 mm high. Family loci: boxes 3 mm high in FAMILY
  colours. Other genes in a bracketed interval: n300 boxes.
- Links between rows join the same orthogroup: n300, 0.35 pt, straight; drawn under the gene marks. More than
  about 40 links per pair of rows are merged into bands (n200 polygons).
- A bracketed interval without a candidate is a `tint(blue, 0.25)` band with the direct label
  "no candidate in 604 kb". The words are "no candidate" and "not detected".
- At most six rows per panel and three panels per figure.

### 7.5 Species × family matrix

- Species are rows when the species are the subject and there are more families than species; columns
  otherwise. Order: the species cladogram (0.5 pt ink, no branch lengths, no node names, nothing written on
  branches) or, without a tree, the group order.
- Species-group strip (neutral ramp) between names and cells, with group names under or beside the strip.
- Cells: `seq_blue` on a stated quantity (genes per 10,000 gene models, or the count itself when the claim is
  about counts); the count printed in the cell under the rule of 5.6; "0" in n700 on white with an n300 edge.
- Family identity of a row or column: a 2-mm block in the FAMILY colour next to the label.
- Completeness (BUSCO) belongs in the species table, or as one dot column at the right on a 0–100 axis.
- "Annotated gene models", and "0 = not detected", are written in the figure.

### 7.6 Dot plots of alignments

- Square panel, equal scales, both axes in kb from the start of each sequence, axis titles "*T. solium*
  unit (kb)" and "*T. multiceps* unit (kb)".
- Forward matches ink, 0.75 pt; reverse matches n500, 0.75 pt, dashed. No colour by identity. Identity is a
  number in the legend or a marginal track (n300 step, 50–100 %) under the x axis.
- Features of each sequence (gene, flank, unit boundary) as boxes along the axes, FAMILY colour for the gene.
- Word size or minimum match length in the legend.

### 7.7 k-mer spectra

- x: k-mer multiplicity, linear from 0 to about three times the single-copy peak; y: number of distinct
  k-mers, linear, in millions with the unit in the title. Low-multiplicity error k-mers are cut off by the
  y limit and the cut is marked by a break.
- The genome-wide spectrum is an n300 filled step. The k-mers of the unit or gene are ink ticks or a rug
  along the top, with their median as a 1.5-pt tick.
- Reference lines at 1×, 2×, 4×, 5× the single-copy multiplicity, labelled "1 copy", "2", "4", "5" above
  the plot. One row per library, never overlaid.

### 7.8 Expression heat maps

- One block per species, blocks side by side or stacked, **equal cell size in every block**; block heading =
  species name, bold italic.
- Rows: genes, named from the synonym table where a name exists; FAMILY strip at the left; type order.
- Columns: stages in life-cycle order with full words; under each stage name the number of libraries, "n = 1"
  written out in every column. The sentence "one library per stage" is not left to the legend.
- Values: log2(TPM + 1) on `seq_blue` from 0 to a common maximum across blocks; one colour bar.
- A stage without a library: hatch. A library excluded by a quality rule: hatch, and named in the legend.
- No enrichment symbols, stars or arrows per row. The comparison is descriptive (triage); the reader sees
  the cells.

### 7.9 Structure-similarity plots

- Strip plot by class on the x axis (words on two lines), FAMILY colours, one marker shape, "n = " above each
  group, 1.5-pt ink median bars.
- Thresholds as reference lines labelled in words at the line end; the decision band between them may be an
  n100 band labelled "undecided".
- The candidates under test: open diamonds, 4.5 pt, ink edge; labelled with their IDs by leader lines only if
  there are six or fewer.
- A scatter of two scores has equal axis ranges and the diagonal as a dotted reference line.
- Model-confidence filter (pLDDT) is a separate small panel or the legend, not a note in a corner.

### 7.10 Study-design diagram

- 170 mm wide, at most 90 mm high. Boxes: white, 0.5-pt ink edge, square corners, 8-pt text, at most three
  lines per box, sentence case. Data sources at the left (n100 fill), analyses in the middle, claims at the
  right (bold text, no fill).
- Arrows: 0.75 pt ink, small filled heads, only left to right and top to bottom, no crossings, no diagonals
  (orthogonal connectors).
- No icons, no clip art, no worm drawing, no logos, no shadows, no gradients. Colour only if a box stands for
  a FAMILY class or a GENOTYPE, as a 2-mm colour block at its left edge.
- Counts in boxes come from the numbers table (section 8.3).

## 8. Legends, annotations and text in the figure

### 8.1 Keys

- A panel with two or more series has a key or direct labels; with four series or fewer, direct labels are
  preferred and the key may be dropped. A single series has no key.
- One key per figure for a scale shared by several panels, placed outside the axes (below the row of panels,
  or to the right), without frame, 8 pt, entries in the fixed order of the registry. The same key is never
  repeated per panel (the existing screen figure draws it three times).
- A key never lies on data.
- Key titles are not needed when the entries are self-explanatory; otherwise a bold 8-pt heading.
- Marker and line keys show exactly the mark used (shape, fill, weight).

### 8.2 Annotations

- Direct labels are placed by hand-set offsets in the figure script, checked by the overlap lint (9.3), with
  0.35-pt n500 leader lines when the label is not adjacent to its mark.
- At most six annotations per panel.
- An arrow is a leader line with a small head; no curved arrows, no boxes around labels, no call-outs.

### 8.3 Text limits

- **No title** in any figure or panel. What the existing figures print as titles is legend text.
- No sentence that states a result. No footnotes, no "Notes" block, no file names, no method parameters
  (E-values, tool names, versions): legend or Methods.
- At most 12 words in any single text element.
- **Numbers that can go stale** (gene counts, n, read counts, copy estimates, percentages) are never typed
  into a figure script. They come from the plotted data, or from `results/integrated/key_numbers.tsv` through
  `figstyle.numbers.num("key")`, and the exporter records which keys a figure used. A typed literal number in
  a text artist is reported by the lint.
- The forbidden-wording list of the triage applies to figures. The lint refuses, in any text artist:
  "absent", "absence" (write "not detected", "no candidate"), "adhesome", "p =", "p <", "q =", "z =",
  "significant", "tandem array", "fixed difference", "isolate", "population", "restricted", "specific to",
  "depleted", "depletion", "expanded in", "candidate" as a noun for a protein, "surface", "restored",
  "egg-expressed", "enriched" in a panel of *E. granulosus*, "activated" in a panel of *T. multiceps*, and
  "N = 5" or any integer copy number for TSOL18. Topology terms need "predicted" in the same text element.

### 8.4 Sample sizes and caveats on the figure

- "n = " is printed in the panel for every group of points, every summarised group, and every stage column of
  an expression block.
- Where a panel rests on one library per condition, the column or row label says "n = 1". Where libraries are
  the unit, each library is a row or a marker of its own.
- Read fractions are shown as k/n at the right of each row; a library with 0/n is shown, with "not seen".
- Libraries or species left out of a panel are named in the legend with the reason.
- A panel of simulated or held-out data says so in its axis title or row label ("held out").

## 9. Export

### 9.1 Files per figure

`figstyle.export.save(fig, "Fig2")` writes, into `figures/final/`:

| file | purpose | settings |
|---|---|---|
| `Fig2.pdf` | master; submission to Elsevier and BMC | vector, fonts embedded as TrueType (Type 42), page = figure size, no transparency |
| `Fig2.tif` | submission to PLOS | 600 dpi, RGB 8 bit, flattened on white, no alpha, LZW; 300 dpi if the file would exceed 10 MB |
| `Fig2.svg` | editing | text as text (`svg.fonttype = none`) |
| `Fig2.png` | preview in drafts | 300 dpi |
| `Fig2_data.tsv` | every plotted value | written by the figure script; `save` refuses to run without it |
| `Fig2.lint.json` | what the checks found, the fonts used, the numbers-table keys used | |

Supplementary figures are `FigS1`, `FigS2`, …. The Elsevier profile additionally copies to `Figure_2.pdf`.
RGB throughout; no CMYK conversion and no embedded ICC profile other than sRGB.

Tested on the samples: a 170 × 128 mm figure gives a 4,015 × 3,023-pixel LZW TIFF of 0.97 MB and a 45-kB PDF
with Liberation Sans embedded as TrueType in all four styles.

### 9.2 Raster inside vector

- Line art, markers, heat-map cells and colour bars are vector.
- A raster layer is allowed only for a 2-D density with more than 5,000 cells, at 600 dpi, declared with
  `allow_raster=True` in the `save` call.
- A scatter with more than 5,000 points is a design error under 5.5, not a reason to rasterise.

### 9.3 Checks

`save` runs the lint on the live figure before writing; `python -m figstyle.validate figures/final` checks the
files afterwards. Either failing is an error, not a warning.

On the figure object:

1. Width is 85, 132 or 170 mm ± 0.1 mm; height is a multiple of 5 mm and ≤ 215 mm.
2. Every non-empty text is 8 pt, or 12 pt bold for panel letters; mathtext contains no sub- or superscript.
3. Font family resolves to Arial or Liberation Sans for every text.
4. Every line width and edge width is 0 or within 0.35–1.5 pt.
5. Every face, edge and text colour is in `palette.tsv` (including the map anchors and declared tints).
6. No artist has alpha < 1.
7. No `suptitle`, no axes title.
8. At most one of the FAMILY and GENOTYPE scales is used; at most six hues per axes.
9. Text bounding boxes do not overlap each other, and no text overlaps a marker or leaves the canvas.
10. No forbidden wording (8.3); no snake_case token; no internal ID pattern; species names of the registry are
    italic; no typed numeric literal outside the allowed patterns.
11. Panel letters are consecutive and placed by the helper.
12. No bar on a log axis; no second y axis.

On the files:

1. PDF page size equals the figure size; one page.
2. `pdffonts`: every font embedded, type TrueType, no Type 3; names Arial or LiberationSans.
3. Font sizes in the content streams (`/Fn size Tf`) are only 8 and 12. (Tested on the sample PDFs.)
4. `pdfimages -list`: no image unless declared.
5. No `/ca` or `/CA` below 1 in any graphics state.
6. TIFF: RGB, 8 bit, 3 samples per pixel, LZW, 300–600 dpi, pixel width = width × dpi ± 1.
7. Every file ≤ 10 MB.
8. File names match `Fig(S)?[0-9]+\.(pdf|tif|svg|png)`; the data table and the lint report exist and are
   newer than the script.

## 10. Accessibility and honesty

1. **Colour never alone.** Every categorical colour is repeated by a direct label, a marker shape, a position
   or a hatch. Test: the figure must be readable in the greyscale preview that `save` writes into the lint
   report.
2. **Show the data.** With fewer than 50 observations per group every observation is a mark. A summary
   (median, range) is drawn on top of the points, not instead of them.
3. **No smoothing.** No kernel densities, no LOESS, no spline through points, no interpolated heat maps.
   Depth is a step function of its windows; the window size is in the legend.
4. **Axis breaks are drawn.** So are overflow bins ("≥ 40" as a separate, labelled last bin after a gap).
5. **Zero, not detected, and not assessed are three different marks** (5.6, 4.6).
6. **No inferential decoration.** No stars, no brackets with p-values, no "ns". Cross-species and
   cross-library comparisons carry no p, q or z value anywhere (triage).
7. **Ranges are ranges** (5.4).
8. **One library is one library.** No error bar on a single library; "n = 1" is on the figure.
9. **Equal treatment.** The library, species or model that disagrees with the headline is drawn with the same
   weight as the others. Peru genotype 2 and the Zambian material appear in the read-fraction panel.
10. **Area and length are honest.** Marker size encodes nothing unless a size key is shown; wedge heights and
    bar thicknesses follow the stated rule; no truncated bars.
11. **Simulated and synthetic values are labelled** in the panel.
12. **Every figure has its data table**, and the table is what is plotted: the script reads the table it
    writes.

## 11. Which form for which figure of this paper

The forms the figure plan should expect for the five main figures named in the triage, and the colour scale
each uses:

| figure (triage section 6) | panels and forms | colour |
|---|---|---|
| 1 Family | score-band strip plot of units by class with the 28–32-bit band; species × family matrix of annotated models with group strip; the positional intervals as array plots | FAMILY |
| 2 TSOL18 locus | locus tracks: depth rows per library, unit band, gene row, junction arcs under the axis; candidate arrangements as schematic rows; dot plot against the *T. multiceps* unit | FAMILY (gene glyphs); libraries by row |
| 3 Copy number | dot-and-range plot of depth ratio per named locus across libraries; k-mer spectra rows; read fractions of Y69 and of the TSOL16B-type sites per library with k/n | GENOTYPE |
| 4 Gene models | gene structures with splice arcs for *TSOL18* and the L084/L060 pair; rival models open | FAMILY |
| 5 Stage | egg evidence as binned density plus highlighted classes; comparator expression heat map with named genes | EVIDENCE (panel A), `seq_blue` and FAMILY strip (panel B) |

Supplementary: census matrix, collapsed tree and tip-level pages, host-interface panel, expression heat map of
*T. solium* family members, sample QC.

## 12. State of the existing figures

`existing_figures_critique.tsv` has one row per figure. In short:

- 27 figures were found (the brief says 29; `find` over the eight result directories, without
  `superseded_round0/`, gives 27 PNG files, one of them without a PDF).
- Scores: 1 for six figures, 2 for thirteen, 3 for five, 4 for three. None is ready.
- Faults shared by all: DejaVu Sans; `bbox_inches="tight"`, so no defined size; smallest text 2.7–6.0 pt when
  placed at 170 mm (the column `smallest_text_pt_at_170mm` multiplies the smallest font size set in the
  script by the reduction factor; for scripts that draw several figures the script-wide minimum was assigned
  by reading the figure, so treat it as an estimate to ± 1 pt); titles inside the figure; internal
  identifiers as labels.
- The same class has different colours in different figures: OAF is blue, orange and green in three figures;
  the oncA-like group is orange, violet and pink; blue is also "18K", "strict", "curated", "Mexico genotype A"
  and "adhesion GPCR".
- Panel letters are capitals in six figures, lower case in six, "b1/b2" in one, absent in the other fourteen.
- Species names are italic in four figures only (the two census heat maps and the two species-tree figures).
- Three PDFs carry Type 3 fonts; one figure exists only as a 150-dpi PNG; eight PDFs carry transparency
  (an alpha below 1 in a graphics state, found by a text search of the files; there may be more).
- The three figures closest to the target are the copy-number overview, the read-depth tracks and the
  structure plot.

## 13. Not verified

- The current Parasites & Vectors figure page (section 1).
- Whether IJP's template sentence against combined images is applied to multi-panel data figures.
- Whether any journal's preflight objects to the embedded font name LiberationSans.
- Print behaviour on paper: all colour work was computed and viewed on screen; nothing was printed.
- The stability criterion of the tree and the decision rule of the structure comparison are taken as given
  from the analysis teams; the guide only fixes how their outcome is drawn.
- The registry entries for Zambian libraries and for *T. ovis* and *T. pisiformis* sequences follow the triage
  text; I did not check accession lists.
