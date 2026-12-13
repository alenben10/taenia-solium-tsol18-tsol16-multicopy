# `figstyle`: reference implementation specification

Specification for the shared style module that implements `STYLE_GUIDE.md`. Signatures and behaviour, not
code. A working sketch of the core (rcParams, palette constants, panel letters, range bars, heat map,
collapsed tree, locus tracks, matrix, TIFF export) is in `samples/make_samples.py`; it produced the four
sample images and can be mined for the first version.

Rule for every figure script: `import figstyle as fs; fs.use()` first, then only `fs.*` calls and plain
matplotlib drawing calls **without** style arguments (no `fontsize=`, no `color="#…"`, no `lw=` with a
number, no `alpha=`). The lint finds violations on the finished figure, so the rule does not depend on
code review.

## 1. Layout

```
workflow/18_figures/
  figstyle/
    __init__.py        use(), constants, re-exports
    rc.py              the rcParams dictionary
    profiles.py        journal profiles (plos, elsevier, bmc)
    geometry.py        widths, figure(), grids, panel letters
    palette.py         colours from palette.tsv, scales, maps, tint()
    semantics.py       registries: species, family classes, libraries, stages, evidence classes
    text.py            species(), gene(), protein(), number formats
    numbers.py         numbers table access
    marks.py           dots, ranges, intervals, strips, bars, heat map, colour bar, references, keys
    tracks.py          locus tracks, gene structures, arcs, lollipops, enlargement
    tree.py            collapsed tree with strips
    matrix.py          species x family matrix, expression blocks
    synteny.py         array / synteny rows
    dotplot.py         alignment dot plot
    diagram.py         study-design diagram
    export.py          save(), lint()
    validate.py        file-level checks, command line
    data/palette.tsv   copied from figures/style/palette.tsv by `make style`; never edited here
  figures.tsv          manifest: one row per figure
  fig1_family.py, fig2_locus.py, ...   one script per figure
  Makefile             `make figures`, `make validate`, `make style`
  tests/test_figstyle.py
figures/
  style/               this directory (guide, palette, samples)
  plan/                the figure editor's plan
  final/               Fig1.pdf, Fig1.tif, Fig1.svg, Fig1.png, Fig1_data.tsv, Fig1.lint.json, ...
```

`figures.tsv` columns: `figure_id` (Fig1, FigS3), `script`, `width_class` (W1, W15, W2), `height_mm`,
`colour_scale` (FAMILY, GENOTYPE, none), `allow_raster` (0/1), `inputs` (result tables read),
`numbers_keys` (filled by `save`). `make figures` runs every script; `make validate` runs
`python -m figstyle.validate figures/final --manifest figures.tsv`.

Dependencies: matplotlib ≥ 3.8 (sub-figures, `loc="outside …"` legends, font fallback), numpy, pandas,
Pillow; `pdffonts`, `pdfimages` and `pdfinfo` (poppler) for the file checks. All are present in the
`adhesome` environment and on the build machine. No seaborn styling: seaborn may be used for statistics, not
for `set_theme`, palettes or figure-level functions.

## 2. `figstyle/__init__.py`, `rc.py`, `profiles.py`

```python
def use(profile: str = "plos") -> None
```
Sets `matplotlib.use("Agg")`, applies `rc.RC`, registers the three colour maps, checks that the font
resolves to Arial or Liberation Sans (`RuntimeError` otherwise), seeds `RNG`, stores the profile.
Calling any other `figstyle` function before `use()` raises.

Constants re-exported: `MM = 1/25.4`, `W1 = 85*MM`, `W15 = 132*MM`, `W2 = 170*MM`, `HMAX_MM = 215`,
`FS = 8`, `FS_PANEL = 12`, `LW_HAIR = 0.35`, `LW_AXIS = 0.5`, `LW_CTX = 0.75`, `LW_DATA = 1.0`,
`LW_EMPH = 1.5`, `MS = 4`, `MS_DENSE = 3`, `MS_OPEN = 4.5`, `RNG_SEED = 7`.

`rc.RC` (complete list; values not listed keep matplotlib's default):

| key | value |
|---|---|
| `font.family`, `font.sans-serif` | `sans-serif`, `["Arial", "Liberation Sans"]` |
| `font.size`, `axes.labelsize`, `axes.titlesize`, `xtick.labelsize`, `ytick.labelsize`, `legend.fontsize`, `legend.title_fontsize`, `figure.titlesize` | 8 |
| `axes.titleweight`, `axes.titlelocation` | `bold`, `left` (used only by `row_heading`) |
| `mathtext.fontset`, `.rm`, `.it`, `.bf`, `.default` | `custom`, `sans`, `sans:italic`, `sans:bold`, `regular` |
| `text.color`, `axes.labelcolor`, `axes.edgecolor`, `xtick.color`, `ytick.color` | ink `#1a1a1a` |
| `axes.prop_cycle` | `cycler(color=["#1a1a1a"])` |
| `axes.linewidth`, `xtick.major.width`, `ytick.major.width`, `patch.linewidth` | 0.5 |
| `xtick.minor.width`, `ytick.minor.width`, `hatch.linewidth`, `grid.linewidth` | 0.35 |
| `xtick.major.size`, `ytick.major.size` / `*.minor.size` | 2.5 / 1.5 |
| `xtick.major.pad`, `ytick.major.pad`, `axes.labelpad` | 2, 2, 2.5 |
| `xtick.direction`, `ytick.direction` | `out` |
| `axes.spines.top`, `axes.spines.right`, `axes.grid` | False |
| `axes.axisbelow`, `axes.unicode_minus` | True |
| `lines.linewidth`, `lines.markersize`, `lines.markeredgewidth` | 1.0, 4, 0.5 |
| `lines.solid_capstyle`, `lines.solid_joinstyle` | `butt`, `round` |
| `hatch.color`, `grid.color` | n700, n200 |
| `legend.frameon`, `legend.handlelength`, `legend.handletextpad`, `legend.labelspacing`, `legend.columnspacing`, `legend.borderpad`, `legend.borderaxespad` | False, 1.2, 0.5, 0.3, 1.2, 0, 0 |
| `figure.facecolor`, `savefig.facecolor`, `savefig.transparent` | white, white, False |
| `figure.dpi`, `savefig.dpi`, `savefig.bbox`, `savefig.pad_inches` | 150, 600, `standard`, 0 |
| `pdf.fonttype`, `ps.fonttype`, `svg.fonttype` | 42, 42, `none` |
| `image.cmap`, `image.interpolation` | `seq_blue`, `nearest` |

`profiles.PROFILES`: `plos` (panel letters upper case; deliver TIFF and PDF; names `Fig1`), `elsevier`
(upper; PDF; also copies `Figure_1.pdf`), `bmc` (lower; PDF). A profile changes nothing else.

## 3. `geometry.py`

```python
def figure(width: float, height_mm: float, *, rows: int = 1, cols: int = 1,
           width_ratios=None, height_ratios=None, independent_rows: bool = False
           ) -> tuple[Figure, np.ndarray]
```
Creates the figure at exactly `width` × `height_mm` with the constrained layout engine
(`w_pad = h_pad = 1.5/72`, `wspace = hspace = 0.05`). `width` must be `W1`, `W15` or `W2`; `height_mm` a
multiple of 5 in 40–215. Returns the figure and an array of axes. With `independent_rows=True` each row is
its own sub-figure, so the margins of one row do not constrain another (needed whenever tick-label lengths
differ between rows).

```python
def subfigures(fig, rows: int, cols: int, *, width_ratios=None, height_ratios=None) -> np.ndarray
def panel_letter(ax: Axes, letter: str) -> Text
def panel_letters(axes: Sequence[Axes], start: str = "A") -> None
def row_heading(ax: Axes, text: str, *, italic: bool = False) -> Text
```
`panel_letter` draws the figure once without rendering, measures the left edge of the axes' tight bounding
box, and places a bold 12-pt letter there, 4 pt above the axes; case follows the profile. `panel_letters`
assigns consecutive letters in the given order. `row_heading` writes a bold 8-pt heading above the left end
of an axes (species block, contig name).

```python
def legend_outside(fig_or_subfig, handles, *, where: str = "lower center", ncol: int = 1) -> Legend
```
Wraps `legend(loc="outside " + where)`; refuses `bbox_to_anchor`.

## 4. `palette.py` and `semantics.py`

`palette.py` reads `data/palette.tsv` once.

```python
INK, N700, N500, N300, N200, N100, WHITE: str
MASTER: dict[str, str]                 # blue, orange, plum, teal, olive, lavender, brick (slot order)
def colour(key: str) -> str            # any id of palette.tsv, e.g. colour("fam.18k"); KeyError otherwise
def tint(c: str, f: float = 0.25) -> str            # opaque mix with white; registers the result as allowed
def text_on(fill: str) -> str          # WHITE or INK by APCA, as tabulated in palette.tsv
SEQ_BLUE, DIV_BLUE_ORANGE, SEQ_GREY: Colormap       # registered as "seq_blue", "div_blue_orange", "seq_grey"
def seq_norm(vmin: float, vmax: float) -> Normalize
def div_norm(limit: float, reference: float = 0.0) -> Normalize     # symmetric by construction
```
Maps are built from the anchors by linear interpolation in OKLab (256 steps), not in sRGB.

`semantics.py` holds the registries. Each is a frozen dataclass table; nothing in a figure script spells a
class name, a label or a marker.

```python
@dataclass(frozen=True)
class FamilyClass: key: str; label: str; short: str; colour: str; edge: str | None; hatch: str | None; marker: str
FAMILY: dict[str, FamilyClass]         # oaf, 18k, 16k, 45w, eg95, onca, generic, undecided (this order)
def family_of(type_label: str) -> FamilyClass
    # maps every label used in the result tables (OAF18, 18K, OAF45W, 45W_d1, Tso31_d2, OAF95, OAFhtB, oncB,
    # oncA-like, OAFhtA, generic, generic_FN1, MCU candidates ...) to one class; unknown label -> KeyError

@dataclass(frozen=True)
class Library: accession: str; genotype: str; genotype_label: str; platform_label: str; marker: str; filled: bool; usable_for_depth: bool
LIBRARY: dict[str, Library]            # SRR522869, SRR522868, SRR524725, SRR646564, SRR650708, SRR644531, Zambian runs
GENOTYPE: dict[str, str]               # mex_ref, mex_a, peru_1, peru_2, zambia -> colour
def library_style(accession: str) -> dict        # marker, mfc, mec, mew, color for plot()/Line2D
def library_label(accession: str, *, two_lines: bool = False) -> str

@dataclass(frozen=True)
class Species: tag: str; full: str; short: str; group: str; focal: bool
SPECIES: dict[str, Species]            # keyed by the pipeline tags tsol_wbps, tsol_gb, tsag, tasi, tmul, htae, emul, egra,
                                       # hmic, mcor, sman, smed, mlig, hsap, sscr, plus tovi, tpis
SPECIES_ORDER: list[str]               # tree order used for every matrix and synteny figure
GROUP: dict[str, tuple[str, str]]      # taeniidae, cestode_other, trematode, freeliving, host -> (label, colour)

STAGE: dict[str, tuple[str, str, str]] # egg, oncosphere, metacestode, adult -> (label, colour, marker)
def stage_of(sample_label: str) -> str           # maps every stage_group string of the expression tables
EVIDENCE: list[tuple[str, str]]        # four (label slot, colour) from strongest to weakest
def evidence_style(rank: int | None) -> dict     # rank 4..1 -> ramp colour; 0 -> N200; None -> white + hatch
```
The display names of genes and proteins are read from
`results/integrated/gene_models/nomenclature_synonyms.tsv`; the registry adds nothing to that table and
fails if a requested name is not in it.

## 5. `text.py` and `numbers.py`

```python
def species(tag_or_name: str, *, short: bool = True, qualifier: str | None = None) -> str
    # mathtext italic for use inside mixed strings; thin space after an abbreviated genus
def set_species_labels(axis: Axis, tags: Sequence[str], *, short: bool = True) -> None
    # tick labels as plain strings with fontstyle="italic"; the focal species bold
def gene(name: str) -> str             # italic; name must be in the synonym table as gene, locus or transcript
def protein(name: str) -> str          # roman; name must be in the synonym table as protein
def num(x: float, decimals: int = 0) -> str      # thousands comma, U+2212 minus
def pct(x: float, decimals: int = 0) -> str      # fraction -> "25%"
def rng(lo: float, hi: float, unit: str = "") -> str     # "4–5", "28–32 bits"
def n_label(n: int) -> str             # "n = 26"
def kb(bp: float, decimals: int = 1) -> str      # "5.36 kb"; switches to Mb above 1,000 kb
def plain_log_axis(axis: Axis) -> None           # plain-number major tick labels, no minor labels
def position_axis(ax: Axes, start_bp: int, end_bp: int, *, unit_on_last_tick: bool = True) -> None
```

```python
# numbers.py
def num(key: str, *, decimals: int = 0) -> str   # value of results/integrated/key_numbers.tsv, formatted;
                                                 # KeyError if absent or if status != "ok"; the key is logged
def used_keys() -> list[str]
```

## 6. `marks.py`

```python
def dots(ax, x, y, *, colour: str = INK, marker: str = "o", filled: bool = True, size: float = MS, **zorder) -> Line2D
    # filled: white 0.5-pt edge; open: white face, 0.75-pt edge in `colour`
def range_bar(ax, pos: float, lo: float, hi: float, *, width: float, orient: str = "v",
              colour: str = N300, median: float | None = None) -> Rectangle
    # filled rectangle from lo to hi; optional 1.5-pt median tick; never caps
def library_points(ax, pos: float, values: Mapping[str, float], *, dodge: float = 0.14, orient: str = "v") -> None
    # one marker per library from the registry, dodged in registry order; draws the range_bar underneath
def interval(ax, x, y, lo, hi, *, orient: str = "h") -> None
    # 0.75-pt ink line with 2-pt caps; for computed intervals only
def binomial_row(ax, row: float, k: int, n: int, *, accession: str | None = None, level: float = 0.95) -> None
    # point at k/n with Wilson interval; "k/n" printed at the right; k == 0 -> open marker and "not seen"
def strip(ax, pos: float, values, *, colour: str, marker: str = "o", open_marker: bool = False,
          jitter: float = 0.2, show_n: bool = True, median: bool = True) -> None
def nested_bars(ax, labels, outer, inner, *, orient: str = "h") -> None
def ranked_dots(ax, labels, values, *, colour=INK, open_mask=None, max_rows: int = 15) -> None
def dumbbell(ax, pos, a, b, *, labels: tuple[str, str]) -> None
def step_hist(ax, values, bins, *, colour: str, fill: bool = False, overflow: float | None = None) -> None
def density(ax, x, y, *, gridsize: int = 40, log: bool = True) -> PolyCollection      # hexbin on SEQ_GREY
def heatmap(ax, values: np.ndarray, *, cmap=SEQ_BLUE, norm, annotate: bool | None = None, fmt: str = "{:.0f}",
            missing=None, gap_pt: float = 1.0) -> list[Rectangle]
    # vector cells with white gaps; annotate=None decides by the 6.5 x 3.6 mm rule; NaN -> hatch; 0 -> "0" in N700
def colourbar(fig_or_subfig, ax, *, cmap, norm, label: str, ticks, orient: str = "v", length_mm: float = 30) -> Axes
    # 64 vector steps, 2.5 mm wide
def strip_cells(ax, positions, classes: Sequence[FamilyClass] | Sequence[str], *, orient: str = "v",
                width_mm: float = 2.5, heading: str | None = None) -> None
def ref_line(ax, value: float, label: str, *, orient: str = "h", second: bool = False) -> None
def band(ax, lo: float, hi: float, label: str | None = None, *, orient: str = "h", colour: str = N100) -> None
def axis_break(ax, at: float, *, axis: str = "y") -> None
def zero_position(ax, *, axis: str = "x") -> float
    # adds a separate '0' position left of a log axis after a marked break; returns its coordinate
def key(fig_or_subfig, scale: str, *, present: Sequence[str] | None = None, where: str = "lower center", ncol: int | None = None) -> Legend
    # scale in {"FAMILY", "GENOTYPE", "EVIDENCE", "GROUP", "STAGE"}; entries in registry order, only those present
def direct_label(ax, x, y, text: str, *, dx_pt: float = 4, dy_pt: float = 0, leader: bool = False) -> Annotation
def emphasis_lines(ax, x, series: Mapping[str, Sequence[float]], *, focal: str, tier2: Sequence[str] = ()) -> None
```

## 7. `tracks.py`

```python
class LocusFigure:
    def __init__(self, parent, start_bp: int, end_bp: int, *, contig_label: str | None = None)
        # parent: Figure or SubFigure; builds the row stack on one shared position axis (kb or Mb)
    def depth(self, accession: str, positions_bp, ratio, *, ymax: float = 7.0, window_bp: int) -> Axes
        # n300 filled step with 0.5-pt ink outline, reference line at 1, two-line library label top right
    def gc(self, positions_bp, gc_fraction, *, genome_mean: float) -> Axes
    def band(self, start_bp: int, end_bp: int, label: str, *, colour: str) -> None       # tint behind all depth rows
    def genes(self, models: Sequence[GeneModel], *, colour_by_family: bool = True, show_exons: bool = False) -> Axes
    def junctions(self, pairs: Sequence[tuple[int, int, int, str]]) -> Axes
        # (from_bp, to_bp, supporting_reads, kind) drawn below the axis; kind "inverted" -> dashed
    def lollipops(self, sites: Sequence[VariantSite]) -> Axes
        # per site: one stem per library, head = library marker, 0/n drawn open on the baseline
    def enlarge(self, start_bp: int, end_bp: int) -> "GeneStructure"
        # second axis below, joined by two hairline connectors that leave below the tick labels
    def finish(self) -> list[Axes]          # axis labels, single y title for the depth stack

@dataclass(frozen=True)
class GeneModel: name: str; family: str | None; strand: str; exons: tuple[tuple[int, int], ...]; cds: tuple[int, int] | None; source: str
@dataclass(frozen=True)
class VariantSite: position_bp: int; label: str; counts: Mapping[str, tuple[int, int]]     # accession -> (k, n)

class GeneStructure:
    def __init__(self, ax: Axes, start_bp: int, end_bp: int, *, flip_minus: bool = True)
    def model(self, m: GeneModel, row: float, *, style: str = "filled", row_label: str | None = None) -> None
        # style "filled" (family colour) or "open" (white, 0.75-pt ink edge) for the rival model
    def splice_arcs(self, junctions: Sequence[tuple[int, int, int]], row: float, *, side: str = "above",
                    library_label: str | None = None) -> None      # count printed at the apex; 0 -> dashed arc
    def coverage(self, positions_bp, fragments, *, row: float, ymax: float) -> None
    def scale_bar(self, length_bp: int) -> None
```
The same `GeneStructure` on an amino-acid axis draws protein architectures:
`protein_row(ax, row, length_aa, domains, *, signal_peptide, tm, gpi, scale_bar_aa=100)`.

## 8. `tree.py`

```python
def collapsed_tree(ax: Axes, tree, *, clades: Sequence[CladeSpec], stable_splits: set,
                   strips: Sequence[str] = ("family", "groups"), focal_column: bool = True,
                   scale: float = 0.5, rooting_note: bool = True) -> dict
    # tree: Bio.Phylo tree or a Newick path. Draws rectangular branches (0.5 pt ink), wedges for the clades,
    # filled 3-pt dots on stable splits, strips, scale bar. Returns the y position of every wedge and leaf.

@dataclass(frozen=True)
class CladeSpec: label: str; family: str; tips: frozenset[str]

def clades_from_table(path: str) -> list[CladeSpec]      # the analysis team's stable-clade table
def tip_pages(tree, *, clades, out_prefix: str, tips_per_page: int = 60) -> list[str]
    # supplementary PDF pages with 8-pt tip labels at 3.6-mm pitch
```
A clade that is not in `stable_splits` cannot be passed as a `CladeSpec`: the function raises, so the figure
cannot collapse what the analysis did not support.

## 9. `matrix.py`, `synteny.py`, `dotplot.py`, `diagram.py`

```python
def species_matrix(parent, counts: pd.DataFrame, *, species_as: str = "rows", value: str = "count",
                   denominators: Mapping[str, int] | None = None, tree=None, annotate: bool | None = None,
                   family_blocks: bool = True, completeness: Mapping[str, float] | None = None) -> dict[str, Axes]
    # counts: index = species tags, columns = family keys. Draws cladogram or group order, group strip with labels,
    # seq_blue cells (per 10,000 gene models if denominators given), "0" cells, colour bar, optional BUSCO dot column.

def expression_blocks(parent, blocks: Mapping[str, pd.DataFrame], *, row_family: Mapping[str, str],
                      row_names: Mapping[str, str], n_libraries: Mapping[tuple[str, str], int], vmax: float) -> dict[str, Axes]
    # one block per species tag; equal cell size everywhere; columns = stages in registry order with "n = k" beneath;
    # missing stage -> hatch; one shared colour bar.

def array_plot(ax: Axes, rows: Sequence[ArrayRow], links: Sequence[tuple[int, float, int, float]], *,
               scale_bar_bp: int, interval: tuple[int, float, float, str] | None = None) -> None
@dataclass(frozen=True)
class ArrayRow: species: str; sequence: str; start_bp: int; end_bp: int; reversed: bool; anchors: Sequence[float]; loci: Sequence[tuple[float, float, str]]; other_genes: Sequence[tuple[float, float]]

def dotplot(ax: Axes, matches: Sequence[tuple[float, float, float, float, bool]], *, x_label: str, y_label: str,
            x_features=(), y_features=()) -> None          # (x0, y0, x1, y1, reverse) in bp; equal aspect; kb axes

def kmer_rows(parent, spectra: Mapping[str, tuple[np.ndarray, np.ndarray]], unit_multiplicities: Mapping[str, np.ndarray],
              single_copy: Mapping[str, float], *, copies=(1, 2, 4, 5)) -> list[Axes]

def flow(ax: Axes, boxes: Sequence[Box], arrows: Sequence[tuple[str, str]]) -> None
@dataclass(frozen=True)
class Box: key: str; column: int; row: float; lines: tuple[str, ...]; kind: str    # "source" | "analysis" | "claim"
```

## 10. `export.py` and `validate.py`

```python
def lint(fig: Figure, *, colour_scale: str | None = None, allow_raster: bool = False) -> list[Finding]
    # the twelve figure-level checks of STYLE_GUIDE.md section 9.3; Finding(level, rule, artist, message)

def save(fig: Figure, figure_id: str, *, data: str | pd.DataFrame, outdir: str = "figures/final",
         colour_scale: str | None = None, allow_raster: bool = False, strict: bool = True) -> dict[str, str]
    # 1 lint (raises on any error when strict); 2 writes <id>_data.tsv if a DataFrame was given, else checks the path;
    # 3 PDF (metadata: no creation date, for reproducible bytes); 4 SVG; 5 PNG 300 dpi;
    # 6 TIFF: render PNG at 600 dpi, composite on white, convert to RGB, save with tiff_lzw and dpi tag;
    #   re-render at 450 then 300 dpi while the file exceeds 10 MB;
    # 7 greyscale preview and protan/deutan previews into <id>.lint.json (as file references), with fonts, sizes,
    #   numbers-table keys, git commit and input checksums; 8 closes the figure. Returns the paths.
```

`python -m figstyle.validate DIR [--manifest figures.tsv] [--profile plos]` runs the eight file-level checks
of section 9.3 for every figure of the manifest and prints one line per figure and check; exit status 1 on
any failure. Implementation notes, each tried on the sample files:

- page size: `pdfinfo` "Page size" in points × 25.4/72;
- fonts: `pdffonts`, columns name, type, emb; required type "CID TrueType" or "TrueType";
- font sizes: inflate every content stream with `zlib` and collect the operands of `/F<n> <size> Tf`
  (matplotlib writes the size in points when the figure is saved at 1 : 1);
- raster: `pdfimages -list` must list nothing unless `allow_raster`;
- transparency: no `/ca` or `/CA` below 1 in the file;
- TIFF: Pillow `mode == "RGB"`, `info["compression"] == "tiff_lzw"`, `info["dpi"]`, size in pixels.

## 11. Tests (`tests/test_figstyle.py`)

1. `use()` fails without Arial or Liberation Sans (font list patched).
2. Every colour returned by any registry is in `palette.tsv`; every `family_of()` label found in the current
   result tables resolves.
3. `figure()` refuses a width of 100 mm and a height of 217 mm.
4. A figure with a title, a 6-pt text, an alpha artist, a `#ff0000` line, a 0.2-pt line, FAMILY and GENOTYPE
   colours together, the word "absent", a snake_case label, or a roman species name fails `lint` with the
   matching rule; the clean sample figure passes.
5. `save()` of the sample figure yields a PDF whose page is 170.0 × 128.0 mm with only embedded TrueType
   fonts and sizes {8, 12}, and an RGB LZW TIFF of 4,015 pixels width at 600 dpi.
6. `build_palette.py` reproduces `palette_validation.txt` byte for byte.

## 12. Migration order

1. Build `figstyle` from `samples/make_samples.py`; port `workflow/10_antigen_family/figstyle.py` and
   `workflow/12_reads/18_figlib.py` users first (they already separate style from drawing), then delete both.
2. Redraw the three figures that score 4 (copy-number overview, read-depth tracks, structure plot): they need
   restyling only and exercise `library_points`, `LocusFigure` and `strip`.
3. Build the new forms: collapsed tree, gene structures with arcs, species matrix, expression blocks.
4. Everything else follows the figure plan. No existing figure script is patched in place: each main figure
   gets a new script under `workflow/18_figures/` that reads the plotted-data tables of the analysis modules.
