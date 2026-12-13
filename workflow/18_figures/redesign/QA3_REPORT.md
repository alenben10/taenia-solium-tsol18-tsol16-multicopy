# QA3 report — QA editor pass on Fig S5–S19

2026-12-13, 09:20–09:50. Scope: the fifteen supplementary figures S5–S19, judged against both reviews, the style
amendments (incl. section E) and the map. Verdict scale: 5 = send as is; 4 = polish left; 3 = corrections left.
All fifteen render FINAL in strict mode on the inputs regenerated this morning (read-based verify pass ended 09:29;
structure tables 09:29; adhesion/host tables 09:37) and pass `figstyle.validate` 14/14. FigS18 and FigS19 were
expected STALE; their inputs had been re-run by the time of rendering, so both are FINAL (not draft).

| id | verdict | size (mm) |
|---|---|---|
| FigS5 | 5 | 170 x 210 |
| FigS6 | 5 | 85 x 195 |
| FigS7 | 5 | 132 x 95 |
| FigS8 | 4 | 170 x 170 |
| FigS9 | 4 | 170 x 185 |
| FigS10 | 4 | 170 x 200 |
| FigS11 | 5 | 170 x 170 |
| FigS12 | 5 | 170 x 165 |
| FigS13 | 5 | 170 x 125 |
| FigS14 | 5 | 170 x 140 |
| FigS15 | 4 | 170 x 190 |
| FigS16 | 5 | 170 x 210 |
| FigS17 | 5 | 170 x 175 |
| FigS18 | 5 | 170 x 165 |
| FigS19 | 4 | 170 x 185 |

## Per figure

**FigS5 (5).** Five seconds: copy number of every named and OAF-only locus, most above the collapse threshold, GA IIx
apart. Changed: the open 25-mer bar is drawn at least ~1 mm wide (two equal library values drew a hairline that read
as a median tick); legend notes it. Doubts: "scaffold 03105" vs "contig_03159" (wording check refuses snake_case
scaffold names); 210 mm over the 195 budget (3.8-mm rows). Spot-checked (scaffold 03105:2,660): median of four 23.90,
range 20.38–31.03, GA IIx 23.54, 25-mers 7.36–8.44 = Table S5.

**FigS6 (5).** Five seconds: the oncA-like loci, same encodings. Change as S5 (shared code). Spot-checked 2 rows x 6
values (scaffold 01620:6,930; TsM_000905300) against Table S5: equal.

**FigS7 (5).** Five seconds: family loci reach 1.5x more often than large-orthogroup genes and other genes. Changed:
on-figure definition "depth and shares: median of the three Illumina libraries, GA IIx included"; legend states the
share is of the median, not "in every library"; table check adapted to the new layout of Table 2 part B (it broke the
strict render at 09:34); derived ECDF re-run on the 09:24 inputs. Spot-checked: 49/88 (56 %), 20/38 (53 %), 498/1,131
(44 %), 1,439/12,299 (12 %), 3/5 = plotted data.

**FigS8 (4).** Five seconds: 15–16 % of the assembly collapsed in four libraries (GA IIx 17.2 % apart); genome size
by 21-mers, depth and assembly side by side. Changed: legend defines "TE-domain genes". Residual: the shared key
under C is ~70 mm from the genome-size strip of B (row labels carry the meaning). Spot-checked: 15.0, 17.2 (GA IIx),
15.2, 15.3, 16.4 %; 245–253, 247–249, 190–236 (GA IIx 222), 122.4 Mb = review/Table 2 C; no range ends at GA IIx.

**FigS9 (4).** Five seconds: which libraries share a genotype; the TSO45-type differences on reads; the
TSO45-3A/5A-type copy almost absent from Mexican genotype A. Changed: panel A and the left block of B at 6.5-mm
columns (A's numerals were in 5.2-mm cells); the right block keeps 5.2 mm with its own heads and its row labels at its
right; the bracket names the copy and prints the evidence ("TSO45-3A/5A-type copy; GA IIx reads: 7/129, 3/120,
0/100", asserted = key) instead of "differs between genotypes"; colour bar in the free corner above A's labels.
Residual: two column widths in B; colour bar at the left. Spot-checked: GA IIx counts = key; 495 cells = Table S6 D;
9 pooled fractions = Table S7 C (asserted).

**FigS10 (4).** Five seconds: read-based 18K copies in three Taenia species (few runs each); assembled copies mostly
near one read copy. Changed: B's k-mer marks open (fill had opposite meanings in A and B); head "1 short-read run
(HiSeq 2500), 3 PacBio runs". Caveat of ruling 11 and true run counts are on the figure. Residual: open outliers
clump above the boxes. Spot-checked: T. saginata 6.00 (4.33–7.09) / 5.47, 5.39 / 5.12; T. multiceps 18K loci 0.79 x 12;
runs 2, 2, 1 + 3 PacBio.

**FigS11 (5).** Five seconds: the edge is a 28–32-bit band, not a cliff. Changed: key shows the open non-taeniid
oncA-like points (two entries). Spot-checked B: 31.8, 29.6/29.8, 29.5, 28.5, 28.1 bits = plotted data.

**FigS12 (5).** No change. Spot-checked at the rule used: 42, 38, 59, 71, 86, 36 (31–37) = family matrix.

**FigS13 (5).** No change. Counts per class (751, 504, 4,534, 273, 6) as in the legend.

**FigS14 (5).** Changed: head "confident models of all models" over the k/n row of C. Spot-checked group sizes
36/28/43/10/12/13/12/5 and 100/50/100/6/50 in the data.

**FigS15 (4).** Five seconds: few stable groups, mostly within one genus; nothing above them is stable. Changed: the
named types (with published names) span the page on top, the unnamed OAF, oncA-like and generic rows follow in three
columns; key right of the top table; 195 -> 190 mm (manifest row updated); derived tree re-run (unchanged). Stability
criterion is in the legend (SH-aLRT >= 80, UFBoot >= 95 in each of 7 runs; read from the key definition). Residual:
white space beside the unnamed 45W rows; 190 mm against the 160 budget.

**FigS16 (5).** No change. Spot-checked: all named types within genus 3.36 (IQR 2.58–4.81), recall 5.1 %, n = 20;
18K 7.73, recall 0; Tso31 n = 10 = Table S15.

**FigS17 (5).** No change; same glyphs as Fig 5C. Spot-checked anchors: A T. solium 5, T. saginata 6; B T. solium 7,
E. multilocularis 14, E. granulosus 12; C E. granulosus 14 = Table S16.

**FigS18 (5).** Changed (lead's decision a): "OAF orthogroup" instead of OG0000177 / HOG0000869 (identifiers stay in
the plotted data and Table S17); legend updated. Spot-checked B: rank 1 of 351, 190 gene models (186 OAF) = Table S17.

**FigS19 (4).** Five seconds: adhesion-domain rates per gene set; hosts higher in several families; unscored families
hatched. Changed: the table check accepts Table S19's new "not assessed" cells (strict render had failed); RESPONSE
S-033 note updated. Legend implements decision (c) (no expansion statement). Residual: colour bar top-left (no room at
the right within 170 mm at 6.5-mm columns); the bacterial-adhesin row is two rows high. Spot-checked OAF 42, 38, 59,
71, 86, 36, 16, 23; oncA-like group 18, 70, 47, 89 (= Fig 5 oncA-like only + mixed).

## RESPONSE rows corrected
A-077, S-035 (S9 layout and bracket label), A-062, A-063 (S15 layout and key), S-033 (table now prints "not assessed").

## Not done / for the lead
- `__pycache__` directories appear in workflow/18_figures (python 3.11 and 3.13 files from concurrent runs, not only
  this pass); not removed while other agents run.
- No module fault blocked this pass; figstyle not edited.
