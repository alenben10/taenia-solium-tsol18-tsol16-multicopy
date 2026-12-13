# D - S2-19 conservation table (T. solium OAF vs T. saginata / T. asiatica / T. multiceps; T. hydatigena genome-only)

Descriptive only (no cross-protection, epitope, sequon or ranking statement). Member table read once, md5
7ef837d627adea808705c9751dde4de1 at start and at end of the run.

## Numbers first

### Named antigens (`results/conservation/named_antigens_conservation.tsv`)
Unit identity: published T. solium protein's FnIII unit vs its counterpart / T. solium genome model vs its own
counterpart; full length likewise (NA when the T. solium model is a fragment). n2 = members of that species within
2 identity points of the best (one-to-many). pub-vs-pub = published T. solium protein vs published homologue, full length.

| antigen (T. solium ref; genome model) | species | counterpart (n2) | unit pub / model | full pub / model | complete | call | pub-vs-pub full |
|---|---|---|---|---|---|---|---|
| TSOL18 (AF017788.1; TsM_000390400, collapsed 4.2x) | tsag | TSAs00136g09227 (1) | 60.8 / 60.8 | 61.1 / 61.1 | yes | clear | TSA-18 X95983.2 61.1 (HQ318711.1 63.4) |
| | tasi | TASs01640g12407 (2) | 62.9 / 62.9 | 63.4 / 63.4 | yes | clear | TASI18 HQ318712.1 64.1 |
| | tmul | Tm5G011555 (11: 4 genes + 7 gene-less loci, all 58.8) | 58.8 / 58.8 | 58.0 / 58.0 | yes | clear | Tm18 B3FEB8 61.1 (E4W5V7 61.8) |
| TSOL16A (AY147841.1; TsM_000130200, collapsed 4.1x) | tsag | TSAs00460g11314 (1) | 80.4 / 80.4 | 82.0 / 82.0 | yes | clear | TSA16 JX489220.1 81.2 |
| | tasi | TASs00273g09600 (1) | 80.4 / 80.4 | 82.0 / 82.0 | yes | clear | none published |
| | tmul | Tm6G012419 (4) | 82.5 / 82.5 | 74.3 / 74.3 | yes | clear | Tm16 B3FEC0 82.7 |
| TSOL45-1A d1 (AF267115.1; L119 5' fragment, collapsed 4.4x) | tsag | TSAs00073g07701 (4, pair) | 61.9 / 71.1 (vs TSAs00073g07700) | 57.9 / NA | yes | clear | TSA-9 AY147845.1 64.2 |
| | tasi | TASs00245g09407 (1) | 66.2 / 67.0 (vs locus tasi:L275) | 61.4 / NA | no (unit truncated) | clear | none published |
| | tmul | Tm1G000167 (1) | 62.9 / 61.9 | 66.8 / NA | yes | clear | '45m' E4W679 63.0 |
| TSOL45-1A d2 (AF267115.1; TsM_000501100 = 40-aa d2 fragment) | tsag | TSAs00073g07701 (4, pair) | 78.3 / 67.5 (40 aa) | 57.9 / NA | yes | clear | TSA-9 64.2 |
| | tasi | TASs00245g09407 (1) | 79.4 / 38.5 (40 aa) | 61.4 / NA | no | clear | none |
| | tmul | Tm1G000167 (1) | 80.4 / 62.5 (40 aa) | 66.8 / NA | yes | clear | E4W679 63.0 |
| TSO45-4 (AF267124.1; TsM_001089500, collapsed 2.25x) | tsag | TSAs00073g07695 (1) | 72.9 (d1 75.8, d2 70.1) / same | 74.3 / 74.7 | yes | clear | no designated homologue (nearest 45W record TSA-9 64.0) |
| | tasi | TASs00266g09559 (1) | 72.9 (75.8, 70.1) / same | 73.8 / 74.2 | yes | clear | none |
| | tmul | Tm1G000156 (1) | 73.5 (75.8, 71.1) / same | 73.5 / 73.9 | yes | clear | (E4W679 63.0, not designated) |
| Tso31 (AY752889.1; TsM_000203200, 1.1x) | tsag | TSAs00073g07696 (1) | 78.9 (d1 80.4, d2 77.3) / same | 81.4 / 81.4 | yes | clear | none published |
| | tasi | TASs01478g12260 (2) | 85.6 (84.5, 86.6) / same | 85.4 / 85.4 | yes | clear | none |
| | tmul | Tm1G000157 (1) | 82.0 (79.4, 84.5) / same | 83.9 / 83.9 | yes | clear | none |
| Tsol15 (GU338867.1; TsM_000120000 3' fragment, 2.0x) | tsag | TSAs00078g07937 (1) | 81.2 / 82.3 | 71.2 / NA | no (merged/split/truncated) | no_clear (not reciprocal: L060 is closer) | none |
| | tasi | TASs00079g06711 (1) | 81.2 / 82.3 | 66.9 / NA | no | no_clear | none |
| | tmul | Tm5G011488 (1) | 82.3 / 83.3 | 66.2 / NA | yes | no_clear | none |

T. hydatigena (genome-only, unannotated locus translations, best by unit identity): TSOL18 thyd:O710 52.6; TSOL16A
L582 59.8; TSOL45-1A d1/d2 L534 37.8/38.1; TSO45-4 L328 37.4; Tso31 L344 52.6; Tsol15 L037 59.1.

Is the genome model the published antigen? (counterpart / species' best genome match vs the published homologue, full
length): TSA-18 X95983.2 = TSAs00136g09227 100 % (AJ319900.1 100 %; the other genotype HQ318711.1 84.0 %); TASI18 =
TASs01640g12407 99.2 %; TSA16 = TSAs00460g11314 99.2 %; Tm18 B3FEB8 = gene-less locus tmul:L364 100 % (the gene
model Tm5G011555 92.4 %, longer model); Tm16 B3FEC0: best Tm6G012404 88.9 % (counterpart Tm6G012419 88.2 %); TSA-9
AY147845.1: best TSAs01065g12551 84.9 % (no tsag model is TSA-9; the TSOL45-1A counterpart TSAs00073g07701 66.1 %);
Ts45S clone tovis32 = TSAs00073g07689 96.5 %; T. multiceps '45m' E4W679: best Tm1G000160 94.9 %.

### Members (77 rows = 42 genes [39 OAF_member + 3 OAF_oncA_mixed] + 35 gene-less loci; 15 oncA-like out of scope)
* Clear orthologue / clade-mate (reciprocal best AND same named type or common stable clade): T. saginata 27/77
  (genes 19/42), T. asiatica 30/77 (21/42), T. multiceps 35/77 (27/42); tsag and tasi 24; all three 18.
* Reciprocal best: tsag 54/77, tasi 57/77, tmul 56/77. Of the reciprocal rows without a clear call, all are
  untestable, none negative (tsag 27, tasi 27, tmul 21; 23/23/17 because the counterpart is a gene-less locus, which
  is not in the tree). Column orthology_call_basis gives the reason per row.
* Counterpart kind: gene model 43/46/54, gene-less locus translation 34/31/23 (tsag/tasi/tmul).
* Unit identity to the counterpart: tsag median 80.3 (IQR 73.2-85.6, range 40.7-96.9); tasi 81.0 (74.7-85.6,
  40.4-96.9); tmul 78.3 (71.6-83.5, 36.4-95.8); T. hydatigena 53.7 (47.9-59.5, 35.6-71.4). < 40 %: TsM_000303600 x
  tmul 36.4, L052 x tmul 39.7, L112 x tmul 39.4, TsM_000501100 x tasi 38.5 (40-aa fragment).
* Full length (31 complete T. solium proteins): tsag median 74.6, tasi 74.3, tmul 71.2.
* Counterpart completeness (rule e1): tsag 22 no / 21 yes / 34 gene-less locus; tasi 24 / 22 / 31; tmul 26 / 28 / 23.
* One-to-many (> 1 member within 2 points): tsag 20 rows, tasi 28, tmul 35. Largest: TSOL18 x tmul 11 (the To18-type
  array: Tm5G011555/11745/11752/11755 + loci L364-L372), TsM_000303600 x tmul 8 (at ~35 %, not meaningful),
  L106 x tasi 7, TsM_000203100 x tasi 6 (six tasi loci, all at 85.6 %), TSOL16A x tmul 4.

### Sanity checks (`conservation_sanity_checks.tsv`)
* (i) TSA-18 X95983.2 vs HQ318711.1: 21 differing positions of 131 (83.97 %; unit 80.4 %) = LF19 (two TSA18 genotypes
  differ at 21 aa, mainly in the FnIII exon). X95983.2 = AJ319900.1 (0 differences). TSOL18 vs TSA-18 61.1 % full
  length (a secondary source, PMC3124692, quotes 61 % similarity). Tso31a vs TSOL45-1A 40.3 % (Mayta et al. 2007:
  'about 40 %'). TSOL16A vs TSA16 81.2 %, vs Tm16 82.7 %: no number in literature_facts.tsv to compare with.
* (ii) Self-check vs the GenBank (Mexico) annotation of T. solium: WBPS-unchanged models: unit >= 98 % in 20/23,
  full length >= 98 % in 13/17; the rest are model-extent differences (TsM_000130200 93.98, TsM_001221200 89.7: longer
  GenBank models) or WBPS members whose GenBank gene is not an OAF member (TsM_000794200, TsM_000383800,
  TsM_000955400). Revised / round-2 models: unit >= 98 % 15/19, full 4/10 (expected: the models were changed).
* (iii) 145 row x species pairs (< 40 % or no clear counterpart) are listed with the nearest alternatives.
* Alignment check: three unit identities recomputed with EMBOSS needle 6.6 (test file): 60.82 / 80.41 / 79.38 vs table
  60.8 / 80.4 / 79.4. Outputs identical with and without the alignment cache.

## Files
* `workflow/17_conservation/20_conservation_definitions.py` -> `results/conservation/conservation_definitions.tsv`
  (written before computing; thresholds read from it by the compute script)
* `workflow/17_conservation/21_taenia_conservation.py` -> `results/conservation/conservation_table.tsv` (long, 84 rows
  x 3 species = 252), `conservation_table_wide.tsv`, `named_antigens_conservation.tsv`,
  `conservation_sanity_checks.tsv`, `conservation_selfcheck_tsol_gb.tsv`, `SUMMARY.md`, `run.json`; rows
  `taenia_cons_*` appended to `r2_key_numbers.tsv` (dcan rows untouched)
* `workflow/17_conservation/tests/test_conservation.py` (9 tests, pass); README section `taenia_conservation`
* work: `data/conservation/taenia/alignment_cache.tsv.gz` (3.7 MB)

Re-run (repository root, env adhesome; ~17 s without cache, 1 thread):

    python3 workflow/17_conservation/20_conservation_definitions.py
    nice -n 10 python3 workflow/17_conservation/21_taenia_conservation.py
    python3 -m pytest -q workflow/17_conservation/tests/test_conservation.py

## Failed, substituted, unverified, choices to check
* Choices of mine (not in the brief), all in the definitions file: unit pair eligible if the aligned region covers
  >= 70 % of the shorter and >= 50 % of the longer unit; two-unit pairs accepted only if each identity is within 15
  points of that unit's best hit anywhere (otherwise single-unit fallback, flag no_two_unit_counterpart: 7 row x species pairs);
  reciprocal best counts ties and the same member-table gene_group_id (TsM_000085200 + TsM_000120000;
  L119 + TsM_000501100); counterpart ties broken gene model before gene-less locus; contig edge = 100 bp (module-10
  convention).
* Substitution: Biopython PairwiseAligner (needle parameters) instead of running needle for all 136k pairs; needle used
  only for the spot checks.
* Tm18 / Tm16 / E4W679 / Ts45W-clone sequences are UniProt entries (uniprot_candidates.fasta); the GenBank nucleotide
  records are not on disk. E4W679 ('45m oncosphere protein') is not in the curated synonym table and is labelled so.
* The r2_model translations of L100, L112, L127, L130 carry internal stops and no OAF unit: their unit is taken from
  the module-10 locus translation (column tsol_unit_source).
* T. hydatigena: no named types exist for its 715 loci; identities are low (median 54 %) and the translations are
  partial (464 without start Met) - genome-only presence, no interpretation.
* Gene-less counterparts (about a third) can pass the orthology rule only through a shared named type; the clear
  counts are therefore lower bounds of what a tree with these loci might give.
* Outputs are written directly in results/conservation/ as the brief asked; SUMMARY.md and run.json there belong to
  S2-19 (the D. caninum module keeps its own run.json in its subdirectory).
* Not done: read-level (copy-resolved) comparison, T. pisiformis / T. crassiceps, any structure / epitope / sequon work.
