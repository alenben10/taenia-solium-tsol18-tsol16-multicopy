# Repeat / transposon filter for novel loci (R1-30) — WBPS production loci

Code `workflow/04_loci_next/te_repeat_filter.py` (prep → run → filter), TE list
`workflow/04_loci_next/te_pfam_domains.tsv` (72 Pfam-A 39.0 families, 54 strong / 18 weak, accessions
checked against `Pfam-A.hmm.dat.gz` by `tests/v2/test_next_te.py`). Loci: `data/loci/tsol_wbps/tsol_wbps.loci_final.tsv`
(5,912; original E-value rule). Per-locus table: `te_filter_tsol_wbps_loci.tsv`; counts: `te_filter_tsol_wbps_summary.tsv`;
intermediates (blastn, hmmsearch, baseline): `data/search_validation/te_filter/tsol_wbps_production/`.

## Rule (stated before looking at the survivors)

A locus may be called a *novel adhesion gene* only if **all** hold (`novel_locus_filter = pass`):
1. no strong TE Pfam on the translated locus (`<ds>.locus_pfam.tsv`, GA cut-offs);
2. no strong TE Pfam in the ±2 kb flanks (six-frame translation, hmmsearch of the 72 TE HMMs, `--cut_ga`, i-E ≤ 1e-3);
3. not (≥ 30 % of the top-10 supporting targets carry a strong TE Pfam or a TE keyword AND ≥ 2 such targets);
4. genomic copy number ≤ 3: placements of the locus exonic sequence elsewhere in its own genome
   (blastn megablast word 16, ≥ 80 % identity, HSPs clustered per contig/strand within 20 kb, ≥ 50 % of the
   query covered; own site excluded);
5. intact ORF over the domain: a non-TE Pfam domain (family-defining one preferred) is on the translated
   locus, no `*` inside its envelope, no frameshift/stop chain overlapping its genomic interval, locus not
   `frame_shift_or_stop`. `rnaseq_support` is an empty column for the expression team (R1-30 allows RNA-seq
   support as the alternative to 5).
Weak (host-shared) TE Pfams are reported (`te_weak_locus`, `te_weak_flank`) but never fail a locus.
`te_class` = `none` or the "+"-joined TE/copy criteria (1–4) that fire.

**Copy-number cut-off.** Baseline: 600 random WBPS gene models (spliced CDS, seed 1) with the same statistic:
median 0, 90th pct 1, **95th pct 3**, 99th pct 13; 11.2 % have ≥ 1 other placement, 4.5 % have > 3.
Cut-off = 95th percentile = 3, i.e. ~4.5 % of genuine gene models would be failed by this criterion
(observed on annotated clean loci: 107/3,492 = 3.1 %). Repeat-derived loci are far above it: the 1,930
`repeat_like` loci have median 1,760 placements.

## Numbers (loci removed by each criterion; criteria overlap)

| criterion | all (5,912) | clean (3,779) | annotated clean (3,492) | novel clean (287) | novel high-conf. (50) |
|---|---|---|---|---|---|
| 1 strong TE Pfam on locus | 125 | 58 | 46 | 12 | 0 |
| 2 strong TE Pfam in flanks | 80 | 16 | 13 | 3 | 0 |
| 3 TE targets | 153 | 78 | 54 | 24 | 0 |
| 4 multicopy (> 3) | 2,030 | 160 | 107 | 53 | 5 |
| any of 1–4 (`te_class` ≠ none) | 2,101 | 193 | 129 | 64 | 5 |
| 5a no non-TE Pfam domain | 2,567 | 577 | 379 | 198 | 25 |
| 5b domain present, ORF not intact | 154 | 100 | 93 | 7 | 2 |
| **fail (any)** | 2,834 | 751 | 533 | **218** | **28** |
| **pass** | 3,078 | 3,028 | 2,959 | **69** | **22** |
| pass and family domain confirmed | 201 | 195 | 178 | 17 | 10 |

Novel clean loci: 287 → 223 survive the TE/copy-number criteria (1–4), → **69** also have an intact ORF over
a Pfam domain; only 17 of those carry their family's defining domain. Novel high-confidence: 50 → 45 → **22**
(10 with the family domain; all 10 are also in the adhesome set).

**Agreement with the old `repeat_like` flag** (1,930 loci): 1,800 (93 %) are also TE/multicopy here.
Missed by the old flag: 301 loci are TE/multicopy but not `repeat_like` (193 clean, 64 novel clean, 5 novel
high-confidence). Wrongly flagged by the old flag: 130 `repeat_like` loci have no TE evidence and ≤ 3 copies;
51 of them overlap annotated gene models (29 with 0 other placements, i.e. annotated single-copy genes).

**Cross-check with the teammate's benchmark classes** (`bench_novel_loci_tsol_wbps_production_evalue.tsv`,
novel clean): all 21 `unannotated_gene_with_intact_domain` pass; of 109 `TE_derived`, 55 are TE/multicopy here
and 101 fail overall (8 pass: the bench class also uses weak domains, description regexes and its repeat
overlap); 39 of 100 `pseudogene_or_fragment` pass (fragments whose Pfam domain itself is intact — the
filter does not test completeness of the gene).

Per family (novel clean, pass / n): igsf 18/58, fn3 11/72, cub 6/32, lectin_ctype 6/23, tsp1 6/10,
collagen 4/18, cadherin 3/7, claudin 3/5, egf 3/6, ldla 3/6, adhesion_gpcr 2/26, integrin 1/1, laminin 1/4,
ph_domain 1/2; onco-antigen 0/3 (no Pfam signature → fails 5a; needs RNA-seq support instead).

## Manual inspection of TE-flagged loci

* L003384, L001298 (novel, "lectin_ctype"): Integrase_H2C2 on the locus, all top targets Ty3/Gag-Pol,
  6 / 38 genomic copies — clear TE ORFs.
* L000269 (annotated TsM_000945500, "lectin_ctype"): top targets RNA-directed DNA polymerases / Gypsy
  integrase-like — the gene model itself is a TE ORF; correct to flag.
* L003770 (annotated Gln-tRNA ligase TsM_000620600) and L001233: flagged only by rve/Integrase_H2C2 in the
  flanks — a TE next to a genuine gene. The flank criterion marks TE neighbourhood, not the locus; it fails
  only 3 novel clean loci but would be over-strict on annotated genes (13 annotated clean).
* L001957 (novel, "igsf", best target Histone H2B; 8 copies) and L004700 (14 copies): multicopy, correctly
  not called novel adhesion genes (histone = family-label error of the vote).
* A first version used criterion 3 without the "≥ 2 targets" condition; L000601 (3 targets, one Ig protein
  with a TE Pfam) and L005385 (1 target) were then flagged spuriously — fixed (153 instead of 282 loci).

## Surviving novel high-confidence loci (22; evidence in `te_filter_tsol_wbps_loci.tsv`)

Family-domain confirmed (10): L000963 fn3 (best target "Oncosphere antigen A", 2 copies), L001020 & L001021
CUB (metalloendopeptidase), L001554 Ig_3, L001873 CUB, L002141 fn3, L002150 I-set (titin), L002752 fn3
(Tie-1), L003709 Cadherin ×3, L004880 Ig_3. Not family-confirmed (12; the domain on the locus is not an
adhesion domain → label problem, not TE): L003275 SNF2, L003277/L003278 glutamate-receptor Lig_chan,
L003637/L004017/L005120 HSP70 (the HSP70-in-Ig-protein chimera of wbps_validation.md §4), L004120/L004969
LRR_8, L004158 Kunitz, L000947/L004640 DUF23467, L003387 fn3 on an igsf locus. All have copy number ≤ 2 and
no TE evidence.

## Limits

* Copy number uses blastn megablast (word 16): copies at 80–85 % identity may be under-counted; the footprint
  (intronic) copy number was not computed. No RepeatMasker/RepeatModeler2 overlap (per triage only as a later
  confirmation).
* Criterion 5 requires a Pfam domain: families without a Pfam signature (oncosphere antigens) always fail it
  and need `rnaseq_support`.
* Not yet run on the revised-rule (bits) loci; one command (`filter` with the other loci table) re-does it.
