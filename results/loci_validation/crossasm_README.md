# Cross-assembly locus correspondence (R1-29) — results, round 1 (sequence-placement mode)

Method: `workflow/04_loci_next/CROSS_ASSEMBLY.md`. Loci = production WBPS run
(`data/loci/tsol_wbps/tsol_wbps.loci_final.tsv`, original E-value rule, 5,912 loci). The revised-rule loci
were not finished when this was run; the code takes the loci table as an argument (re-run = one command).
All numbers below come from the files listed; run 2026-12-12, minimap2 2.28 (asm10), miniprot 0.18, 1 thread.

## 1. How many loci cannot have two flanks (`crossasm_tsol_wbps_contig_edge_distance.tsv`)

| subset | loci | < 2 kb from a contig end | < 5 kb | < 10 kb |
|---|---|---|---|---|
| all | 5,912 | 1,543 (26.1 %) | 2,180 (36.9 %) | 2,857 (48.3 %) |
| clean | 3,779 | 768 (20.3 %) | 1,230 (32.6 %) | 1,696 (44.9 %) |
| high_confidence | 1,467 | 296 (20.2 %) | 473 (32.2 %) | 654 (44.6 %) |

(`partial_at_contig_edge`, which also needs the best target to be truncated on that side: 1,068 = 18.1 %.)
With 2 kb flanks and a 1 kb minimum, 1,155 loci (19.5 %) lack one A-side flank. Any absence call for those
is impossible by construction → `not_assessable / a_flank_missing` unless the locus is placed.

## 2. Semi-synthetic truth experiment (`crossasm_semisynthetic_confusion.tsv`)

`cross_assembly_semisynthetic.py` (seed 7): A = 106 real WBPS contigs (12.09 Mb, 5 pilot contigs) with their
652 real loci; B = 121 contigs derived with known operations, 30 % of B contigs reverse-complemented and all
renamed; 609 A loci lifted to B coordinates for the reciprocal mode.

| truth (operation, n) | called present | present_degraded | absent | not_assessable | accuracy |
|---|---|---|---|---|---|
| present: untouched 580 | 580 | 0 | 0 | 0 | 1.000 |
| present: 2 % substitutions 10 | 9 | 1 | 0 | 0 | 1.000 |
| present: tandem duplicate 5 | 5 (all `multi_copy`) | 0 | 0 | 0 | 1.000 |
| present: relocated to another contig 5 | 5 (all `nonsyntenic`) | 0 | 0 | 0 | 1.000 |
| present: contig broken 1 kb inside flank 4 | 4 | 0 | 0 | 0 | 1.000 |
| present/NA: contig broken inside locus 4 | 4 (3 `partial_at_b_contig_end`) | 0 | 0 | 0 | 1.000 |
| **absent**: clean deletion 12 | 0 | 0 | **8** | 4 | 0.667 |
| NA: locus replaced by N 5 | 0 | 0 | 0 | 5 | 1.000 |
| NA: deletion + contig break at the site 5 | 0 | 0 | 0 | 5 | 1.000 |
| NA: deletion + break inside left flank 5 | 0 | 0 | 0 | 5 | 1.000 |
| NA: deletion of a locus < 1 kb from an A contig end 4 | 0 | 0 | 0 | 4 | 1.000 |
| NA: whole contig dropped 13 | 0 | 0 | 0 | 13 | 1.000 |

Totals: truth present 604 → 604 present/present_degraded (100 %); truth absent 12 → 8 absent (66.7 %; the 4
misses are all `repeat_like` Talin-repeat loci, which by design are never called absent → 8/8 = 100 % for
non-repeat loci); truth not_assessable 32 → 32 (100 %). **False `absent` calls: 0 of 652.** Reciprocal pairs
recovered for 593/594 lifted untouched loci; 5/5 tandem duplicates `multi_copy`; 5/5 relocations `nonsyntenic`.

Development note (honest record): the first version of the rule called 8 deleted loci `present` because a
≥ 90 % nt / ≥ 85 % aa copy existed elsewhere in B; all 8 were `repeat_like` loci of the genome-wide Talin-1
repeat (plus 4 `break_in_locus` cases, which are correct). The rule was changed so that a `repeat_like` /
`low_complexity` locus placed only away from its own site is `not_assessable / repeat_or_low_complexity_locus`.
For non-repeat loci a `present` call that is `nonsyntenic` still means "the sequence (or a ≥ 90 % paralogue)
exists in B", not "the orthologous locus exists": use `synteny in {syntenic, syntenic_one_flank}` for
orthology statements.

## 3. Real data: WBPS loci placed in the other three assemblies

Per-locus: `data/search_validation/crossasm/tsol_wbps_production/tsol_wbps__vs__<B>.locus_correspondence.tsv`,
wide: `.../locus_presence_matrix.tsv`; summaries (region all/pilot/rest × subset × state × reason):
`crossasm_tsol_wbps__vs__<B>_summary.tsv`.

| B | subset | n | present | present_degraded | absent | not_assessable |
|---|---|---|---|---|---|---|
| tsol_mex (same isolate) | all | 5,912 | 5,676 | 23 | **0** | 213 |
| | clean | 3,779 | 3,743 | 14 | 0 | 22 |
| | high_confidence | 1,467 | 1,457 | 8 | 0 | 2 |
| | adhesome_set | 281 | 280 | 1 | 0 | 0 |
| | oncosphere antigen | 17 | 17 | 0 | 0 | 0 |
| tsol_hua | all | 5,912 | 5,266 | 33 | 0 | 613 |
| | clean | 3,779 | 3,693 | 14 | 0 | 72 |
| | high_confidence | 1,467 | 1,443 | 2 | 0 | 22 |
| | adhesome_set | 281 | 277 | 0 | 0 | 4 |
| | oncosphere antigen | 17 | 14 | 0 | 0 | 3 |
| tsol_pun | all | 5,912 | 5,307 | 35 | 0 | 570 |
| | clean | 3,779 | 3,695 | 16 | 0 | 68 |
| | high_confidence | 1,467 | 1,441 | 3 | 0 | 23 |
| | adhesome_set | 281 | 277 | 0 | 0 | 4 |
| | oncosphere antigen | 17 | 14 | 0 | 0 | 3 |

not_assessable reasons (all loci) — mex: repeat/low-complexity 190, a_flank_missing 22, mito 1; hua:
repeat/LC 537, a_flank_missing 59, flank_unaligned 10, b_contig_end 3, flanks_different_b_contigs 2,
flank_repetitive 1, mito 1; pun: repeat/LC 497, a_flank_missing 55, flank_unaligned 9, b_contig_end 4,
flanks_different_b_contigs 3, flank_repetitive 1, mito 1. Clean loci (no repeat/LC by definition): mex 22 all
a_flank_missing; hua 56 a_flank_missing, 10 flank_unaligned, 3 b_contig_end, 2 different B contigs, 1 repetitive.
The 3 onco-antigen NA loci (hua and pun): L001465 (no right flank in A), L002146 (left flank < 1 kb in A,
right flank unaligned), L002834 (right flank unaligned in B). Presence matrix: 5,174 loci present in all three
assemblies, 306 present in 1 (NA in 2), 256 in 2, 176 NA in all three (essentially Talin-repeat loci);
0 loci absent anywhere.

**Same-isolate error rate (WBPS vs Mexico, R1-29):** 0 `absent` of 5,912 (rule-of-three 95 % upper bound
0.05 %); among clean loci 0/3,779 absent, 14 present_degraded (0.37 %), 22 not_assessable (0.58 %, all
A-side flank missing). Placed syntenic copies have median nt identity 1.000 (97 % exactly identical) in
Mexico, 94 % (hua) and 88 % (pun) exactly identical — the four assemblies are near-identical at these loci.

**Manual look.** No real `absent` call exists in any assembly, so ≥ 5 absent calls could not be inspected on
real data (the only spanned site with a deletion, L000863 in hua/pun, is a low-complexity locus →
not_assessable). The 8 semi-synthetic absent calls all have both flanks at qcov ≥ 0.99, identity 1.0, B site
length 0. Inspected not_assessable calls (hua): L003705 (both flanks ok, each at the start of a different B
contig — assembly break exactly at the site), L004157 (same pattern), L003989 / L003380 (`b_contig_end`: the
aligned flank ends at B position 1 on the locus side), L000875 / L001351 (both flanks only 14–51 % aligned,
each at a B contig end), L000921 (flank repetitive). All are convincing "cannot tell" cases.

**Interpretation for the manuscript.** At the locus level there is no evidence for between-isolate gene
presence/absence among these four assemblies: every assessable WBPS locus is present in each other assembly;
all non-present calls are assembly-structure cases. Any isolate-difference claim would have to rest on
`absent` calls, of which there are none.

## 4. What is not done yet / caveats

* Reciprocal mode on real loci needs the loci of tsol_mex/hua/pun (searches finish ~13 Dec); tested here on
  synthetic (pytest) and semi-synthetic (593/594) data only.
* Not run on the revised-rule (bits) loci.
* `present_degraded / b_copy_frameshift_or_stop` uses miniprot fs/st of the B copy; there is no A-side miniprot
  baseline (miniprot of the protein against A itself) yet — a cheap improvement for round 2.

## Round 2 commands (when `data/loci/<B>/<B>.loci_final.tsv` exist)

```bash
export MINIMAP2_BIN=/path/to/minimap2   # or have minimap2 on PATH
G=data/search_validation/crossasm/genomes; O=data/search_validation/crossasm/round2
for A in tsol_wbps tsol_mex tsol_hua tsol_pun; do for B in tsol_wbps tsol_mex tsol_hua tsol_pun; do
  [ $A = $B ] && continue
  nice -n 10 python -B workflow/04_loci_next/cross_assembly.py place \
    --loci-a data/loci/$A/$A.loci_final.tsv --protein-a data/loci/$A/$A.locus_protein.faa \
    --genome-a $G/$A.fa --index-a $G/$A.asm10.mmi --genome-b $G/$B.fa --index-b $G/$B.asm10.mmi \
    --miniprot-index-b $G/$B.mpi --loci-b data/loci/$B/$B.loci_final.tsv \
    --name-a $A --name-b $B --outdir $O --pilot-contigs data/search_validation/pilot/pilot_contigs.txt \
    --summary-out results/loci_validation/crossasm_${A}__vs__${B}_summary.tsv
done
  python -B workflow/04_loci_next/cross_assembly.py matrix --tables $O/${A}__vs__*.locus_correspondence.tsv \
    --out $O/${A}.locus_presence_matrix.tsv
done
```
(genomes/indexes: `zcat` the four FASTAs into `$G`, `minimap2 -x asm10 -d $G/<x>.asm10.mmi`, `miniprot -t 1 -d $G/<x>.mpi`.)
