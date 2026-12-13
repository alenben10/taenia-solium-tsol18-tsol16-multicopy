# Cross-assembly locus correspondence (R1-29) — specification

Code: `cross_assembly.py` (CLI `place | matrix | edges`), truth experiment `cross_assembly_semisynthetic.py`,
tests `tests/v2/test_next_crossasm.py`. Results and numbers: `results/loci_validation/crossasm_README.md`.

## Why a third state is needed (measured on the WBPS loci)

WBPS19 has 11,237 contigs (N50 68 kb). Of the 5,912 production loci, 26.1 % lie < 2 kb, 36.9 % < 5 kb and
48.3 % < 10 kb from a contig end (clean loci 20.3 / 32.6 / 44.9 %; high-confidence 20.2 / 32.2 / 44.6 %;
`results/loci_validation/crossasm_tsol_wbps_contig_edge_distance.tsv`). The other assemblies are as or more
fragmented. A locus without a counterpart in B therefore usually tells us nothing about biology: its site
falls in a gap, at a contig end, in a collapsed repeat, or is simply missing from B. Hence every call is
one of four states and only `present*` and `absent` are biological statements.

## Inputs

* A: loci table (any `<ds>.loci_final.tsv` / `loci_annotated.tsv`; needs `locus_id contig start end strand
  segments`; uses `mito_contig repeat_like low_complexity frame_shift_or_stop` when present), genome A,
  optionally the translated loci `<ds>.locus_protein.faa` (protein level).
* B: genome (plain or gz FASTA; prebuilt `minimap2 -x asm10 -d` and `miniprot -d` indexes accepted), and
  optionally B's loci table (`--loci-b`) for the reciprocal mode.
* Tools: minimap2 (`$MINIMAP2_BIN`, default PATH), miniprot (`$MINIPROT_BIN`, default PATH); one thread each.

## Evidence

1. **Nucleotide placement** of the locus footprint (start..end incl. introns) in B:
   `minimap2 -x asm10 -c --secondary=yes -N 20 -p 0.5 -s 80` (asm10: up to ~1–2 % divergence, also fine for
   the same isolate; `-s 80` so that 150–200 bp single-exon loci are still reported). Alignments are grouped
   into *placements* (copies): a further alignment joins a placement when it is on the same B contig/strand
   within query length + 5 kb and adds mostly new query sequence (split alignment of one copy), otherwise it
   opens a new copy (tandem duplicate, paralogue). Per placement: `exon_cov` = fraction of the locus's
   exonic bp (its `segments`) covered, and identity = matches / alignment block length.
   Placed = `exon_cov >= 0.5` and identity >= 0.90.
2. **Protein placement**: miniprot of the translated locus (`locus_protein.faa`, >= 30 aa) against B
   (`-N 10 -p 0.5 --outs=0.3`): catches diverged / rearranged / split copies and loci too short for minimap2.
   Placed = query coverage >= 0.5 and identity >= 0.85 (paralogues of the same species are typically below;
   this threshold is the main parameter to revisit for between-isolate comparisons). miniprot `fs`/`st`
   tags give frameshifts/stops of the B copy.
3. **Synteny from flanks**: 2 kb flanks left/right of the footprint (contig orientation of A) aligned with the
   same minimap2 call. A flank is `ok` if one alignment covers >= 80 % of it at >= 90 % identity and no second
   alignment reaches >= 0.9 x its score (else `repetitive`). A side with < 1 kb of A sequence has no flank
   (`a_flank_missing`). Both flanks ok, on one B contig, same strand, in the right order (L before R on `+`,
   R before L on `-`) and at most A-footprint + 20 kb apart => the site is **spanned**; the B interval between
   the inner flank ends is the *site*; N-runs inside it are counted.

## Decision (one state per A locus x assembly B; `classify_locus`)

In this order:

| condition | state | reason |
|---|---|---|
| A locus on mito contig | not_assessable | `mito_contig` |
| nucleotide or protein placement exists | **present** | `placed_syntenic` (inside the spanned site), `placed_syntenic_one_flank` (next to the only alignable flank), `placed_nonsyntenic` (elsewhere: relocation/paralogue), `placed_site_unassessed` (no flank info), `placed_protein_only` |
| ... but the locus is `repeat_like`/`low_complexity` and no placement is syntenic | not_assessable | `repeat_or_low_complexity_locus` |
| ... but best nucleotide placement covers < 80 % of the exonic bp, no protein placement >= 80 %, and the placement does not touch a B contig end | present_degraded | `partial_placement` |
| ... partial placement that runs into a B contig end (<= 200 bp) | present | `partial_at_b_contig_end` (rest lies beyond the end: assembly, not biology) |
| ... A has no fs/stop, all protein placements have miniprot fs/st > 0, and the B copy is not a near-identical (>= 98 % nt, >= 80 % exonic) copy | present_degraded | `b_copy_frameshift_or_stop` |
| only a partial nucleotide placement (20–50 % exonic) | present_degraded | `partial_placement` (or present/`partial_at_b_contig_end`) |
| not placed, locus `repeat_like` or `low_complexity` | not_assessable | `repeat_or_low_complexity_locus` |
| not placed, site not spanned | not_assessable | `a_flank_missing`, `flank_repetitive`, `flank_unaligned`, `b_contig_end` (the single aligned flank runs into a B contig end on the locus side), `flanks_different_b_contigs`, `flanks_not_collinear` |
| not placed, site spanned, N in site | not_assessable | `n_gap_in_b_site` |
| not placed, site spanned, no N, site < (1 − 0.5) x A footprint | **absent** | `clean_deletion` |
| not placed, site spanned, site not shorter | not_assessable | `site_spanned_sequence_divergent` (replacement, not deletion) |

`absent` therefore requires: no placement anywhere in B at either level, both flanks unique, contiguous,
collinear on ONE B contig, no N-gap between them, and the inter-flank interval shorter than the A locus by
> 50 %. `multi_copy` (subtype) = >= 2 nucleotide placements with `exon_cov` >= 0.8 x the best.

## Reciprocal mode (`--loci-b`)

B's loci are placed back onto A (nucleotide level, same placement rules). For A locus *a* with best placement
in B overlapping B loci {b}: the pair is **reciprocal** when b's best placement in A overlaps a and the
relative orientation agrees (strand_b = strand_a if the placement is `+`, flipped otherwise). Subtypes of
`present`: `reciprocal`; `locus_in_B_not_reciprocal` (overlaps a B locus that does not map back / wrong
strand); `sequence_only_no_locus_in_B` (sequence placed but B's locus caller made no locus there);
`sequence_only_no_locus_table` (no `--loci-b` given); `multi_copy` (takes precedence). `copy_relation`:
`1:1`, `1:many` (a's placement overlaps several B loci: split or tandem copies called separately in B),
`many:1` (several A loci point at one B locus: collapsed copies in B), `many:many`.

## Output

`<outdir>/<A>__vs__<B>.locus_correspondence.tsv`, one row per A locus:

| column | meaning |
|---|---|
| locus_id, assembly_a, assembly_b, contig, start, end, strand, length_nt, exonic_nt | A locus (exonic = union of `segments`) |
| a_left_avail, a_right_avail | bp of A sequence left/right of the footprint |
| state, subtype, reason | the call (above) |
| synteny | syntenic / syntenic_one_flank / nonsyntenic / unknown / spanned (absent) |
| n_copies, n_nuc_placements, n_prot_placements | copies at nucleotide (>= 0.5 exonic, >= 0.9 id) / protein level |
| nuc_contig, nuc_start, nuc_end, nuc_strand, nuc_exon_cov, nuc_ident | best nucleotide placement (1-based) |
| prot_contig, prot_start, prot_end, prot_qcov, prot_ident, prot_fs_stop | best miniprot placement |
| best_contig_b, best_start_b, best_end_b, best_strand_b | placement used for reciprocity |
| flankL_* / flankR_* (status, contig, start, end, strand, qcov, ident, n_equiv) | flank alignments (`no_flank_in_A`, `ok`, `unaligned`, `repetitive`) |
| site_status, site_contig, site_start, site_end, site_len_b, site_n_bp, len_ratio_b_over_a | synteny of the site |
| locus_id_b, n_loci_b, reciprocal, copy_relation | reciprocal mode (empty/False without `--loci-b`) |
| clean, high_confidence, adhesome_set, family, domain_family, annotation_status, repeat_like, low_complexity, self_only, partial_at_contig_edge, frame_shift_or_stop, mito_contig, region | pass-through from A (region = pilot/rest) |

`<A>__vs__<B>.summary.tsv` (or `--summary-out`): `region` (all/pilot/rest) x `subset` (all, clean,
high_confidence, adhesome_set, family:<f>) x `state` x `reason` (`ALL` = state total) with `n`, `n_loci`, `frac`.

`cross_assembly.py matrix --tables <A>__vs__*.locus_correspondence.tsv --out locus_presence_matrix.tsv`:
one row per A locus, `state__<B>`, `reason__<B>`, `subtype__<B>`, `locus_id__<B>` for every B, plus
`n_present`, `n_absent`, `n_not_assessable`.

## Replacement of the planned `locus_present__<ds>` (workflow/11_integration/join_loci.py; not edited)

The planned boolean must not be used. Mapping:

| planned | replacement |
|---|---|
| `locus_present__<ds>` = True | `state__<ds>` in {present, present_degraded} (`locus_id__<ds>` gives B's locus in reciprocal mode) |
| `locus_present__<ds>` = False | split into `state__<ds>` = `absent` (biological, flank-spanned deletion) and `not_assessable` (with `reason__<ds>`) |
| (none) | `subtype__<ds>` (reciprocal / multi_copy / ...), `n_present`, `n_absent`, `n_not_assessable` |

Any "present in X but not Y" statement must use `absent`, and must be accompanied by the same-isolate
(WBPS vs Mexico) absent rate as the method + assembly error rate.

## Round 2 (when the loci of tsol_mex / tsol_hua / tsol_pun exist)

See `results/loci_validation/crossasm_README.md` § "Round 2 commands" (one `place` per ordered pair with
`--loci-b`, then `matrix`).

## Known limitations

* Placement thresholds (0.5 exonic coverage, 0.90 nt / 0.85 aa identity) are set for within-species
  comparisons; a non-repeat locus with a paralogue >= 90 % identical elsewhere in B is called `present`
  (`placed_nonsyntenic`) even if its own copy was deleted. This errs towards "present", never "absent";
  use `synteny` for orthology statements.
* `repeat_like` / `low_complexity` loci are never called absent (by design).
* Flanks are fixed 2 kb windows; a flank that is itself a repeat is `flank_repetitive` (not masked/extended).
* minimap2 asm10 does not report very short or highly repetitive footprints; the protein level covers most.

## Round 2 (12 Dec): whole-assembly alignment required for `absent`; reciprocal mode on real loci

Driver: `run_cross_assembly_r2.sh <ds1> <ds2> [<ds3> <ds4>]` (THREADS, DRY_RUN, FORCE; refuses datasets without
`results/loci_next/<ds>/<ds>.loci_final.tsv` or with a `locus_rule_id` other than `fixed_rule.json`). Results and
numbers: `results/loci_next/crossasm/README.md`. Tests: `tests/v2/test_next_crossasm_r2.py`.

**New evidence (R1-29 wording: "absent with contiguous whole-genome alignment spanning the site").** Whole assembly A
(query) against whole assembly B (target): `minimap2 -x asm5 -c --secondary=yes -N 5` (decision) and `-x asm10`
(sensitivity), PAF with CIGAR (`cg`). Per A locus, window W = footprint F (start..end) ± 1 kb (`--wga-flank`), flank
windows WL / WR. Only primary chains (`tp:A:P`/`I`) span; a window is covered by a chain when >= 80 % of its bases are
aligned (M) in it (`--wga-min-flank-frac`). States, evaluated in this order (`wga_site_state`, column `wga_state`;
`wga_asm10_state` for asm10):

| wga_state | definition |
|---|---|
| (spanned, one chain) | ONE chain covers WL and WR -> B site = bases between the projections (via CIGAR) of the last WL base and the first WR base |
| (spanned, two chains) | WL and WR covered by two chains on ONE B contig, same strand, in order, B gap <= \|F\| + 20 kb (else `wga_flanks_discordant`) |
| `wga_n_gap_in_site` | spanned, but the B interval of W contains an N |
| `wga_spanned_contiguous` | one chain, >= 50 % of F aligned (`--wga-locus-frac`) |
| `wga_spanned_two_chains` | two chains, >= 50 % of F aligned |
| `wga_spanned_deletion` | spanned (one or two chains), < 50 % of F aligned, B site < (1 − 0.5) × \|F\|, no N |
| `wga_flanks_collinear_site_unaligned` | spanned, F not aligned, B site not shorter (replacement, not deletion) |
| `wga_flanks_discordant` | WL and WR covered by chains on different contigs / strands / out of order / too far apart |
| `wga_multi` | not spanned; F aligned (>= 80 %) by >= 2 alignments incl. secondaries |
| `wga_a_flank_short` | not spanned; < 1 kb of A sequence on one side (`wga_locus_aligned_frac` still reported) |
| `wga_locus_aligned_partial` | not spanned; >= 20 % of F aligned (a chain ends inside W, e.g. at a B contig end) |
| `wga_flank_only_one_side` | not spanned; F not aligned; only WL or WR covered |
| `wga_unaligned` | nothing aligned in W |

**Decision change.** `absent` now requires BOTH the round-1 flank evidence (no placement at either level, both 2 kb
flanks unique/contiguous/collinear on one B contig, no N, B interval < 50 % of the footprint) AND
`wga_state == wga_spanned_deletion` with the WGA site on the same B contig within 2 kb of the flank site
(`--wga-site-tol`). Flank-rule `absent` without WGA support -> `not_assessable / wga_not_spanning`; both say deletion
but at different places -> `not_assessable / wga_site_discordant` (`reason_pre_wga` is kept internally;
`state_flank_rule` / `reason_flank_rule` = the round-1 call). `present*` calls are unchanged and carry `wga_state`,
so that the two lines of evidence can be tabulated (`<A>__vs__<B>.wga_concordance.tsv`: concordant = present* with
`wga_spanned_contiguous/two_chains` or absent with `wga_spanned_deletion`; discordant = present* with
`wga_spanned_deletion` or absent with a spanned-present WGA state; everything else uninformative). The four states
are kept; nothing is reduced to a boolean.

**Reciprocal mode** (`--loci-b`) is run for both ordered pairs on the fixed-rule loci (`results/loci_next/<ds>/`).

**Round-2 columns.** Correspondence tables pass through `family_locus, domain_confirmed, domain_confirmed_set,
locus_rule_id` (+ round-1 flags; the round-1 `adhesome_set/family/domain_family` only if the loci table has them) and
add `state_flank_rule, reason_flank_rule, wga_state, wga_contig, wga_strand, wga_site_start, wga_site_end,
wga_site_len_b, wga_site_n_bp, wga_locus_aligned_frac, wga_n_copies, wga_n_chains, wga_asm10_state,
state_if_wga_asm10, reason_if_wga_asm10, crossasm_mode`. Summaries: subsets `all, clean, high_confidence,
domain_confirmed_set`; per-family subsets only with `--family-summaries` (never for `results/`). Matrix
(`matrix --loci-a --mode reciprocal_wga_r2`): `locus_id, contig, start, end, strand, high_confidence,
domain_confirmed_set, family_locus, locus_rule_id, crossasm_mode`, per B `state__, reason__, subtype__, reciprocal__,
locus_id__, wga__`, then `n_present` (present + present_degraded, as in round 1), `n_present_degraded` (the
degraded part of n_present), `n_absent`, `n_not_assessable`. `calibrate`: same-isolate table (Clopper–Pearson
one-sided 95 % bound of absent / assessable; reciprocity breakdown). `keynumbers`: rows for
`results/loci_next/r2_key_numbers.tsv`.

Commands:
```bash
THREADS=1 workflow/04_loci_next/run_cross_assembly_r2.sh tsol_wbps tsol_mex          # today
THREADS=4 workflow/04_loci_next/run_cross_assembly_r2.sh tsol_wbps tsol_mex tsol_hua tsol_pun   # after the search
```
