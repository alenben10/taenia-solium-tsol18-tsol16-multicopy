# WBPS genome (TsM, WBPS19 PRJNA170813): validation of the first real search + locus run

Dataset `tsol_wbps`: 11,237 sequences, 122.4 Mb, 2,488,792 ORFs (≥ 30 codons, table 1). Production
library **c50** (444,769 representatives; choice in `workflow/07_run/README.md`) + self set (318
T. solium proteins). Published thresholds (E ≤ 1e-10, id ≥ 30 %, ≥ 50 aa for anchors) unchanged.
Everything below is **measured** unless marked *inferred*. Tables: `results/loci/wbps_*.tsv`
(made by `workflow/07_run/validate_loci.py`; Pfam check of the loci by `workflow/07_run/locus_domains.py`).

## 1. Search and saturation (`wbps_saturation.tsv`)

| | main (c50) | self set |
|---|---|---|
| wall time | 34,483 s (9.6 h; pass 1 33,276 s in 25 chunks, ~21–26 min each; pass 2 1,109 s) | 2,857 s |
| ORFs with ≥ 1 hit | 24,126 | 13,446 |
| alignments (HSPs) | 4,487,312 | 27,461 |
| ORFs with a full pass-1 prefilter list (K = 4000) | 2,488,645 / 2,488,792 | 0 (318 targets: uncapped) |
| saturated → re-searched uncapped (max-seqs = 444,769) | **1,516** (0.061 % of ORFs; +2,071,974 alignments) | — |
| max hits per ORF (final) | 36,916 | 50 |
| ORFs not re-searched: max hits / deepest accepted prefilter rank | 1,492 / 1,999 (both < 0.5·K = 2,000) | — |
| kept disk | 2.55 GB | — |

The cap scheme behaved as designed: no ORF that was *not* re-searched came near the saturation
criterion (most hits 1,492 < 2,000; deepest accepted rank 1,999 ≤ 2,000); every ORF whose accepted hits
reached the cap region was re-searched with a cap equal to the library size, which cannot bind.
Statement for the paper: *no query ORF was truncated with respect to the reporting thresholds*
(within the validated rule; residual risk = weak gappy hits ranked behind > 2,000 unrelated
diagonals, quantified on the proxy library as ≤ 5 HSPs per 5 Mb, all E > 4e-5). On the pilot slice
the most-hit ORFs were collagen (Gly-X-Y), Ig/titin-like and EGF-repeat ORFs (not re-checked
genome-wide). Pilot projection was 119
saturated ORFs × 24.5 = ~2,900 → measured 1,516 (the pilot slice is enriched for these families).

## 2. HSP → chain → locus (`wbps_filter_counts.tsv`, `wbps_flags.tsv`)

| step | n |
|---|---|
| main HSPs / anchors (E ≤ 1e-10, id ≥ 30 %, ≥ 50 aa) | 4,487,312 / 826,263 |
| HSPs failing E / id / length (non-exclusive) | 3,296,804 / 1,009,690 / 546,883 |
| self HSPs / anchors | 27,461 / 6,437 |
| chains (≥ 1 anchor) main + self | 736,787 + 4,445 = 741,232 |
| **loci** | **5,912** |
| "clean" (not low_complexity / mito / self_only / repeat_like) | 3,779 |
| clean: annotated / partially annotated / novel | 3,358 / 134 / 287 |
| high_confidence (definition §6) | 1,467 (novel 50) |
| loci whose translated region encodes their family's Pfam domain | 238 (clean 227) |
| loci of families with no Pfam signature (onco-antigen, catenin, cam_named, lectin_other, …) | 166 |
| **adhesome set** = high_confidence ∧ (family domain-confirmed ∨ family without Pfam signature) | **281** (novel 15) |
| WBPS genes whose CDS is overlapped by a clean locus | **3,805 of 12,467 (30.5 %)** |
| genes covered by ≥ 2 clean loci (splits) / clean loci on ≥ 2 genes (merges or fragmented models) | 92 / 338 |

Flags (fraction of all 5,912 loci): repeat_like 1,930 (32.6 %), self_only 1,717 (29.0 %),
partial_at_contig_edge 1,068 (18.1 %), frame_shift_or_stop 293 (5.0 %), low_complexity 168 (2.8 %),
transposon Pfam domain 121 (2.0 %), mito_contig 1. **1,521 loci** have one best target, the T. solium
TrEMBL "Talin-1" A0ACN2YUG3 (self set), covered over < 20 % of its length: a genome-wide repeat
embedded in that protein model — correctly flagged repeat_like/self_only (same artefact as on the slice).

Distributions (`wbps_distributions.tsv`; median [IQR]): clean loci — non-self targets 3 [1–11],
chained target coverage of the best chain 0.22 [0.11–0.40], best coverage over all targets 0.31
[0.16–0.56], exons of the best chain 2 [1–4], identity 48.8 % [40.8–60.1]; high_confidence loci —
9 [3–42] targets, best coverage 0.59 [0.43–0.97], 4 [2–6] exons, 57.3 % identity.

## 3. Positive controls (`wbps_controls.tsv`) — all six recovered, via self AND non-self

| control | gene model (CDS) | locus | self hit (control protein) | best non-self homologue |
|---|---|---|---|---|
| TSOL18 | TsM_000390400 contig_01408:1843–3132 (+), 4 CDS | L003545 1843–2413 | O96346 TSOL18 94.4 %, cov 0.94, E 1.6e-67 | O01361 *T. ovis* host-protective antigen (To18) 59.6 %, cov 0.81, E 5.7e-35 (overall best non-self: *H. taeniaeformis* FnIII protein A0A0R3X6D5 37.5 %) |
| TSOL16 | TsM_000130200 contig_02541:3245–5749 (+) | L002682 3245–4882 | Q867R3 TSOL16A 99.2 %, E 3.5e-67 | Q868Z5 *T. ovis* TO16 88.4 %, cov 0.94, E 1.2e-58 |
| TSOL45 | TsM_000794200 contig_00794:34966–36640 (+) | L002835 34966–36637 | Q9BH49 TSO45-1A 64.4 % | Q94810 *T. ovis* 45W ToW5/7 61.9 %, E 5.2e-24 |
| TSOL45 | TsM_001089600 contig_01377:3283–5224 (+) | L003535 3283–5221 | Q9BKD8 TSO45-5A 53.6 % (best self: TrEMBL 45 kDa antigen 96.9 %) | Q94807 *T. ovis* W1/2 74.2 %, E 9.3e-40 |
| TSOL45 | TsM_001089500 contig_00794:11–1301 (−) | L002831 2–1301 (contig edge) | Q9BH49 59.9 % | Q94809 *T. ovis* 45W ToW4 71.8 %, E 1.8e-39 |
| Tso31 | TsM_000203200 contig_00794:15174–17351 (−) | **L002832** 15177–17366 + **L002833** 16778–17107 | Q08EV8 Tso31a 96.6 %, E 3.0e-63 | Q94809 ToW4 41.5 %, E 1.0e-15 |

All controls are `taeniid_onco_antigen`, annotated, high_confidence, with non-self anchor chains.
Boundaries: starts exact (0 to −9 nt); TSOL45/Tso31 ends within 3–15 nt. TSOL18 ends 719 nt before the
gene model: the WBPS model has two extra 3′ CDS exons (2957–3006, 3085–3132) that TSOL18 (130 aa) does
not contain — a likely gene-model over-extension, not a locus error. TSOL16: last CDS exon is 26 nt
(too short to align). **Tso31 is split into two loci**: L002833 (exon 3 only, supported by Tso31b/c/d
and 45W single-exon chains) is nested inside L002832 — the tandem-copy splitter treats the paralogue
chains on that exon as copy evidence. A known over-split mode of the locus caller on multi-copy
families (not fixed; see §8).

## 4. Concordance with the Pfam GA scan of the WBPS proteome

**Sensitivity** (`wbps_pfam_sensitivity.tsv`): genes carrying the domain whose CDS is overlapped by a
clean locus.

| Pfam | genes | overlapped by any clean locus | … labelled with the family (strict) | lenient | locus itself encodes the domain |
|---|---|---|---|---|---|
| PF00041 fn3 | 64 | 64 (100 %) | 39 (61 %) | 64 (100 %; +igsf 22, onco 3, lectin 1) | 59 (92 %) |
| PF00028 Cadherin | 46 | 46 (100 %) | 30 (65 %) | 46 (100 %; +protocadherin 16) | 45 (98 %) |
| PF01391 Collagen | 10 | 1 clean (10 genes all hit by `collagen` loci, ~99 % CDS covered, domain-confirmed, but 9/10 flagged low_complexity) | 10 incl. flagged | 10 | 10 |
| PF00059 C-type lectin | 3 | 3 | 3 | 3 | 2 |
| PF00362 Integrin β | 1 | 1 | 1 | 1 | 1 |

Sensitivity is essentially complete. Strict-label misses for fn3/cadherin are multidomain genes
labelled by another true adhesion domain they carry (fn3 genes called igsf; cadherin genes called
protocadherin) — acceptable. The collagen result exposed a flag problem: the `low_complexity` flag
removes genuine collagens from the "clean" set (Gly-X-Y repeats are low complexity by definition).
`high_confidence` therefore excuses low complexity when the locus encodes its family's domain.

**Specificity of the family label** (`wbps_pfam_specificity.tsv`): clean, *annotated* loci of a family
whose gene(s) carry one of the family's Pfam domains (GA; GA or sub-GA).

| family | loci | gene has domain | spec | top domains of the discordant genes |
|---|---|---|---|---|
| igsf | 840 | 51 (+13 subGA) | **6 %** | Pkinase 86, HSP70 43, zf-C2H2 29, PK_Tyr 19, DEAD/Helicase 18, Ras 17 |
| lectin_ctype | 352 | 3 | **0.9 %** | Tubulin 26, Pkinase 24, RVT_1 14, dynein 10 |
| fn3 | 285 | 37 (+13) | 13 % | DEAD/Helicase_C 13, PK_Tyr 13, Ras 9, Y_phosphatase 7 |
| collagen | 293 | 2 (+1) | 0.7 % | Pkinase 12, RRM 10, AAA 10, Ion_trans 10, Forkhead 9 |
| egf | 230 | 25 | 11 % | Metallophos 19, Pkinase 10 |
| cadherin | 143 | 27 | 19 % | Ankyrin 15, ZU5/UPA, PHD, HMG |
| protocadherin / dystrophin / ph_domain | 35 / 28 / 79 | 11 / 10 / 15 | 31 / 36 / 19 % | |
| integrin, claudin, vwa, galectin, prok_adhesin, adhesion_gpcr | 108, 100, 104, 48, 48, 80 | 5, 3, 2, 1, 0, 3 | 0–5 % | |

**This is the major problem of the run, and it is in the family assignment, not the search.** A locus
inherits the `primary_family` of its best-scoring library proteins, but many library proteins are
multidomain or chimeric TrEMBL gene models that were selected (route B, Pfam/InterPro membership) for
an adhesion domain they carry *elsewhere*. A T. solium gene that aligns only to their non-adhesion part
gets the adhesion label. Concrete cases (all `primary_basis = domain`, route B):
* 27 tubulin genes → `lectin_ctype` via A0A662YYP2 "Collectin-12" (sturgeon, 1,284 aa: Lectin_C +
  Collagen + **Tubulin + Tubulin_C**) and A0AA88YQA3 (pearl oyster, integrin-α FG-GAP + **tubulin**).
* 43 HSP70 genes → `igsf` via A0A151NRC7 (alligator "Ig-like domain-containing protein" = **HSP70** +
  2 Ig domains) and A0A9D3NHR6 (catfish "Heat shock cognate 71 kDa protein" with an Ig domain).
* 89 protein-kinase genes → `igsf` via e.g. L9KZG1 (tree-shrew kinase with a V-set domain) and T1IV67.
* DEAD-box helicases → `fn3` via V8PFN8 (king cobra DDX4 with an fn3 domain); RRM genes → `collagen`
  via A0AAJ7UAM1 / A0ABD0JMR3.
On the pilot slice the same pattern was seen (15 of 177 clean loci domain-confirmed), so it is not a
WBPS-specific effect. Consequence: **the raw per-family locus counts (igsf 931 clean, lectin_ctype
396, collagen 316, fn3 379, …) are dominated by non-adhesion genes and must not be reported.** About
30 % of all WBPS genes (3,805/12,467) overlap a clean locus — an "adhesome" of that size is implausible.

Remedy applied here (explicit, documented, nothing dropped): `locus_domains.py` translates each locus
(union of its chains' HSP segments, same-frame merged) and scans it with Pfam-A 39.0 (GA, clan-resolved,
identical to 05_domains) → per locus `pfam_architecture`, `adhesion_families_with_domain`,
`domain_family`, `family_domain_status` (confirmed / not_confirmed / no_pfam_signature). The
domain-based census (`wbps_family_domain_census.tsv`) is the defensible family table. Recommended
upstream fix (not done; outside my remit): make the family vote region-aware — count a target's family
only if the chain's target segment overlaps the target's family-defining domain (needs domain
coordinates on library proteins, e.g. one hmmsearch of the family HMMs over the 445 k c50
representatives), or use the locus-side Pfam result directly as the family.

## 5. Loci per family and tier (`wbps_family_counts.tsv`, `wbps_tier_counts.tsv`, `wbps_family_domain_census.tsv`)

Raw label vs domain-confirmed (clean loci) and the adhesome set:

| family (tier) | loci | clean | clean & domain-confirmed | adhesome set (novel) |
|---|---|---|---|---|
| igsf (core) | 1,110 | 931 | 51 | 51 (3) |
| fn3 (core) | 410 | 379 | 53 | 44 (5) |
| cadherin (core) | 160 | 157 | 29 | 29 (1) |
| protocadherin (core) | 35 | 35 | 12 | 12 |
| egf (core) | 280 | 242 | 22 | 21 |
| collagen (ecm) | 379 | 316 | 2 (+9 LC-flagged) | 11 |
| cub / tsp1 / ldla (core) | 191 / 136 / 198 | 173 / 125 / 134 | 9 / 7 / 6 | 9 (3) / 7 / 6 |
| integrin / laminin / vwa / claudin (core) | 117 / 69 / 110 / 111 | 111 / 56 / 106 / 107 | 4 / 5 / 2 / 2 | 4 / 5 / 2 / 2 |
| lectin_ctype / galectin / adhesion_gpcr (core) | 461 / 64 / 193 | 396 / 53 / 113 | 2 / 0 / 1 | 2 / 0 / 1 |
| taeniid_onco_antigen (core, no Pfam signature) | 17 | 13 | — | 11 (2) |
| lectin_other / cam_named / catenin (no signature) | 93 / 22 / 28 | 86 / 22 / 27 | — | 27 (1) / 8 / 16 |
| vinculin_talin (junction) | 1,537 (1,521 = Talin-1 repeat) | 15 | 3 | 3 |
| legacy (dystrophin, ph_domain, vimentin) | 121 | 117 | 17 | 10 |

Per tier (all / clean / high_confidence / adhesome set): core_adhesion 3,836 / 3,293 / 1,279 / 241;
ecm 386 / 323 / 120 / 11; junction_cytoplasmic 1,568 / 45 / 23 / 19; legacy_not_adhesion 121 / 117 / 45 / 10.
Caveat: families without a Pfam signature (lectin_other 86 clean, catenin 27, cam_named 22) are
*unverifiable* by this check and are probably contaminated by the same chimera effect; they enter the
adhesome set only through high_confidence.

## 6. Novel loci (no same-strand gene model) and the `high_confidence` flag

2,148 novel loci (36 %): 1,526 repeat_like+self_only, 170 repeat_like, 70 self_only, 382 neither;
287 clean. Clean novel loci: families fn3 72, igsf 58, cub 32, adhesion_gpcr 26, lectin_ctype 23,
collagen 18, tsp1 10, …; support median [IQR] — 3 [1–7] non-self targets, best coverage 0.26
[0.12–0.57], 1 [1–2] exons, 51.7 % identity; 21 domain-confirmed. An inflated, weak set, as feared.

Hand inspection (`wbps_novel_inspected.tsv`, 17 entries / classes):
* **plausible missed genes (adhesion)**: L003709 (cadherin, 3 exons, 8.6 kb, 94 % to *T. asiatica*,
  3 Cadherin domains, 40-kb gene-free region), L004880 (Ig_3, contig end), L002612 (SUEL lectin, 4
  exons, 87 %), L000963 / L004692 (oncosphere-antigen-A fn3 paralogues; L004692 has a frameshift/stop →
  possible pseudogene), L002146 (TSO45 copy at contig edge);
* **gene-model extensions / unannotated exons**: L001020, L001021 (CUB exons next to astacin model
  TsM_000857200, which has only the Astacin domain);
* **assembly duplication**: L004969 and L004120 are identical (684/684 aa) on contig_00736 and
  scaffold_00753 — redundant sequence in the TsM assembly (IGSF10-like, LRR part only);
* **real but non-adhesion (label artefact)**: L003277/L003278 ionotropic glutamate receptors
  ("claudin"), L004017/L003637/L005120 HSP70 fragments ("igsf"), L005111 histone H2B ("igsf");
* **transposon-derived**: L000137 (RVT_1 + RT_RNaseH + integrase), L004925 (rve; Gypsy integrase);
  121 loci genome-wide carry a TE Pfam domain;
* **artefacts**: 9 loci whose single target is an *Echinops* "Contactin-5" (A0AC55DPJ1), all antisense
  to WBPS genes; the 1,521-locus Talin-1 repeat.

`high_confidence` (documented in `validate_loci.py`; columns `high_confidence`, `hc_fail_reasons` in
`data/loci/tsol_wbps/tsol_wbps.loci_final.tsv` and `wbps_loci_slim.tsv`): not mito/self_only/
repeat_like; not low_complexity unless family domain-confirmed; best chain E ≤ 1e-20; best chained
target coverage over all targets ≥ 0.30; for **novel** loci additionally ≥ 3 non-self targets, no
transposon Pfam domain, not antisense to a gene model. Result: 1,467 HC loci, **50 HC novel** (of 2,148);
fail reasons among novel loci: coverage 1,905, < 3 targets 1,831, repeat_like 1,696, self_only 1,596,
E 833, antisense 173, low complexity 145, TE 33. Of the 50, 15 are in the adhesome set (family
confirmed or no signature); the rest are mostly fn3/oncosphere-antigen fragments on short contigs that
the Pfam GA threshold does not confirm, plus the non-adhesion genes listed above.

## 7. Taxon of the best non-self target (`wbps_taxon.tsv`, `wbps_bacterial.tsv`)

Chordata-other 1,402, Platyhelminthes-Cestoda 667, Arthropoda 629, other Metazoa 565, Nematoda 307,
Mammalia 241, Platyhelminthes-other 147, non-metazoan eukaryotes/fungi/plants 203, **Bacteria 34**
(26 clean, 9 HC), self only 1,717. The bacterial-best loci are not contamination: 27 lie on WBPS gene
models in large contigs (12–436 kb) of normal eukaryotic context; they are conserved enzymes whose
eukaryotic orthologues are absent from an adhesion-enriched library (enolase ×3 → *S. aureus* enolase,
a laminin-binding "adhesin"; α-glucosidase; MiaB; alkaline phosphatase) or repeat proteins where the
bacterial hit beats a eukaryotic one by ≤ 5 bits (collagen-like repeats L000095 177 vs 172 bits,
kelch L000489 183 vs 182). Seven bacterial-best loci are novel: collagen-like/serine-rich repeats,
all low_complexity/flagged; two (L001088, L002743; 55–58 % to a *Streptococcus* adhesin) sit on tiny
contigs (1.6 kb, 1.0 kb) — the only candidates for residual contamination (the WBPS assembly was not
FCS-screened here); both are excluded by the flags.

## 8. Open issues (not fixed)

1. Family assignment is target-level, not region-level (§4) — the single most important defect.
2. `low_complexity` removes true collagens from "clean" (handled in high_confidence only).
3. Over-split of multi-copy antigen genes (Tso31 → two nested loci); 92 genes carry ≥ 2 clean loci.
4. 338 clean loci overlap the CDS of ≥ 2 gene models (fragmented models or tandem merges; not inspected
   individually).
5. Assembly redundancy in TsM (identical loci on contig/scaffold pairs) will inflate copy numbers.
6. 18 % of loci touch a contig edge — the TsM assembly (N50 68 kb) fragments genes.
