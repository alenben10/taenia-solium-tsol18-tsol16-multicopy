# Orthology and host-similarity layer: summary

Scope: 12,356 *T. solium* genes (WBPS19 `TsM_*`) compared across 14 proteomes:
*T. solium*, *T. saginata*, *T. asiatica*, *T. multiceps*, *H. taeniaeformis*,
*E. multilocularis*, *E. granulosus*, *H. microstoma*, *M. corti*, *S. mansoni*,
*S. mediterranea*, *M. lignano*, human and pig. Methods, commands and runtimes are in
`workflow/09_orthology/README.md`. All per-gene tables are keyed on the WBPS gene id.

Main tables:
* `tsol_gene_orthology.tsv`: per-gene orthology, phyletic class, copy numbers, expansion,
  human/pig orthologues.
* `tsol_host_similarity.tsv`: per-gene host similarity and the shared-peptide heuristic.

## 1. OrthoFinder QC (3.2, DIAMOND `--ultra-sensitive`, MSA gene trees)

* **93.7 % of 228,130 genes fall into 22,652 orthogroups.** G50 = 17, O50 = 3,604.
* Per species the assigned fraction runs from 85.0 % (*M. corti*) to 97.0 % (*M. lignano*, pig).
  *T. solium*: 92.2 %, with 964 genes unassigned (`orthofinder_qc_per_species.tsv`).
* 2,809 orthogroups contain all 14 species, but **only 15 are single-copy in all 14**.
  - The cause is *M. lignano*: 549 orthogroups are single-copy in the other 13 species, and
    *M. lignano* has exactly 3 copies in 298 of them (≥ 3 in 396).
  - This duplication is at least partly biological (a whole-genome duplication has been reported for
    *M. lignano*; reference to be verified before citing). Species policy from revision round 1
    (`workflow/08_adhesome/species_policy.tsv`): *M. lignano* enters comparisons as 95 % identity clusters
    (25,598 clusters from 49,013 genes); after collapsing it is single-copy in 360 of the 549 orthogroups and
    still multi-copy in 160 (paralogues < 95 % identical, not removed by design); every free-living contrast is
    repeated without it. CAFE (below) was not re-run and still excludes it; CAFE now only nominates.
* **Species tree.** The topology inferred from 1,124 concatenated orthogroups contains every
  settled clade (`species_tree_check.tsv`): Platyhelminthes, Schmidtea+Neodermata, Neodermata,
  Cestoda, Taeniidae, *Echinococcus*, *Taenia*, and *T. saginata*+*T. asiatica*.
* The unsettled parts, as inferred:
  - *Mesocestoides* is sister to (*Hymenolepis* + Taeniidae).
  - *Echinococcus* is sister to (*Hydatigera* + *Taenia*).
  - *T. solium* is sister to (*T. multiceps* + (*T. saginata* + *T. asiatica*)).
* **Rooting.** STRIDE rooted the tree between (*M. lignano* + hosts) and the other flatworms,
  a long-branch artefact. Every analysis instead uses the same topology rooted on the hosts
  (OrthoFinder re-run from the gene trees with `-s`).

## 2. Phyletic classes (genome-wide)

The rules are in `orthlib.py` and `07_orthogroup_tables.py`.

* **`phyletic_class`.** The deepest clade, counted from *T. solium*, that contains every species
  with a gene in the gene's root-level orthogroup. The clades nest as
  *Taenia* ⊂ Taeniidae ⊂ Cestoda ⊂ Neodermata ⊂ Platyhelminthes.
* **Orthogroups that include host genes:**
  - `widespread` if also present in flatworms outside Cestoda;
  - `shared_with_hosts_patchy` otherwise.
* **`phyletic_support`** flags absence from the clade's expected species:
  - `complete`: present in all;
  - `one_missing`: absent from exactly one (tolerated and flagged);
  - `patchy`: absent from two or more.
* **`phyletic_class_blast`** is independent of orthogroups: it uses DIAMOND hits at E ≤ 1e-5 in
  each species.
* **`phyletic_class_robust`** is the older of the orthogroup and DIAMOND calls. Use it for any
  "lineage-specific" claim.

| class | orthogroup | DIAMOND | **robust** |
|---|---:|---:|---:|
| T. solium-specific | 1,024 | 671 | **645** |
| Taenia-specific | 399 | 373 | **283** |
| taeniid-specific | 391 | 554 | **292** |
| cestode-specific | 1,004 | 1,672 | **847** |
| Neodermata-specific | 445 | 638 | **371** |
| flatworm-specific | 1,120 | 1,090 | **891** |
| host-shared, patchy in flatworms | 95 | 44 | **63** |
| widespread (incl. hosts) | 7,878 | 7,314 | **8,964** |

* **Robust *T. solium*-specific genes are mostly very short:** median 77 aa against a genome
  median of 283 aa, and 71 % are < 100 aa against 13 % genome-wide. Treat them as possibly
  spurious or fragmentary gene models.
* Support among the orthogroup calls:
  - taeniid-specific: 109 complete, 67 with one species missing, 215 patchy;
  - cestode-specific: 447, 304 and 253;
  - widespread: 5,332, 1,353 and 1,193.

## 3. Host similarity (DIAMOND `--ultra-sensitive`, independent of orthogroups)

**Round 2 (S3-10).** The stated result of this section is the full-length identity statement: **no adhesion-domain
gene has high identity to a host protein over its full length (0 of the 356 canonical adhesome genes;** identity ≥ 60 %
and query and subject coverage ≥ 70 % of the best DIAMOND `--ultra-sensitive` hit, E ≤ 1e-5, in the human or the pig
UniProt reference proteome, each host checked separately; the highest best-hit identity of any adhesome gene is
57.6 %; `r2_host_similarity_definition.tsv`). The class counts below are **supplementary sensitivity; depends on
database size; not for the main text**: the E ≤ 1e-5 cut scales with the size of each host proteome. Under the
database-size-independent rule of `workflow/10_antigen_family/39b_blast_presence_rethreshold.py` (E × 5.5e6 /
host-proteome residues ≤ 1e-5) 71 of 12,356 genes change class (all from "no hit" to a hit class); per gene set in
`r2_host_similarity_sensitivity.tsv` (script `26_r2_host_similarity_sensitivity.py`; no new search).

The class is taken from the better of the human and pig best hits (supplementary sensitivity; depends on database
size; not for the main text).

| class | rule | genes |
|---|---|---:|
| no host hit at E ≤ 1e-5 (class code `no_detectable_host_homologue`) | no hit with E ≤ 1e-5 | **4,998 (40.4 %)** |
| remote / domain-level | E ≤ 1e-5, but query coverage < 50 % or identity < 30 % | 2,838 (23.0 %) |
| moderate | query coverage ≥ 50 % and identity ≥ 30 % | 4,027 (32.6 %) |
| high identity, full length | identity ≥ 60 %, query and subject coverage ≥ 70 % | 493 (4.0 %) |

* **How the cut-offs were chosen.** They come from the observed distribution
  (`figures/fig_host_identity.*`). Best-hit identity is unimodal: median 39 %, upper quartile
  50 %, with a tail above 60 %. 30 % is the conventional twilight-zone edge.
* **Orthology support:**
  - 4,553 genes have a reciprocal best hit in human or pig (counted only among significant hits).
  - OrthoFinder orthologues exist in human for 7,846 genes and in pig for 7,683.
* **What the high-identity class contains:** ultra-conserved proteins such as dynein light
  chain (16 genes), tubulins, histones, actins, HSP70 and ubiquitin.
* **Shared-peptide heuristic (supplementary; not for the main text, S3-10).** This is a crude
  cross-reactivity/mimicry indicator, not an epitope prediction.
  - Calibration: composition-shuffled *T. solium* proteins never share an identical stretch
    longer than 12 aa with either host, and never more than 5 complex 9-mers (≥ 5 distinct
    residues).
  - 2,338 genes exceed one of these null maxima (`peptide_sharing_beyond_null`), almost all of
    them moderate- or high-similarity genes.

## 4. Adhesion families

Membership: the canonical adhesome of 356 *T. solium* genes (permissive; module-08 rules with the round-1
oncosphere-antigen family (OAF) membership of module 10; `results/integrated/tsol_adhesome_master.tsv`). This
module's own `adhesion_family_summary.tsv` and `candidates_*.tsv` still hold the interim round-0 set of 275 genes
(Pfam-GA genes of `b_route = yes` families + the round-0 profile-defined family); the counts below are from the
canonical table.

* **Phyletic class (orthogroup call):** 200 widespread, 53 flatworm-specific, 51 cestode-specific,
  22 taeniid-specific, 12 Neodermata-specific, 9 *T. solium*-specific, 8 *Taenia*-specific, 1 host-shared patchy.
  Robust class (older of the orthogroup and DIAMOND calls): 271 widespread, 29 taeniid-specific, 24 flatworm-specific,
  18 cestode-specific, 10 host-shared patchy, 4 Neodermata-specific.
* **Host similarity:** 196 remote/domain-level, 111 without a host hit at E ≤ 1e-5, 49 moderate — supplementary
  sensitivity; depends on database size; not for the main text (database-size-independent rule: 204 / 102 / 50; OAF
  unit-bearing genes 7 / 33 / 2 of 42 at E ≤ 1e-5 and 8 / 32 / 2 under the fixed-database rule;
  `r2_host_similarity_sensitivity.tsv`).
  **Stated result: no adhesion-domain gene has high identity to a host protein over its full length (0 of 356;
  definition in §3).**

**Lineage-specificity: one comparison defined in response to review** (round 2, S3-17;
`adhesion_enrichment_review_comparison.tsv`, also written as `adhesion_enrichment_prespecified.tsv` for module 11;
definition in `workflow/09_orthology/README.md`; OAF and oncA-like members removed from the universe, membership = the
frozen round-1 antigen-family tables; round-0 values, `adhesion_enrichment_review_comparison.membership_round0.tsv`,
in parentheses; feature = `phyletic_class_robust` cestode-specific or narrower). Descriptive: odds ratio and exact
95 % CI only; no test and no p-value is computed:
* **Primary** (Pfam-GA genes on both sides): adhesion-family genes defined by Pfam-GA evidence 2/223 (0.9 %)
  (4/230) vs all other Pfam-GA genes 120/7,438 (1.6 %); **OR 0.55 (95 % CI 0.07–2.06)**
  (OR 1.08, 0.29–2.88) — no excess under either membership. With two events in the test set the estimate
  supports nothing beyond "no excess".
* Second ascertainment stratum (genes without any Pfam-GA domain; descriptive): adhesome genes 4/49 (8.2 %)
  (5/49) vs 1,899/4,589 (41.4 %) of other genes, OR 0.13 (0.03–0.35) (0.16): unannotated genes are mostly
  lineage-specific, which is why the earlier "vs all genes" background was wrong. (Re-run 12 Dec 13:44 on the current
  canonical adhesome table; the 01:53 run had 6/51 (3/47); the primary row is unchanged.) The two strata are
  differently ascertained and are read separately (no pooled odds ratio or heterogeneity test is reported); the
  primary comparison is the Pfam-GA stratum.
* Labelled descriptive row, not read inferentially: excluding the OAF only, i.e. keeping the oncA-like FnIII genes,
  10/236 (4.2 %), OR 2.70 (1.24–5.23) (11/244, OR 2.88). The oncA-like group is lineage-defined in the same way as
  the OAF, so this row is circular and says nothing about adhesion genes. Strict adhesome 1/108, OR 0.57 (0.01–3.33).
* Check against the referee's like-for-like recomputation (permissive adhesome genes that have any Pfam-GA
  domain, a broader test set than ours): with the round-0 membership the referee used, reproduced exactly, 11/272
  (OR 2.56) excluding the OAF and 4/258 (OR 0.96) excluding the OAF and oncA-like genes
  (`adhesion_enrichment_prespecified.membership_round0.run.json`); with round 1, 10/264 (OR 2.39) and 2/251 (OR 0.49).
  Our primary test set is narrower because it requires the Pfam-GA domain to be one of an adhesion family.
* Deleted: the test including the lineage-defined antigen family (circular), the "vs all other genes" rows
  (wrong background), and the uncorrected post-hoc subsets as results. The withdrawn table
  (`adhesion_enrichment_tests.tsv`, 12 like-for-like rows marked `superseded`) is moved to `superseded/` (round 2); the
  old path is a symlink kept only for `workflow/11_integration` (consistency check C21) until it reads the new path.

**(a) Parasite-specific adhesion-type genes** — supplementary sensitivity; depends on database size; not for the
main text (classes 1 and 2 require "no host hit at E ≤ 1e-5"; S3-10). (This module's rule applied to the canonical adhesome:
`results/integrated/parasite_specific_adhesion_canonical.tsv`; `candidates_parasite_specific_adhesion.tsv` here is the
round-0 interim list). Three descriptive classes (column `tier` of the table), not a ranking of candidates:
* **class 1, 47 genes:** lineage-specific by both orthogroup and DIAMOND, with no host hit at E ≤ 1e-5.
  - 33 are OAF unit-bearing genes (none of them OAF + oncA mixed), among them TSOL18, TSOL16A, Tso31, the
    TSO45-like TsM_000794200 (probable pseudogene) and TsM_001089600, and TsM_001089500 (TSO45-4-type two-FnIII
    product, contig-edge model); 8 are oncA-like only.
  - 6 are not family members: five FnIII genes (TsM_000348000, TsM_000593100, TsM_000869800, TsM_001038000;
    TsM_001007500 in a *Taenia* orthogroup) and TsM_000925100, a 1,168-aa collagen-domain protein (*T. solium*-only
    orthogroup).
* **class 2, 10 genes:** lineage-specific orthogroup and no host hit, but with flatworm homologues.
* **class 3, 22 genes:** lineage-specific orthogroup with remote host similarity.

**(b) Host-like adhesion-type genes** — supplementary; the shared-peptide flag is not for the main text (S3-10).
(`candidates_host_like_adhesion.tsv`, 32 genes of the round-0 interim set; in
the canonical adhesome 39 genes exceed the shuffled-null shared-peptide maxima):
* None is high-identity full-length; every one is flagged only by the shared-peptide heuristic.
* Collagens (COL4A5/COL4A2-, COL1/3/5-like): the shared stretches are largely Gly-X-Y repeats.
* Talin TsM_000902500: 30 % identity over 87 %, 19-aa identical stretch.
* Vinculin TsM_000053000: 33 % over 98 %.
* PTPRD/PTPRF-like FnIII receptor TsM_000126800: 34 % over 99 %, 24-aa identical stretch.
* Others: FAT- and protocadherin-like cadherins, titin-like Ig proteins and peroxidasin.

These are the proteins in which to check the mimicry and cross-reactivity question.

**(c) Lineage-specific expansions in adhesion families** (`candidates_adhesion_expansions.tsv`):
* **OG0000011**, the oncosphere-antigen-like FnIII group, which is present only in cestodes:

| species | *T. solium* | *T. saginata* | *T. asiatica* | *T. multiceps* | *H. taeniaeformis* | *E. granulosus* | *E. multilocularis* | *H. microstoma* | *M. corti* |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| copies | 31 | 63 | 57 | 67 | 29 | 14 | 3 | 2 | 13 |

* The taeniid antigen orthogroups OG0000177 and OG0000282.
* Orthogroups nominated by CAFE on the *T. solium* branch (nomination only, see §6):
  - Ig-superfamily (OG0000196, JAM/CD4-like): tandem, full-length copies.
  - Titin-like (OG0000351) and LDLa/perlecan-like (OG0000197): many short models; review
    for artefacts before using them.

## 5. Oncosphere antigens: a worked check (the deep dive is done separately)

**OrthoFinder scatters the family.** The 57 *T. solium* family genes (module 10, round 1: 42 OAF unit-bearing +
18 oncA-like unit-bearing genes; the 3 mixed OAF + oncA genes are in both and counted once) are spread over 12 root
orthogroups (`results/integrated/oaf_orthogroup_composition.tsv`):

| antigen | WBPS gene | orthogroup | class | copies tsag/tasi/tmul/htae/emul/egra/hmic/mcor | host class |
|---|---|---|---|---|---|
| TSOL18 | TsM_000390400 | OG0004675 | taeniid-specific | 1/2/5/4/0/3/0/0 | none |
| TSOL16 | TsM_000130200 | OG0000673 | taeniid-specific | 4/4/16/0/1/8/0/0 | none |
| TSO45 family | TsM_000794200, TsM_001089500, TsM_001089600 | OG0000177 | taeniid-specific | 17/17/12/6/3/4/0/0 | none |
| Tso31 | TsM_000203200 | OG0000177 | taeniid-specific | (as TSO45) | none |

The other members sit in:
* OG0000282 and OG0000346: EG95/EM95-like, taeniid-specific;
* five *Taenia*-only orthogroups and one *T. solium*-only orthogroup;
* OG0000011: the broad, cestode-specific oncosphere-antigen-A/B-like FnIII orthogroup
  (28 of the 57 *T. solium* family genes: 10 OAF only, 3 mixed, 15 oncA-like only).

**Profile search of round 0** (`antigen_search_species_counts.tsv`, `antigen_family_check.tsv`; replaced as the
membership rule by module 10's unit-level rule in round 1):
* **Membership rule:** the best domain score must exceed the highest score reached by any host
  or non-cestode flatworm protein, plus 5 bits.
* **Outgroup ceiling:** 29.7 bits for phmmer and 22.8 bits for the family HMM. The proteins
  reaching it are generic FnIII receptors (PTPRH, FN1, DCC, ROBO2).
* **Antigen scores:** *T. solium* antigens reach up to 522 bits (phmmer) and 157 bits (HMM).
* **Members per species, current (module 10 round-1 unit rule; each gene counted once; the two unit-bearing
  columns overlap by the mixed OAF + oncA genes and are never added; `results/antigen_family/family_counts_by_species_r1.tsv`):**

| species | OAF unit-bearing | oncA-like unit-bearing | union |
|---|---:|---:|---:|
| *T. solium* | 42 | 18 | 57 |
| *T. saginata* | 59 | 70 | 123 |
| *T. asiatica* | 71 | 47 | 112 |
| *T. multiceps* | 86 | 89 | 170 |
| *H. taeniaeformis* | 36 | 19 | 55 |
| *E. granulosus* | 23 | 13 | 36 |
| *E. multilocularis* | 16 | 2 | 17 |
| *M. corti* | 0 | 5 | 5 |
| *H. microstoma*, *S. mansoni*, free-living flatworms, human, pig | **0** | **0** | **0** |

* **jackhmmer** drifts into generic FnIII proteins by iterations 2–3 (more than 120 human and pig
  hits), so it cannot delimit the family. It is reported but not used.

**What the data support.**
* The canonical vaccine-antigen subfamilies (TSOL18, TSOL16, TSO45/Tso31, EG95-like) sit in orthogroups of
  phyletic class taeniid-specific — **not detected outside Taeniidae** (module 10's detection limit: about 5 %
  predicted recall for an orthologue at the Taeniidae–Hymenolepididae distance) — and have **no human or pig hit at
  E ≤ 1e-5 at sequence level**. Their only host similarity is generic FnIII-fold similarity below the outgroup ceiling.
* The oncA-like FnIII group and the mixed orthogroup OG0000011 reach *Mesocestoides* (5 *M. corti* oncA-like genes),
  so that group is cestode-level; the OAF itself was not detected outside Taeniidae.
* The family is strongly multi-copy in *Taenia*.

## 6. Expansions (`expansions.tsv`)

**Scope (revision round 1, R3-38).** CAFE5 is used only to **nominate** orthogroups for the manual artefact
checks below; no CAFE-based expansion call is reported as a result. What was run: one global λ and one global
error model for all families and species, a mean-path-length ultrametric tree with an ad hoc relative time
scale (not OrthoFinder's `make_ultrametric`), a single run without a fixed seed, *M. lignano* and hosts
excluded; family p-values are **uncorrected** over the 5,894 tested families (1,407 at p < 0.05, where ≈ 295
are expected at that threshold even if no family changed size). Lineage-specific families — including the
oncosphere-antigen family and the oncA-like group — are absent at the root and were **not tested**; there is no
model-based expansion call for them (they are described by counts and Dollo parsimony in
`results/adhesome/comparative_effects.tsv`). CAFE was not re-run.

**Nomination rule.** All of the following must hold:
* CAFE5 family p < 0.05 (uncorrected);
* a gain of ≥ 3 copies with uncorrected CAFE branch p < 0.05 on the *T. solium* branch (`Tsolium`), or on the
  Taeniidae→*T. solium* path (`taeniid_lineage`);
* for `taeniid_lineage`, a taeniid mean copy number ≥ 2× the mean of *H. microstoma*, *M. corti*,
  *S. mansoni* and *S. mediterranea*.

Orthogroups that are lineage-specific (so CAFE cannot test them) and have ≥ 4 *T. solium* copies
are flagged `lineage_specific_multicopy`. CAFE itself calls +1/+2 changes significant on short
branches; the tree-figure counts include those.

**Artefact check:**
* protein lengths compared with the other flatworm members;
* genomic adjacency from the GFF3;
* whether adjacent members align to complementary, non-overlapping parts of a reference
  orthologue, which is the split-gene signature.

| flag | orthogroups | split-gene artefact | mostly short | partly fragmented | tandem full-length | dispersed full-length |
|---|---:|---:|---:|---:|---:|---:|
| Tsolium (4 also taeniid_lineage) | 59 | 30 | 11 | 5 | 11 | 2 |
| taeniid_lineage only | 32 | 6 | 4 | 5 | 10 | 7 |
| lineage-specific multicopy (top 40 checked) | 64 | 1 | 7 | 5 | 18 | 9 |

**Rejected:** more than half of the *T. solium*-branch calls are split gene models. Examples:
actin OG0000030, afadin OG0000226, neuron navigator OG0000278, GRIN-like OG0000345,
nardilysin OG0000449, tensin OG0000182.

***T. solium*-branch candidates nominated by CAFE and then verified by the copy / length / adjacency checks**
(full-length copies, tandem or dispersed; this is a description of checked gene models, not a statistical
call):

| family | orthogroup | *T. solium* copies | note |
|---|---|---:|---|
| dynein light chain DYNLL | OG0000064 | 17 | other *Taenia* 8–14 |
| SIAH E3 ligases | OG0000224 | 16 | also taeniid-lineage: other *Taenia* 7–10, else 1 |
| LicD / FKRP-like | OG0000056 | 14 | |
| JAM/CD4-like Ig | OG0000196 | 9 | |
| PP1 catalytic subunit | OG0000391 | 8 | |
| GATA | OG0000208 | 6 | |
| C1GALT1 | OG0000242 | 6 | |
| DYNC1LI | OG0000600 | 6 | |

**Taeniid-lineage candidates nominated by CAFE and passing the same checks** (not a statistical call): C2H2 zinc fingers, SKP1, cyclin B, H2A/H2B histones,
CNOT2, Src-family kinases, MARCH E3 ligases, carbonyl reductases and WASP.

## 6b. Round-1 genome-wide controls: large-family share (R1-10) and family-agnostic screen (R1-06)

Scripts `20`–`24` (`workflow/09_orthology/README.md`, section "Round-1 genome-wide screens"). Family membership is an input (frozen round-1 tables; round 0 as sensitivity).

**Sources.**
* Methods and commands: `workflow/09_orthology/README.md, section "Round-1 genome-wide screens"`.
* Membership: the frozen round-1 tables (`data/orthology/membership_inputs/r1_20261212T0026/`). In *Taeniidae*
  these give 333 OAF genes and 258 oncA-like genes.
  - The 24 `OAF_oncA_mixed` genes are counted in BOTH groups (multi-label).
  - Round 0 is a sensitivity analysis (§3).
* Host-interface panel: agent A's `panel_membership_all_species.tsv`, 15 families.

**Caveats for every number.**
* These are assembled, annotated gene models in 14 gene sets: collapsed arrays, split models and haplotigs all act
  on the counts, and there is no read-depth correction.
* "Restricted" is defined by the 14-species sampling.
* Orthogroup inference splits and merges families.

### 1. Large-family share control (R1-10)

**Reviewer's check reproduced exactly** (`large_family_share.run.json`). There are 86 root OGs with ≥ 56 copies
summed over the 7 taeniids.
* Median *T. solium* share: 0.130.
* *T. saginata* / *T. asiatica* / *T. multiceps*: 0.205 / 0.193 / 0.219.
* *H. taeniaeformis* 0.046; *E. multilocularis* 0.066; *E. granulosus* 0.055.

**Taeniidae level** (N7 hierarchical orthogroups, TE-derived HOGs excluded, pooled shares;
`large_family_share_by_bin.tsv`). The columns are Tso/Tsa/Tas/Tmu/Hta/Emu/Egr.

| taeniid copies per N7 HOG | n HOGs | Tso | Tsa | Tas | Tmu | Hta | Emu | Egr |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 in each species | 2,545 | .143 | .143 | .143 | .143 | .143 | .143 | .143 |
| 2–6 | 6,420 | .144 | .169 | .172 | .094 | .122 | .156 | .142 |
| 7–13 | 2,424 | .163 | .134 | .144 | .131 | .171 | .130 | .126 |
| 14–27 | 285 | .134 | .193 | .191 | .233 | .089 | .090 | .069 |
| 28–55 | 95 | .108 | .202 | .202 | .332 | .044 | .047 | .065 |
| ≥ 56 | 47 | .076 | .272 | .255 | .323 | .018 | .024 | .032 |

The shift towards *T. saginata*, *T. asiatica* and *T. multiceps*, and away from *T. solium*, *Hydatigera* and
*Echinococcus*, grows with family size. This profile of large families is present with and without TE-derived HOGs,
and at root-OG level; it is a property of these assembled gene sets, not of any one family.

**Focal families versus the 50 size-matched N7 HOGs** (`large_family_share_focal_families.tsv`, reference
`N7_excl_TE_excl_focal`). Each cell gives observed copies, observed share as a ratio to the matched pooled share,
and P = percentile of the observed share among the matched HOGs.

| family | Tso | Tsa | Tas | Tmu | Hta | Emu | Egr |
|---|---|---|---|---|---|---|---|
| OAF (333) | 42, 1.60×, P74 | 59, 0.66×, P18 | 71, 0.85×, P34 | 86, 0.78×, P38 | 36, 6.1×, P98 | 16, 2.7×, P92 | 23, 1.9×, P90 |
| oncA-like (258) | 18, 0.89×, P54 | 70, 1.01×, P52 | 47, 0.73×, P22 | 89, 1.04×, P56 | 19, 4.2×, P96 | 2, 0.43×, P44 | 13, 1.4×, P86 |
| gp50 (279) | 25, 1.14×, P60 | 83, 1.11×, P60 | 75, 1.07×, P55 | 56, 0.61×, P28 | 9, 1.8×, P80 | 24, 4.8×, P96 | 7, 0.70×, P82 |
| taeniidae_antigen_8kDa (113) | 11, 1.24×, P64 | 28, 0.93×, P44 | 14, 0.49×, P12 | 37, 0.99×, P56 | 4, 2.0×, P80 | 10, 5.0×, P96 | 9, 2.2×, P94 |
| tetraspanin (229) | 38, 2.1×, P88 | 31, 0.51×, P16 | 31, 0.54×, P12 | 29, 0.38×, P14 | 24, 5.9×, P98 | 41, 10×, P98 | 35, 4.2×, P94 |
| kunitz (147) | 26, 2.3×, P90 | 22, 0.56×, P16 | 20, 0.54×, P12 | 22, 0.45×, P18 | 20, 7.7×, P100 | 22, 8.4×, P98 | 15, 2.8×, P94 |

The other 9 panel families are small (≤ 1–22 genes per species) and are in the table. Against **root-OG**
references (sensitivity; all values in `r2_large_family_share_oaf_table.tsv`):
* OAF: *T. solium* 1.12× (P44); other *Taenia* 0.77–1.00×; *H. taeniaeformis* 1.87× (P78); *E. multilocularis*
  0.71× (P40); *E. granulosus* 1.19× (P66).
* oncA-like: *T. solium* 0.62× (P28); *E. multilocularis* 0.11× (P2).

**Answer to R1-10 (corrected in round 2, S1-15).** Tables: `r2_large_family_share_oaf_table.tsv` (OAF and oncA-like
group; 7 species × 3 references: observed and expected copies, ratio to the matched pooled and to the matched median
share, percentile; script `workflow/09_orthology/25_r2_large_family_share_statement.py`) and
`r2_large_family_share_statement_check.tsv` (which part of the sentence holds under which reference). The matched sets
are the 50 orthogroups nearest in size; all of them are smaller than the 333-gene OAF (N7: 50–185 copies; root: 72–272).
* The lower OAF count of *T. solium* follows its genome-wide deficit in large families: against the primary reference
  (size-matched N7 HOGs, TE-derived and family HOGs removed) the *T. solium* OAF holds 1.6 times its expected share
  (P74). It holds at least its expected share under every reference (1.48× against all N7 HOGs, 1.12× against root OGs).
* In *Echinococcus* and *Hydatigera* the OAF is larger than size-matched families predict against the two N7
  references (primary: *H. taeniaeformis* 6.1×, P98; *E. multilocularis* 2.7×, P92; *E. granulosus* 1.9×, P90; all N7
  HOGs: 1.7–6.1×). **This does not survive the root-OG reference:** *E. multilocularis* 0.71× (P40), *E. granulosus*
  1.19× (P66), *H. taeniaeformis* 1.87× (P78). A sentence using it must name the N7 reference and state this.
* The other *Taenia* are at or below their expected share under every reference (0.66–0.86× N7; 0.77–1.00× root).
* The oncA-like group follows no common pattern across references (e.g. *E. multilocularis* 0.43× / 0.27× / 0.11×).
* Panel families: per-family values in the table; no general rule across them is claimed.
* Withdrawn in round 2: "species differences in family size are genome-wide", "follow the genome-wide profile of
  large families" and "the *Taenia* > *Echinococcus* difference cannot be told apart from the genome-wide profile". The
  control explains the *T. solium* deficit; it does not explain the *Echinococcus* and *Hydatigera* counts.
* Every value here is on assembled, annotated gene models (the *T. solium* read analysis of module 12 finds the
  assembled family count too low). No statement of relative family size between species is made from them.
* Wording for the paper: "The lower OAF count of *T. solium* follows its genome-wide deficit in large families
  (1.6 times its expected share against size-matched Taeniidae-level orthogroups); in *Echinococcus* and *Hydatigera*
  the family is larger than size-matched Taeniidae-level orthogroups predict (1.9–6.1 times), but not against
  root-level orthogroups (*E. multilocularis* 0.71 times). All values are from assembled gene models."

Figure: `figures/fig_large_family_share.{png,pdf,data.tsv}`.

### 2. Family-agnostic screen (R1-06)

**Units.**
* 14,651 root OGs with a taeniid member; 12,264 N7 HOGs.
* Superfamilies: `SF_strict` (12,437) is the operative L2 unit. The primary merge rule (`SF_primary`, the first of three rules written into the script) failed its
  giant-component guard (one component of 2,086 OGs).
* Counts per class (all / secretory-majority / clean):

| class | root OG | N7 HOG | SF_strict |
|---|---|---|---|
| (i) Taeniidae-restricted multi-copy | 331 / 20 / 300 | 338 / 22 / 308 | 351 / 18 / 308 |
| (ii) *Taenia*-restricted multi-copy | 248 / 7 / 228 | 248 / 7 / 228 | 275 / 6 / 242 |
| (ii) *T. solium*-restricted multi-copy | 9 / 1 / 4 | 9 / 1 / 4 | 9 / 1 / 4 |
| (iii) expanded in *Taenia*, raw / normalised | 101 / 93 | – | 83 / 76 |
| (iii) expanded in Taeniidae, raw / normalised | 27 / 32 | – | 22 / 25 |

**Where the focal families rank.** Source: `taeniid_expansion_screen_focal_summary.tsv`. Ranks are by total taeniid
copies, under the three TE/artefact filters side by side:
* clean = not Pfam-TE and not artefact-flagged;
* clean_strict = clean and also not `te_suspect_no_domain`.

| family → unit holding most members (members in unit / family) | class | all | clean | clean_strict | secretory majority | secretory + clean |
|---|---|---|---|---|---|---|
| OAF → SF:OG0000177 (TSO45/Tso31 + EG95-like; 186 / 333) | (i) | **1/351** | **1/308** | excluded (te_suspect) | **1/18** | **1/15** |
| OAF → root OG0000177 (TSO45/Tso31; 66) | (i) | 9/331 (1/331 by *T. solium* copies) | 9/300 | **1/286** | 2/20 | 2/17 |
| OAF → root OG0000011 (holds the most OAF genes under r1: 76 OAF + 183 oncA-like; mixed) | (iii) expanded in *Taenia* | 3/101 | 2/74 | 2/71 | not secretory (0.32) | – |
| oncA-like → OG0000011 = SF:OG0000011 (183 / 263 incl. 5 *M. corti*) | (iii) expanded in *Taenia* | 3/101 (SF 6/83) | 2/74 | 2/71 | not secretory | – |
| taeniidae_antigen_8kDa → OG0000031 (114 / 121, all species) | (iii) raw only | 10/101 | excluded (artefact: median 85 aa) | excluded | **1/2** | – |
| kunitz → OG0000107 (85 / 274, all species) | (iii) raw | 24/101 | excluded (artefact: median 88 aa) | excluded | 2/2 | – |
| gp50 → OG0000008 (297 / 320, all species) | none | – | – | – | – | – |
| tetraspanin, papain_c1, trypsin_s1, innexin, annexin, cd36, enolase, fasciclin, glypican, syndecan, neurexin_iv_caspr, protein_14_3_3 | none | – | – | – | – | – |

**Why families fall in no class.** These are gene-set level calls, `why_raw` / `why_norm` in the table.
* **GP50 (PF18997):** 25/83/75/56/9/24/7 in the taeniids, 41 in *H. microstoma*, none outside cestodes.
  - It is cestode-restricted, not Taeniidae-restricted.
  - It is not "expanded in *Taenia*". Raw: the minimum *Taenia* count of 25 is not above the *H. microstoma*
    count of 41. Share-normalised: the *Taenia* minimum of 27.5 is not above the normalised *H. microstoma* count
    of 79.6, and the fold is 1.98 < 2.
* **8-kDa antigen (PF05596):** passes "expanded in *Taenia*" on raw counts. Its *Taenia* minimum of 11 is above
  the *H. microstoma* count of 7, and the fold is 9.2. It fails after share normalisation: the *Taenia* minimum
  of 9.2 is not above the normalised *H. microstoma* count of 13.6.
* **The other 12 panel families** are present in free-living flatworms and/or the hosts. In each, the minimum
  *Taenia* count is not above the reference flatworm maximum, and the fold is 0.3–1.3.
* **oncA-like:** passes "expanded in *Taenia*" both raw (fold 32) and normalised (fold 30). It is not
  Taeniidae-restricted (5 *M. corti* genes).

**The three filters, and what the TE-suspect heuristic can and cannot do.**
* `te_suspect_no_domain` flags units where at least 80 % of members have no Pfam-GA domain and there are at least
  56 taeniid copies. It flags the OAF superfamily (89 % of its members lack a Pfam-GA fn3 hit) and OG0000088.
* **It cannot distinguish divergent, Pfam-invisible secreted families from unannotated repeats.** Ranks are
  therefore given under all three filters.
* The RepeatMasker track (WBPS19 GFF3, source `repeatmasker`, *T. solium* only) is not a clean substitute:
  - 49,923 of its 54,959 features carry no repeat class;
  - all 8 *T. solium* members of the TSO45/Tso31 OAF core OG0000177 are 81–100 % masked, and only by such
    unclassified features. The library evidently masks multi-copy gene families.
* Only overlap with **classified** TE repeats (LTR/LINE/SINE/DNA/RC) is usable as TE evidence. It is ≥ 50 % for
  190 genes, 83 of which carry Pfam TE domains. The fraction of *T. solium* members with at least 50 % classified-TE overlap is 0 for every OAF and every secretory restricted unit
  (`taeniid_restricted_secretory_families.tsv`, `R1_TE`).

### 3. How credible are the other Taeniidae-restricted secretory families?

Source: `taeniid_restricted_secretory_families.tsv`, one row per unit. The assessment rule is fixed in
`24_restricted_secretory_families.py`:
* E1: at least 3 taeniid sets carry the family;
* E2: at least 1 *T. solium* member is transcribed (any egg tier, or cyst median ≥ 1 TPM; the egg tiers use the interim
  TPM rule, withdrawn as egg evidence in round 1 — the three credible groups below pass E2 through cyst expression);
* E3: at least 50 % of the *T. solium* members are complete secreted models (Met + DeepSig SP);
* R1: classified TE;
* R2: artefact flag.

**Root level, class (i), secretory majority: 20 units.**
* 3 are OAF-holding: OG0000177, OG0000346, OG0000673. The EG95-like OG0000282 has an SP fraction of 0.44 and is
  not secretory-majority.
* The other **17 units** break down as follows:
  - **11 have no *T. solium* member.** Their models and expression cannot be assessed here. They are small (4–10
    copies), and 9 of them sit in only 2–3 gene sets.
  - **3 are "credible secreted family"** (E1+E2+E3, no artefact):
    * **OG0000088** (3/41/28/12/9/1/3; no Pfam; median 115 aa). Two of its 3 *T. solium* genes have high egg
      salmon TPM (TsM_001173000 1,712/1,315, TsM_000300400 1,198/0), which is not evidence of egg expression (both are
      single-exon models, not assessable by splicing on the calibrated scale). All 3 are expressed in cysts, which is
      what E2 rests on. The family is dominated by *T. saginata*/*T. asiatica* copies and is TE-suspect by the Pfam
      heuristic; its *T. solium* genes are masked by unclassified repeats only.
    * **OG0002748** (3/6/6/4/1/0/0; 191 aa; 4 Cys). Strongly cyst-expressed: TsM_000432000 reaches up to
      6,700 TPM. Not egg-specific.
    * **OG0007978** (3/2/3/0/0/0/0; *Taenia*-only; GPI-anchored; 133–144 aa). Very high cyst expression, up to
      20,714 TPM (TsM_000988900). Not egg-specific.
  - **3 are "cannot tell":**
    * OG0000804 (5 *T. solium* genes, only 1 with an SP; TsM_001170900 has 1,445/948 egg TPM (egg-specific only
      under the withdrawn interim TPM rule; single-exon, not assessable by splicing), but it is a 79-aa model without
      an SP);
    * OG0007231 (1 *T. solium* gene, not transcribed);
    * OG0004871 (artefact-flagged but transcribed).
* **Supported by more than gene models:**
  - 5 of the 17 have at least 1 transcribed *T. solium* member: OG0000088, OG0002748, OG0007978, OG0000804,
    OG0004871;
  - 12 of the 17 are conserved in at least 3 taeniid sets;
  - only 3 have complete SP models in *T. solium* AND expression AND conservation.
* At **SF_strict** the picture is the same: 18 units; 4 credible, including the OAF superfamily SF:OG0000177
  itself; 10 with no *T. solium* member.

**Consequence for the wording.** "The OAF is the largest of about 20 Taeniidae-restricted, multi-copy,
predicted-secreted families" (round-1 wording, withdrawn: "Taeniidae-restricted" may not be said of the family -
it was not detected outside Taeniidae, which is not absence; module 10 §5) counted screen units correctly. It overstates the evidence behind the
others: only 3 of the 17 non-OAF units are supported beyond gene models in *T. solium*, and 2 of these are
cyst-expressed, not egg-expressed. A safer sentence:

"A family-agnostic screen found 20 multi-copy orthogroups with mostly predicted-secreted members and no member
detected outside Taeniidae (phyletic class of the screen; not detected is not absent); the OAF orthogroups are the
largest of these (and the OAF superfamily ranks first among 351 such multi-copy superfamilies), and only three
non-OAF groups (OG0000088, OG0002748, OG0007978) are supported by complete, transcribed *T. solium* models."

**Class (iii) secretory and named families.** All are "cannot tell" by the rule:
* **8-kDa antigen OG0000031:** 10 of 11 *T. solium* members are strongly cyst-expressed (up to 32,060 TPM).
  The family is artefact-flagged only because the proteins are genuinely about 70–90 aa.
* **Kunitz OG0000107:** 12 of 14 transcribed; host similarity moderate. Also artefact-flagged for length.
* **OG0001956** (SF_strict; 1 member with DUF5727): 6 *T. solium* genes; incomplete SP models.
* **oncA-like OG0000011:** 9 of 31 *T. solium* members transcribed, 4 with spliced support; only 32 % carry an
  SP, partly from N-terminally incomplete 2013 models.
* The "< 100 aa" artefact rule penalises genuinely small secreted families. These units should be read as
  credible but short.

**Top-30 lists** for every level × class × filter × key are in `taeniid_expansion_screen_top.tsv`. All ranks are
in `taeniid_expansion_screen_ranks_long.tsv`.

Figure: `figures/fig_expansion_screen.{png,pdf,data.tsv}`.

### 4. Round 1 versus round 0 membership

Tables: `*.membership_round0.tsv` and `*.membership_round0.run.json`.

| | round 0 | round 1 (primary) |
|---|---|---|
| OAF genes per taeniid set (Tso/Tsa/Tas/Tmu/Hta/Emu/Egr) | 34/45/51/67/28/15/23 (263) | 42/59/71/86/36/16/23 (333) |
| oncA-like | 18/49/40/64/19/2/13 (+3 *M. corti*) | 18/70/47/89/19/2/13 (+5 *M. corti*); 24 genes in both tables |
| OAF, ratio of observed to expected share, *T. solium* (N7) | 1.64×, P74 | 1.60×, P74 |
| OAF, *Taenia* others (N7) | 0.64–0.77× | 0.66–0.85× |
| OAF, *Hydatigera* / *Echinococcus* (N7) | 6.0× / 3.2×, 2.4× | 6.1× / 2.7×, 1.9× |
| OAF superfamily SF:OG0000177 | 180 OAF; 1/351, secretory 1/18 | 186 OAF; 1/351, secretory 1/18 |
| root OG0000177 | 9/331; secretory 2/20 | same |
| OAF genes in the oncA-like OG0000011 | 19 | 76 (mixed and reassigned genes) |
| oncA-like OG0000011, expanded in *Taenia* | 3/101 | 3/101 |

The conclusions do not change. The only structural difference: under r1 the mixed OG0000011 holds the most OAF
genes of any root OG (76). OAF membership is therefore no longer confined to Taeniidae-restricted orthogroups.


## 7. What can and cannot be claimed

* **Can be claimed:**
  - No adhesion-domain gene has high identity to a host protein over its full length (0 of 356; identity ≥ 60 % and
    query and subject coverage ≥ 70 % of the best human or pig hit; §3).
  - The validated oncosphere vaccine antigens belong to multi-copy FnIII subfamilies that were not detected
    outside Taeniidae (with module 10's detection limit).
* **Supplementary sensitivity only (depends on database size; not for the main text; S3-10):** every count or
  fraction of genes without a host hit at E ≤ 1e-5 (genome 4,998 / 12,356; adhesome 111 / 356; OAF unit-bearing genes
  33 / 42), the host-similarity classes, the parasite-specific classes (a) and the shared-peptide flag.
* **Cannot be claimed:**
  - That adhesion genes in general are in excess among lineage-specific genes: in the one comparison defined in
    response to review (Pfam-GA genes on both sides, OAF and oncA-like genes removed) the odds ratio is 0.55
    (95 % CI 0.07–2.06) with the round-1 membership and 1.08 (0.29–2.88) with round 0 — no excess. The row that keeps
    the oncA-like genes is descriptive and is not read inferentially.
  - Any CAFE-based expansion: CAFE only nominated orthogroups for manual checking.
  - Mimicry or cross-reactivity from the shared-peptide heuristic alone.
  - That *T. solium* orphans are real genes without further evidence: 71 % are under 100 aa.
* **Copy numbers in other *Taenia* may be inflated.** The *T. multiceps* and *T. saginata*
  annotations probably have fragmented gene models. Cross-species copy differences inherit
  this, and the artefact check was only done for *T. solium*.
* **Absence calls depend on annotation completeness**, hence the support flags and the
  orthogroup-independent DIAMOND class.
* **Host proteomes** are the UniProt reference proteomes (2026_04), one protein per gene, so
  isoform-specific similarity is not captured.
