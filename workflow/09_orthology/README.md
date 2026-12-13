# workflow/09_orthology — orthology and host-similarity layer

For every *T. solium* gene (WBPS19 `TsM_*`, the `tsol_wbps` gene set): which orthogroup it is in,
how far back it can be traced (phyletic class), whether it is expanded, and how similar it is to
human / pig proteins. Results: `results/orthology/` (see `results/orthology/SUMMARY.md`).
Large intermediates: `data/orthology/` (git-ignored).

## Re-run

```bash
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate adhesome          # OrthoFinder 3.2 only works with the env ACTIVATED
bash workflow/09_orthology/run_all.sh
```

`run_all.sh` lists every step. Extra tool outside `adhesome`: CAFE 5.1.0 in its own env
`adhesome-ortho`, spec `environment.adhesome-ortho.yml`. Create it with
`conda env create -n adhesome-ortho -f workflow/09_orthology/environment.adhesome-ortho.yml`.
All heavy steps run under `nice -n 10` with at most 8 threads. The machine was shared and heavily
loaded during the run, with a load average of 50–70 on 24 cores.

| step | script | what | wall time (this run) |
|---|---|---|---|
| 1 | `01_prepare_inputs.py` | 14 proteomes → `data/orthology/of_input/<tag>.fa`, headers `<tag>\|<gene_id>` (newick-unsafe characters → `_`, e.g. `HGNC:100` → `HGNC_100`); `data/orthology/id_map.tsv` (+ UniProt gene symbol / name for hsap, sscr) | s |
| 2 | `02_host_diamond.sh` | DIAMOND 2.2.9 `--ultra-sensitive -e 1e-3`: tsol→hsap, tsol→sscr (`-k 50`, gapped alignments kept), hsap→tsol, sscr→tsol (`-k 5`, for RBH) | 4 × ~15 s (8 threads) |
| 3 | `03_host_kmers.py [--shuffle]` | shared 8/9-mers, longest exact shared peptide (exact two-pointer substring search); `--shuffle` = composition-preserving shuffled null | 7 min each (1 thread) |
| 4 | `05_host_besthits.py` | best hit per host, identity, query/subject coverage, bit score, E, RBH, longest identical / ≤1-mismatch aligned window | 9 s |
| 5 | `04_run_orthofinder.sh` (+ `04b_resume_searches.sh`) | OrthoFinder 3.2 on 14 proteomes (see below) | search 30 min + 44 min; algorithm 25 min; re-rooting 1 min (7 threads) |
| 6 | `06_antigen_profile_search.sh` | phmmer, jackhmmer (3 iter.), family-HMM hmmsearch of the 30 FnIII oncosphere-antigen controls vs the 14 proteomes + tsol_gb | 1.4 min (1 thread) |
| 7 | `07_orthogroup_tables.py` | OrthoFinder QC, species-tree check, root-HOG copy-number table, phyletic classes | 30 s |
| 8 | `07b_blast_presence.py` | presence of each *T. solium* gene in every species from OrthoFinder's own DIAMOND hits (E ≤ 1e-5), giving an orthogroup-independent phyletic class | 2 s |
| 9 | `08_host_similarity.py` | host-similarity classes, null-calibrated peptide flag | 10 s |
| 10 | `09_expansions_and_gene_table.py` | CAFE5 (nomination of orthogroups for manual checks only — see "CAFE5: scope"), expansion flags, artefact checks, host orthologues, final per-gene table | CAFE ~4 min (8 threads); rest < 1 min |
| 11 | `10_family_and_antigen.py [--adhesome]` | adhesion-family view, candidate lists, antigen check; `superseded/adhesion_enrichment_tests.tsv` is the withdrawn descriptive table (moved in round 2, S3-17; symlink at the old path for module 11 only) | 10 s |
| 11a | `13_enrichment_prespecified.py` | the ONE lineage-specificity comparison defined in response to review (R3-15; S3-17) → `adhesion_enrichment_review_comparison.tsv` (+ compatibility copy `adhesion_enrichment_prespecified.tsv` read by module 11) | 2 s (1 thread) |
| 12 | `11_figures.py`, `12_manifest.py` | figures (PNG+PDF+data), `manifests/orthology_{outputs,versions}.tsv` | 30 s |

## Exact OrthoFinder commands that produced the results

```bash
# (a) full run. It was stopped after 30 min by the job runner's wall-clock limit, with 49/196 searches complete
orthofinder -f data/orthology/of_input -S diamond_ultra_sens -M msa -t 7 -a 1 \
            -o data/orthology/orthofinder/run -n ultrasens
# (b) the 147 missing/truncated searches were re-run with OrthoFinder's own command lines
#     (blast_commands.txt), 7 in parallel. Each output was checked with gzip -t, then recorded
#     in checkpoint.txt as "Search completed" (OrthoFinder 3.2 -b only trusts recorded searches).
bash workflow/09_orthology/04b_resume_searches.sh
orthofinder -b data/orthology/orthofinder/run/Results_ultrasens/WorkingDirectory \
            -S diamond_ultra_sens -M msa -t 7 -a 1 -n ultrasens_b
# (c) re-rooting: same inferred topology, rooted on the hosts
orthofinder -fgt data/orthology/orthofinder/run/Results_ultrasens \
            -s workflow/09_orthology/species_tree_user_rooted.nwk -t 7 -a 1 -n hostroot
```

Settings and why:
* **14 proteomes.** `tsol_wbps` is the only *T. solium* set. `tsol_gb` is the same assembly
  re-annotated; including it would create artificial in-paralogues. It is mapped afterwards
  through `data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv` (column `tsol_gb_genes`).
* **`-S diamond_ultra_sens`.** The question spans flatworm↔vertebrate divergences (> 550 Myr)
  and short, divergent secreted proteins. `--ultra-sensitive` recovers more remote homology
  than OrthoFinder's default `--more-sensitive`. It was affordable: one tsol×human search took
  111 CPU-s, and the whole all-vs-all about 7 CPU-h.
* **`-M msa`** (FAMSA 2.4.1 + FastTree 2.2.0) is OrthoFinder 3.2's default and was affordable.
  The species tree comes from the concatenated alignment of 1,124 orthogroups that are
  single-copy in ≥ 64.3 % of species. This tree is the first-pass tree (OrthoFinder's choice).
* **Rooting.** STRIDE rooted the inferred tree between (*M. lignano* + hosts) and
  (*S. mediterranea* + Neodermata). This is long-branch attraction of the redundant, long
  Macrostomum branch to the vertebrates. The **unrooted topology agrees with every settled
  clade** (`results/orthology/species_tree_check.tsv`). Gene-tree reconciliation, orthologs and
  HOGs were recomputed (`-fgt -s`) on that same topology rooted on the hosts. The first-pass
  STRIDE tree is archived in `data/orthology/orthofinder/stride_rooted_first_pass/` and
  `results/orthology/species_tree_stride_rooted.nwk`.
* In OrthoFinder 3.2 the root-level hierarchical orthogroups are written as
  `Orthogroups/Orthogroups.tsv` (there is no `N0.tsv`). They are the unit called `hog_N0` / `og`.

## CAFE5: what was run, and its scope (R3-38, R1-07)

**Scope.** CAFE5 flags only **nominate** orthogroups for the manual artefact checks (copy length, genomic
adjacency, complementary coverage of a reference orthologue); **no CAFE-based expansion call is reported as a
result**. CAFE was not re-run in revision round 1. What was run (read from `run_cafe()` in
`09_expansions_and_gene_table.py`; its docstring now agrees with the code):
* CAFE 5.1.0, base birth–death model: **one global λ** for all families and branches (λ = 0.00408), Poisson
  root prior (`-p`), **one global error model** (`-e`, ε = 0.060, although metazoa_odb12 completeness ranges
  56–86 % between the species), `-c 8`; a **single run without a fixed seed** (CAFE's optimiser is
  stochastic; no replicate runs, no reported likelihood spread).
* Input: root-HOG copy numbers of the 11 flatworm gene sets without *M. lignano* and without the hosts (an
  exception to the round-1 species policy, which collapses *M. lignano* at 95 % — tolerated because CAFE now
  only nominates; in the 549 orthogroups single-copy in all 13 other species the raw *M. lignano* set has ≥ 3
  copies in 396, 2 in 109).
* Tree: the inferred OrthoFinder species tree pruned to these 11 and rooted on *S. mediterranea*, made
  ultrametric in the script by **mean-path-length** dating (node age = mean distance to its tips, root = 100
  relative units) — an ad hoc relative time scale, not a dated tree. OrthoFinder's `make_ultrametric` was **not**
  used (it only stretched terminal branches).
* Families tested: present in *S. mediterranea* or *S. mansoni* and in ≥ 1 cestode, < 100 copies everywhere
  (5,894 tested; 6 larger ones untested). **Family p-values are uncorrected** over the 5,894 families: 1,407
  have p < 0.05, where about 295 would be expected at that threshold if no family had changed size; branch
  p-values likewise.
* **Lineage-specific families are not tested and cannot be**: CAFE assumes presence at the root, so every
  cestode-or-younger orthogroup — including the oncosphere-antigen family and the oncA-like group — is outside
  the model. There is no model-based expansion call for the OAF; its pattern is described by counts and Dollo
  parsimony on the species tree (`workflow/08_adhesome/51_comparative_effects.py`).
Column documentation of `results/orthology/expansions.tsv` / `tsol_gene_orthology.tsv`: `expansion_flag`
(`Tsolium`, `taeniid_lineage`, `lineage_specific_multicopy`) = NOMINATION rule (docstring of
`09_expansions_and_gene_table.py`); `cafe_family_p`, `tsol_branch_p`, `taeniid_path_min_p_increase` =
uncorrected CAFE p-values, recorded for traceability only; `tsol_branch_change` = CAFE ancestral-state change
on the *T. solium* branch; `expansion_artefact_check` = result of the manual checks, which is what any
expansion statement rests on.

## Lineage-specificity: ONE comparison defined in response to review (R3-15, S3-17; `13_enrichment_prespecified.py`)

Defined after round 1, in response to review R3-15; a referee had already computed the same comparison, and nothing
under version control documents that it was fixed before any number was seen, so it is described only as "one
comparison defined in response to review" (round 2, S3-17). The block of 21 uncorrected Fisher tests in
`10_family_and_antigen.py` / module 11 is withdrawn; its circular test, which included the lineage-defined
oncosphere-antigen family, and its "vs all other genes" rows, whose background mixed Pfam-annotated and unannotated
genes, are deleted.
* **Universe**: *T. solium* genes with ≥ 1 Pfam-GA domain, minus the OAF members and the oncA-like genes
  (frozen membership, `--membership current|round0`; both groups are defined by lineage, so including them
  would be circular).
* **Test set**: adhesion-family genes defined by Pfam-GA evidence (a Pfam-GA domain of a non-legacy family of
  `config/adhesion_families.tsv` + the module-08 supplement). **Background**: all other genes of the universe.
* **Feature**: `phyletic_class_robust` cestode-specific or narrower (orthogroup and DIAMOND presence agree).
* **Statistic**: odds ratio (conditional MLE) with exact conditional 95 % CI, descriptive. No test and no p-value
  is computed or written (round 2: the Fisher p, the Holm adjustment and the Breslow–Day test were removed from the
  script and the table). Result: 2/223 vs 120/7,438, OR 0.55 (0.07–2.06) — no excess; with two events nothing more.
* Reported alongside (descriptive): the same comparison in the second ascertainment stratum (genes without any
  Pfam-GA domain; adhesion genes = permissive adhesome genes from the per-gene table), the Mantel–Haenszel common
  OR over the two strata (Robins–Breslow–Greenland CI; not a summary claim), and two labelled descriptive rows:
  (i) excluding the OAF only (oncA-like genes kept; 10/236, OR 2.70 — the oncA-like group is lineage-defined like the
  OAF, so this row is not read inferentially), (ii) the strict adhesome.
* Outputs: `adhesion_enrichment_review_comparison{,.membership_round0}.tsv` (+ `.run.json`); the same content under the
  old name `adhesion_enrichment_prespecified*.tsv` for `workflow/11_integration/05_orthology_recompute.py` (it calls
  the script with `--out-tag .integrated_canonical` and moves the old-name files; no neutral copy is written for that
  tag). Pre-round-2 versions: `results/orthology/superseded/r2_adhesion_enrichment_prespecified*`.
* Membership (an input): PRIMARY = the frozen membership (`config/frozen/`, read only through `workflow/lib/family_membership.py`; S3-04); the round-0 snapshot is run as the named baseline `--membership round0` with
  `--out-tag .membership_round0` (`run_all.sh` does both). Paths and md5 are in the `.run.json` files.
* Withdrawn file `results/orthology/superseded/adhesion_enrichment_tests.tsv` (moved in round 2; written there by
  `10_family_and_antigen.py`): the old path `results/orthology/adhesion_enrichment_tests.tsv` is a symlink kept only
  so that `workflow/11_integration` (intlib `m09_enrich_old`, consistency check C21) still runs; it holds the 12
  like-for-like (Pfam vs Pfam) rows, with a `status` column marking them as superseded.

## Tests
`python -m pytest -q workflow/09_orthology/tests/test_enrichment_prespecified.py` — Mantel–Haenszel on a
hand-computed 2×2×2 table (checked against statsmodels), single-stratum and identical-strata cases, the
like-for-like universe filter (the Holm test was removed with the p-values in round 2).

## Round-1 genome-wide screens (R1-10, R1-06; building block for R2-05): scripts 20–24

One command: `bash workflow/09_orthology/run_round1_screens.sh [--rebuild-links] [--force-bam]`.

Scripts 20–23 add genome-wide controls and family-agnostic views on top of the module-09 OrthoFinder run.
They read module-09 outputs and other modules' tables read-only. Shared rules live in `screenlib.py`; the
TE accession list is `te_pfam_accessions.tsv`. Importing `screenlib` has no side effects.

### Re-run (fresh shell, 1 thread, nice 10)

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd <REPO>
nice -n 10 python workflow/09_orthology/20_gene_annotation_table.py    # C1   ~3 s
nice -n 10 python workflow/09_orthology/21_large_family_share.py       # C2   ~3 s
nice -n 10 python workflow/09_orthology/22_family_agnostic_screen.py   # C3   ~100 s (+20 s with --rebuild-links)
nice -n 10 python workflow/09_orthology/23_figures_round1_screens.py   # figures ~10 s
# then the egg table (workflow/14_host_interface/README.md, section "Egg-specific / egg-enriched genes"): 31_ (BAM pass, ~2 min) and 30_
python -m pytest -q workflow/09_orthology/tests/test_20_screen_rules.py   # 15 tests, < 1 s
```

All scripts are deterministic. A full re-run from a fresh shell reproduced every output byte for byte,
including the gzip link cache, the PNG/PDF figures and the `*.run.json` files. The order matters:
20 → 21 → 22 → 23. Script 22 reads the C1 table and the C2 relative yields. Peak memory is 1.0 GB, in the
link build of script 22.

**Wave 2 (one command for everything, incl. egg table, script 24 and the round-0 sensitivity):**

```bash
bash workflow/09_orthology/run_round1_screens.sh [--rebuild-links] [--force-bam]   # ~4-6 min, 1 thread, nice 10
```

Two runs from a fresh shell (`env -i`) gave byte-identical outputs for all 40 output files. The second run
also rebuilt the DIAMOND link cache and the BAM evidence; the only exception is `runtime_s` in
`data/orthology/egg_evidence/*.bam_evidence.json`.

**Membership inputs (swappable in every script):**
* **Primary (default, `--membership current`)** is the frozen membership (`config/frozen/`, read only through `workflow/lib/family_membership.py`; S3-04); the freeze id and sha256 are recorded in every
  `.run.json` (`family_membership`). The interim copy `data/orthology/membership_inputs/r1_20261212T0026/` is no
  longer read. **Baseline**: `--membership round0` (named version, the round-0 snapshot).
  - Column `family_class`. The 24 `OAF_oncA_mixed` genes are listed in both tables and counted in BOTH groups
    (multi-label).
  - The constants are `screenlib.MEMBERSHIP_R1` and `DEFAULT_OAF` / `DEFAULT_ONCA`.
* **Round 0** is `data/antigen_family/round0_snapshot/results_antigen_family/`. It is a compact sensitivity run:
  `--focal-only-suffix .membership_round0` writes only the membership-dependent focal tables and run.json with
  that suffix.
* **`--panel-membership`** is agent A's `results/host_interface/panel_membership_all_species.tsv`, with columns
  `species_tag`, `gene_id`, `family_id`. Every one of its 15 families is a focal family.
  - The reviewer-named Pfam hints are now only a fallback, used when the panel table is absent.
* Script 20 also takes `--reconciliation` and `--adhesome-master`.
* Paths and md5s of all inputs used are recorded in each `*.run.json`.

**New in wave 2:**
* **`24_restricted_secretory_families.py`** writes `results/orthology/taeniid_restricted_secretory_families.tsv`
  (+ `.run.json`). It critically characterises every secretory class-(i) unit and every secretory class-(iii)
  unit, plus OG0000011, at root-OG and SF_strict level.
  - Assessment rule (in the script docstring; tested):
    * E1 = at least 3 taeniid sets with a copy;
    * E2 = at least 1 *T. solium* member in an egg tier or with cyst median TPM ≥ 1 (the egg tiers use the interim TPM
      rule, which is withdrawn as egg evidence in round 1; the three credible groups pass E2 through cyst expression);
    * E3 = at least 50 % of the *T. solium* members start with Met and carry a DeepSig SP;
    * R1 = Pfam-TE, or at least 50 % of *T. solium* members ≥ 50 % covered by **classified** TE repeats;
    * R2 = the screen's artefact flag.
  - **R1 was changed after a first run.** The first version counted ANY RepeatMasker overlap. It flagged the
    TSO45/Tso31 OAF core OG0000177: all 8 *T. solium* members are 81–100 % masked, every overlapping feature
    unnamed and unclassified.
  - In the WBPS19 GFF3 `repeatmasker` track, 49,923 of the 54,959 repeat_region features carry no
    `repeat_class`. Only 3,752 are LTR and 125 are DNA. The library thus masks multi-copy gene families and is not TE
    evidence by itself.
  - Both calls are reported: `assessment` (classified TE classes) and `assessment_if_any_repeatmasker` (the first
    rule).
  - The C1 table gained `repeatmasker_te_class_exon_overlap_frac`. It is ≥ 0.5 for 190 genes, 83 of which are
    Pfam-TE-related, against 101 Pfam-TE genes in total.
* **`taeniid_expansion_screen_focal_summary.tsv`** has one row per focal family × level:
  - level `gene_set` is the family's own per-species counts, classified by the same rule raw and normalised;
  - levels root_OG / SF_strict / N7_HOG give the unit holding most members.
  - Each row gives `why_raw` / `why_norm` (`screenlib.explain_calls`), and ranks under the six filters side by
    side: all, clean, clean_strict and their secretory variants, by total and by *T. solium* copies.
* **C1** gained `antigen_family_class`, the round-1 `family_class`.

### Scripts, inputs, outputs

| script | what | main inputs | outputs (`results/orthology/` unless stated) |
|---|---|---|---|
| `20_gene_annotation_table.py` | C1: one row per tsol_wbps gene (12,356 rows, 104 columns) | proteome, WBPS19 GFF3, Pfam-GA table, DeepSig, PredGPI, `tsol_gene_orthology.tsv`, N7.tsv, membership tables, `tsol_adhesome_master.tsv`, salmon TPM/NumReads, `gene_stage_summary.tsv` | `tsol_gene_annotation_genomewide.tsv` (+ `.run.json`) |
| `21_large_family_share.py` | C2: per-species share of copies by size bin and size-matched expectations for focal families | N7.tsv, Orthogroups.tsv, Pfam tables of 14 sets, membership tables | `large_family_share_per_hog.tsv`, `large_family_share_by_bin.tsv`, `large_family_share_focal_families.tsv`, `large_family_share.run.json` |
| `22_family_agnostic_screen.py` | C3: superfamilies + expansion classes + ranks for every unit | OrthoFinder Orthogroups (+ unassigned), N7.tsv, `WorkingDirectory/Blast*.txt.gz` (cestode pairs only), C1 table, C2 yields, `expansions.tsv`, whole-proteome DeepSig/PredGPI of the 7 taeniids | `taeniid_expansion_screen_units.tsv`, `_ranks_long.tsv`, `_top.tsv`, `_focal_ranks.tsv`, `_superfamily_sizes.tsv`, `superfamily_components.tsv`, `taeniid_expansion_screen.run.json`; cache `data/orthology/screens/cestode_crossOG_links.tsv.gz` (14 MB) |
| `23_figures_round1_screens.py` | figures from the tables above | — | `figures/fig_large_family_share.{png,pdf,data.tsv}`, `figures/fig_expansion_screen.{png,pdf,data.tsv}` |

### Rules (each has hand-checked tests in `tests/test_20_screen_rules.py`)

* **Hierarchical level is stated in every table** (column `level`):
  * `N7_Taeniidae_HOG`: OrthoFinder 3.2 Phylogenetic_Hierarchical_Orthogroups/N7.tsv. N7 is the Taeniidae node
    of `species_tree_inferred.nwk`.
  * `root_OG`: Orthogroups.tsv, the root HOGs, identical to `hog_counts.tsv`; the script asserts this.
  * `root_OG_flatworms11`: root OGs counted over the 7 taeniids plus *H. microstoma*, *M. corti*,
    *S. mansoni* and *S. mediterranea*.
  * `SF_primary`, `SF_strict`, `SF_lenient`: superfamilies, defined below.
* **TE-derived flag** (`te_pfam_accessions.tsv`, Pfam 39):
  * A protein is TE-related if it carries one of the 30 accessions with rule `flag`. These are reverse
    transcriptases, LTR integrase, gag protease, the LINE endonuclease, DDE / Tc1-mariner / hAT / piggyBac /
    Helitron / MULE / P-element / KDZ transposases, and others; the reason for each is in the table.
  * RNase_H and Exo_endo_phos count only in reverse-transcriptase context, so they never flag a protein on their
    own.
  * THAP, CENP-B_N, HTH_psq, chromo, GIY-YIG, DUF4371, TNP-like_RNaseH, aspartyl proteases, phage integrase and
    PF03732 are excluded, each with its reason. PF03732 was called Retrotrans_gag; in Pfam 39 it is
    PEG10_N-capsid and hits only the host proteomes.
  * A unit is `te_derived` if ANY member carries a flagged domain.
  * `te_suspect_no_domain`: at least 80 % of members have no Pfam-GA domain AND there are at least 56 taeniid
    copies. This is a heuristic for unannotated repeats. It also hits divergent, Pfam-invisible families,
    including the OAF superfamily (see SUMMARY).
* **Size bins** are based on total copies over the species of the level: 2–6, 7–13, 14–27, 28–55 and ≥ 56.
  The baseline bin `single_copy_all7` has exactly one copy in every species.
  * The bin statistics are: median and IQR of the per-unit share, the pooled share (sum of the species' copies /
    sum of all copies), and the relative yield (pooled share × number of species).
* **Size-matched expectation** for a focal family:
  * Reference set: the 50 reference units nearest in log(total taeniid copies). The primary reference is N7 HOGs
    without TE-derived HOGs and without any HOG holding OAF or oncA-like members. Sensitivity references are
    all N7 HOGs, and root OGs.
  * Reported per species:
    * the mid-rank percentile of the observed share;
    * observed / matched median share;
    * observed / matched pooled share (= "family size as a ratio to the species' share in size-matched
      orthogroups");
    * the expected copies.
* **Superfamilies (L2)** are connected components of root OGs. They are built from OrthoFinder's own DIAMOND
  ultra-sensitive hits among the 9 cestode gene sets only: 81 of the 196 `Blast*.txt.gz` files, 5,286,733
  lines, giving 995,456 cross-OG gene pairs in the cache. The rules were fixed before looking at where the
  OAF lands:

  | variant | gene link | OG pair merged if | role |
  |---|---|---|---|
  | `SF_primary` | E ≤ 1e-5, alignment ≥ 50 % of the shorter and ≥ 30 % of the longer protein | ≥ 50 % of the smaller OG's cestode members linked; ≥ 2 linked pairs (1 if the smaller OG has 1 cestode member) | primary (first of the three rules written into the script) |
  | `SF_strict` | E ≤ 1e-10, ≥ 50 % of both proteins | as primary and ≥ 10 % of the larger OG's members linked | sensitivity |
  | `SF_lenient` | E ≤ 1e-5, ≥ 50 % of the shorter | ≥ 25 % of the smaller OG's members, ≥ 1 pair | sensitivity |

  * Guard: a component with more than 50 OGs or more than 2,000 cestode genes is flagged `giant_component`.
  * **The primary rule failed the guard.** It produced one component of 2,086 OGs and 23,119 cestode genes
    (protein kinases, HSP70, RRM …). That component holds 259 of the 263 taeniid OAF genes and 204 of the 205
    oncA-like genes. The lenient variant is worse: one component of 5,596 OGs.
  * Only `SF_strict` passes, except for three flagged components: kinases (120 OGs), histones (116) and Ras/Arf
    (59). None of them holds OAF or oncA-like members.
  * **`SF_strict` is therefore the operative L2 unit** for interpretation and for the egg table.
  * This choice was made after seeing the guard fail; the OAF position was not used to make it. `SF_primary`
    and `SF_lenient` are kept in all tables.
* **Expansion classes**, computed per unit by `screenlib.expansion_calls`:
  * (i) `taeniid_restricted_multicopy`: all members are in the 7 Taeniidae; at least 2 taeniid species have at
    least 2 copies; and, where the unit has *T. solium* members, at least 50 % of them have a module-09
    `phyletic_class_robust` (DIAMOND-based) of taeniid_specific or younger.
  * (ii) `Taenia_restricted_multicopy`: all members in Taenia, at least 2 Taenia species with at least 2 copies,
    robust class Taenia or younger.
  * (ii) `Tsolium_restricted_multicopy`: only *T. solium* members, at least 2 copies, robust class
    Tsolium_specific.
  * (iii) `expanded_taeniid` or `expanded_Taenia`: present in at least 1 non-taeniid set; every taeniid (or every
    Taenia) count is above the maximum of hmic/mcor/sman/smed; and (mean + 0.5) / (reference mean + 0.5) ≥ 2.
    This is the module-08 rule shape. *M. lignano* is excluded as a reference (redundant annotation).
  * Class (iii) is computed on raw counts, and on counts divided by each species' relative yield in the
    same-size bin of `root_OG_flatworms11` (TE excluded).
  * At N7 level, restriction is judged from the parent root OG, and class (iii) is not computed.
* **Annotations per unit:**
  * fractions of taeniid members with an SP: secreted, GPI or SP+TM, by the module-08 uniform rule applied to
    the whole proteomes;
  * top Pfam domains, TE flags, *T. solium* tandem arrangement, model quality, module-09 artefact verdicts,
    host-similarity classes of *T. solium* members, egg/cyst expression of *T. solium* members, and
    OAF / oncA-like / adhesome / panel labels.
  * Tandem arrangement: members on the same contig that are adjacent in gene order or no more than 20 kb apart.
  * Model quality: median length, fraction < 100 aa, fraction without an initiator Met.
  * `secretory_majority`: at least 50 % of all taeniid members carry a DeepSig SP.
  * `artefact_flag`: a module-09 verdict of split / partly fragmented / mostly short, OR at least 50 % of members
    < 100 aa, OR at least 50 % without Met. The length criterion also flags genuinely small secreted proteins:
    the Kunitz and 8-kDa groups have a median length of 85–88 aa.
* **Filters:**
  * `all`;
  * `secretory_majority`;
  * `clean`: not TE-derived and not artefact-flagged, as specified in the brief;
  * `clean_strict`: clean and also not te_suspect;
  * secretory combinations of these.
* **Ranks** are min-ranks, descending, within each level. Keys: a = total taeniid copies, b = *T. solium* copies,
  c = fold over the reference flatworms.

### C1 table: column groups (`tsol_gene_annotation_genomewide.tsv`)

* **Structure:**
  * `protein_length`, `starts_with_met`, `contig`, `start`, `end`, `strand`;
  * `contig_gene_rank`: order on the contig among all 12,467 WBPS19 genes;
  * `n_exons`, `exonic_bp`;
  * `repeatmasker_exon_overlap_frac` and `dust_lowcomplexity_exon_overlap_frac`, from the GFF3 repeat features.
* **Domains:** `pfam_architecture` (ordered by env_from), `pfam_accessions`, `pfam_clans`, `n_pfam_domains`,
  `te_pfam_domains`, `te_related`, and `pfam_host_interface_hint` (PF00335, PF05596, PF00014, PF00112, PF00188).
* **Composition:** `composition_ge15pct`, `frac_cys`, `frac_ser_thr`.
* **Topology:**
  * `sp_deepsig`, `sp_deepsig_end`, `sp_uniform`, `predgpi_score`, `gpi_uniform`, `n_tm_uniform`,
    `tm_segments_uniform`, `topology_class_uniform`;
  * `secreted_or_surface_pred`: secreted | gpi | sp_tm | tm_no_sp | none | unknown_nterm;
  * `secretory_sp`.
  * The rule is imported verbatim by AST from `workflow/08_adhesome/40_topology_classify.py`. It agrees with
    module 08's `topology_class_uniform` on all 356 adhesome genes.
* **Orthology:**
  * `hog_N0`, `og`, `hog_Taenia`, `hog_Cestoda`, and `root_n_<species>` for 14 sets;
  * `hog_N7_Taeniidae` and `n7_n_<taeniid>` / `n7_total_taeniid` (N7 is the Taeniidae HOG; it is identical to
    module 09's `hog_Taeniidae`, which is asserted and then dropped);
  * `phyletic_class`, `phyletic_support`, `phyletic_class_blast`, `phyletic_class_robust`,
    `missing_expected_species`;
  * `host_similarity_class`, `host_best_hit`, `host_rbh`, `rbh_any_host`;
  * `expansion_flag`, `expansion_artefact_check`, `hsap_orthologues`, `sscr_orthologues`.
* **Membership:**
  * `oaf_member` and `oncA_like` (from the INPUT tables);
  * `oaf_canonical_member` (from the reconciliation table);
  * `adhesome_permissive`, `adhesome_strict`, `adhesome_primary_family`, `adhesome_architecture_class` and
    `adhesome_source` (`master` = `results/integrated/tsol_adhesome_master.tsv`);
  * `host_interface_family` (empty until agent A's table exists).
* **Expression:**
  * `egg_TPM_<run>` and `egg_NumReads_<run>` for the 2 egg libraries;
  * `egg_mean_TPM`, `cyst_max_TPM`, `cyst_median_TPM`, `cyst_n_libs_TPM_ge2` (over the 31 cyst libraries);
  * `mean_TPM__<stage>` (9 stage groups), `cyst_max_stage_mean_TPM`, `cyst_max_stage`;
  * `salmon_identical_genes_collapsed_here`, `salmon_collapsed_onto`;
  * `expression_reliability_flag` (master table; adhesome genes only).

### Versions

python 3.11.18, pandas 3.1.2, numpy 2.4.6, scipy 1.17.1, matplotlib 3.11.2 (env `adhesome`); OrthoFinder 3.2 /
DIAMOND outputs reused (no new search); Pfam 39.0. Versions are also recorded in every `*.run.json`.

### Runtime and threads

C1 3 s, C2 3 s, C3 100 s, plus 20 s for the link cache. The figures take about 10 s. Everything ran with
1 thread under `nice -n 10`. No GPU was used and no new search was run.


## Swapping in the final adhesome table

`10_family_and_antigen.py --adhesome` reads `results/adhesome/tsol_adhesome_genes.tsv`. It needs
a `gene_id` column (or `wbps_gene` / `gene`) and one of `primary_family`, `family_id` or
`family`. An optional `families` column (`;`-separated) is also read. See
`orthlib.load_adhesome_table`. Without the flag, membership is Pfam GA
(`results/domains/tsol_wbps.pfam.tsv`) for the `b_route=yes` families, plus the profile-defined
oncosphere-antigen family. All tables are keyed on the WBPS gene id.

## Files

`orthlib.py` holds the shared definitions: species, clades, phyletic rules, reference
flatworms, the expected tree and the family-membership loaders.
`species_tree_user_rooted.nwk` is the host-rooted topology used with `-s`.

## Round 2 additions (S1-15, S3-10): scripts 25 and 26 (no new search)
* `25_r2_large_family_share_statement.py` (run by `run_round1_screens.sh` after script 21): from
  `large_family_share_focal_families.tsv` writes `r2_large_family_share_oaf_table.tsv` (OAF and oncA-like group x 7 species
  x 3 references: observed / expected copies, ratio to the matched pooled and median share, percentile) and
  `r2_large_family_share_statement_check.tsv` (which sentence part holds under which reference). Result: the T. solium
  OAF is at >= 1x its size-matched expectation under every reference (1.60 / 1.48 / 1.12); "larger than size-matched
  families predict in Echinococcus and Hydatigera" holds against both N7 references (1.9-6.1 / 1.7-6.1) but NOT against
  root OGs (E. multilocularis 0.71). All on assembled gene models.
* `26_r2_host_similarity_sensitivity.py` (run by `run_all.sh`; reads `tsol_host_similarity.tsv`, the canonical
  `results/integrated/tsol_adhesome_master.tsv` and the 39b re-threshold tables of module 10): host classes under
  E <= 1e-5 versus the database-size-independent rule of `39b_blast_presence_rethreshold.py` (E x 5.5e6 / host-proteome
  residues), per gene set -> `r2_host_similarity_sensitivity.tsv` (use = supplementary sensitivity) and
  `r2_host_similarity_definition.tsv` (the stated result: 0 of 356 adhesome genes high-identity full-length; highest
  best-hit identity 57.6 %).
* `results/orthology/SUMMARY.md` is hand-written; pre-round-2 copies of the changed files are in `results/orthology/superseded/`.
