# Referee report — Reviewer 3 (bioinformatics methods, statistics, reproducibility, data/code availability)

Study: *The Taenia solium adhesome, rebuilt around genes and loci* (pre-manuscript: analyses, tables, figures, code, `results/integrated/SYNTHESIS.md`).
Reviewed: working tree of branch `redesign` at HEAD `d812e27` plus uncommitted work, 2026-12-11.
Everything I ran is in `reviews/round1/reviewer3/scratch/` (scripts, logs, the scratch copy of the repo, `recomputed_vs_reported.tsv`).
Actionable points, one per row: `reviews/round1/reviewer3/points.tsv` (R3-01 … R3-41).

## 1. Summary and overall assessment

The redesign replaces HSP counting with a gene-level, domain-defined census, an explicit family definition for the
oncosphere antigens, orthology/host-similarity layers, re-quantified public RNA-seq and an integration module that
audits the modules against each other. As a piece of computational work it is unusually self-critical: limitations are
written next to the claims, superseded numbers are tracked, and the integration module is deterministic.

**What I could verify.** The integration module re-runs from a clean state in 68 s and reproduces every result table
byte-for-byte (all 22, including the master table and `key_numbers.tsv`, plus the validated crosswalk). I recomputed 91 of the 288
non-pending key numbers independently from upstream module tables and raw FASTA files (own code, not the authors'
functions): 89 agree exactly, one differs only in number formatting, and one is a definitional choice that should be
stated (BH q quoted from the permissive definition, 0.051; the strict definition gives 0.067). All six conda lock files
are identical to the live environments. Tests pass (v2: 32 passed, 1 GPU test skipped; integration: 8 passed).

**Why this is nevertheless not yet publication-grade.** The numbers are reproducible *on this machine by these authors*;
the study is not yet reproducible by a third party, several validations do not test what they are said to test, and the
inferential statistics add nothing to (and in places contradict the wording of) the descriptive results:

1. The entire v2 study (376 files: `workflow/`, `results/`, `manifests/`, `tests/v2/`, `config/adhesion_families.tsv`) is
   untracked; git contains only the superseded 2024 pipeline. The production genome search is running from untracked
   code and logs `git=d812e27`, a commit that does not contain it.
2. There is no entry point, seven conda environments plus three hand-installed tools, and 47 files (37 of them scripts) with
   `/home/berg/...` or `/media/berg/...` paths. A clean clone cannot run any stage as documented.
3. One E-value cut-off is applied to searches whose database sizes differ by up to three orders of magnitude (self set
   vs production library; per-proteome `hmmsearch`/DIAMOND), and per-ORF MMseqs2 E-values are presented as "the published
   thresholds".
4. The two validations on which the pending locus results rest are weaker than stated: the saturation rule was
   validated on a proxy library and a purposively chosen slice, and its production diagnostic is tautological; the
   HSP→locus algorithm was validated on 28 synthetic genes designed by the author of the algorithm (1 decoy for
   "precision").
5. Cross-species p-values, q-values and z-scores are uninformative by construction (minimum attainable BH q = 0.0505 for
   7 vs 5 gene sets and 20 families); one z-score is mislabelled; the candidate tiers are circular and their stage
   criterion passes four of the 14 Tier-1 genes on ≤ 5 reads.

None of this overturns the descriptive conclusions I could test (adhesome not expanded; OAF restricted to Taeniidae in
the sets searched; no adhesion gene resembling a host protein at full length; no lineage enrichment outside OAF and
oncA-like genes — the last two I confirmed with stricter analyses than the authors'). My recommendation is **major
revision before writing**: the biology is mostly safe as description; the methods, validation and availability layers
need the work listed in §7, and the locus-level results cannot be assessed until the validation in M4–M6 is reported
on the real run.

## 2. What I re-ran or recomputed

| # | Check | Command / method | Reported | Mine | Verdict |
|---|---|---|---|---|---|
| 1 | Integration module from a clean state (no `results/integrated/`, no validated crosswalk), read-only sandbox | `bwrap --ro-bind / / … bash workflow/11_integration/run_all.sh` in `scratch/repo` (log `scratch/rerun_clean.log`) | 24 files in `results/integrated/`, the validated crosswalk, 2 manifests | all 22 result tables (incl. master table and `key_numbers.tsv`), the crosswalk, `integration_versions.tsv` and both `work/` tables byte-identical; 3 bookkeeping files differ | **reproduces**, with an ordering defect (row 2) |
| 2 | The 3 differing files | `diff` | `figure_table_plan.tsv` says SYNTHESIS.md "yes" | clean run says "MISSING"; `integration_outputs.tsv` lacks `SYNTHESIS.md` and `old_vs_new.tsv` | step 09 runs before step 10; fixed point needs 3 runs (R3-28) |
| 3 | Second pass | `run_all.sh --skip-mapping` (`scratch/rerun_second.log`) | – | all tables + SYNTHESIS identical; manifest sha256 of SYNTHESIS is that of the previous pass | converges; manifest one pass behind |
| 4 | Wall time | `time` | "~23 s" / README "~2 min" | 68 s clean, 31 s cached (4 threads, load ≈ 20) | consistent |
| 5 | 91 key numbers recomputed independently | `python -I scratch/recompute_key_numbers.py` → `scratch/recomputed_vs_reported.tsv` | – | 89 exact, 1 formatting (`OR 9.24` vs `9.240`), 1 definitional (`oaf_mwu_bh_q`) | **match** |
| 5a | – gene-set sizes, assembly size/N50/sequence counts (from FASTA), library c50 and self-set sizes (from FASTA) | counting `>` / lengths | 12,356; 11,854; 122.4 Mb/68 kb …; 444,769; 318 | identical | match |
| 5b | – OAF members and oncA-like per gene set (30 numbers), inclusion rule respected | value counts; rule check | 34/31/45/51/67/28/15/23/0… | identical; 0 violations of E ≤ 1e-5 & margin > 5 | match |
| 5c | – adhesome sizes, rates, log2 ratios, z, Cliff's δ, rate ranges | own counting from the canonical gene table and FASTA gene counts | 356/163/217; 0.04/0.13; −0.74/0.25; −1.35 | identical | match |
| 5d | – host-similarity classes from raw best-hit columns | stated rules applied to `hsap_*/sscr_*` columns | 4998/2838/4027/493 | 4998/2838/4026/494 | match (1 boundary gene) |
| 5e | – Fisher tests (3) | own `fisher_exact` | 15/322 OR 2.968 p 4.7e-4; 7/305 OR 1.427 p 0.35; 47/356 OR 9.24 | identical | match |
| 5f | – expression: runs, TSOL18 TPM, egg detection, surface/egg, activation-responsive counts | from `salmon_gene_tpm.tsv`, `de_results.tsv` | 33; 2766; ≤ 0.13; 42.8 %; 96/217; 38; 29/217 | identical (activation numbers only with the 5 hard-coded contrasts, see M10) | match |
| 5g | – candidate tiers and two sensitivity rows | own implementation of C1–C5 on the master table | 14/21/32; 8 | identical | match |
| 5h | – crosswalk relation counts, isolate SNVs, OAF loci, egg-RPM loci | value counts | 9566/37/10; 2 in 14,318 bp, 2 in 8,082 bp; 52/57/43/45; 18/9 | identical | match |
| 6 | Module SUMMARY spot checks (12 numbers: phyletic table, RBH 4,553, orthologues 7,846/7,683, null 2,338, OAF 240/294 high confidence, mapping ranges, TSOL18 2,299/3,233, racemose 148, Spearman 0.35) | pandas one-liners | as in SUMMARYs | identical | match |
| 7 | MWU p for the OAF, exact | own exact permutation rank-sum | p = 0.0042, q = 0.051 | exact p = 0.00253 (= the minimum attainable); scipy default 0.0042 (asymptotic because of ties) | statistics concern M7 |
| 8 | OAF z "among the Taeniidae" | z vs the 6 other Taeniidae | 0.55 | **−0.26** (0.55 is z vs all 11 other flatworm sets) | mislabelled (R3-13) |
| 9 | Lineage enrichment with a like-for-like background | Fisher, test set restricted to Pfam-GA genes | OR 2.97 p 4.7e-4; OR 1.43 p 0.35 | OR 2.56 p 0.0066 (11/272); OR 0.96 p 1 (4/258) | conclusion holds, design must change (M8) |
| 10 | Host-identity thresholds grid | identity 40–70 % × coverage 50–90 % | 0 adhesome genes at ≥ 60 %/≥ 70 % | 0 at ≥ 50 %/≥ 70 %; max full-length identity 48.6 % (PSMD4-like) | **robust** |
| 11 | "No host homologue" vs E cut-off | raw best-hit E | 4,998 (40.4 %) at 1e-5 | 4,527 (36.6 %) at 1e-3; 5,903 (47.8 %) at 1e-10 | threshold-dependent (R3-39) |
| 12 | Family calls under completeness adjustment and leave-one-out of the two free-living sets | own | strict depleted: aGPCR, claudin, C-lectin, TSP1, CUB, LDLa | LDLa (strict) and CUB (permissive) become "unremarkable" when rates are completeness-adjusted; CUB depletion depends on *M. lignano* only | partly fragile (R3-14) |
| 13 | Read support of egg detection in Tier 1 | `salmon_gene_counts.tsv` | "TPM ≥ 1" | 4/14 Tier-1 genes pass on ≤ 5 length-scaled counts (two on 1.0) | M9 |
| 14 | Activation-responsive definition | union over contrasts in `de_results.tsv` | "any activation contrast": 38 adhesome genes, 9 % of genome | any of 15 contrasts: 74 adhesome genes, 17.6 % of genome; the 5 hard-coded contrasts: 38, 9.1 % | definition mis-stated (R3-18) |
| 15 | Tests | `pytest tests/v2 -q` (sandbox); `pytest workflow/11_integration/tests` | pass | 32 passed, 1 skipped (GPU); 8 passed | pass |
| 16 | Top-level `pytest` (as configured in `pyproject.toml`) | sandbox | – | 160 passed, 1 skipped, **1 failed**: legacy `tests/test_mmseqs_gpu.py::test_mmseqs_gpu_end_to_end_pipeline` tries a real GPU search whenever `nvidia-smi` exists | see §8 and R3-37 |
| 17 | Conda locks vs live environments | `conda list --explicit` vs `*.explicit.txt` | – | adhesome 266/266, quant 304/304, antigen 62/62, ipr 73/73, deepsig 96/96, tmbed 26/26 identical; ortho = cafe 5.1.0 | match |
| 18 | "All numbers are taken from key_numbers.tsv" | scan of `synthesis_template.md` for literals | all | ≥ 30 result-bearing literals are hard-coded | claim not true (R3-27) |

Scope of "independent" in row 5. Counts, rates, tests, class assignments from raw columns and everything read from
FASTA, module-06/09/10 tables were recomputed with my own code from files upstream of module 11. Two groups were only
*recounted*, not re-derived: the strict/surface calls and per-family cross-species counts come from the per-gene table
that module 11 writes (`results/integrated/work/all_species_adhesome_canonical.tsv`), and the tiers from the master
table. I did not re-implement the topology/architecture classifier, so an error inside `40_topology_classify.py` would
not have been caught by this check (see M14). The permissive total (356) I did derive independently from the module-08
table plus the module-10 member list.

## 3. Major concerns

### M1. The study is not under version control, and the production run cannot be tied to a code version (R3-01)
`git status` shows `workflow/`, `results/`, `manifests/`, `tests/v2/`, `legacy/`, `config/adhesion_families.tsv` as
untracked: 376 files, 139 MB. Git holds 45 files, all of the 2024 pipeline. `data/search/driver.log` records
`git=d812e27` for the running production search; that commit contains none of `workflow/`. `run_translated_search.sh`
does record `script_sha256`/`tools_sha256` (good), but `hsp_to_loci.py`, `loci_lib.py`, `annotate_loci.py` and the
driver are not hashed anywhere.
*Resolve:* commit now (before the search finishes) without touching the files the run uses; tag the commit; after the
run, verify that the blob hashes of the committed scripts equal the `script_sha256` values in each `versions.txt`, and
write the sha256 of every `04_loci`/`07_run` script into `<prefix>.params.json`. *Cost:* 1–2 h. No new data.

### M2. A third party cannot run this from a clean clone (R3-02, R3-03)
* No workflow description (Snakemake/Nextflow/Make) and no top-level README for v2; the stage order and the
  cross-stage dependencies (08 needs 05 and 06; 09 needs 08's table via `--adhesome`, which was not used — C07; 10 and 08
  both define the OAF; 11 re-executes 08's functions by `exec` of parsed source) exist only in prose.
* Seven conda environments (`adhesome`, `-quant`, `-ipr`, `-deepsig`, `-tmbed`, `-ortho`, `-antigen`) plus tools that
  are in no environment file: the MMseqs2 GPU build at `/home/berg/software/mmseqs-gpu-cuda13` (commit ae60ef6),
  InterProScan 5.78-109.0 (49 GB), PredGPI at a GitHub commit, ProtT5 weights from HuggingFace (revision not pinned).
* Cross-environment leaks: module 11 runs in `adhesome` but calls `minimap2` from
  `/home/berg/anaconda3/envs/adhesome-antigen/bin` (`01_validate_crosswalk.py:53`, `join_loci.py:55`); module 08 uses
  `aria2c` from `adhesome-quant`; module 10 uses BLAST+ that is in `adhesome` only as an undeclared OrthoFinder
  dependency; `CAFE_BIN` and `SAMTOOLS` are absolute paths (`09_expansions_and_gene_table.py:44`,
  `13_rnaseq_support.py:20`, `fig_maps.py:14`).
* `/home/berg` or `/media/berg` occurs in 47 files under `workflow/`, 37 of them scripts (list: `grep -rlE "/home/berg|/media/berg" workflow`).
*Resolve:* one `config/paths.yaml` (or environment variables with no machine default), tools resolved from `PATH`
only, a Snakefile or a top-level `run_all.sh` with a stage DAG and declared inputs/outputs, and a container or a
single `envs/` directory with one lock per environment plus an install script for the three external tools.
*Cost:* 2–3 days. No new data.

### M3. E-value thresholds are applied across searches with different search spaces (R3-04, R3-05, R3-06)
(a) **Self set vs production library.** `hsp_to_loci.py` applies one anchor rule (`loci_lib.py:29`, E ≤ 1e-10) to hits
from the c50 library (268.9 M residues) and from the 318-protein self set (0.24 M residues). MMseqs2 E-values scale
with database residues, so a self-set anchor needs about log2(268.9e6/0.24e6) ≈ 10 bits less than a library anchor.
`--min-bits` exists but the production driver uses the defaults (`run_all_genomes.sh`, "published thresholds =
defaults"). The pilot already shows the symptom: 95 self-only loci on 5.1 Mb, 63 of them repeat-derived, for which a
`repeat_like` flag was then invented.
(b) **"Published thresholds".** The 2024 BLASTX E-values were computed per contig; MMseqs2 computes them per ORF
(`04_loci/README.md` says so). For the same alignment the per-ORF E-value is smaller by roughly the ratio of contig to
ORF length (two to three orders of magnitude for N50-size contigs), so E ≤ 1e-10 here is about 7–9 bits more permissive
than in the draft it is said to continue.
(c) **Family and presence/absence rules.** Module 10 runs `hmmsearch -E 10` per proteome without `-Z`
(`04_search_proteomes.py:105`), so the canonical rule "E ≤ 1e-5" is up to 2.3 bits stricter in *M. lignano* (49,013
proteins) and about 1 bit stricter in the hosts than in a 10,000-protein taeniid set — in the direction of "absent
outside Taeniidae". Module 08 fixed Z = 250,000 for the same purpose; module 09's DIAMOND presence/absence at E ≤ 1e-5
uses per-species database sizes.
*Resolve:* make bit score the primary threshold everywhere a threshold is compared across databases (anchor ≥ a stated
bit score, chosen once, e.g. the bit score equivalent to E = 1e-10 against c50 for a 100-codon ORF), or pass a fixed
database size (`mmseqs --db-size`-equivalent rescaling in `normalise`, `hmmsearch -Z`, `diamond --dbsize`). Re-derive
loci (minutes: `hsp_to_loci.py` re-reads the kept hit tables, no re-search), OAF membership (≈ 5 min) and the DIAMOND
phyletic class (seconds), and report how many calls change. *Cost:* 1 day. No new data.

### M4. The saturation-rule validation does not cover the production configuration, and its run-time diagnostic is tautological (R3-07)
* The "zero anchor HSPs lost" table comes from Swiss-Prot (576 k curated, low-redundancy sequences) on one 5.1 Mb slice
  chosen to contain the TSOL18-family contigs. The production library is adhesion-enriched: on the same slice it gave
  3× more saturated ORFs (119 vs 40) and up to 25,899 hits per ORF (vs 3,910). In the proxy the deepest anchor sat at
  prefilter rank 5,482, already beyond K = 4000; the rule rescued it only because that ORF also had many accepted hits.
  Whether this holds for collagen/Ig/EGF-rich c50 is exactly what was not tested.
* `07_run/README.md` offers "ORFs not re-searched reached at most 548 hits and prefilter rank 1,898 < 0.5·K" as
  evidence. An ORF with an accepted hit at rank > 0.5·K is re-searched by definition, so this number can never exceed
  2,000 and says nothing about hits beyond rank K.
* The comparison unit is HSPs; the paper's unit is loci.
*Resolve (on the real run, per assembly or at least for WBPS):* (i) uncapped re-search against c50 of a stratified
random sample of ORFs that were **not** re-searched — e.g. 1,000 ORFs with ≥ 1 accepted hit, all ORFs with 0.25·K ≤
n_accepted < 0.5·K, and 1,000 hit-less ORFs — and report anchors gained (expected 0) with a one-sided 95 % bound (0/1,000
→ < 0.3 %); (ii) show that loci, not only HSPs, are unchanged when those ORFs are added; (iii) report `saturation.tsv`
for each data set in a supplementary table. *Cost:* 2,000–3,000 ORFs × 444,769 targets ≈ 1e9 alignments ≈ 15–45 min of
`align` on CPU per assembly at the measured 0.4–2 M aln/s, no GPU prefilter needed. No new data.

### M5. The HSP→locus algorithm has a regression test, not a validation (R3-08, R3-09, R3-10)
`tests/v2/test_synth_validation.py` asserts recall 28/28 and precision 29/29 on `make_synth_v2.py`. The generator was
written by the developer of the algorithm to contain "the cases the locus stage must handle"; genes are back-translated
with uniform codon usage at 85–97 % identity to their library proteins, introns are random sequence, and "precision" is
measured on a single low-complexity decoy. Thresholds that define the reported product — `high_confidence` (E ≤ 1e-20,
target coverage ≥ 0.30, ≥ 3 non-self targets; `validate_loci.py:145-147`) and the `repeat_like` flag (≥ 10 loci, < 20 %
coverage) — were set while looking at the pilot slice, which is part of the genome they will be reported on.
`validate_loci.py` (positive controls, Pfam concordance, bacterial best hits) is a good plan, but it has no test and it
measures concordance of family labels, not recall/precision of loci.
*Required on the real WBPS run (all from existing files, hours of work):*
1. **Gene-model benchmark, genome-wide.** Truth = WBPS19 genes whose protein has a Pfam-GA domain of a `b_route`
   family (independent of the search). Report locus recall (gene overlapped by ≥ 1 clean locus of any family / of the
   right family), exon-level recall by exon length class (< 90, 90–150, > 150 nt — MMseqs2 drops ORFs < 30 codons, so
   short first/last exons such as the OAF signal-peptide exon are expected to be missed), boundary error, split and
   merge rates. Report the same separately for contigs inside and outside the 15-contig pilot slice.
2. **Curated truth.** The 15 complete curated OAF loci of module 10 (and the 4 cDNA-supported ones) as an independent
   small truth set: found? one locus each? boundaries?
3. **Orthogonal method.** miniprot (already in the environment) with the best library target of each of 500 randomly
   sampled clean loci plus 500 Pfam-defined genes: agreement of exon structure and extent.
4. **Empirical false-discovery control.** Run `hsp_to_loci` on a search of a reversed (not complemented) copy of 10 Mb
   of the genome against c50: every locus is a false positive; report loci per Mb at each confidence level, with and
   without the low-complexity flag (the search ran with `--mask 0`, so this is the only measurement of what the
   post-hoc low-complexity filter lets through). *Cost:* one ≈ 30–60 min GPU search after the production run ends.
5. State in Methods that `high_confidence` and `repeat_like` thresholds were chosen on the pilot slice, or re-derive
   them on a held-out set.

### M6. Forcing every flatworm sequence to be a representative biases the locus annotations (R3-11)
15,269 protected Platyhelminthes/control sequences are singletons at every clustering level: 0.78 % of nr100 but 3.4 % of
c50 (`library_cluster_stats.json`). Consequences in `04_loci`: (i) the family vote uses the top-10 non-self targets by
chained bits; for any conserved gene these will be ten unclustered cestode TrEMBL orthologues whose `primary_family`
labels come from the same automated annotation, so `family_vote_frac` measures redundancy, not agreement;
(ii) `n_nonself_targets ≥ 3`, the extra requirement for *novel* loci to be high-confidence, is met by three orthologues
from *Echinococcus*/*Hymenolepis*/other *Taenia* gene predictions — "several independent library proteins" they are
not; (iii) `taxon_group_best` will be Platyhelminthes almost by construction.
*Resolve:* compute votes and support over c50 **clusters of the unprotected clustering** (cluster the protected set at
50 % for counting purposes only), or require support from ≥ 2 taxon groups / ≥ 1 non-platyhelminth target for a novel
high-confidence locus; report both versions. The search need not be repeated. *Cost:* half a day.

### M7. Cross-species inferential statistics are uninformative by construction and partly mis-stated (R3-12, R3-13, R3-14)
* **The q-value cannot be significant.** With 7 vs 5 gene sets the smallest two-sided exact p is 2/792 = 0.00253; with
  20 families in the BH family the smallest q for a single completely separated family is 0.0505. "Cliff's δ = 1.0;
  exploratory Mann–Whitney BH q = 0.051" therefore reports the floor of the design, not evidence, and readers will take
  it as "borderline". In the table the OAF q is not even its own: scipy switches to the tie-corrected normal
  approximation for the OAF (five zeros; p = 0.0042) and to the exact test for families without ties (p = 0.0101), and
  BH monotonicity then assigns the OAF the q of the rank-4 family (claudin, fn3, lectin_ctype; all 0.0505). Plain
  `fn3` has the same q and is called "unremarkable". Strict definition: q = 0.067; the brief quotes the permissive one.
* **Phylogenetic non-independence is not a caveat here, it is the result.** Presence in all seven Taeniidae and absence
  elsewhere is one gain on one branch. No two-sample test on species applies; the effective sample size is one.
* **z-scores.** "*T. solium* is not an outlier among the Taeniidae (z = 0.55)" (`synthesis_template.md:124`): 0.55 is
  the z against all 11 other flatworm sets, five of which are zero. Against the six other Taeniidae it is −0.26. A
  z-score from 11 heterogeneous, non-independent values cannot support "no family is an outlier (|z| < 2)" either: for a
  bimodal family it can never exceed 2.
* **Calls rest on fixed fold thresholds and on four comparator sets.** "Depleted" = log2 ≤ −1 against the mean of two
  free-living sets (one 79 % duplicated) and of two hosts. In my recomputation LDLa (strict) and CUB (permissive) lose
  the call when rates are divided by BUSCO completeness — a sensitivity analysis module 08 computed and module 11
  dropped — and CUB is depleted relative to *M. lignano* only.
*Resolve:* remove p, q and z from text and tables; show per-species counts and rates on the species tree with
completeness; describe the OAF as a single origin; report calls with their robustness (raw rate, completeness-adjusted,
per-BUSCO-normalised, leave-one-comparator-out) and keep only those stable under all (C-type lectin, claudin, adhesion
GPCR, TSP1 on my numbers). If a model is wanted: a Poisson/negative-binomial GLMM with log(genes) offset and a
phylogenetic random effect, with the explicit statement that 12 tips cannot support it. *Cost:* 1 day. No new data.

### M8. The lineage-enrichment tests compare differently ascertained sets, are selected post hoc and are not corrected (R3-15)
`05_orthology_recompute.py:88` defines the background as genes with a Pfam-GA domain; the test set is the permissive
adhesome, 79 of whose 356 genes have **no** Pfam-GA domain (InterPro-only, OAF-profile-only). Genes without Pfam domains
are far more often lineage-specific (41 % vs 1.6 %), so the comparison is biased towards enrichment. 21 tests (7 sets × 3
features) are reported without correction, and the set that removes the signal (excluding the oncA-like group) was
defined after seeing it. The test including the OAF (OR 9.24, p = 4e-25) is acknowledged as circular but still printed.
My like-for-like recomputation (both sides restricted to Pfam-GA genes): excluding OAF 11/272, OR 2.56, p = 0.0066;
excluding OAF and oncA-like 4/258, OR 0.96, p = 1.0. The conclusion therefore survives and is cleaner than the one
reported.
*Resolve:* replace the block by one pre-specified, stratified comparison (Pfam-annotated genes only, Mantel–Haenszel or
the two strata shown side by side), delete the circular test, state how many comparisons were made. *Cost:* 2 h.

### M9. The candidate tiers are a restatement of the family definition, and their stage criterion is not evidence (R3-16, R3-17)
* C1 is satisfied by OAF membership itself (membership is a "high-confidence family" and its own architecture class);
  C3 and C4 are what the OAF inclusion rule selects for (closer to taeniid seeds than to host/free-living FnIII). Tier 1
  = OAF only is built in. The brief says so in one sentence and then lists it as headline claim 5.
* C5 is "salmon TPM ≥ 1 in ≥ 1 of 2 egg libraries". With 1.7–1.9 M mapped fragments and short CDS-only models, TPM ≥ 1
  is one to five reads: TsM_000819700 and TsM_001089500 pass on 1.0 length-scaled count, TsM_000308000 (58 aa) on 3.0,
  TsM_000621200 on 4.9. The two libraries behave almost like independent draws: 28 % of genes are detected per library,
  42.8 % in either, 13.9 % in both (independence would give 8 %); Spearman ρ = 0.35.
* OAF genes get a second route into C5 (module-10 exon-RPM on curated models) that no other gene has.
* Two Tier-1 genes are probable pseudogenes.
*Resolve:* define detection on estimated counts (e.g. ≥ 10 fragments in a library; Tier 1 is then 10 genes on my
numbers) and show the both-libraries version (8) as the primary one; give every gene the same evidence route (exon-RPM
from the HISAT2 alignments for all adhesome genes — the BAMs exist); present the table as "OAF members ranked by
support", not as a prioritisation result; drop headline claim 5 or reword it as a description. *Cost:* half a day.

### M10. Differential expression: definitions, designs and confounds need to be stated and tested (R3-18 to R3-22)
* **Definition drift.** `activation_responsive` is documented as "padj < 0.05 and |log2FC| ≥ 1 in any cyst-activation
  contrast" but is computed on five hard-coded contrasts of the 15 in `de_results.tsv`
  (`60_expression_join.py:35`). Over all 15 the numbers are 74 adhesome genes and 17.6 % of the genome instead of 38
  and 9.1 %. Which contrasts, and why those, must be in Methods; the union is not corrected across contrasts.
* **Mixed criterion.** The threshold is applied to the ashr-shrunken LFC while padj comes from the Wald test of
  LFC = 0. Either test against the threshold (`results(lfcThreshold = 1, altHypothesis = "greaterAbs")`) or use ashr
  s-values/lfsr; state which.
* **Replication unit.** Each activation library pools 4 cysts, n = 3 pools per group; whether pools come from different
  pigs is not recorded in `rnaseq_samples.tsv`. If all cysts come from one or two animals the inference is to those
  animals. State it; add host animal to the manifest if the source paper gives it.
* **Inferred pairing.** `~ cyst + group` pairs scolex and bladder wall by replicate number (`pairing_unit`), which the
  authors themselves call inferred. With six samples and four coefficients there are two residual degrees of freedom.
  Either obtain the pairing from the data depositors or remove the analysis; a wrong pairing is worse than none.
* **Host confound and contamination.** Racemose (human) vs vesicular (pig) is fully aliased with host; racemose r1
  carries 12 % human reads, and the quantification index has parasite-genome decoys but no host sequences, so human reads
  can be assigned to conserved parasite genes. Re-quantify the nine cyst-type runs with pig+human transcriptomes as
  decoys (≈ 1 h) and report how many of the 148 genes survive, or drop the contrast.
* **Outliers.** One replicate in each of POST TA+, POST TA−, EV TA− "sits apart". Give leave-one-out DE counts for the
  contrasts used.
* **Additivity.** `~ ta + phase` assumes no interaction; test it (LRT against `~ ta * phase`) and report.
* **Cross-study quantities.** TPM is compositional: an egg library with 3,500 detected genes and a cyst library with
  10,000 do not share a scale, so "2,766 TPM vs ≤ 0.13" is safe only because of its size (and because HISAT2 gives 0 RPM
  in cysts); `max_stage_group_CROSS_STUDY` is printed in the Tier-2 table of the brief and should not be.
*Cost:* 1–2 days including the re-quantification. No new data (pairing/animal information may need an e-mail).

### M11. Domain and topology evidence is not collected the same way for every protein (R3-23 to R3-26)
* **InterProScan on candidates.** 86 of 356 *T. solium* adhesome genes rest on InterPro member databases that were run
  only on pre-filtered candidates. The only estimate of prefilter recall is 9/10 in one 500-protein *T. solium* run
  (95 % CI ≈ 55–100 %). Recall in divergent comparators is unknown, and it enters every cross-species rate.
  *Resolve at no compute cost:* for human and pig, UniProt already provides InterPro cross-references — use them as
  truth and report prefilter recall per family; plus full InterProScan on 500 random proteins of two flatworm
  comparators (≈ 20 min each). Report recall with CI; if < 95 % for any family, widen the prefilter.
* **Uniform topology.** The Kyte–Doolittle threshold was calibrated on *T. solium* TMbed calls (docstring: 2.2; README:
  1.6 — one of them is wrong, the code uses 2.2) and then applied to all species. It misses 84/791 (10.6 %) of UniProt
  TM proteins in the human set against 6/117 (5.1 %) of TMbed TM proteins in *T. solium*
  (`topology_method_concordance.tsv`). Classes that need a TM segment (Ig/FnIII CAM-like) are therefore under-called
  more in hosts than in the focal species. Give the host/parasite ratios with UniProt/TMbed topology where both exist as
  a sensitivity row, or run TMbed on the 3 missing sets (GPU, after the search).
* **Signal peptides on wrong models.** One third of *T. solium* signal-peptide calls come from TMbed only; the
  conservative rule removes 35 of 217 surface candidates and 3 of 14 Tier-1 genes; 9/15 assessable OAF models have wrong
  exon boundaries. "Surface candidate" counts should be given as a range (182–217), not a number.
* **Versions.** InterPro 109.0 (InterProScan) and 111.0 (config check, UniProt cross-references used for the library
  labels) are both in use. Show that every InterPro accession in `config/adhesion_families.tsv` exists with the same
  member signatures in 109.0 (I could not: 39 of 70 never occur in any InterProScan output, most because they are
  Pfam-only entries, but IPR048285/IPR048286 need an explicit check).

### M12. "Single source of truth" is not yet true (R3-27 to R3-31)
* `synthesis_template.md` hard-codes at least 30 result-bearing numbers that are not in `key_numbers.tsv` (297
  contaminant sequences; 22 families; 37 controls; 457 background proteins; 7,896/7,896; 56–86 %; 10–20 loci at contig
  edges; 151 aa; 434-aa fusion, residues 1–119 and 130–434, 8 kb; "9 uncharacterised"; "two of the 14"; 13 OAF18-type
  loci; 8 members without locus and 4 loci failing the protein test; ~29 % over 126 aa; TSOL16 0.15 vs 82; ~1.5 %; 2.5×;
  196 columns; …). I checked nine of them against the tables and they are correct today; nothing keeps them correct.
* The module `SUMMARY.md` files still present superseded values (OAF 55, strict 167, surface 132, 43 parasite-specific
  genes, 54 members, 275-gene interim set) with no banner; five figures are drawn from superseded tables.
* "34 items were checked: 20 resolved here" counts the same issue (C03) eight times; the table shows 27 issues, 13
  resolved here. Resolutions are cut at 400 characters mid-word (C14).
* Two different *T. solium* rates appear in one paragraph of F1 (131.9 per 10k from 163 genes; the cross-species range
  uses 155 genes → 125.4) without saying so.
* `run_all.sh` runs `09_inventory_manifest.py` before `10_render_synthesis.py`, so a clean run publishes "SYNTHESIS.md
  MISSING" and a manifest without it; the checksum of SYNTHESIS in the manifest is always that of the previous pass.
*Resolve:* move every literal into `key_numbers.tsv` (the renderer already fails on unknown keys — add a lint that
fails on digits outside placeholders); regenerate or banner the module summaries; reorder the two steps and exclude the
manifest from its own inputs. *Cost:* 1 day.

### M13. Data availability: nothing is deposited or planned, and two inputs will not be retrievable (R3-32, R3-33)
* UniProt is fetched from `current_release` (01_data) and by REST queries (02_library). After 2027_01 neither returns
  2026_04. The library must be deposited, not described.
* Public RNA-seq was obtained through the NCBI mirror; 4 of 33 runs were never compared with ENA.
* There is no `CITATION`/README/licence statement for v2, no DOI, no data-availability text.
See §7 for the deposit list with sizes.

### M14. Most result-defining code has no tests (R3-36)
Tested: `03_search` helpers and the CPU two-pass path, `04_loci` chaining/locus rules, `join_loci.py`.
Not tested at all (see §5): the rules that produce every number in the brief. The "regression" in module 11
(7,896/7,896) re-executes module 08's own functions on module 08's own inputs; it shows the code is deterministic.

## 4. Minor concerns

Points R3-34, R3-35 and R3-37 to R3-41 in `points.tsv` correspond to items below and to §7.

1. **CAFE5** (`09_expansions_and_gene_table.py`): family p < 0.05 over 5,894 families without FDR (≈ 295 expected
   false positives); one global error model although completeness ranges 56–86 % and the authors find > 50 % of
   *T. solium*-branch calls to be split models; tree made ultrametric by an ad hoc mean-path-length scaling; a single
   run (CAFE5 optimisation is stochastic — no seed, no replicate λ). The docstring (line 9) says OrthoFinder's
   `make_ultrametric` was used, line 68 and the README say it was not. Not used for a headline claim; if any CAFE call
   is reported: BH across families, per-species error models, ≥ 3 runs, a dated or at least relaxed-clock tree.
2. **Host-similarity cut-offs "from the observed distribution".** The adhesome conclusion is robust (my grid, §2 row
   10); report the grid instead of one cut-off. The genome-wide "40 % without host homologue" moves from 36.6 % to
   47.8 % between E ≤ 1e-3 and 1e-10 and is inflated by short models (71 % of *T. solium*-specific genes < 100 aa); give
   it for proteins ≥ 100 aa as well.
3. **Shared-peptide null**: one shuffle (seed 20261211) and the null *maximum* as threshold; 2,338 genes exceed it. Use
   ≥ 100 shuffles and a quantile, or drop the flag; 39 adhesome genes "beyond the null" are mostly Gly-X-Y, as stated.
4. **OAF inclusion margin** (> 5 bits, BLAST bit scores of whole proteins): 14 of 294 members lie within 5–10 bits, and
   the same locus flips between annotations (C14). Give counts per species at margins > 0, > 5, > 10, > 20 and use a
   domain-level test; state why 5.
5. **IQ-TREE** command has no `-seed` (the run's seed, 886625, is in `oaf_fn3_tree.iqtree`); MAFFT `--thread 4` and
   IQ-TREE `-T 4` are not guaranteed bit-reproducible. Record seeds in the command.
6. **Salmon**: no inferential replicates (`--numGibbsSamples`), `--gcBias --seqBias` on libraries with 1.5 % mapping;
   12,459 quantified genes include 111 non-translating models while percentages are described against 12,356
   (42.8 % vs 42.7 %).
7. **ENA spot check**: first 100 k reads only, 29/33 runs; finish it or state that integrity rests on the NCBI `.sra`
   md5 and spot counts.
8. **tau** over three groups (cyst types) or four (activation) is too coarse to interpret; keep it out of tables.
9. **Isolate variation**: the 28 "Mexico vs Peru" comparisons are 14 loci × 2 Peruvian assemblies that share a worm;
   the conclusion ("not resolvable") is right, the denominator should be 14.
10. **Code duplication presented as reuse**: `03_recompute_adhesome.py::comparative` is a copy of
    `50_comparative.py` minus the completeness adjustment; README says rules are "reused, not reimplemented".
    `intlib.load_module08_rules` `exec`s parsed source of another script — works, but any edit to module 08 silently
    changes module 11.
11. **Known documentation errors left in place** because "module 08 cannot be edited" (C06 egg-detection docstring; KD
    threshold; `make_ultrametric`). They must be fixed before release.
12. **Channels**: `defaults` is listed in `env_adhesome-tmbed.yml` and `environment.adhesome-ortho.yml`; use
    `nodefaults` (licence terms of the Anaconda channel) as the other files do.
13. **Mixed precision** in the brief ("68.3–70.83 %", "OR 1.427").
14. **Compleasm lineage**: genome mode gives 68–71 % for all four assemblies with metazoa_odb12; say explicitly that
    this is a property of the lineage set for flatworms (missing BUSCOs are largely real losses) or the reader will read
    "30 % of the genome missing".
15. **Legacy GPU test** runs whenever `nvidia-smi` is present; the v2 tests gate GPU use behind `ADHESOME_RUN_GPU=1`.
    On this machine the documented `pytest` starts a GPU job next to the production search.

## 5. Untested or unvalidated critical paths

| Path | What depends on it | Tested? | Minimum needed |
|---|---|---|---|
| `01_data/build_proteomes.py` (longest isoform, internal-stop exclusion, gene↔protein maps) | every denominator | no | fixture GFF3 + FASTA with isoforms, internal stops, missing parents |
| `01_data/fcs_clean.py` | 297 sequences removed | no | fixture report with EXCLUDE/TRIM |
| `02_library/04_assemble.py` primary-family rule; `05_cluster.py` protected sequences | library labels → locus families | invariants only (`07_validate.py`) | unit tests of the precedence rule on hand-made records |
| `05_domains/pfam_scan.py` clan-overlap resolution | 249 Pfam-GA genes | no | compare with `pfam_scan.pl` on 200 proteins |
| `08_adhesome/30_assign_families.py`, `40_topology_classify.py` (`topo`, `surf`, `arch_class`, strict/permissive) | 356/163/217/131 and all cross-species counts | no (module 11 re-executes the same code) | table-driven tests: one hand-checked protein per rule, incl. GPI-vs-TM, incomplete N-terminus, receptor-PTP fragment |
| `09_orthology/orthlib.py` phyletic rules, `08_host_similarity.py` classes | C3, C4, F4 | no | toy orthogroup table; boundary cases of the class rules |
| `10_antigen_family/04b_family_members.py`, `06_call_loci.py`, `08_curate_tsol.py` | OAF counts, loci, curated models | no | the 4 cDNA-supported genes as fixtures (expected exon structure) |
| `06_expression/05_summarise.py` (tau, detection), `04_tximport_deseq2.R` contrasts | F5, C5 | no | tiny count matrix with known contrasts |
| `07_run/validate_loci.py`, `locus_domains.py` | `high_confidence`, all locus numbers | no | run on the synthetic set; assert control rows |
| `11_integration/01`–`10` except `join_loci.py` | crosswalk, tiers, key numbers | no | at least: tiers on a 10-row master; crosswalk relations on 5 hand-made gene pairs |
| Saturation rule on c50 | completeness of the search | proxy only | M4 |
| Locus calling on real genes | all pending results | synthetic only | M5 |
| Low-complexity filter after `--mask 0` | false loci | 1 decoy | M5 item 4 |
| GPU path of `run_translated_search.sh` | production | frozen fixture; GPU test skipped by default | run `ADHESOME_RUN_GPU=1 pytest tests/v2` once after the search and archive the log |

## 6. What the Methods will have to state (currently undocumented or scattered)

* Exact release and retrieval date of every input, including UniProt 2026_04 by `current_release`, WBPS19, Pfam 39.0,
  InterPro 109.0 **and** 111.0 and what each was used for, compleasm lineage date, ProtT5 weight revision.
* The MMseqs2 build (commit, CUDA version, GPU), every module's parameter line (they are in `logs/search.log` — cite
  the file in the deposit), the two-pass rule with K, both fractions and the per-data-set saturation counts.
* That E-values are per ORF; the bit-score equivalents of the thresholds; the database size.
* The anchor/member distinction, chaining parameters, the three tandem-split conditions, the family vote, each QC flag
  with its threshold and where the thresholds came from (pilot slice).
* InterProScan candidate selection (routes a–f), its measured recall, and the T. solium-only route (d).
* Topology rules: which tool on which species (`adhesome_method_coverage.tsv`), the KD fallback and its calibration.
* OAF rule: seeds, HMMs, background set, margin, the fact that it is a whole-protein test; Z used.
* DE: design formulas, the five contrasts used downstream, filtering (`≥ 10 counts in ≥ min group size`), shrinkage,
  thresholds, pooling, pairing, exclusions.
* Which 12 curated models replaced WBPS models and by what rule.
* Not recorded as a command anywhere I could find: the StringTie runs (given only as a README line with `<RUN>`), the
  `--minScoreFraction 0.5/0.3` re-mapping experiment quoted in the module-06 QC table, the BLAST check of unassigned egg
  reads (`contamination_checks/` holds output only), the 500-protein InterProScan timing/sensitivity run, the c50/c70
  pilot comparison (180/183 loci) and the Swiss-Prot bench runs whose outputs are no longer in `data/`.
* Figures. Every existing figure has a script and a tidy data file (modules 08, 09, 10: `*.data.tsv`/`*_data.tsv`;
  module 06: `sample_pca*.tsv`), which is good. Still open: five figures must be regenerated from the canonical tables
  (the brief says so) and their scripts read module-08/09 tables, not `results/integrated/`; proposed Fig. 1 and Fig. 5
  do not exist; `sample_pca_correlation.png` exists only as PNG; modules 05, 07 and 10 have no `run_all.sh`, so the
  module-10 figure scripts are invoked only by a README line.

## 7. Ordered list of changes for a publication-grade repository and deposit

**A. Before the running search finishes (no interference with it)**
1. Commit the v2 tree on `redesign` as is (R3-01). Add to `.gitignore`: `results/integrated/work/`, `reviews/**/scratch/`,
   `data/topology/predgpi/` (a nested third-party git repository that currently escapes `data/**` and would be added as
   a gitlink). Compress or leave out `results/expression/de_results.tsv` (43 MB) and the count/TPM matrices — deposit
   them instead.
2. Record sha256 of every script used by the driver in the run directory.

**B. Repository structure**
3. Move the 2024 pipeline (`src/`, `analysis/`, `scripts/`, `tests/*.py`, `notebooks/`, `data/demo`, `data/README.md`,
   `data/datasets.json`, `config/parameters.json`, top-level `environment.yml`, `requirements.txt`) under
   `legacy/2024/` or to a tagged release `v1.0.0` and delete it from the default branch.
4. Rewrite `README.md`, `CITATION.cff`, `pyproject.toml` (currently: 2024 title, version 1.0.0, date 2025-01-01,
   BLASTX keywords, `testpaths = ["tests"]` which runs legacy tests). Add `LICENSE` statement for data products
   (CC BY 4.0) next to MIT for code.
5. One workflow entry point with a DAG (R3-02), one `envs/` directory, tools from `PATH`, no absolute paths, a
   `--threads`/`--gpu` interface, and a 5-minute demo on the synthetic set that exercises 03→04→07→11.
6. CI (GitHub Actions): `pytest tests/v2 workflow/*/tests` on CPU, the number-literal lint for the synthesis template,
   and a re-run of module 11 on a small frozen input bundle with checksum comparison.
7. Tests for the paths in §5.

**C. Correctness and reporting**
8. M3 (bit scores / fixed Z), M7 (drop p/q/z; fix the z sentence), M8, M9, M10, M12.
9. Fix the documented-but-unfixed errors (C06, KD threshold, `make_ultrametric`, "any activation contrast").
10. Banner or regenerate module SUMMARYs and the five figures.

**D. Validation on the real run** — M4, M5, M6 with the numbers reported in a supplementary validation table.

**E. Deposit (Zenodo; one record per block keeps each under 50 GB)**

| Block | Content | Size now | Note |
|---|---|---|---|
| Library | `library_metadata.tsv.gz` (accession, sequence sha1, labels), `library_main.fasta.gz`, `library_c{90,70,50}_members.tsv.gz`, `library_c50.fasta.gz`, `self_set.fasta` + metadata, `manifests/library_*`, `data/library/queries/*.acc.txt.gz` | ≈ 1.3 GB | UniProt is CC BY 4.0: redistribution allowed with attribution and release statement |
| Search results | per assembly: `hits.tsv.gz`, `saturation.tsv`, `orf_saturation.tsv.gz`, `run.params`, `logs/`, `versions.txt`; the alignment resultDBs only if size allows (≈ 5 GB per genome) | ≈ 2–20 GB | resultDB lets readers re-extract columns without a GPU |
| Loci | `data/loci/<ds>/*` incl. `loci_final.tsv`, chains, QC, params; mito contig lists | < 1 GB | |
| Gene-level tables | `results/` complete, incl. Pfam per-domain tables now git-ignored (181 MB), InterProScan TSVs (`data/interpro/*.ips.tsv.gz`, 10 MB), topology predictions (DeepSig/TMbed/PredGPI outputs), `data/interpro/adhesome_work/` | ≈ 0.5 GB | these are inputs of module 11 and are not in git |
| Orthology | OrthoFinder `Orthogroups/`, species trees, gene trees of the OAF orthogroups, DIAMOND host tables, CAFE input/output | ≈ 0.3–2 GB | full `WorkingDirectory` not needed |
| OAF | curated GFF3/FASTA (already in `results/`), HMMs, seed alignments, tree files, HISAT2 junction tables (not BAMs) | < 0.1 GB | |
| Expression | salmon `quant.sf` per run, tximport matrices, `de_results.tsv`, QC tables | ≈ 0.3 GB | raw reads stay in SRA/ENA; list run accessions with md5 |
| Code | GitHub release archived to Zenodo, with the lock files | small | cite DOI in `CITATION.cff` |

Third-party licences: all tools are used as external programs (GPL-3: PredGPI, DeepSig, salmon, OrthoFinder, HISAT2;
no academic-only tool is used, which is to the authors' credit and should be said in Methods). Do not redistribute the
PredGPI clone or the InterProScan data in the repository; give commit/URL/md5.

**F. Text** — data-availability and code-availability statements with DOIs; a reproducibility table (stage, command,
environment, wall time, hardware).

## 8. What I could not check, and one disclosure

* Anything locus-level (modules 03/04/07 on real data): the search is running; `data/loci/` is empty; the pilot outputs
  are no longer on disk. I reviewed code, READMEs and tests only.
* Modules 01, 02, 05, 06 (download, quantification), 08 (InterProScan, DeepSig, TMbed, PredGPI), 09 (OrthoFinder, CAFE)
  and 10 (searches, HISAT2, phylogeny) were **not re-run** — hours to days of compute and network access. For these I
  checked that the result tables are internally consistent with the summaries and with each other.
* Whether IPR048285/IPR048286 and the other config accessions exist unchanged in InterPro 109.0.
* GPU determinism of the search across runs or hardware.
* Whether deposited-sequence licences of the published antigen GenBank records restrict redistribution (they should not).
* **Disclosure.** Running the repository's default `pytest` (to see what a newcomer would get) collected the legacy
  test `tests/test_mmseqs_gpu.py::test_mmseqs_gpu_end_to_end_pipeline`, which tries a real GPU search. It ran inside my
  read-only sandbox, where no CUDA device is visible, and aborted in < 1 s with "no CUDA-capable device is detected";
  no GPU work was started and the production driver (PID 1132378) was unaffected. Nothing outside
  `reviews/round1/reviewer3/` was written.
