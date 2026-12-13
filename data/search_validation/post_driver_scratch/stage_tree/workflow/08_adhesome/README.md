# workflow/08_adhesome — gene-level adhesome of *T. solium* and 14 comparator gene sets

Replaces the HSP-count tables of the 2024 draft (old Tables 2–7) with a per-gene,
domain-defined adhesome: family assignment from Pfam **and** InterPro member databases,
a homology-defined taeniid oncosphere-antigen family, topology / surface exposure, rule-based
architecture classes, a comparative analysis across the 15 one-protein-per-gene sets, and the
expression join for *T. solium*. Results are in `results/adhesome/` (see `SUMMARY.md` there
and `results/adhesome/data_dictionary.tsv`). Large intermediates are in `data/interpro/` and
`data/topology/` (git-ignored).

## Re-run

```bash
cd <repo root>
# environments (spec + explicit lock files in this directory)
conda env create -n adhesome-ipr    -f workflow/08_adhesome/env_adhesome-ipr.yml      # openjdk 17, python, perl (InterProScan)
conda env create -n adhesome-deepsig -f workflow/08_adhesome/env_adhesome-deepsig.yml # DeepSig 1.2.5 (+ python 3.8 for PredGPI)
conda env create -n adhesome-tmbed  -f workflow/08_adhesome/env_adhesome-tmbed.yml    # TMbed 1.0.2 + torch (pip list: *.pip_freeze.txt)
bash workflow/08_adhesome/run_all.sh      # resumable end to end
```

`run_all.sh` order and what each step does:

| step | script | env | what |
|---|---|---|---|
| 0 | `00_install_interproscan.sh` | adhesome-ipr | download InterProScan 5.78-109.0 (EBI, md5-verified), extract, `setup.py` HMM indexing |
| 1 | `03_fetch_annotations.sh` | – | UniProt REST (UP001732900, UP000005640, UP000008227; release 2026_04), InterPro API member lists of the config InterPro entries, PANTHER prefilter HMMs (hmmfetch) |
| 2 | `10_run_deepsig.sh` | adhesome-deepsig | DeepSig (euk) on all 15 proteomes |
| 3 | `11_run_compleasm.sh` | adhesome | compleasm 0.2.10 `protein` mode, metazoa_odb12 (672 BUSCOs) |
| 4 | `12_run_predgpi.sh` | adhesome-deepsig | PredGPI (GitHub BolognaBiocomp/predgpi @35ac137) on all 15 proteomes |
| 5 | `20_onco_antigen_homology.py` | adhesome | phmmer of 30 FnIII-like oncosphere-antigen controls vs every proteome |
| 6 | `30_assign_families.py` | adhesome | family × evidence per gene (first pass: Pfam + antigen) |
| 7 | `02_select_ips_candidates.py` | adhesome | InterProScan candidate set (see below) |
| 8 | `01_run_interproscan.sh` | adhesome-ipr | InterProScan on the candidates, 500-protein chunks, `-cpu 6`, fully local (`-dp`) |
| 9 | `30_assign_families.py` | adhesome | final family assignment incl. InterProScan |
| 10 | `13_run_tmbed.py` | adhesome-tmbed | TMbed on the permissive adhesome proteins (GPU, guarded) |
| 11 | `40_topology_classify.py` | adhesome | topology, architecture strings, architecture classes, strict/permissive |
| 12 | `50_comparative.py` | adhesome | counts, completeness, artefact checks, LEGACY fixed-threshold `call` (no tests any more) |
| 12a | `05_cluster_mlig.sh` | adhesome | *M. lignano* 95 % identity clusters (MMseqs2, 1 thread) — species policy |
| 12b | `06_mlig_policy_summary.py` | adhesome | cluster sizes; single-copy test on the 549 single-copy orthogroups |
| 12c | `07_flatworm_core.py` | adhesome | leave-one-out flatworm core set (OrthoFinder N2 HOGs) → `flatworm_core_completeness.tsv` |
| 12d | `04_ips_ascertainment_sample.py`, `04_run_ips_ascertainment.sh`, `04b_fetch_uniprot_xrefs.sh` | adhesome / adhesome-ipr | InterProScan-prefilter ascertainment: 2 × 500 random non-candidates (`-cpu 1`), UniProt signature cross-references |
| 12e | `51_comparative_effects.py` (+ `comparative_lib.py`) | adhesome | counts v2 with all denominators, descriptive effects, Dollo/Wagner on the species tree, call stability |
| 12f | `53_withdrawn_statistics.py` | adhesome | documents why MWU p/q, z and Cliff's δ were withdrawn |
| 12g | `55_ips_ascertainment.py` | adhesome | prefilter recall (UniProt truth) + miss rate in random non-candidates + upper-bound call check; then 51 again |
| 12h | `52_outgroup_polarity.py` | adhesome | outgroup polarity of the depletions on agent A's Pfam-only layer (+ *M. lignano* clusters), 19-tip Dollo/Wagner on both topologies |
| 12i | `51_comparative_effects.py --extra-only … --out-prefix pfam_only` | adhesome | the Pfam-only layer through the same stability rules (InterProScan-independent) |
| 12j | `56_depletion_decision.py` | adhesome | decision table for every depletion statement → `depletion_statements_decision.tsv` |
| 12k | `57_panel_same_rules.py` | adhesome | host-interface panel through the same rules → `results/host_interface/panel_calls_same_rules.tsv` (+ SUMMARY section 8) |
| 13 | `60_expression_join.py` | adhesome | expression columns for *T. solium*; egg RNA evidence and activation flags are READ from module 06 (round 1, see "Expression flags" below) |
| 14 | `70_build_outputs.py` | adhesome | master table and summary tables |
| 15 | `80_figures.py` | adhesome | Figures 1–4 (PNG/PDF + plotted data) |
| 15a | `82_fig_counts_on_tree.py` | adhesome | counts on the species tree (OAF, oncA-like, every family that ever had a call) |
| 16 | `90_manifest.py` | adhesome | `manifests/adhesome_outputs.tsv`, `adhesome_method_coverage.tsv`, `adhesome_tool_versions.tsv` |

All Python reading downloaded files runs with `python -I`; heavy steps run under `nice -n 10`
with ≤ 8 threads in total.

## Tool versions

| tool | version / data | used on |
|---|---|---|
| Pfam (from `workflow/05_domains`) | Pfam 39.0, GA cut-offs, clan-resolved; sub-GA table | all 15 sets |
| InterProScan | 5.78-109.0 (InterPro 109.0): SMART 9.0, PROSITE profiles 2026_01, CDD 3.21, CATH-Gene3D 4.3.0, SUPERFAMILY 1.75, PANTHER 19.0 (its own Pfam 38.2 was not used) | candidates of all 15 sets (9,377 proteins, incl. human and pig) |
| pyhmmer / HMMER | 0.12.3 / 3.4 engine | antigen phmmer, SMART/PANTHER prefilter |
| DeepSig | 1.2.5 (bioconda), eukaryote model | all 15 sets, whole proteomes |
| TMbed | 1.0.2 (GitHub tag v1.0.2), ProtT5-XL-U50 half-precision encoder (HuggingFace `Rostlab/prot_t5_xl_half_uniref50-enc`), torch 2.15 | permissive adhesome proteins of T. solium (both annotations) and 9 comparator flatworm sets (`manifests/adhesome_method_coverage.tsv`); not S. mediterranea, M. lignano, hosts (GPU busy) |
| PredGPI | GitHub BolognaBiocomp/predgpi commit 35ac137 (GPL-3), default model | all 15 sets |
| compleasm | 0.2.10, metazoa_odb12 (2026-05-22) | all 15 sets |
| UniProt | release 2026_04 (REST, 10 Nov 2026 deployment) | cross-check (T. solium), TM for hosts |
| InterPro API | InterPro 111.0 (entry → member signatures only) | prefilter model choice; signature-level truth set of the ascertainment check |
| MMseqs2 | 20.ae60e (env `adhesome`), `easy-cluster --min-seq-id 0.95 -c 0.8 --cov-mode 0 --threads 1` | *M. lignano* species policy |
| OrthoFinder output | 3.2, `Results_ultrasens` (workflow/09_orthology) | flatworm core set, species tree |
| python stack | python 3.11, pandas 3.1.2, numpy 2.4.6, scipy 1.17.1, statsmodels 0.15.0, matplotlib 3.11.2 | 51/52/53/55/82 |

## Method details and decisions

### InterProScan: why candidates, not whole proteomes
A 500-protein timing test of `tsol_wbps` on this shared machine (load average 40–70 on 24 cores,
6 InterProScan workers at `nice 10`) took 550 s with all seven analyses (incl. Pfam), 456 s for
SMART + PROSITE profiles + CDD and 215 s for Gene3D + SUPERFAMILY, i.e. ≈1.1–1.3 s per protein:
≈ 75 h for the ≈250,000 proteins of the 15 sets, ≈ 63 h for the 13 flatworm sets. The EBI
pre-calculated match lookup service did not answer for 5.78-109.0 ("Could not determine server
version"), so it could not be used to shortcut; all runs are fully local (`-dp`).
InterProScan was therefore run on a **candidate set** chosen uniformly for every species
(`02_select_ips_candidates.py`):
(a) SMART 9.0 prefilter — the 24 SMART HMMs (taken from the InterProScan data directory) whose
InterPro entries are config families, pyhmmer `hmmsearch`, domain i-E ≤ 1 (lenient; the final
call is always InterProScan's own SMART post-processing); (b) any Pfam GA or sub-GA hit to a
config family; (c) any phmmer hit (E ≤ 0.01) to the antigen controls; (e) PANTHER 19.0 family
HMMs of the five PANTHER-only config entries (catenins, plakophilin/δ-catenin, CTNNAL1, claudin,
integrin β), E ≤ 1e-5; (f) any Pfam GA domain of clans CL0001 (EGF) or CL0056 (C-type lectin).
For *T. solium* WBPS only, (d) all DeepSig-SP proteins were added (secretome), to catch divergent
secreted domains; genes that reached InterProScan **only** by (d) and rest on InterPro evidence
alone are flagged `uniform_pipeline = 0` and excluded from cross-species counts.
Sensitivity of the prefilter: originally estimated from one 500-protein full run of *T. solium* (9/10
non-Pfam config matches in the candidate set; 95 % CI 55–100 %); re-estimated in revision round 1 —
see "InterProScan prefilter ascertainment (R3-23)" below.
Analyses: SMART, ProSiteProfiles, CDD, Gene3D, SUPERFAMILY, PANTHER; `-iprlookup -dra`.
SUPERFAMILY never maps to a config InterPro entry (checked over all 15 outputs). Gene3D mostly maps to
homologous-superfamily entries the config excludes (IPR013783 Ig-like fold, IPR036116 FnIII superfamily),
**but** G3DSA:2.60.220.50 integrates into IPR046338 (GAIN domain superfamily), a config accession of
`adhesion_gpcr`: 168 Gene3D matches in the 15 outputs do assign that family (the earlier statement that
Gene3D/SUPERFAMILY never assign a family was wrong for this one entry).

### Evidence levels and family assignment (`30_assign_families.py`)
(If InterProScan output for a host were missing, the script falls back to the InterPro cross-references of
the UniProt entries and labels the run `uniprot_fallback`; in the final run all 15 sets have InterProScan
output and the fallback was not used.)
`pfam_ga` > `ipr_other` (non-Pfam member DB whose integrated InterPro entry is a family's
InterPro accession) > `antigen_hom_strong` > `antigen_hom_weak` > `pfam_subga`. Multi-label
family set + one additive `primary_family` (config precedence among high-confidence families).
Name-only families (`cam_named`, `lectin_other`) cannot be assigned to gene models.

### Taeniid oncosphere-antigen family (`20_onco_antigen_homology.py`)
Controls = all accessions of `workflow/02_library/positive_controls.tsv` except those annotated
"NOT an FnIII protein" (Tso22 troponins, Q8MUH7 Taeniidae antigen, TSO1 zinc finger): 30 sequences
(22 T. solium from `data/library/self_set.fasta`, orthologues from `library_main.fasta.gz`).
phmmer (pyhmmer, BLOSUM62, Z = 250,000) of every control against every proteome; best control per
target. Member (strong): full-sequence E ≤ 1e-5 **and** best-domain E ≤ 1e-3 **and** ≥ 40 % of the
control covered; weak: same E-values, < 40 % coverage. The domain-E criterion removes human/pig
receptor-PTP-type hits whose full-sequence E comes from summing many weak FnIII matches (best
human/pig hit: full E 5e-13 but domain E 0.31). Caveat: the controls are taeniid proteins, so
homology search is biased toward finding members in Taeniidae; distant non-taeniid homologues
(e.g. *Mesocestoides*) are found only partially. The family includes the "oncosphere antigen A"
(P22080, *H. taeniaeformis*, Pfam fn3 ×2)-like 2×FnIII paralogues; the dedicated antigen-family
analysis (`results/antigen_family/`) supersedes this definition for the family itself.

### Topology (`10/12/13`, `40_topology_classify.py`)
SP: DeepSig and TMbed (≥ 1 tool = `sp_call` yes; conservative variant: both tools, or one + UniProt
SignalP). TM: TMbed (H/h helices, B/b strands outside the SP; a C-terminal hydrophobic segment
within 40 aa of the end of a PredGPI-positive protein is the GPI signal). Hosts: UniProt TRANSMEM
(curated/Phobius) because TMbed was not run on them; any protein without TMbed or UniProt TM falls
back to a Kyte–Doolittle hydropathy scan (19-aa window, mean ≥ 2.2, first 30 aa ignored; the threshold was
calibrated on *T. solium* TMbed calls — see the `kd_segments` docstring; the textbook value is 1.6) — `tm_source` records which.
GPI: PredGPI ≥ 0.70 (FPR ≤ 0.005) and a predicted SP. SignalP 6, Phobius, TMHMM, DeepTMHMM and
NetGPI need licence forms and were not used (InterProScan's bundled `bin/phobius`, `bin/tmhmm`,
`bin/signalp` directories are empty placeholders). No protein sequence was sent to any web service.
TMbed GPU policy: each batch starts only when `nvidia-smi` reports < 70 % utilisation and > 6 GB
free (shared with GROMACS, a basecalling server and an MMseqs2-GPU search); proteins > 1500 aa are
predicted in 1200-aa windows (1000-aa step); identical sequences (e.g. `tsol_gb` vs `tsol_wbps`) are
predicted once.

### Architecture classes and strict / permissive (rules in `40_topology_classify.py` docstring)
Permissive = ≥ 1 non-legacy family at any evidence level. Strict = ≥ 1 high-confidence family
(pfam_ga / ipr_other / antigen_hom_strong) **and** class ∈ {taeniid_onco_antigen, adhesion_gpcr,
classical_cam, ecm_component, lectin, junction_cytoplasmic}. Not strict: receptors with
adhesion-type ectodomains (with or without catalytic domains: RTKs, receptor PTPs, Notch/Delta,
LDLR-like, semaphorins), secreted single-module proteins (often proteases), intracellular proteins
with promiscuous modules (titin/twitchin-like, VWA in proteasome/Sec23), and `uncertain`.

### Comparative counts and the legacy call (`50_comparative.py`)
Rates per 10,000 gene models (and per 10k / BUSCO complete fraction in `family_counts_by_species.tsv`);
log2 ratio of mean Taeniidae (7) vs mean other-flatworm (5) rates (pseudo-count 0.5 per 10k). The column
`call` of `comparative_stats.tsv` is the **legacy** fixed-threshold rule (expanded = every Taeniidae rate
above the maximum of the other flatworms and log2 ratio ≥ 1; depleted = log2(Taeniidae / free-living) ≤ −1
and log2(Taeniidae / hosts) ≤ −1), kept for continuity because `workflow/11_integration` reads it; it is
**superseded** by `call_stability.tsv` (below). The Mann–Whitney U / BH q, the z-score of *T. solium*, Cliff's
δ and the `tsol_outlier` flag were **removed** in revision round 1 (R1-26, R3-12, R1-15, R3-13): with 7 vs 5
gene sets the smallest exact two-sided p is 2/792 = 0.0025 and the smallest BH q a single separated family
can reach is 0.0505 (20 families per definition); scipy mixed exact and tie-corrected asymptotic p-values in
one BH family; and a pattern present in all seven Taeniidae is one gain on one branch (effective n = 1).
`53_withdrawn_statistics.py` writes `results/adhesome/withdrawn_statistics.tsv`, which documents this
arithmetic and must not be quoted as a result. Artefact checks: `tsol_wbps` vs `tsol_gb` counts;
consecutive same-family genes on a contig ≤ 20 kb apart, flagged as possible split models when ≥ 1 lacks an
initiator Met or both are < 60 % of the family median length in the other Taeniidae.

### Species policy (R1-24; `species_policy.tsv`)
One row per gene set with its role in each comparison (`taeniidae_vs_other_flatworms`,
`parasitic_vs_freeliving`, `host_control`, `artefact_check_only`, `outgroup_pfam_only`). Rules used everywhere
from round 1 on: (i) ***M. lignano*** enters as **95 % identity clusters** (`05_cluster_mlig.sh`: MMseqs2
`easy-cluster --min-seq-id 0.95 -c 0.8 --cov-mode 0`, one representative per cluster; 49,013 genes →
25,598 clusters, 11,547 singletons, max 18 members); a cluster is a member of a family if ANY member gene is
(strict: if any strict member gene carries the family as high-confidence); denominator = number of clusters;
count tag `mlig_c95` (the raw gene set stays in the tables as `mlig`, record only). (ii) Every contrast that
involves free-living flatworms is **also computed without *M. lignano*** (*S. mediterranea* alone); a call must
hold under both. (iii) `tsol_gb` never enters a comparison. (iv) Hosts are a control, never "other flatworms".
(v) Outgroups (mgig, lgig, ctel, gsal, fhep/csin) enter only the Pfam-only layer (`52_outgroup_polarity.py`).
Why collapse and not drop: *M. lignano* is the only macrostomorphan; its 79 % duplicated BUSCOs are at least
partly biological — a recent whole-genome duplication has been reported (Zadesenets et al. 2017, Sci Rep;
Wasik et al. 2015, PNAS, describe the genome; *we have not re-checked these references in round 1 — verify
before citing*). Clustering at 95 % removes near-identical/allelic redundancy, not WGD paralogues: of the 549
root orthogroups that are single-copy in all 13 other species, *M. lignano* is single-copy in 15 raw and in
360 after collapsing; 160 stay multi-copy (paralogues < 95 % identical), 29 have no *M. lignano* gene
(`data/orthology/mlig_clusters/mlig_policy_summary.json`).

### Denominators and the flatworm core set (R1-25, R1-27; `07_flatworm_core.py`)
Every family count in `family_counts_by_species_v2.tsv` has: absolute count; per 10k gene models; per 10k /
BUSCO complete fraction (`per_10k_complete_adj`, metazoa_odb12 C); per 1,000 complete BUSCOs
(`per_1k_busco_complete` = count / (C × 672) × 1000; does not depend on gene-model number); per 1,000 complete
flatworm-core HOGs (`per_1k_core_complete` = count / n_core_complete × 1000; NA for hosts and `tsol_gb`).
Flatworm core: OrthoFinder Platyhelminthes-level HOGs (`N2.tsv`) of the 11 flatworm sets without *M. lignano*.
For each focal set X the core is defined **leave-one-out**: HOGs single-copy in ≥ 9 of the OTHER 10 sets
(2,201–2,707 HOGs); X is then scored complete / duplicated (≥ 2 genes) / fragmented (one gene < 0.6 × median
length of the other sets' members) / missing; complete_SD = complete + duplicated (BUSCO-style C). The
all-11 version (single-copy in ≥ 10 of 11; 2,147 HOGs) is given for reference; *M. lignano* is scored against
it raw and cluster-collapsed. Caveats: the same annotations define and are judged by the core (leave-one-out
removes only the focal set; errors shared by related annotations, e.g. the four *Taenia* sets, remain);
fragmentation is inferred from length ratios only; split gene models whose pieces stay in one HOG count as
"duplicated" (possibly part of the 190 of 2,302 "duplicated" core HOGs of *T. solium*; not checked), pieces
placed in other HOGs as "missing".

### Descriptive comparison and counts on the tree (R1-26, R3-12, R1-15, R3-13; `51_comparative_effects.py`)
Input: the per-gene all-species table (`--genes-table`; default the canonical
`results/integrated/work/all_species_adhesome_canonical.tsv`, else the module-08 table) and the membership
tables `--oaf-members` (default `results/antigen_family/proteome_family_members.tsv`) and `--onca-like`
(default `results/antigen_family/proteome_oncA_like.tsv`): a gene is counted in `taeniid_onco_antigen` iff it is
in the OAF table, in `oncA_like_FnIII_group` iff it is in the oncA-like table (membership count, identical for
strict and permissive by construction); `fn3_excl_onco_antigen` and the new `fn3_excl_oaf_and_oncA_like` follow.
Paths and md5 of the inputs are recorded in `comparative_effects.run.json`.
**Membership version.** PRIMARY = the frozen membership (`config/frozen/`, read only through
`workflow/lib/family_membership.py`; `--membership current`; S3-04);
BASELINE = `--membership round0` (named version: the round-0 snapshot), from which the
canonical per-gene table was built, written with `--main-prefix membership_round0.`; the count regression against
`results/integrated/family_counts_by_species_canonical.tsv` is checked on the baseline (1,770/1,770 identical;
the primary run differs in the 80 OAF / oncA-like / FnIII / ALL_ADHESOME rows, as expected). Rules for genes whose
membership differs from the per-gene table (`comparative_lib.apply_membership`): (a) members carry the OAF label
and the OAF architecture class (strict, primary family OAF) — the module-08/11 class rule, under which all 294
round-0 members of the canonical table are strict; (b) members missing from the per-gene table (19 in round 1) are
added as OAF-only genes, strict, and enter ALL_ADHESOME (permissive and strict); their other domain families await
the integration rebuild; (c) former members lose the label and leave the adhesome if no other family remains (4 in
round 1, all OAF-only), otherwise stay non-strict with their other families; (d) `OAF_oncA_mixed` genes (24, in
both tables) count in the OAF row AND the oncA-like row and in neither `fn3_excl_*` row; (e) the oncA-like row is
the membership-table count (identical for strict and permissive; 10 round-1 oncA-like members are not in the
per-gene table and enter only that row). Every affected gene: `membership_changes.tsv` (and
`membership_round0.membership_changes.tsv`). Regression check: the absolute
counts reproduce `results/integrated/family_counts_by_species_canonical.tsv` for all 1,770 family × species ×
definition × mode rows (`family_counts_v2_regression.tsv`; the 150 new rows are `mlig_c95` and the new derived
row). `comparative_effects.tsv` (one row per family × definition): counts per gene set; range and median per
clade (Taenia, Taeniidae, other cestodes, trematode, free-living, hosts) for counts and every denominator; log2
ratios of clade means (Taeniidae / other flatworms, Taeniidae / free-living, Neodermata / free-living — each
with *M. lignano* collapsed, excluded and raw — and Taeniidae / hosts) under every denominator; *T. solium*'s
rank among the 7 Taeniidae and the 4 *Taenia* with its value and the range of the others (replaces every
z-score); the presence pattern ("present in a/7 Taeniidae, b/2 other cestodes, …"); Dollo and Wagner summaries.
No p, q, z or Cliff's δ. Tree reconstruction (pure Python, `comparative_lib.py`) on the 14-taxon host-rooted
OrthoFinder tree (`results/orthology/species_tree_inferred.nwk`; *M. lignano* = clusters): Dollo parsimony for
presence/absence (one gain at the MRCA of the present tips, losses on the minimal set of branches below it)
and Wagner (linear-cost) parsimony for absolute counts by Sankoff dynamic programming, reporting for each node
the range of states that occur in any most-parsimonious reconstruction and one chosen reconstruction (root =
lowest optimal state, each child the optimal state closest to its parent) →
`tree_count_reconstruction.tsv`, `figures/fig_counts_on_tree.*`. What parsimony on 14 tips can and cannot
show: it places a minimal number of gains/losses on branches and shows that the OAF pattern is ONE gain (on the
Taeniidae stem, N7); it cannot date events, cannot polarise anything at the root (host vs flatworm branch:
the root state is ambiguous whenever hosts and flatworms differ — see the MPR ranges), ignores annotation
error (a missing gene model looks like a loss) and gives no uncertainty measure. The same CLI runs on any tree
and long counts table (`51_comparative_effects.py tree --tree … --counts …`, e.g. agent A's 20-taxon tree;
`--extra-counts FILE --out-prefix P` pushes the host-interface panel or the Pfam-only outgroup counts through
exactly the same rules).

### Stability of depletion / expansion calls (R3-14; `call_stability.tsv`)
The legacy rule is evaluated under every combination of: denominator ∈ {per 10k genes, per 10k / BUSCO C,
per 1,000 complete BUSCOs, per 1,000 complete flatworm-core HOGs (host arm: per 1,000 complete BUSCOs, because
no flatworm core exists for hosts)} × *M. lignano* ∈ {collapsed, excluded} (raw recorded, not decisive) ×
leave-one-out ∈ {none, each Taeniidae set, each other flatworm set, each host} × definition ∈ {strict,
permissive}; the legacy pseudo-count (0.5 per 10k) is converted into each denominator's unit (0.5 × median
unit ratio). **Rule (team lead): a call is retained only if it holds under ALL denominators, BOTH *M. lignano*
policies, ALL leave-one-out variants and under BOTH definitions**; otherwise it is dropped (`call_not_stable`,
with the failing conditions listed); conditions in which the arm of the call cannot be evaluated (e.g. no
free-living set left) are not counted. Columns: the call and log2 ratios under each denominator, each
*M. lignano* policy, each leave-one-out variant, `n_conditions`, `n_pass`, `call_stable`,
`stable_within_this_definition` (information only), whether a depletion is shared by *H. microstoma*,
*M. corti* and *S. mansoni* (then it is one Neodermata-wide pattern, one event on one branch, never n
species), the Wagner change on the neodermatan stem, the R1-37 strict-upper-bound record and the InterProScan
upper-bound check. Every condition is in `call_stability_conditions.tsv`.

### Strict counts as a range (R1-37, our part)
`family_counts_by_species_v2.tsv` gives `n_genes_strict_lower` (= strict) and `n_genes_strict_upper` (strict +
genes whose uniform-topology architecture class is `uncertain` and that carry the family as a high-confidence
family). `call_stability.tsv` records whether a call would also be stable on the upper bound
(`strict_upper_call_stable_record_only`; not part of the decision).

### Outgroup polarity and the decision table (`52`, `56`; R1-22 analysis part, R3-14)
Input: agent A's `results/adhesome/outgroups/pfam_only_family_counts.tsv` (20 gene sets; Pfam-A 39.0 GA,
clan-resolved; outgroups `mgig lgig ctel gsal fhep`), `outgroup_completeness.tsv`, `species_tree_20taxa.nwk`
(19 tips) and `species_tree_20taxa_alt_cercomeromorphae.nwk`. Checked: the layout is as documented; C-type lectin,
VWA, CUB, LDLa and TSP1 counts recomputed from `results/domains/*.pfam*.tsv` agree with the file in all 19 sets.
*M. lignano* is collapsed to 95 % clusters with the gene-level domain table and A's expression rule
(`workflow/14_host_interface/hilib.py`, imported read-only); the raw count must reproduce A's row (checked); the
augmented table is `pfam_only_family_counts_mlig_c95.tsv`. Rule (written before the data existed): BUSCO-adjusted
AND raw per-10k means of LOPH (mgig, lgig, ctel), FREE (smed + mlig clusters; and smed alone), NEOD (7 Taeniidae,
hmic, mcor, sman, gsal, fhep), VERT (hsap, sscr), pseudo-count 0.5 per 10k; `loss_on_neodermatan_stem` if
NEOD/FREE ≤ ½ and the outgroups are ≥ 2-fold closer (log2) to FREE than to NEOD; `gain_in_freeliving_or_vertebrates`
if the outgroups are ≥ 2-fold closer to NEOD and FREE or VERT ≥ 2 × outgroups; else `ambiguous`; the verdict must be
the same in all four variants. Also reported: how many of the 12 neodermatan sets are individually ≤ ½ free-living
(is the pattern Neodermata-wide, incl. the monogenean and the second trematode?), the chosen Wagner change on the
flatworm, *S. mediterranea* + Neodermata, Neodermata and trematode + cestode branches (with the range of states over
all most-parsimonious reconstructions), the Dollo events, and what the alternative topology (monogeneans sister to
cestodes) changes. Outputs: `outgroup_polarity.tsv`, `tree_count_reconstruction_20taxa.tsv` (+ `_alt`). The same
Pfam-only counts go through the B4 stability rule (`pfam_only.call_stability.tsv`). `56_depletion_decision.py`
combines stability, polarity, Neodermata-wide check, parsimony, the Pfam-only-vs-pipeline ratio
(`outgroups/pfam_only_vs_pipeline_counts.tsv`) and the InterProScan check into
`depletion_statements_decision.tsv` with `statement_status`: `retained_as_call` = stable under ALL conditions
and both definitions AND polarity = loss in all four variants; `retained_as_descriptive_only` = stable within one
definition only where the two definitions count different biological objects (judgement recorded per family in the
script, with its reason), or a descriptive candidate; `dropped` otherwise. Results: SUMMARY §3.

### Host-interface panel under the same rules (`57_panel_same_rules.py`)
Agent A's panel (`results/host_interface/panel_counts_by_species.tsv`; definitions `signature`,
`signature_secreted_or_membrane`) + *M. lignano* clusters from `panel_membership_all_species.tsv` are passed to
`51_comparative_effects.py --extra-only` (identical library, species policy, stability rule; the outgroups and
gsal/fhep enter only the restriction class and the 19-tip tree), plus the `tree` CLI on the 14-taxon tree →
`results/host_interface/panel_calls_same_rules.tsv` (+ `.run.json`; intermediates `results/adhesome/host_interface_panel.*`)
and section 8 of `results/host_interface/SUMMARY.md` (written between markers, idempotent).

### InterProScan prefilter ascertainment (R3-23; `04*`, `55_ips_ascertainment.py`)
(a) Truth = proteins of the one-protein-per-gene set whose UniProt entry (2026_04; InterPro 111.0) carries an
InterPro accession of the family (human, pig; *T. solium* GenBank proteome UP001732900 = `tsol_gb`). Recall =
fraction in the candidate set, split into proteins with a Pfam-GA domain of the family (counted anyway) and
proteins without one (the stratum the prefilter exists for), and an "attainable" variant restricted to truth
proteins whose UniProt cross-references include a signature of a member database we actually run
(SMART, PROSITE profiles, CDD, PANTHER, Gene3D; from `04b_fetch_uniprot_xrefs.sh`). Exact Clopper–Pearson CIs.
Caveats: InterPro 111 (UniProt) vs 109 (InterProScan); UniProt also integrates PRINTS, PROSITE patterns,
NCBIfam etc., which we do not run. (b) Full InterProScan (same options as step 8, SUPERFAMILY dropped —
it never maps to a config entry; Gene3D kept) on 500 random non-candidate proteins each of *S. mediterranea*
and *T. saginata* (numpy `default_rng(20261211 + i)`), `-cpu 1`, chunks of 100: a non-candidate is missed for
family F if a non-Pfam member-database match integrates into one of F's InterPro entries (the `ipr_other`
rule of `30_assign_families.py`); miss rate with exact CI, extrapolated to all non-candidates (point and
upper 95 % bound), compared with the permissive counts; call check (`ips_ascertainment_call_check.tsv`):
missed genes at the point estimate and at the exact upper bound of the per-family miss rate are added to every
Taeniidae set for depletions / to every other flatworm for expansions (verdict `no` / `only_at_upper_bound` /
`YES_at_point_estimate`; `not_applicable` for families without any InterPro accession, e.g. the OAF), plus the
break-even miss rate (and genes per gene set) at which the call would be lost — with 500 proteins per species
the per-family upper bound (≈ 0.7 % of all non-candidates even with zero misses) is far too wide to protect any
small family, so the break-even value is the informative number. Results: `results/adhesome/SUMMARY.md` §5.

### Expression flags (revision round 1, 2026-12-12; `60_expression_join.py`)

Module 08 no longer defines expression flags. `60_expression_join.py` reads, keyed on `gene_id`,
`results/expression/egg_evidence_genes.tsv` (`egg_rna_evidence`, `egg_evidence_class`; `egg_rna_evidence_use` =
`recommended_use` of `egg_rna_evidence_definitions.tsv`, i.e. spliced reads in >= 1 egg library = classes a, b1,
b2; `egg_rna_evidence_replicated` = classes a, b1) and `results/expression/activation_response.tsv`
(`activation_responsive`, `activation_direction`, `taurocholate_responsive`, up/down contrasts). Retired in round 1:
the flag `egg_detected` (TPM >= 1 in an egg library; retired in round 1) and the 5-contrast activation rule, together
with the egg-TPM enrichment column and the per-contrast columns of the five old activation contrasts. Egg TPM is
kept only as `egg_mean_TPM_not_evidence`. Figure 4 no longer shows an egg TPM column; its side strips show the
egg RNA evidence (replicated / one library / none) and the activation flag. Effect on `summary_numbers.json`
(surface candidates, 217): egg-detected 96 -> egg RNA evidence 13 (replicated 6); strict surface 59 / 132 -> 9
(replicated 4); activation-responsive 29 -> 8 (strict surface 17 -> 6). Re-run: `60`, `70`, `80` only (no
InterProScan / DeepSig / compleasm step depends on them).

### Tests
`python -m pytest -q -p no:cacheprovider workflow/08_adhesome/tests` (seconds, no network): Dollo and Wagner on
hand-worked trees, Newick parsing, the stability rule (stable depletion, flip under completeness adjustment, flip
strict vs permissive, *M. lignano*-only depletion, leave-one-out, absent), the legacy thresholds, *M. lignano*
collapsing, the membership rules (new / missing / former / mixed members), denominators, the leave-one-out core
definition and status rules, the exact minimum p/q arithmetic, Clopper–Pearson, the outgroup polarity rule and an
end-to-end synthetic run of `52_outgroup_polarity.py` and of the `tree` CLI, the decision-status rule and the panel
restriction classes. Helpers live in `tests/adhesome08_testutils.py` (not `conftest`), so the team's test
directories run in one call:
`python -m pytest -q -p no:cacheprovider workflow/08_adhesome/tests workflow/08_adhesome/outgroups/tests workflow/09_orthology/tests workflow/14_host_interface/tests`.

## Runtimes (this machine, shared; ≤ 8 threads, nice 10)
DeepSig 1–5 min per proteome (mlig 18 min); PredGPI ≈ 1 min per proteome; compleasm 1–5 min
per proteome; phmmer antigen search ≈ 3 min; SMART/PANTHER prefilter ≈ 10 min; InterProScan
≈ 10–17 min per 500-protein chunk, ≈ 5.5 h in total for the 9,377 candidates (`data/interpro/runtimes.tsv`); TMbed 8–30 min per species
subset on the shared GPU (`data/topology/tmbed/*.log`); scripts 30–80 < 5 min each.
Revision round 1 (1 thread, nice 10): `05_cluster_mlig.sh` 30 s; `07_flatworm_core.py` 3 s;
`51_comparative_effects.py` ≈ 7 s (peak RSS < 0.5 GB); `53`/`55` < 15 s; `82` 5 s; ascertainment InterProScan
≈ 5–8 min per 100 proteins at `-cpu 1` (≈ 1 h for 1,000; `data/interpro/ascertainment/runtimes.tsv`).
Re-run of the round-1 steps only:
```bash
cd <repo root>; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
W=workflow/08_adhesome
nice -n 10 python -I $W/50_comparative.py
bash $W/05_cluster_mlig.sh && nice -n 10 python -I $W/06_mlig_policy_summary.py && nice -n 10 python -I $W/07_flatworm_core.py
nice -n 10 python -I $W/04_ips_ascertainment_sample.py && bash $W/04_run_ips_ascertainment.sh && bash $W/04b_fetch_uniprot_xrefs.sh
R1=data/orthology/membership_inputs/r1_20261212T0026; R0=data/antigen_family/round0_snapshot/results_antigen_family
M1="--oaf-members $R1/proteome_family_members.tsv --onca-like $R1/proteome_oncA_like.tsv"
M0="--oaf-members $R0/proteome_family_members.tsv --onca-like $R0/proteome_oncA_like.tsv"
nice -n 10 python -I $W/51_comparative_effects.py $M0 --main-prefix membership_round0.
nice -n 10 python -I $W/51_comparative_effects.py $M1 && nice -n 10 python -I $W/53_withdrawn_statistics.py
nice -n 10 python -I $W/55_ips_ascertainment.py && nice -n 10 python -I $W/51_comparative_effects.py $M1
nice -n 10 python -I $W/52_outgroup_polarity.py
nice -n 10 python -I $W/51_comparative_effects.py --extra-only --extra-counts results/adhesome/pfam_only_family_counts_mlig_c95.tsv \
    --completeness results/adhesome/outgroups/outgroup_completeness.tsv --extra-tree results/adhesome/outgroups/species_tree_20taxa.nwk --out-prefix pfam_only
nice -n 10 python -I $W/56_depletion_decision.py && nice -n 10 python -I $W/57_panel_same_rules.py
nice -n 10 python -I $W/70_build_outputs.py && nice -n 10 python -I $W/80_figures.py && nice -n 10 python -I $W/82_fig_counts_on_tree.py
python -m pytest -q -p no:cacheprovider $W/tests workflow/08_adhesome/outgroups/tests workflow/09_orthology/tests workflow/14_host_interface/tests
```
Deterministic: all outputs re-run byte-identically (the PDFs of `80_figures.py` embed a creation date;
`82` fixes it). MMseqs2 clustering at 1 thread is deterministic for a given version.

## Supplement to the family definitions
`family_definition_supplement.tsv` adds Pfam PF20805/PF20806 (Integrin_A_Ig_2/3; InterPro IPR048285/
IPR048286) to the `integrin` family. The config lists only Integrin_A_Ig_1 (PF08441) and the α cytoplasmic
GFFKR motif for α subunits; flatworm integrin α chains carry only Ig-like domains 2/3, so without the
supplement every flatworm appeared to have one (β) integrin. (`config/adhesion_families.tsv` now also lists
PF20805/PF20806 — edited upstream on 11 Dec 2026, 21:41 — so the supplement is redundant but harmless.)

## Round 2 (S3-11): cross-species statements on the topology-independent layer — `58_r2_cross_species_layers.py`
`nice -n 10 python3 workflow/08_adhesome/58_r2_cross_species_layers.py` (seconds; no TMbed, no GPU) reads
`family_counts_by_species_v2.tsv` (ALL_ADHESOME) and writes `results/adhesome/r2_cross_species_layers.tsv` (species x
layer, columns `use` = main_text / supplement_with_caveat / not_a_data_point and `caveat`) and
`r2_cross_species_layers_summary.tsv` (ranges, T. solium rank, log2 Taeniidae / other flatworms with the three
M. lignano variants, checked against `comparative_effects.tsv`). The cross-species statement uses the permissive,
topology-independent layer (Taeniidae 222-358 per 10k gene models, other flatworms 220-290, log2 0.14 with the raw
M. lignano gene set; 0.07 with 95 % clusters, 0.17 without M. lignano). Strict cross-species values (topology by a
hydrophobicity fallback calibrated on T. solium) are supplementary only. The strict count of T. solium on its own TMbed
topology (168) is not in these tables and is never set beside a cross-species value. `results/adhesome/SUMMARY.md` is
hand-written (no script writes it); its pre-round-2 copy is `results/adhesome/superseded/r2_SUMMARY.md`.
