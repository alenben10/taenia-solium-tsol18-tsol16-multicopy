# workflow/14_host_interface — host-interface comparator panel (R2-03, R2-04, R1-37)

Purpose: count an explicitly defined panel of taeniid/cestode **host-interface** families (tetraspanins, GP50,
8-kDa/Taeniidae antigen, Kunitz, C1 cathepsins, S1/Ag5), the **adhesion candidates outside the config**
(fasciclin, glypican, syndecan, CD36), **junction context** (innexins, neurexin IV/Caspr) and **moonlighting
context** (enolase, annexin, 14-3-3) in all 20 gene sets with ONE uniform rule, so that the OAF expansion can be
read beside them. The panel is context: it is never merged into adhesome counts and `config/adhesion_families.tsv`
is not edited. Definitions, citations and the inclusion principle: `config/host_interface_families.tsv` and
`config/host_interface_families.README.md`.

Files of this module: `0*`, `1*`, `2*`, `hilib.py`, `tests/` (agent A); `3*_egg*` and `results/host_interface/egg_*`
belong to agent C.

## Rule (all 20 gene sets)

* A gene is a member when its one-protein-per-gene protein carries clan-resolved Pfam-A 39.0 GA domains that
  satisfy the family's `membership_expression` (`hilib.is_member`; CNF over Pfam accessions). Gene-level,
  multi-label counts. evidence = `pfam_ga`.
* Domain tables: 15 core sets `results/domains/<tag>.pfam.tsv` (full Pfam-A scan); 5 outgroups
  `results/domains/<tag>.pfam.clansubset.tsv` (clan-complete subset; proven identical to a full scan for every
  family used, `results/adhesome/outgroups/clansubset_vs_full_check.tsv`).
* Secreted/GPI/membrane subset (15 core sets only; DeepSig/PredGPI were not run on the outgroups): the module-08
  uniform topology — DeepSig SP, Kyte–Doolittle TM segments (`kd_segments`), PredGPI >= 0.70 with SP, class by
  `topo` — with the functions taken unchanged from `workflow/08_adhesome/40_topology_classify.py` (extracted with
  `ast`, because importing that script would rerun module 08). `secreted_or_membrane` = SP or GPI or >= 1 TM.
* Reference rows: the OAF and oncA-like groups are taken from the antigen team's membership tables
  (frozen membership via `workflow/lib/family_membership.py`, `--membership`; freeze id + sha256 in `*.run.json`); not assessed in the outgroups -> NA.
* GP50 turned out to have a Pfam family, PF18997 (DUF5727; every UniProt GP50 entry carries it), so it is defined
  like the others. GP50 and PF05596 are Pfam models built from cestode sequences (UniProt 2026_04: cestode-only),
  i.e. they carry the same ascertainment circularity as the OAF. `10_seeded_family_calibration.py` reports, for both,
  GA against the best NON-cestode score in an unthresholded search (Z = 53,275) — an outgroup ceiling, not a tuned
  threshold — and reproduces reviewer 2's blastp count (Q6XR71, E <= 1e-10).

## Commands (from the repository root; 1 thread)

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# prerequisite: the outgroup layer (bash workflow/08_adhesome/outgroups/run_all.sh)
nice -n 10 python -I workflow/14_host_interface/00_fetch_gp50_seeds.py        # network; UniProt GP50 sequences
nice -n 10 python -I workflow/14_host_interface/01_verify_references.py       # network; PubMed check of all PMIDs
nice -n 10 python -I workflow/14_host_interface/20_panel_membership.py        # [--membership current|round0]
nice -n 10 python -I workflow/14_host_interface/21_panel_tsol_genes.py        # [--membership current|round0]
nice -n 10 python -I workflow/14_host_interface/22_panel_lineage_summary.py
nice -n 10 python -I workflow/14_host_interface/10_seeded_family_calibration.py   # needs 20_ output
nice -n 10 python -I workflow/14_host_interface/23_write_summary.py           # reviewer check + SUMMARY.md
python -m pytest -q -p no:cacheprovider workflow/14_host_interface/tests
```
(`run_all.sh` runs the same sequence.) Runtimes at 1 thread on the shared machine: 20_ ~1–2 min, 21_ < 1 min,
10_ ~3 min (unthresholded hmmsearch of 2 HMMs over 20 gene sets + blastp), others seconds.

## Inputs
`config/host_interface_families.tsv`; Pfam tables (above); proteomes `data/proteomes/`, `data/outgroups/`;
DeepSig `data/topology/deepsig/`, PredGPI `data/topology/predgpi_out/`; completeness
`results/adhesome/outgroups/outgroup_completeness.tsv`; orthology `results/orthology/tsol_gene_orthology.tsv`,
`tsol_host_similarity.tsv`; `results/integrated/tsol_adhesome_master.tsv`,
`results/integrated/antigen_family_reconciliation.tsv`; antigen-team membership tables; expression
`results/expression/salmon_gene_tpm.tsv`, `salmon_gene_counts.tsv`, `gene_stage_summary.tsv`,
`manifests/rnaseq_samples.tsv`; GP50 seeds `data/outgroups/gp50_seeds/` (`manifests/outgroup_gp50_seeds.tsv`).

## Outputs (`results/host_interface/`)
| file | content |
|---|---|
| `panel_membership_all_species.tsv` | species_tag, gene_id, family_id, panel_group, evidence, score (best defining-domain bits), n_domains, protein_length, starts_with_met, + pfam_architecture and uniform topology columns |
| `panel_counts_by_species.tsv` | long; columns of `results/adhesome/family_counts_by_species.tsv` (tier = panel_group; definition `signature` / `signature_secreted_or_membrane`) + row_type (panel / reference_from_antigen_team), busco_C, per_10k_complete_adj, note |
| `panel_tsol_genes.tsv` | one row per T. solium panel gene: architecture, topology, orthology, host similarity, adhesome flags, OAF/oncA-like, egg TPM + reads per library, max/median TPM of the 31 non-egg libraries, stage means. No egg-specificity call (agent C) |
| `panel_lineage_summary.tsv` | per family: counts in 20 sets, presence per clade, descriptive phyletic distribution, ranges, log2(Taeniidae / other-flatworm rate, pseudo-count 0.5 per 10k) for 3 comparison sets. No expanded/lineage-specific call (agent B's rules) |
| `taeniid_seeded_family_calibration.tsv`, `gp50_blastp_vs_pfam_tsol.tsv` | GP50/PF05596 outgroup ceiling; GP50 Pfam vs blastp |
| `reviewer_numbers_check.tsv` | reviewer 2's numbers vs this panel |
| `reference_check.tsv` | PubMed check of every cited PMID |
| `SUMMARY.md` | generated summary (23_) |
| `*.run.json` | input paths + md5; the only non-reproducible bytes of this module are in `*.run.json` (none hold timestamps except reference/seed fetch metadata in the manifests) |

## Versions
Python 3.11 (env `adhesome`), pyhmmer 0.12.3 (HMMER 3.4), BLAST+ (version recorded in
`taeniid_seeded_family_calibration.run.json`), Pfam-A 39.0, UniProt 2026_04 (GP50 seeds).

## Limitations
* Pfam-only membership: divergent members below GA are missed (as for the TSOL18 fn3 domain); no InterPro/
  profile rescue is applied, by design, so that the 20 sets are counted identically.
* GP50 and PF05596 counts are biased toward cestodes by construction (cestode-seeded models).
* Gene-model quality differs between sets (completeness in `busco_C`; `per_10k_complete_adj` is a sensitivity
  rate, not a correction). Fragmented sets (G. salaris, H. taeniaeformis, T. multiceps) can split or lose genes.
* Topology is predicted, not observed; tegument-apical vs other surfaces are not distinguishable.

## Egg-specific / egg-enriched genes, genome-wide (R2-05): scripts 30–31

Run as part of `bash workflow/09_orthology/run_round1_screens.sh` (needs the module-09 annotation table).

**Caveat carried by every output.** The egg evidence is 2 libraries of stool-derived eggs: SRR14668032 and
SRR14668033, whose parasite signal is mostly unevenly amplified genomic DNA (< 1 % of exon fragments spliced;
`results/expression/SUMMARY.md` §1), with poor replicate agreement. Only spliced reads (the calibrated mode below)
count as egg RNA evidence; the interim TPM tiers are kept for the record.
* Spearman rho over all genes is 0.35; over genes ≥ 1 TPM in both libraries it is 0.36. The Jaccard index of
  genes ≥ 10 TPM is 0.27 (`egg_count_distribution.tsv`).
* There is no oncosphere-only and no adult sample. "Egg-specific" means only "seen in the 2 egg libraries, not in
  the 31 cyst libraries".
* The outputs give counts, ranks and shares only. There are no p-values.

### Re-run (fresh shell, 1 thread, nice 10)

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd <REPO>
## prerequisites: workflow/09_orthology/20_ and 22_ (annotation table, superfamily map)
nice -n 10 python workflow/14_host_interface/31_egg_bam_evidence.py [--force]   # BAM pass, ~2 min, skips existing outputs
nice -n 10 python workflow/14_host_interface/30_egg_specific_table.py            # ~6 s
python -m pytest -q workflow/14_host_interface/tests/test_30_egg_tiers.py workflow/14_host_interface/tests/test_31_egg_bam_evidence.py
```

Wave 2: everything, including the round-0 sensitivity, is run by `bash workflow/09_orthology/run_round1_screens.sh`.
Membership: frozen membership (`config/frozen/` via `workflow/lib/family_membership.py`, `--membership`). The 24
OAF_oncA_mixed genes count as OAF and as oncA-like. `--focal-only-suffix .membership_round0` together with
`--membership round0` writes only `egg_specific_family_summary.membership_round0.tsv` (the OAF and oncA-like rows)
and its run.json. `host_interface_family` comes from agent A's panel table (15 families), and the family summary
has a `host_interface_panel` grouping.

### Swappable inputs

* `--egg-evidence <tsv>` takes an external per-gene table with columns `gene_id`, `egg_evidence_class` and any
  extra columns.
  - It REPLACES the interim tier: column `egg_tier`. Extra columns are added with the prefix `ext_`.
  - The classes none / no_call / not_detected / NA / empty count as no call.
  - This is the hook for the expression team's calibrated scale (R2-07).
* `--rule-json <json>` overrides any key of `INTERIM_RULE`. The effective rule is written to
  `results/host_interface/egg_table.run.json`.
* Other inputs:
  - `--membership current|round0` (frozen-membership loader; membership is recomputed from it);
  - `--panel-membership` (agent A's table, picked up when present);
  - `--annotation` (`results/orthology/tsol_gene_annotation_genomewide.tsv`);
  - `--superfamilies` (`results/orthology/superfamily_components.tsv`).

### Interim rule (`INTERIM_RULE`, applied in this order; tested in `tests/test_30_egg_tiers.py`)

| tier | rule |
|---|---|
| `egg_specific_strict` | TPM ≥ 10 in BOTH egg libraries AND salmon NumReads ≥ 10 in BOTH AND TPM < 2 in ALL 31 cyst libraries |
| `egg_specific_lenient` | TPM ≥ 10 AND NumReads ≥ 10 in at least one egg library (the same library), TPM < 2 in all 31 cyst libraries |
| `egg_enriched` | egg mean TPM ≥ 10, egg NumReads summed ≥ 10, egg mean ≥ 8 × the highest cyst stage-group mean (8 cyst groups of `gene_stage_summary.tsv`) |
| none | otherwise |

**Why a count floor of 10** (`egg_count_distribution.tsv`): at 1.7–1.9 M salmon-assigned fragments per egg
library, a TPM threshold alone admits genes supported by only a few fragments.

| TPM bin | library | median NumReads | genes with < 10 NumReads |
|---|---|---:|---:|
| 10–20 | SRR14668032 | 25 | 31 % |
| 10–20 | SRR14668033 | 39 | 16 % |
| 5–10 | SRR14668032 | 5.7 | 64 % |
| 5–10 | SRR14668033 | 16.8 | 38 % |

Ten fragments per library is the floor reviewer 3 asked for (R3-17). The thresholds were fixed before looking at
the OAF share. `egg_tier_sensitivity.tsv` gives tier sizes and the OAF share on a 72-cell grid:
* TPM 5 / 10 / 20;
* NumReads floor 0 / 5 / 10 / 20;
* cyst maximum 1 / 2 / 5 TPM;
* both libraries / either library.

### Spliced-read evidence (`31_egg_bam_evidence.py`; tested in `tests/test_31_egg_bam_evidence.py`)

* **Inputs:** the HISAT2 genome BAMs `data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam` (another team's
  files, read-only).
* **samtools call:** samtools 1.21 from env `adhesome-antigen`, run as
  `samtools view -F 0x904 -M -L <WBPS19 gene spans>`, 1 thread, `nice -n 10`. That gives primary alignments only;
  mates are counted separately; the libraries are unstranded.
* **Per gene and library:** `span_reads`, `exon_reads` (and both with MAPQ ≥ 10), `annot_junction_reads`,
  `n_annotated_introns_supported` and `unannot_junction_reads`.
  - Annotated introns: the gaps between consecutive exons of each WBPS19 transcript.
  - `annot_junction_reads` counts alignments with an N gap whose ends match an annotated intron exactly.
  - `unannot_junction_reads` counts N gaps lying inside the gene span that match no annotated intron.
* **Output:** `data/orthology/egg_evidence/<run>.gene_bam_evidence.tsv` (+ `<run>.bam_evidence.json`).
  - 16.4 M and 18.2 M primary alignments fell in gene spans; each library took 58 s.
* **`egg_spliced_support`** is an evidence column, not a filter:
  - `yes`: at least 2 alignments, summed over both libraries, match an annotated intron;
  - `no`: the model has introns but fewer than 2;
  - `NA`: single-exon model (`single_exon_model = 1`).
* **`model_reads_discordance`**: at least 5 spliced alignments (annotated + unannotated junctions) in an egg
  library while salmon TPM is < 1 in that library. Such genes are listed in `egg_bam_salmon_discordant.tsv`.
  - Unspliced counts are deliberately NOT used. The BAMs hold ~40.7 M primary alignments per library on a 122 Mb
    assembly (~330 per kb). These are mostly non-genic or genomic-DNA reads: 17 % of read pairs map outside
    gene models. So every exon collects unspliced reads.
  - A first version based on span reads ≥ 20 flagged 1,394 genes and was rejected for that reason.
  - Reads lying entirely outside a wrong model are not seen by this per-gene flag. This is the case for TSOL16
    and Tso31, which have 3 and 0 span alignments respectively.
* **`expression_reliability_flag`** is copied from `results/integrated/tsol_adhesome_master.tsv`, so it exists
  for adhesome genes only.

### Outputs (`results/host_interface/`)

| file | content |
|---|---|
| `egg_specific_genes.tsv` | every gene in any tier; all C1 annotation columns; egg TPM and NumReads per library; BAM evidence; cyst max; `SF_strict` / `SF_primary` component; `rank_by_egg_mean_TPM` |
| `egg_specific_secreted.tsv` | subset predicted secreted or GPI-anchored (`secretion_subset = secreted_or_gpi`, ranked) plus TM proteins flagged separately (`tm_flagged`); uniform module-08 rule |
| `egg_specific_family_summary.tsv` | per family unit (OAF, oncA-like, root OG, N7 HOG, SF_strict component, Pfam hint, panel family, adhesome family, Pfam architecture): genes per tier, secreted/GPI genes per tier, summed egg TPM of egg-specific (strict + lenient) secreted/GPI genes and its share of the total; the same for strict only |
| `egg_named_genes_check.tsv` | one row per reviewer-named gene, whatever its tier |
| `egg_tier_sensitivity.tsv` | the 72-cell threshold grid |
| `egg_count_distribution.tsv` | NumReads by TPM bin per library; replicate agreement |
| `egg_bam_salmon_discordant.tsv` | genes flagged `model_reads_discordance` |
| `egg_table.run.json` | effective rule, input paths and md5s, tier counts, reproduction of the reviewer's numbers, versions |

**Superfamily unit.** The egg table uses `SF_strict`. The primary superfamily rule of module 09 failed its
giant-component guard (see `workflow/09_orthology/README.md, section "Round-1 genome-wide screens"`).

**Versions:** python 3.11.18, pandas 3.1.2, numpy 2.4.6, samtools 1.21 / htslib 1.24. Outputs are deterministic
(re-run checked byte for byte). The only exception is `runtime_s` in the BAM-evidence `.json` files in `data/`.

### Fragment rule (final integration, membership freeze 2)

A gene whose frozen annotation says its annotated protein is a fragment (`config/frozen/family_membership.tsv` column
`sp_gpi_topology_call_r2 == not_called_fragment`: protein prediction status fragment, or unresolved with a
transcript-proven fragment flag; TsM_000085200, TsM_000120000, TsM_000501100, TsM_000551300) gets `not_called_fragment`
in every signal-peptide / GPI / TM / topology column and is in neither the secreted / GPI nor the TM-flagged subset
(`fragment_genes()` / `mask_fragment_calls()` in `30_egg_specific_table.py`; the step stops on a freeze without the
column). Effect: TsM_000120000 leaves `egg_specific_secreted.calibrated.tsv` (TM-flagged 4 -> 3) and, with
TsM_000501100, `egg_specific_secreted.tsv`; gene counts and the secreted / GPI counts are unchanged. Test:
`tests/test_30_fragment_rule.py`.

### Calibrated mode (wave 3)

```bash
EXT=data/orthology/egg_evidence/external     # frozen copy of results/expression/egg_evidence_genes.tsv (+ definitions)
python workflow/14_host_interface/30_egg_specific_table.py --egg-evidence $EXT/egg_evidence_genes.tsv \
   --egg-evidence-definitions $EXT/egg_evidence_class_definitions.tsv \
   --egg-evidence-source results/expression/egg_evidence_genes.tsv --out-suffix .calibrated
```

`run_round1_screens.sh` freezes the copy once (`cp -p`; `MD5SUMS` beside it) and runs this, also with the round-0
membership (`--focal-only-suffix .membership_round0`).

**What the mode does:**
* The external `egg_evidence_class` replaces the interim egg-side evidence.
* Egg-evidence classes: `--egg-evidence-classes`, or by default every class with `recommended_use == yes` in the
  definitions table, i.e. the spliced-RNA classes a, b1, b2 (if the table has no `recommended_use` column, as the
  frozen 01:19 copy, the built-in default is the same a, b1, b2). The class is the tier label.
  Changed 2026-12-12 (round-1 integration): before, every class whose `evidence_strength` was not "none" counted
  (a, b1, b2, c1, c2, d) and "replicated" was a, b1, c1, c2; c1, c2 and d are unspliced exon coverage of the order
  the intergenic null predicts and are not RNA evidence. Effect: 64 -> 16 calibrated egg-specific genes, 10 -> 8
  secreted / GPI, OAF among them 5 -> 5 (`results/host_interface/egg_results.fragment.md`).
* The cyst side stays ours: < `--max-cyst-tpm` (2) TPM in all 31 cyst libraries.
* Final integration (review S-006): for the 60 WBPS19 family genes the external class is REPLACED by the class counted
  on the selected gene model (coding + UTR introns; `results/expression/r2_egg_splice_selected_models_classes.tsv`,
  column `egg_evidence_class_selected_model`, written by `workflow/06_expression/31_egg_splice_selected_models.py`),
  by default (`--egg-evidence-selected-models`); the external value is kept in `egg_evidence_class_wbps19_introns`,
  the basis in `egg_evidence_class_basis`. `--no-selected-models` reproduces the earlier outputs byte for byte. Effect:
  egg-specific 16 -> 18 genes, secreted / GPI unchanged (8), replicated secreted / GPI 6 -> 7; previous files in
  `results/host_interface/superseded/r2_egg_wbps19_introns/`. Test: `tests/test_30_selected_model_override.py`.
* The family summary uses "replicated" (a, b1) in place of strict, and "eggevidence" (a, b1, b2) in
  place of strict + lenient.

**Outputs:**
* `egg_specific_genes.calibrated.tsv`, `egg_specific_secreted.calibrated.tsv`,
  `egg_specific_family_summary.calibrated[.membership_round0].tsv`, `egg_named_genes_check.calibrated.tsv` and
  `egg_table.calibrated[.membership_round0].run.json`. The run.json records the source path and md5 (no file time
  since the final integration: step 17 rewrites the source with identical bytes, and a time made identical runs
  differ), the frozen-copy md5, the class list and the selected-model replacement (`selected_models_override`).
* `egg_interim_vs_calibrated_crosstab.tsv` and `egg_named_genes_interim_vs_calibrated.tsv`.
* The interim-only diagnostics (sensitivity grid, count distribution, discordance) are not written in this mode.

Tests: `tests/test_30_egg_calibrated.py`.
