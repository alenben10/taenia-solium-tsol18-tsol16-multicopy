# Notes on `03_results.md`

## Audit summary

- **File**: `manuscript/sections/03_results.md`
- **Word count**:
  - Prose words with `{key:...}` tags stripped: **2,598** (within target 1,800–2,600)
  - Prose words with `{key:...}` tags and `[CHECK]`/`[PENDING]` markers stripped: **2,536**
  - Raw words (including `{key:...}` tags and markers): **2,833**
- **`{key:...}` tags**: **128** tag blocks containing **342** key references (**339** distinct keys), all verified present with `status = ok` in `results/integrated/key_numbers.tsv` (**0** missing, **0** non-`ok`).
- **Markers**: **6** `[CHECK: ...]` markers, **2** `[PENDING: ...]` markers.
- **Wording & nomenclature audit**: **0** forbidden phrases (`Taeniidae-specific/-restricted`, `restricted to`, `absent`, `zero false positives`, `monophyly`, `EG95-type genes in Taenia`, `copies, not alleles`, `every isolate`, `re-interpreted`, `only TSOL18 is expressed`, bare `42 genes`, `adhesome`, `adhesin`, `surface protein`, `candidate`, `target`, cross-species p/q/z values, `tandem` for TSOL16, bare `0.051`, `complete array`, `active oncosphere`); all topology terms prefixed with `predicted`.
- **Figure/table IDs cited**: **61** distinct IDs (`Fig 1`–`Fig 8`, `Fig S1`–`Fig S25`, `Table 1`–`Table 3`, `Table S1`–`Table S25`), **0** invalid IDs against `figures/FIGURE_SET_FINAL.tsv`.

---

## `[CHECK]` markers (6)

1. **`[CHECK: L013 deletion 4,582 vs 4,585 bp]`**
   - **Location**: Section 4 (*Copy number, variants between copies and genotypes, genome-wide collapse, and other Taenia species*), paragraph 2.
   - **Reason**: Source conflict on the length of the Peruvian genotype 1 zero-coverage deletion block at `L013` (`TsM_000185700` on `contig_00794`).
   - **Sources**:
     - `results/integrated/key_numbers.tsv` (`read_l013_zero_coverage_block_bp`), `results/integrated/SYNTHESIS.md`, and `figures/FIGURE_SET_FINAL.tsv` (`Fig S2` / `s_depth_other_loci`): **4,582 bp**.
     - `results/read_based/SUMMARY.md` (lines 155 and 419): **4,585 bp**.
   - **Action needed**: Confirm whether `4,582 bp` (`read_l013_zero_coverage_block_bp`) is canonical and reconcile `results/read_based/SUMMARY.md` before finalising.

2. **`[CHECK: single-copy SNV rate 2.1–3.6/Mb vs 0.011–0.038/kb]`**
   - **Location**: Section 4, paragraph 2.
   - **Reason**: Two sources report different single-copy heterozygous-looking SNV rates, and neither value has a key in `results/integrated/key_numbers.tsv`.
   - **Sources**:
     - `results/read_based/SUMMARY.md` (line 405): **2.1–3.6 per Mb** (`0.0021–0.0036 per kb`) across callable single-copy genome.
     - `figures/legends.md` (Fig 4D legend): **0.011–0.038 per kb** (`11–38 per Mb`).
   - **Action needed**: Verify whether the discrepancy reflects different filtering (e.g. strict callable single-copy windows vs all 1$\times$ windows in Fig 4D), add the canonical key to `results/integrated/key_numbers.tsv`, and reconcile the Fig 4D legend.

3. **`[CHECK: intergenic GT-AG pairs 0/199,791]`**
   - **Location**: Section 7 (*Stage of transcription in T. solium and in other taeniids*), paragraph 1.
   - **Reason**: Requested by `results/integrated/WRITERS_BRIEF.md` (writing-stage item S3-16) and reported in `results/expression/SUMMARY.md` (`0 of 199,791` random intergenic GT-AG pairs with spliced reads in the egg libraries), but no key exists in `results/integrated/key_numbers.tsv`.
   - **Action needed**: Add a key to `results/integrated/key_numbers.tsv` or omit the exact denominator from prose.

4. **`[CHECK: egg counts for TsM_000406700, TsM_000085200+TsM_000120000, TsM_000621200]`**
   - **Location**: Section 7, paragraph 2.
   - **Reason**: `WRITERS_BRIEF.md` (item S2-15) asks to show that the other strong egg OAF genes rest mainly on library 2 with their per-library spliced fragment counts. Only `TsM_000334200` has a key (`wpe_l060_hybrid_final_intron_egg_libraries = 5 / 275`); the other three genes (`TsM_000406700`: 52/1,354 coding, 248/3,887 coding+UTR; `TsM_000085200`+`TsM_000120000`: 8/356 coding, 16/611 coding+UTR; `TsM_000621200`: 2/1 coding, 5/104 coding+UTR) appear in `results/expression/r2_egg_splice_selected_models_classes.tsv` / `results/expression/SUMMARY.md` but lack keys in `results/integrated/key_numbers.tsv`.
   - **Action needed**: Add keys to `results/integrated/key_numbers.tsv` or rely on `Table S23` / `Fig 7A`.

5. **`[CHECK: GP50 in T. saginata, T. asiatica, T. multiceps]`**
   - **Location**: Section 8 (*Comparative context*), paragraph 1.
   - **Reason**: `WRITERS_BRIEF.md` (item S2-16) asks to note GP50 counts in *T. saginata* (83), *T. asiatica* (75), and *T. multiceps* (56) beside OAF (59, 71, 86), but `results/integrated/key_numbers.tsv` only contains `panel_gp50__tsol_wbps` (25), `panel_gp50_range__Taeniidae` (7–83), `panel_gp50__hmic` (41), and `panel_gp50_noncestode_sets_with_genes` (0/10) — no per-species GP50 keys for *T. saginata*, *T. asiatica*, or *T. multiceps*.
   - **Action needed**: Add per-species GP50 keys to `results/integrated/key_numbers.tsv` or rely on `Table S20` / `Fig S19`.

6. **`[CHECK: OAF share 186/333; root-OG/N7-HOG ranks 9/331, 7/338]`**
   - **Location**: Section 8, paragraph 2.
   - **Reason**: `WRITERS_BRIEF.md` (items S1-21 / S3-19) and `figures/FIGURE_SET_FINAL.tsv` (`Fig S18`) ask to report the OAF share of the strict superfamily (`186 of 333` OAF genes) and the family's ranks across all three screen levels (`9/331` root OG, `1/351` linked superfamily, `7/338` N7 HOG), but `results/integrated/key_numbers.tsv` only holds `screen_taeniid_restricted_multicopy_root_ogs` (331), `screen_oaf_superfamily_rank` (1/351), `screen_oaf_superfamily_rank__clean` (1/308), and `screen_oaf_superfamily_rank__secretory_clean` (1/18; 1/15) — missing keys for `186/333`, `9/331`, and `7/338`.
   - **Action needed**: Add keys for `186/333`, `9/331`, and `7/338` to `results/integrated/key_numbers.tsv` before quoting them in prose.

---

## `[PENDING]` markers (2)

1. **`[PENDING: WBPS19 novel domain-confirmed loci (loci__n_loci_domain_confirmed_set_novel__tsol_wbps) pending locval_negative_control review.]`**
   - **Location**: Section 8, paragraph 2.
   - **Reason**: Marked `pending_phase_B` in `results/integrated/key_numbers.tsv` and held pending human review in `results/integrated/WRITERS_BRIEF.md` and `reviews/round2/triage/orchestrator_rulings.md`.
   - **Note**: `results/loci_next/r2_key_numbers.tsv` already contains populated phase-B outputs (e.g., `negctrl_combined_domain_confirmed_set_false_loci = 0.0`, upper 95% bound `18.3` loci), which have not yet been reviewed and integrated into `results/integrated/key_numbers.tsv`. Per binding rules, those numbers are not quoted in `03_results.md`.

2. **`[PENDING: GCA_002082475.1 and GCA_002221735.1 fixed-rule counts and cross-assembly states (loci__n_loci__tsol_hua, loci__n_loci__tsol_pun, locval_crossasm_genome__tsol_hua, locval_crossasm_genome__tsol_pun) pending phase-B integration.]`**
   - **Location**: Section 8, paragraph 2.
   - **Reason**: Marked `pending_phase_B` in `results/integrated/key_numbers.tsv` and `results/integrated/SYNTHESIS.md`.
   - **Note**: `results/loci_next/r2_key_numbers.tsv` contains populated phase-B counts (e.g., `pun_loci_fixed_rule = 5340.0`) awaiting integration into `results/integrated/key_numbers.tsv`.

---

## Source inconsistencies identified across frozen documents

1. **L013 deletion length**: `4,582 bp` (`results/integrated/key_numbers.tsv`, `SYNTHESIS.md`, `Fig S2`) vs `4,585 bp` (`results/read_based/SUMMARY.md`, lines 155, 419). Flagged with `[CHECK]` #1.
2. **Single-copy heterozygous-looking SNV rate**: `2.1–3.6 per Mb` (`results/read_based/SUMMARY.md`, line 405) vs `0.011–0.038 per kb` (`figures/legends.md`, Fig 4D). Flagged with `[CHECK]` #2.
3. **42 WBPS19 OAF gene-model evidence-class counts**:
   - `results/integrated/key_numbers.tsv` (`oaf_models_evidence_class_r2__*`), `SYNTHESIS.md`, and `WRITERS_BRIEF.md` report the six mutually exclusive round-2 evidence classes: `10` RNA-supported complete, `6` RNA-supported partial (`16/42` in whole or part), `11` homology only, `6` contradicted, `5` fragments of split genes (`4` transcript-proven, `1` probable), `4` single-exon not assessable.
   - `figures/legends.md` (Fig 6C) and `figures/FIGURE_SET_FINAL.tsv` (`gene_models`) report the within-contig breakdown (`r2_within_contig_class`: `11` RNA-supported, `10` in part, `6` contradicted, `11` homology only, `4` single-exon) and describe all `5` fragments as "probable fragments of the same gene" (rather than `4` transcript-proven + `1` probable).
   - **Resolution in `03_results.md`**: Used the binding six-class counts from `results/integrated/key_numbers.tsv` and `WRITERS_BRIEF.md`. Fig 6C legend should be aligned with the six-class breakdown and the `4` proven / `1` probable distinction.
4. **TSOL18 curated intron-2 spliced fragment count**: `wpe_tsol18_curated_intron_unique_fragments = 3265` (sum across 35 RNA-seq libraries; also Fig 6A) vs `egg_tsol18_junction_2394_2951_unique_rep1_rep2 = 1175/2089` (sum `3,264` in the two egg libraries alone, with 1 fragment in a non-egg library).
   - **Resolution in `03_results.md`**: Both numbers are stated explicitly with their distinct scopes ("3,265 unique spliced fragments at intron 2 across 35 libraries, 1,175/2,089 in eggs").
5. **TSO45-3A/5A-type fragment fraction range**: `14–44%` in `results/integrated/key_numbers.tsv` (`r2read_var_TSO45_3A5A_type__four_libraries_pct_range`), `SYNTHESIS.md`, and `figures/FIGURE_SET_FINAL.tsv` (`Fig S9`) vs `13–44%` in `reviews/round2/implementation/team_reads_locus.md`.
   - **Resolution in `03_results.md`**: Used `14–44%` from `results/integrated/key_numbers.tsv`.
6. **Phase-B locus-layer status drift**: `results/integrated/key_numbers.tsv` and `SYNTHESIS.md` retain `pending_phase_B` for `locval_negative_control`, `loci__n_loci_domain_confirmed_set_novel__tsol_wbps`, and the Huancayo/Puno fixed-rule and cross-assembly keys, whereas `results/loci_next/r2_key_numbers.tsv` already holds populated values. Handled via `[PENDING]` #1 and #2 per `WRITERS_BRIEF.md`.

---

## Figure and table IDs cited in `03_results.md`

Verified against `figures/FIGURE_SET_FINAL.tsv` (`61` distinct IDs cited; `0` invalid).

### Main Figures (8 of 8)
- `Fig 1` (`Fig 1A–C`) — Design and material
- `Fig 2` (`Fig 2A`, `Fig 2B`, `Fig 2C`, `Fig 2D`) — The TSOL18 locus
- `Fig 3` (`Fig 3A–B`, `Fig 3C`, `Fig 3D`, `Fig 3E–F`) — The 18K unit across species and *T. multiceps* long reads
- `Fig 4` (`Fig 4A`, `Fig 4B–C`, `Fig 4D`, `Fig 4E`) — Copy number, paralogous variants, genotype control, and other *Taenia* species
- `Fig 5` (`Fig 5A`, `Fig 5B`, `Fig 5C`) — Family distribution, detection limit, and positional evidence
- `Fig 6` (`Fig 6A`, `Fig 6B`, `Fig 6C`) — *T. solium* gene models and evidence classes
- `Fig 7` (`Fig 7A`, `Fig 7B`, `Fig 7C`) — Stage of transcription in *T. solium*
- `Fig 8` — Stage of transcription in other taeniids

### Supplementary Figures (25 of 25)
- `Fig S1` (`Fig S1A`), `Fig S2` (`Fig S2B`), `Fig S3`, `Fig S4` (`Fig S4A`, `Fig S4B`)
- `Fig S5`, `Fig S6`, `Fig S7` (cited as `Fig S5–S7`), `Fig S8`, `Fig S9` (`Fig S9A`, `Fig S9B`), `Fig S10`
- `Fig S11`, `Fig S12`, `Fig S13` (also cited as `Fig S11–S13`), `Fig S14`, `Fig S15`, `Fig S16`, `Fig S17`
- `Fig S18`, `Fig S19`, `Fig S20`, `Fig S21` (`Fig S21B`), `Fig S22` (cited as `Fig S21–S22`), `Fig S23`, `Fig S24`, `Fig S25` (cited as `Fig S24–S25`)

### Main Tables (3 of 3)
- `Table 1`, `Table 2`, `Table 3`

### Supplementary Tables (25 of 25 Results tables)
- `Table S1`, `Table S2`, `Table S3`, `Table S4`, `Table S5`, `Table S6`, `Table S7` (cited as `Table S6–S7`)
- `Table S8`, `Table S9`, `Table S10` (also cited as `Table S8–S10`), `Table S11`, `Table S12`, `Table S13`, `Table S14`, `Table S15`, `Table S16`
- `Table S17`, `Table S18`, `Table S19`, `Table S20`, `Table S21`, `Table S22`, `Table S23`, `Table S24`, `Table S25`

*(Intentionally uncited in Results per `figures/FIGURE_SET_FINAL.tsv`: `GraphicalAbstract`, `Table S26` [Methods], `Table S27` [Discussion], `Table S28` [Methods].)*
