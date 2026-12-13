# Editorial Check Report (`CHECK_REPORT.md`)

Assembling-editor audit of the *Taenia solium* oncosphere-antigen manuscript against `results/integrated/key_numbers.tsv` (freeze `freeze2`), `results/integrated/SYNTHESIS.md`, `results/integrated/WRITERS_BRIEF.md`, `reviews/round2/triage/orchestrator_rulings.md`, `reviews/round2/triage/triage_value.md`, and `figures/FIGURE_SET_FINAL.tsv`.

---

## 1. Summary Counts

| Check category | Result | Notes / Evidence |
|---|---|---|
| `{key:NAME}` references verified (post-edit) | **407 / 407** | `manuscript/checks/number_check.tsv` (`check_numbers.py`): **0** missing keys, **0** non-`ok` status keys, **0** numeric mismatches (**394** exact/precision matches, **13** qualitative/verdict keys) |
| Key mismatches fixed during editing | **6** | 5 composite-key alignment fixes in `03_results.md` (phase-B cross-assembly & negative-control keys matched to exact `ok` single-value keys) + 1 parser handling fix for `1.6×` (`oaf_size_matched_ratio_pctl__taeniidae_og__tsol_wbps`) |
| Unkeyed / uncovered numerals audited | **56** rows in `number_check.tsv` | **2** literature epidemiology numerals in Introduction (`2.56–8.30` million [ref:who2026_factsheet]); **54** uncovered numerals in keyed Results/Discussion sentences consisting of: (a) **5** verified module-table quantities lacking keys in `key_numbers.tsv` (all marked `[CHECK: no key for ...]`), plus (b) coordinate bounds (`1–5,363`, `5,365–18,098`, `4,611–5,061`, etc.), method cutoffs (`≥1.5×`, `≥3`, `10-bit` margin, `35/40/50` bit grid points, `≥2-fold`, `35` BAMs from `33` runs), and `3'`/`5'` orientation digits |
| Forbidden-wording hits found & fixed | **11 found → 0 remaining** | Fixed: 6 vaccine-trial `*P*`-values in `01_introduction.md:3` (summarised in words per Task 4); 3 `absence` hits in `04_discussion.md` (`missing members`, `exclude diverged homologues outside Taeniidae`, `positional evidence`); 1 `presence/absence` hit in `02_methods.md:67`; 1 `restricted to taeniid gene sets` + `absent` in `03_results.md:41` (`with members only in the taeniid gene sets examined`; `unplaced`). **0** hits remain across all sections |
| Topology terms missing `predicted` | **0** | Automated scan across all main sections (`check_wording_and_refs.py`) |
| Inline markers resolved | **7 of 16** | Resolved: 2 phase-B `[PENDING]` markers (`02_methods.md:77`, `02_methods_supplementary.md:167`), 2 environment-count `[CHECK]` markers (`02_methods.md:81`, `02_methods_supplementary.md:88`), 1 NCBI FCS-GX version `[CHECK]` marker (`02_methods_supplementary.md:14`, verified `v0.5.3` from raw report headers), 1 `L013` deletion length `[CHECK]` (`03_results.md:23` → `4,582 bp` via `read_l013_zero_coverage_block_bp`), 1 phase-B Peruvian assembly `[PENDING]` (`03_results.md:53` → populated `ok` keys) |
| Inline markers remaining (visible) | **9** (+ title/back-matter `[OWNER]` placeholders) | **5** `[CHECK: no key for ...]` in `03_results.md` (values verified in module tables, no key in `key_numbers.tsv`); **1** `[CHECK: verify full bibliographic details ...]` in `04_discussion.md`; **1** `[OWNER: sign off on requires_negctrl_review ...]` in `03_results.md`; **2** `[OWNER: repository/deposit DOI]` in `02_methods.md` (plus title-page/back-matter `[OWNER]` placeholders in `manuscript/final/manuscript.md`). All catalogued in `manuscript/checks/OPEN_ITEMS.md` |
| Main figures cited (`Fig 1`–`Fig 8`) | **8 / 8** | Strictly ascending order of first appearance; **0** uncited, **0** out of order |
| Main tables cited (`Table 1`–`Table 3`) | **3 / 3** | Strictly ascending order of first appearance; **0** uncited, **0** out of order |
| Supplementary figures cited (`Fig S1`–`Fig S25`) | **25 / 25** | **6** out-of-order citations fixed (`Fig S1`, `Fig S8`, `Fig S14`, `Fig S15`, `Fig S18`, `Fig S19`); now **strictly ascending** (**0** uncited, **0** out of order) |
| Supplementary tables cited (`Table S1`–`Table S28`) | **28 / 28** | **3** previously uncited tables added (`Table S26`, `Table S27`, `Table S28`) and **6** out-of-order tables fixed (`Table S13`, `Table S14`, `Table S17`–`Table S20`). **1** remains out of order: `Table S12` (cited after `Table S20` in the single translated-search sentence inside the census paragraph, as required by `WRITERS_BRIEF.md` rule 12) |
| Unique references merged (`references.tsv`) | **104** (101 main, 3 SI-only) | Strictly numbered `1–101` in exact order of first appearance in `manuscript.md` (+ `102–104` SI-only): **29** complete (28 enriched from local `data/literature_r2/pubmed/pubmed_*.xml` + 1 GenBank record), **3** unverified at source, **72** incomplete (16 papers + 56 software/databases; all printed with `[INCOMPLETE]`) |
| Stray `{key:...}` / `[ref:...]` in final files | **0 / 0** | Verified in both `manuscript/final/manuscript.md` and `manuscript/final/supplementary_information.md` |

---

## 2. Verification of Ruled Statements and Nomenclature

All mandatory ruled sentences and conventions from `WRITERS_BRIEF.md` and `orchestrator_rulings.md` were verified present and exact:
- **Exact family names:** `"FnIII-like oncosphere-antigen family (OAF; ...)"` and `"oncA-like FnIII group"` used consistently across Abstract, Introduction, Methods, Results, and Discussion (`TAF` given once at first use in Introduction and Results).
- ***TSOL18* copy-number sentence (ruling 10):** Both halves quoted together in Abstract, Results, and Discussion (`4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives 5–7 (4–7 without the GC-biased GA IIx library)`), with no bare single integer and no range ending at a GA IIx value.
- ***TSOL18* arrangement (ruling 10):** Head-to-tail repeated unit; excludes one array with one flank; two inverted arms compatible, arm sizes and order unresolved; `"tandem"` never applied to *TSOL16*.
- **Cross-species copy-number caveat (ruling 11):** *T. multiceps* positive control accepted with caveat that the assembly's ten units in two arms lack read support, and exact libraries per species stated (*T. saginata* 2 short-read runs; *T. asiatica* 2 short-read runs; *T. multiceps* 1 short-read + 3 PacBio runs); no assembly-based family-size comparisons.
- **Variants & *TSA18* (rulings 5 & 12):** H69Y and T37M/Y38H limited to the three *T. solium* genotypes where seen; Y69 unseen in Peruvian genotype 2 and Zambian material; *TSOL16B* confirms Gauci & Lightowlers (2003); *T. saginata* *TSA18* negative result included; residue 69 of registered vaccine construct unestablished; selection-analysis sentence included verbatim in Discussion.
- **Detection limit (ruling 6):** `"not detected in 12 non-taeniid species"` paired with predicted recall `5% (1–16%)` at Taeniidae–Hymenolepididae and *M. corti* `"undecided by sequence and by predicted structure"`.
- **Species & gene/protein formatting:** Every species name italicised and written in full at first mention (fixed 5 abbreviated first mentions in `02_methods.md`); gene/transcript names italicised (`*TSOL18*`, `*TSOL16*`, `*Tso31*`, `*To18*`, `*TSA18*`, `*Tsol15*`), protein names roman.

---

## 3. Substantive Edits Made to Drafters' Text (One Line Each)

1. `01_introduction.md` (para 1): Removed pig-trial sample sizes and six `*P*`-values, summarising experimental and field vaccine outcomes in words while keeping all references (Task 4).
2. `01_introduction.md` (para 2–6): Broke up the long gene-name/cloning sentence and tightened prose across paragraphs 2–6 from 873 words to 744 words (≤ 750-word target) without removing any claim or citation.
3. `02_methods.md` (para 1–2): Added `Table 1` and `Table S1` citations, noted `FCS-GX v0.5.3`, wrote `*Taenia crassiceps*`, `*Taenia hydatigena*`, `*Taenia pisiformis*`, `*Hymenolepis diminuta*`, and `*Hymenolepis nana*` in full at first mention, and removed inline code backticks around software/accession names for consistent PLOS NTD prose style.
4. `02_methods.md` (all sections) & `02_methods_supplementary.md`: Unified 14 duplicate reference keys (`gauci1998`, `gauci2001`, `gauci2003`, `cougle1991`, `est_lundstrom2010`, `xspecies_korhonen2022`, `mayta2007`, `parkhouse2008`, `flisser2004`, `johnson1989`, `harrison1996`, `lightowlers1996_tsag`, `gauci2008`, `gonzalez2011`) to the canonical `01_introduction_refs.tsv` keys.
5. `02_methods.md` (Gene-model curation & Transcriptome): Clarified `35 splice-evidence BAMs across 33 runs`, noted $K = 5$ chosen after inspection of the spliced-fragment ladder, and added the exact `DESeq2` union-BH denominator (`9,983` tested genes) and `ashr` *s*-value note per `WRITERS_BRIEF.md` S3-16 / S3-21.
6. `02_methods.md` (Adhesion-domain census): Added the explicit adhesion-family inclusion principle (`tetraspanins, innexins, and a neurexin-IV/Caspr row` outside the census, R1-37), stated that OAF expansion rests on detection and counts rather than a birth–death model (R1-07), and removed the shared 8-/9-mer peptide mention (R1-36).
7. `02_methods.md` (Translated search) & `02_methods_supplementary.md` (S10): Resolved the `[PENDING: negctrl_dsh ...]` markers using completed `data/search_validation/post_driver/run.log` and `results/loci_next/SUMMARY.md` (all four assemblies re-derived, negative controls and four-way cross-assembly finished, code migrated to `workflow/04_loci/`).
8. `02_methods.md` (Reproducibility) & `02_methods_supplementary.md` (S2.2): Resolved the `[CHECK: 8 vs 9 environments]` markers (nine locked Conda environments verified on disk; omitted table row logged in `OPEN_ITEMS.md`).
9. `02_methods_supplementary.md` (S1.1): Resolved the `[CHECK: NCBI FCS-GX version]` marker directly from the raw report headers (`v0.5.3`, database build `2023-01-24`, run date 13 May 2024).
10. `03_results.md` (heading 2 & para 2–3): Italicised `*TSOL18*` in heading and `*To18*` in prose, removed backticks around gene/contig/accession IDs, and cited `Fig S1` alongside `Fig 2A` so `Fig S1` precedes `Fig S2`.
11. `03_results.md` (section 4): Moved the genome-wide collapse paragraph (`Fig S8`) ahead of the variant paragraph (`Fig S9`) so supplementary figures follow strictly ascending order (`Fig S5–S7` → `Fig S8` → `Fig S9` → `Fig S10`).
12. `03_results.md` (section 4, variants): Resolved `L013` deletion to `4,582 bp {key:read_l013_zero_coverage_block_bp}` (key table over `4,585 bp` in `SUMMARY.md`), qualified `21-mer heterozygosity 0.03–0.08%` as the complete Peruvian paired-end run, and reported both single-copy SNV rates (`2.1–3.6/Mb` strict CS1 vs `0.011–0.038/kb` less-filtered Fig 4D windows) with `[CHECK: no key for ...]`.
13. `03_results.md` (section 5, family): Reordered paragraphs to match `Fig 5A → 5B → 5C` (`Fig S11–S13` → `Fig S14`/`Table S13` → `Fig S15`/`Table S14` → `Fig S16`/`Table S15` → `Fig S17`/`Table S16`), making all family supplementary figures and tables strictly ascending.
14. `03_results.md` (Comparative context): Placed Comparative context between Family and Gene models so `Fig S18`–`Fig S19` and `Table S17`–`Table S20` precede `Fig S20` and `Table S21`; replaced forbidden `"restricted to taeniid gene sets"` with `"with members only in the taeniid gene sets examined"`; inserted verified unkeyed module-table counts (`186/333`, `9/331`, `7/338`; GP50 `83, 75, 56`) with `[CHECK: no key for ...]`; resolved phase-B Huancayo/Puno & negative-control `ok` keys and replaced the novel-loci `[PENDING]` marker with `[OWNER: sign off on requires_negctrl_review ...]`.
15. `03_results.md` (Gene models & Stage): Clarified `35 splice-evidence BAMs from 33 runs`, added `{key:oaf_members__tsol_wbps}` for `42`, and inserted verified unkeyed module-table counts (`0/199,791` random intergenic GT–AG pairs; per-gene egg counts for `TsM_000406700`, `TsM_000085200`/`TsM_000120000`, and `TsM_000621200`) with `[CHECK: no key for ...]`.
16. `04_discussion.md` (throughout): Reduced repetition of secondary Results numbers (1,895 → 1,728 words) while retaining every ruled sentence; added `Table S26` and `Table S27` citations; fixed `"single assembled copies"` → `"single loci"`, `"alongside 5 / 41"` → `"among 5/41"` (preventing a 6-gene misreading), and the three `absence` phrasing hits; added explicit lectin-proxy caveat (R2-40) and non-inference of paralogue vaccine candidacy (R2-27).

---

## 4. Word Counts per Section (`manuscript/final/manuscript.md`)

| Section | Word count | Target / Limit |
|---|---:|---|
| Title page | 23 | — |
| Abstract | 282 | ≤ 300 (PLOS NTD) |
| Author Summary | 180 | 150–200 (PLOS NTD) |
| Introduction | 744 | ≤ 750 (Task 4) |
| Methods | 2,997 | — |
| Results | 2,673 | (2,608 excl. inline `[CHECK]`/`[OWNER]` markers) |
| Discussion | 1,728 | (1,707 excl. inline `[CHECK]` marker) |
| **Main body (Intro + Methods + Results + Discussion)** | **8,142** | — |
| Data & Code Availability (+ Acknowledgements/Funding placeholders) | 246 | — |
| References (101 main entries, incl. `[INCOMPLETE]` tags) | 2,203 | — |
| Main Figure Legends (Fig 1–Fig 8) | 2,246 | — |
| Supplementary Information (`supplementary_information.md` total) | 10,097 | — |

---

## 5. Potential Scientific Overstatements Relative to `SYNTHESIS.md` (Quoted Verbatim — Not Silently Rewritten)

Per editorial policy, the following sentences from the drafters' text are flagged for the authors rather than silently altered:

1. **`03_results.md` (Comparative context, paragraph 1):**
   > "three non-OAF predicted-secreted groups (OG0000088, OG0002748, OG0007978) had complete, transcribed *T. solium* models."
   - **Why flagged:** In `results/integrated/key_numbers.tsv` (`screen_secretory_groups_repeatmasked = OG0000088`, `screen_og_repeatmasked_tsol_masked = 3 of 3`, `screen_og_repeatmasked_assessment_any_rm = probable repeat / TE-derived`, `screen_og_repeatmasked_tsol_spliced = 0`) and `results/orthology/taeniid_restricted_secretory_families.tsv`, all three *T. solium* members of `OG0000088` are ≥50% repeat-masked (`probable repeat / TE-derived` under the any-RepeatMasker assessment) and have `0` spliced reads (`n_tsol_spliced_support_yes = 0` for all three groups, though `2–3` have cysticercus median TPM ≥ 1). Presenting `OG0000088` alongside `OG0002748` and `OG0007978` as a complete, transcribed secreted group without mentioning its repeat-masked / `probable repeat / TE-derived` flag overstates its credibility relative to the source table.

2. **`03_results.md` (Stage of transcription, paragraph 3):**
   > "and *Echinococcus granulosus* 17/19 (89%) expressed in activated oncospheres at higher levels vs 13.2% against its sole egg-containing adult library"
   - **Why flagged:** `SYNTHESIS.md` §2.6 and `WRITERS_BRIEF.md` §1 rule 9 / §3 state that *E. granulosus* supports `"expressed in activated oncospheres"` (`17/19 expressed (89 %) vs genome 13.2 %`) and forbid `"enriched"` for *E. granulosus* because only an egg-containing adult library is available for comparison. Although the word "enriched" is avoided, adding `"at higher levels ... against its sole egg-containing adult library"` nudges the wording toward an enrichment claim beyond `SYNTHESIS.md`'s `"expressed in activated oncospheres"`.

3. **`00_abstract.md` (Background):**
   > "*Taenia solium* causes neurocysticercosis, a major preventable cause of acquired epilepsy, and pig vaccination with oncosphere antigens TSOL18 and TSOL16 underpins control."
   - **Why flagged:** While `SYNTHESIS.md` §1 uses `"TSOL18 and TSOL16, the oncosphere antigens of the pig vaccine against Taenia solium"`, `config/literature_facts.tsv` (LF08, LF09) shows that TSOL18 has been tested in experimental and Cameroon field trials (and registered commercially), whereas TSOL16 has been tested in one five-pig experimental trial (`Gauci et al. 2012`). Saying `"TSOL18 and TSOL16 underpins control"` may read to parasitologists as claiming TSOL16 is deployed alongside TSOL18 in field control programmes.

4. **`03_results.md` (original draft, now clarified in prose; recorded here for transparency):**
   > Original drafter sentence: "Each Illumina library was essentially homozygous (21-mer heterozygosity 0.03–0.08% ...)"
   - **Why flagged:** `r2read_genomescope_p2__SRR646564` (`0.03–0.08%`) applies only to the complete Peruvian paired-end run (`SRR646564`); the GA IIx (`0.00–1.62%`) and mate-pair (`5.05–7.21%`) GenomeScope2 fits are not usable (`Fig S8B` legend). Clarified to `"21-mer heterozygosity 0.03–0.08% in the complete Peruvian paired-end run"` alongside the strict single-copy SNV rate across all three Illumina libraries (`2.1–3.6/Mb`).
