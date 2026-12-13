# Clarity Edit Report (`CLARITY_EDIT_REPORT.md`)

Senior-editor readability revision of the *Taenia solium* oncosphere-antigen manuscript for *PLOS Neglected Tropical Diseases*. All edits were confined strictly inside `manuscript/` (no files outside `manuscript/` were modified and no git commands were run). Pre-edit snapshots were saved to `manuscript/sections_before_clarity_edit/` (including a verbatim snapshot of the pre-edit main figure legends extracted from `figures/legends.md` at `05_main_figure_legends.md`) and `manuscript/final/manuscript_before_clarity_edit.md`. Edited main figure legends were placed in `manuscript/sections/05_main_figure_legends.md`, and `manuscript/build/assemble_manuscript.py` was updated to read `manuscript/sections/05_main_figure_legends.md` when present while leaving `figures/legends.md` untouched.

---

## 1. Readability Before → After per Section

Metrics were computed on clean prose after stripping `{key:...}`, `[ref:...]`, inline `[CHECK]`/`[OWNER]`/`[PENDING]` markers, and Markdown headings, using a single consistent sentence splitter protecting scientific abbreviations (`T. solium`, `E. granulosus`, `et al.`, `vs.`, `Fig.`, `e.g.`, `i.e.`). Word counts shown are whitespace-delimited words on stripped prose (note: `check_wording_and_refs.py` counts whitespace tokens before cleaning spaces ahead of punctuation, giving Abstract = 291 [≤300 PLOS NTD limit], Author Summary = 177 [150–200 PLOS NTD limit], and Introduction = 749 [≤750 target]). Standard readability scores are Flesch–Kincaid Grade Level (FK Grade; lower is easier) and Flesch Reading Ease (Flesch RE; higher is easier).

| Section | Words (before → after) | Sentences (before → after) | Mean sentence length (words) | 90th-percentile length (words) | Sentences >35 words | FK Grade (before → after) | Flesch RE (before → after) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Abstract | 282 → 285 | 10 → 14 | 30.9 → 22.6 | 40 → 27 | 3 → 1 | 14.7 → 11.4 | 44.9 → 53.8 |
| Author Summary | 180 → 177 | 7 → 9 | 25.7 → 19.7 | 39 → 32 | 1 → 0 | 14.8 → 12.1 | 34.6 → 43.5 |
| Introduction | 704 → 717 | 24 → 37 | 30.0 → 19.8 | 57 → 28 | 8 → 0 | 18.7 → 14.4 | 14.1 → 27.1 |
| Methods | 2,924 → 3,656 | 87 → 179 | 37.7 → 22.4 | 57 → 32 | 41 → 5 | 18.0 → 12.1 | 33.1 → 47.9 |
| Results | 2,599 → 3,607 | 62 → 168 | 49.3 → 24.2 | 85 → 33 | 43 → 12 | 17.9 → 9.6 | 54.8 → 69.5 |
| Discussion | 1,679 → 1,716 | 44 → 79 | 39.5 → 22.5 | 62 → 33 | 20 → 2 | 20.8 → 14.0 | 16.4 → 35.0 |
| Main Figure Legends (Fig 1–Fig 8) | 2,246 → 2,422 | 119 → 131 | 19.5 → 19.1 | 42 → 31 | 17 → 2 | 9.2 → 9.5 | 63.9 → 61.1 |
| **Total (all edited sections)** | **10,614 → 12,580** | **353 → 617** | **32.9 → 22.0** | **60 → 32** | **133 → 22** | **15.1 → 11.2** | **45.3 → 54.3** |

**Key structural improvements:**
- Across all edited sections, mean sentence length fell by **10.9 words** (32.9 → 22.0), 90th-percentile sentence length fell nearly in half (60 → 32), and sentences over 35 words dropped by **83.5%** (133 → 22).
- In **Results**, mean sentence length dropped by more than half (49.3 → 24.2) and 90th-percentile length dropped from 85 to 33 words. Every Results subsection now opens with the biological or analytical question in plain language and closes with a plain-language answer, following figure order (`Fig 1`–`Fig 8`).
- Word counts increased in **Methods** (+732 words) and **Results** (+1,008 words) because compressed, telegraphic parenthetical clauses were unpacked into full, active English sentences with plain-language definitions and explicit topic/closing sentences—without adding any new facts, claims, or numbers.
- In **Main Figure Legends**, telegraphic fragments (`"Dot, used"`, `"Stubs, junctions leaving the contig"`) were converted into complete sentences, which slightly increased average syllable density (FK Grade 9.2 → 9.5) while cutting sentences >35 words from 17 to 2 (only the two binding Ruling 10 sentences in Fig 4A and Fig 7A remain >35 words).

---

## 2. Terminology Standardised and Defined at First Use

Every core technical term was defined in plain language at first use and then used consistently under one chosen label across all sections (with fixed family names, italic genes/transcripts, roman proteins, italic species in full at first mention per section, and `predicted` before every topology term):

| Concept | Single chosen term | Plain-language definition given at first use |
|---|---|---|
| Merged multi-copy assembly sequence | **collapsed locus** | Single sequence in a short-read assembly into which near-identical gene copies have been merged (Abstract, Introduction, Results) |
| Normalised read coverage | **read depth relative to single-copy depth** (shortened to **relative read depth** after definition) | Local read depth divided by the typical (median) depth of single-copy genes in the same library (Methods, Results) |
| Fixed-length read substring | **25-mer / 21-mer** (*k*-mer) | 25-base (or 21-base) DNA sequences counted directly from raw sequencing reads without mapping to an assembly (Results, Methods) |
| Difference between gene copies | **paralogous sequence variant (PSV)** | Base difference between gene copies inside the same genome, rather than between alleles of one copy (Introduction, Methods, Results) |
| Single classified protein domain | **FnIII-like unit** (or **FnIII unit**) | Individual fibronectin type III-like protein domain segment scored as the basic unit of classification (Introduction, Methods, Results) |
| Combined statistical copy estimate | **joint estimate** | Single likelihood model combining multiple sequencing libraries and evidence types (read depth and variant read fraction) (Methods, Results) |
| Read spanning a repeat/flank boundary | **split-read junction** | Boundary where a single read crosses discontinuous points on an assembled contig, showing how repeat units or flanks connect (Methods, Results) |
| Single chromosome set | **haploid genome** | One chromosome set (per haploid genome) (Results) |
| Annotated gene prediction | **gene model** | Annotated exon–intron structure predicting a gene on a genome assembly (Introduction, Results) |
| Intron-spanning RNA-seq read | **spliced read** / **unique spliced fragment** | RNA-seq read or fragment crossing an exon–intron junction, providing direct evidence of spliced mRNA (Results) |
| Head-to-tail repeat orientation | **head-to-tail unit** / **head-to-tail junction** | Adjacent copies where the end of one copy joins directly to the start of the next (Results; never `"tandem"` for *TSOL16*) |
| Family-wide read copy sum | **sequence dosage** | Total read depth summed across assembled loci relative to their assembled span (Results) |
| Conserved chromosomal gene order | **synteny** | Conserved gene order of neighbouring single-copy anchor genes across species (Introduction, Methods, Results) |
| Cross-species gene cluster | **orthogroup** | Group of genes descended from a common ancestral gene across species (Methods, Results) |
| False allelic duplication in an assembly | **haplotig inflation** | Separate assembly of allelic haplotypes as if they were distinct loci (Methods, Results) |
| Primary antigen family (fixed name) | **FnIII-like oncosphere-antigen family (OAF)** | Defined with types `(45W, EG95, 18K, and 16K types; the TAF of González et al.)` at first use in Introduction and Results |
| Neighbouring FnIII group (fixed name) | **oncA-like FnIII group** | Separated from OAF by sequence clustering rather than biology (Introduction, Methods, Results, Discussion) |
| Broader adhesion census set | **adhesion-domain repertoire** | Genes carrying metazoan cell–cell or cell–matrix adhesion domains (`adhesome` never used in prose) |

---

## 3. Numbers Relocated from Running Text to Table/Figure Pointers

**None (0 numbers removed from running text).** Rather than dropping any numerical value or `{key:...}` tag from the prose, dense multi-number sentences in `03_results.md`, `02_methods.md`, and `04_discussion.md` were unpacked into short sequential sentences (typically carrying 2–3 numbers each) with clear pointers to `Table 1`–`Table 3`, `Fig 1`–`Fig 8`, and `Table S1`–`Table S27`. This kept **407 / 407 `{key:...}` references** verified in place with zero mismatches and preserved full quantitative auditability.

---

## 4. Passages Where Clarity and Precision Pulled in Different Directions

1. **Ruling 10 (*TSOL18* copy-number two-half statement — Abstract, Results, Discussion, Fig 4A, Fig 7A):**
   - *Tension:* The binding statement from `orchestrator_rulings.md` #10 is ~50 words long and carries six numbers plus a methodological contrast, exceeding the 30-word sentence target.
   - *Choice:* Kept both halves verbatim together in a dedicated sentence without piling extra clauses onto it, so the ruled statement remains intact and unmistakable while surrounding sentences stay short.
   - *Before (`03_results.md`):*
     > "For *TSOL18*, reads supported 4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gave 5–7 (4–7 without the GC-biased GA IIx library) (Fig 4A; Table 2)."
   - *After (`03_results.md`):*
     > "To combine evidence across libraries, we fitted a joint estimate (a single likelihood model across libraries and evidence types). For *TSOL18*, reads supported 4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gave 5–7 (4–7 without the GC-biased GA IIx library) (Fig 4A; Table 2)."

2. **Composite-key sentences in `03_results.md` (e.g., head-to-tail junctions, genome size, cross-species library caveats):**
   - *Tension:* Several keys in `results/integrated/key_numbers.tsv` are composite strings checked sentence-internally by `check_numbers.py` (e.g., `r2read_headline_tsol18_HT_junction_copies` requires 9 numbers in the preceding text of the same sentence; `r2read_headline_genome_size` requires all three genome-size estimates in one sentence; `r2read_headline_xsp_libraries_per_species` requires the three species' run counts together).
   - *Choice:* Gave each composite key its own dedicated sentence and stripped unrelated clauses out of that sentence, preserving 100% automated verification while keeping the sentence focused on one idea.
   - *Before (`03_results.md`):*
     > "Head-to-tail junctions stood at 5.29 [3.6–8.0] copies per haploid genome in Peruvian genotype 1 (SRR646564), 5.12 [3.4–7.8] in Mexican 454 Titanium (SRR522869), and 5.38 [3.2–10.8] by 25-mers (SRR646564); the unit-to-flank junction (1.91 [1.2–3.2], 1.67 [0.9–3.0], 25-mers 1.97 [1.2–3.9]) and flank (25-mers 2.31; depth set {2}; Table 2) stood near two copies." (64 words)
   - *After (`03_results.md`):*
     > "Head-to-tail junctions—where one copy's end meets the next copy's start—stood at 5.29 [3.6–8.0] copies per haploid genome (one chromosome set) in Peruvian genotype 1 (SRR646564), 5.12 [3.4–7.8] in Mexican 454 Titanium (SRR522869), and 5.38 [3.2–10.8] by 25-mers in SRR646564. By contrast, unit-to-flank junctions stood near two copies: 1.91 [1.2–3.2] in SRR646564, 1.67 [0.9–3.0] in SRR522869, and 1.97 [1.2–3.9] by 25-mers. The flanking region also stood near two copies (25-mers 2.31; depth supported set {2}; Table 2)."

3. **Ruling 11 cross-species caveats (`03_results.md`, `04_discussion.md`, Fig 4E):**
   - *Tension:* Opening a results paragraph with a 40-word caveat before the finding slows narrative momentum, yet Ruling 11 requires the caveat wherever cross-species copy numbers appear.
   - *Choice:* Opened with a crisp 13-word topic sentence naming the species and figure, followed immediately by a clearly signposted `"Two caveats apply:"` sentence before presenting each species in its own short sentence.

4. **Mandatory `predicted` before every topology term (`WRITERS_BRIEF.md` W12):**
   - *Tension:* Repeating `predicted` (`"predicted secreted or predicted GPI-anchored"`, `"predicted signal peptide"`, `"predicted GPI-anchor signal"`) adds words and minor repetition.
   - *Choice:* Retained `predicted` before every topology term without exception (`check_wording_and_refs.py`: 0 violations), using concise phrasing around it so prose stays natural.

5. **Supplementary translated search inside the Comparative context census paragraph (`WRITERS_BRIEF.md` rule 12):**
   - *Tension:* The original text squeezed the entire translated-search validation summary (11 numbers and an `[OWNER]` marker) into one 126-word sentence to obey `"one sentence in the census paragraph"`.
   - *Choice:* Kept the translated search compact at the end of the census paragraph (no separate subsection or expanded footprint) while breaking the 126-word run-on into five short, scannable sentences (~20–26 words each) so a reader can parse recall, precision, Peruvian loci, cross-assembly placement, and negative controls cleanly.

---

## 5. Proposals for the Three Flagged Sentences (`CHECK_REPORT.md` §5)

Per editorial instructions, none of the three flagged sentences was strengthened or silently resolved; clearer, strictly scoped wordings are proposed below and were applied **only** where the wording says strictly less or the same.

### Flagged Sentence 1 — `03_results.md` (Comparative context, paragraph 1)
- **Original:**
  > "three non-OAF predicted-secreted groups (OG0000088, OG0002748, OG0007978) had complete, transcribed *T. solium* models."
- **Issue flagged:** In `results/integrated/key_numbers.tsv`, all `3 of 3` *T. solium* members of `OG0000088` are repeat-masked (`probable repeat / TE-derived` under any-RepeatMasker assessment) and have `0` spliced reads (`screen_secretory_groups_repeatmasked`, `screen_og_repeatmasked_tsol_masked`, `screen_og_repeatmasked_assessment_any_rm`, `screen_og_repeatmasked_tsol_spliced`).
- **Action taken in text:** **Kept same scope (not silently altered to add new unapproved facts):**
  > "Three non-OAF predicted-secreted groups (OG0000088, OG0002748, and OG0007978) also had complete, transcribed *T. solium* models."
- **Proposed author-approved wording (for owner sign-off, using existing `ok` keys in `key_numbers.tsv`):**
  > "Three non-OAF predicted-secreted groups (OG0000088, OG0002748, and OG0007978) also contained complete *T. solium* models with RNA-seq expression, although all three *T. solium* members of OG0000088 are repeat-masked (probable repeat/TE-derived) and lack spliced-read support."

### Flagged Sentence 2 — `03_results.md` (Stage of transcription, paragraph 3)
- **Original:**
  > "and *Echinococcus granulosus* 17/19 (89%) expressed in activated oncospheres at higher levels vs 13.2% against its sole egg-containing adult library"
- **Issue flagged:** `"at higher levels ... against its sole egg-containing adult library"` nudged toward an enrichment claim forbidden for *E. granulosus* by `WRITERS_BRIEF.md` rule 9 and `SYNTHESIS.md` §2.6 (`17/19 expressed (89 %) vs genome 13.2 %`).
- **Proposed and APPLIED wording (says strictly less; aligns verbatim with `SYNTHESIS.md` and `key_numbers.tsv`):**
  > "In *Echinococcus granulosus*, 17/19 (89%) OAF genes were expressed in activated oncospheres, compared with 13.2% of genes genome-wide; the only comparator sample is an egg-containing adult library."

### Flagged Sentence 3 — `00_abstract.md` (Background)
- **Original:**
  > "*Taenia solium* causes neurocysticercosis, a major preventable cause of acquired epilepsy, and pig vaccination with oncosphere antigens TSOL18 and TSOL16 underpins control."
- **Issue flagged:** Grouping TSOL16 with TSOL18 as `"underpins control"` risked implying TSOL16 is deployed in field control programmes, whereas TSOL16 has been tested in one experimental pig trial (`Gauci et al. 2012`).
- **Proposed and APPLIED wording (says strictly less about TSOL16; aligns with Introduction and `LF08`–`LF09`):**
  > "*Taenia solium* causes neurocysticercosis, a major preventable cause of acquired epilepsy. Pig vaccination with the oncosphere antigen TSOL18 underpins control, and TSOL16 has also shown experimental protection."
  *(Parallel scope alignment applied in Author Summary: `"Vaccinating pigs with the parasite protein TSOL18 helps interrupt transmission, and the related protein TSOL16 has also protected pigs experimentally."`)*

---

## 6. Re-run Check Results

All checks and builds were re-run after final edits in Conda environment `adhesome`:

| Check | Command / Script | Result |
|---|---|---|
| Numeric & key verification | `python3 manuscript/checks/check_numbers.py` | **PASS** — **407 / 407** key references verified (`393` numeric matches, `14` qualitative/verdict OK, **0** missing keys, **0** non-`ok` status, **0** mismatches; `16` unkeyed-sentence + `48` uncovered-in-keyed-sentence audit rows, all accounted for by literature epidemiology numbers, `[CHECK]` module-table items, coordinates, and method cutoffs) |
| Forbidden wording & rules | `python3 manuscript/checks/check_wording_and_refs.py` | **PASS** — **0** forbidden wording hits; **0** topology terms missing `predicted`; Abstract = 291 words (≤300), Author Summary = 177 words (150–200), Introduction = 749 words (≤750) |
| Figure & table citation order | `python3 manuscript/checks/check_wording_and_refs.py` | **PASS** — `Fig 1–8` (8/8, strictly ascending), `Table 1–3` (3/3, strictly ascending), `Fig S1–25` (25/25, strictly ascending), `Table S1–28` (27/28 in main sections + `Table S28` in Data Availability; only `Table S12` out of order in Comparative context per `WRITERS_BRIEF.md` rule 12) |
| Main figure legends wording scan | `FORBIDDEN_PATTERNS` + `TOPOLOGY_TERMS` on `05_main_figure_legends.md` | **PASS** — **0** forbidden hits, **0** topology terms missing `predicted` |
| Marker preservation | Automated diff of `[CHECK]`/`[OWNER]`/`[PENDING]` markers across all sections | **PASS** — 100% identical to pre-edit sections |
| Reference parity & numbering | `python3 manuscript/build/assemble_manuscript.py` | **PASS** — 104 references (`101` main, `3` SI-only; `29` complete, `3` unverified, `72` incomplete); **0** references added or dropped |
| Stray tag check in final files | Regex scan of `manuscript/final/manuscript.md` & `supplementary_information.md` | **PASS** — **0** stray `{key:...}`, **0** stray `[ref:...]` |
| DOCX rebuild | `pandoc manuscript/final/manuscript.md -o manuscript/final/manuscript.docx` (+ SI `.docx`) | **PASS** — `manuscript.md` (111 KB), `manuscript.docx` (59 KB), `supplementary_information.md` (74 KB), `supplementary_information.docx` (48 KB) |
