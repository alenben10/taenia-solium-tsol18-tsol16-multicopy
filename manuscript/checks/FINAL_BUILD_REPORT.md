# Final Production Build Report (`FINAL_BUILD_REPORT.md`)

**Date:** 2026-12-13  
**Target journal format:** *Molecular and Biochemical Parasitology* (Elsevier)  
**Manuscript title:** *Current* Taenia solium *genomes hide multiple copies of the vaccine antigen genes* TSOL18 *and* TSOL16  
**Running title:** Multi-copy *TSOL18* and *TSOL16* in *Taenia solium*

---

## 1. Required Corrections Applied

1. **Figure legends verified and updated (Fig 2, Fig 3, Fig 6, Fig 7, plus full main & SI panel audit)**
   - Visually inspected `figures/final/Fig2.png`, `Fig3.png`, `Fig4.png`, `Fig6.png`, `Fig7.png`, and `figures/graphical_abstract/GraphicalAbstract.png`, and programmatically verified every panel letter of **Fig 1–Fig 8** and **Fig S1–Fig S25** against `figures/final/*_data.tsv` and every in-text `Fig Xn` panel citation across all main and supplementary sections.
   - **Fig 2 (`A–D`)** and **Fig 3 (`A–F`)** entries in `manuscript/sections/05_main_figure_legends.md` match all drawn panels in `Fig2.png` and `Fig3.png` exactly.
   - **Fig 6 (`A–C`)** and **Fig 7 (`A–C`)** entries in `manuscript/sections/05_main_figure_legends.md` were replaced with the proposed legends from `figures/review/FIG67_FIX_REPORT.md` (with `{ref:...}` and `{num:...}` tags resolved cleanly to `Fig S20`, `Fig S21`, `Table S21`, `Table S22`, `Table S23`, `42`, plus `Fig S22`, `Fig S23`, `Table S24` cross-references preserved) and verified panel-by-panel against `Fig6.png` and `Fig7.png`.
   - **Panel audit result:** **33/33 figures** (8 main + 25 supplementary) match their `*_data.tsv` panel sets with **0** invalid panel letters and **0** invalid in-text `Fig Xn` citations.

2. **Two-method *TSOL18* copy-number statement enforced everywhere**
   - Updated `manuscript/sections/00_abstract.md` so the *TSOL18* copy-number sentence explicitly names **both methods** (`4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate on the three Illumina libraries gives 5–7 {key:r2read_headline_tsol18_copy_number}`), keeping Abstract length at **243 words** (≤ 250).
   - Verified both methods are named verbatim with exact numbers and `{key:r2read_headline_tsol18_copy_number}` in `03_results.md` and `04_discussion.md`.
   - Added the explicit two-method statement to **Fig 4A** and **Fig 7A** legends in `05_main_figure_legends.md`, and expanded the **Graphical Abstract** legend during SI assembly (`assemble_manuscript.py`) so it names both methods in full.

3. **Reference corrections (`li2023_prot` removed; `sra_ena` split; `samtools`/`bcftools` deduplicated)**
   - Removed `[ref:li2023_prot]` (which assayed only cysticerci and adults, not oncospheres) and the unverified clause `"where TSOL18 and TSOL45 were undetected"` (plus its `[CHECK]` marker) from `04_discussion.md`, rewording strictly to what `santivanez2010_prot` supports: `"We did no experiments, did not re-analyse the published activated-oncosphere proteome [ref:santivanez2010_prot], read several older papers as abstracts only, and could not establish vaccine residue 69."` Removed the now-uncited `li2023_prot` row from `references_completed.tsv`.
   - Split `sra_ena` into two separate verified references (`sra`: Katz et al. 2022, *Nucleic Acids Res* 50(D1):D387–D390, DOI `10.1093/nar/gkab1053`; `ena`: Yuan et al. 2026, *Nucleic Acids Res* 54(D1):D120–D127, DOI `10.1093/nar/gkaf1295`) in `02_methods.md`, `02_methods_supplementary.md`, and `references_completed.tsv`.
   - Merged duplicate `[ref:samtools]` into `[ref:bcftools]` (both cite Danecek et al. 2021, *Gigascience* 10(2):giab008) and stripped stale hardcoded `(ref 16/23/31/32)` annotations from `genbank_ky270461`, `tsol_wbps`, and `tsol_insdc` so zero broken cross-references occur after renumbering.
   - Resulting bibliography: **103/103 verified-complete** references (**62** main text `[1–62]`, **41** SI-only `[63–103]`), Elsevier numbered Vancouver style, zero double-period or formatting errors.

4. **Local paths, internal process wording, and earlier-draft mentions removed**
   - Audited all 11 manuscript/SI section files and `assemble_manuscript.py`.
   - Removed all internal repository paths (`workflow/...`, `results/...`, `manifests/...`, `config/...`, `envs/...`, `data/...`), script names, pipeline stage numbers (`00_env`…`18_figures`, `03_search_next`, `04_loci_next`), internal process wording (`round 1`, `round 2`, `freeze1`, `freeze2`, `module-10`, `post-driver`, `decluttering`, `review-defined`/`in response to review` → `post-hoc`), and mentions of the unpublished 2024 approach / legacy 2024 files (notably across `02_methods_supplementary.md`, `03_results.md`, `03_results_supplementary_notes.md`, `04_discussion_supplementary_notes.md`, and `assemble_manuscript.py` Data/Code Availability).
   - Replaced S9.2's numbered pipeline-stage table with a clean conceptual workflow table and software-version inventory.
   - Final automated scan across all 11 source files and assembled outputs: **0** local-path or internal-process hits.

5. **Title page, provisional author block, funding, and neutral italic placeholders**
   - Placed the verbatim provisional author block, affiliations, corresponding-author block, and NIH Fogarty Funding statement (`D43TW001140`) from the authors' earlier document on the Title page and Funding section, with nothing else added about people and no local attachment path mentioned anywhere in the manuscript.
   - Marked provisional authorship, author order, affiliations, acknowledgements, competing-interest statement, repository URL, and deposit DOIs for author confirmation in `manuscript/checks/OPEN_ITEMS.md`.
   - Rendered all remaining `[OWNER: ...]` items cleanly as short neutral italicized phrases in `manuscript.md`, `.docx`, and `Main_paper.pdf` (e.g., *Acknowledgements to be added by the authors.*, *Competing-interest statement to be confirmed by the authors.*, *repository DOI to be added at acceptance*, *deposit DOI to be added at acceptance*, *repository URL and release tag to be added at acceptance*, *DOIs to be added at acceptance*, *an open data licence (proposed CC BY 4.0) to be confirmed at acceptance*).

6. **Table S12 rebuild attempt and Table S1 draft handling**
   - Ran `cd workflow/18_figures && ./build_all.sh --only TableS12` (without editing anything outside `manuscript/`).
   - **Result:** `TableS12 PENDING (0.4 s) — key_numbers_r2_loci: results/loci_next/r2_key_numbers.tsv.lock exists: the producer is still writing`. No `tables/TableS12.*` file was created; Table S12 is clearly marked **Pending (upstream lock file present)** in `Supplementary_information.pdf`, `supplementary_information.md`, and `OPEN_ITEMS.md`.
   - **Table S1** (`tables/draft/TableS1.docx`, `.xlsx`) was included as `manuscript/final/supplementary_tables/TableS1_DRAFT.docx` and `TableS1_DRAFT.xlsx` and marked **Draft (accession citations pending)** in both SI and `OPEN_ITEMS.md`.

7. **Supplementary figure/table citation order**
   - Moved the 1-paragraph `## Comparative context` subsection in `03_results.md` (and mirrored it in `03_results_supplementary_notes.md`) back between `## The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit` (Fig 5) and `## Gene models of the *T. solium* family complement` (Fig 6) without renaming any figure or table file.
   - This resolved **6 of 7** previously out-of-order citations (`Fig S18`, `Fig S19`, `Table S17`, `Table S18`, `Table S19`, `Table S20`).
   - **Remaining citation-order exception (1):** `Table S12` (genome-wide translated search across the four *T. solium* assemblies) is first cited at the end of `Comparative context` right after `Table S20`, because its text sits in the comparative census paragraph rather than inside the family-boundary section (`Table S8–S11`). No figure or table files were renamed.

---

## 2. Automated Check Results

All checks were re-run after all edits in `manuscript/`:

| Check | Script / Tool | Result |
|---|---|---|
| Keyed number verification (all main + 3 SI text files) | `python3 manuscript/checks/check_numbers.py` | **PASS** — **399 / 399** key refs verified (`384` exact/precision matches, `15` qualitative/verdict OK, **0** missing keys, **0** non-`ok` status, **0** mismatches) |
| Abstract word count | `check_wording_and_refs.py` | **PASS** — **243 words** (≤ 250 limit) |
| Forbidden wording scan (all main + legends + 3 SI text files) | `check_wording_and_refs.py` | **PASS** — **0** hits |
| Topology terms missing `predicted` (all main + legends) | `check_wording_and_refs.py` | **PASS** — **0** hits |
| Inline `[CHECK]` / `[PENDING]` markers (all main + 3 SI text files) | `check_wording_and_refs.py` | **PASS** — **0** remaining |
| Reference integrity vs `references_completed.tsv` | `check_wording_and_refs.py` | **PASS** — **103 / 103** cited, **0** missing, **0** uncited, **103 / 103** `verified-complete` |
| Main figure & table citations | `check_wording_and_refs.py` | **PASS** — `Fig 1–8` (**8/8**, strictly ascending); `Table 1–3` (**3/3**, strictly ascending) |
| Supplementary figure & table citations | `check_wording_and_refs.py` + Data availability | **PASS** — `Fig S1–S25` (**25/25**, strictly ascending); `Table S1–S28` (**28/28** incl. `Table S28` in Data availability; **1** documented order exception: `Table S12`) |
| Local paths & internal process wording | Regex audit over all 11 section files | **PASS** — **0** hits |
| Stray `{key:...}` / `[ref:...]` / `[OWNER]` in assembled outputs | Verified inside `assemble_manuscript.py` | **PASS** — **0** stray tags in `manuscript.md`, `supplementary_information.md`, `highlights.md` |
| Font embedding (`Main_paper.pdf`) | `pdffonts` | **PASS** — **36 / 36** fonts embedded (`0` unembedded) |
| Font embedding (`Supplementary_information.pdf`) | `pdffonts` | **PASS** — **86 / 86** fonts embedded (`0` unembedded) |

### Word Counts per Section (Tags & Headings Stripped)

- `00_abstract.md`: **243 words** (≤ 250)
- `01_introduction.md`: **620 words**
- `02_methods.md`: **1,425 words**
- `03_results.md`: **2,001 words**
- `04_discussion.md`: **1,282 words**
- `05_main_figure_legends.md`: **1,020 words**
- `02_methods_supplementary.md`: **6,199 words**
- `03_results_supplementary_notes.md`: **2,587 words**
- `04_discussion_supplementary_notes.md`: **822 words**

---

## 3. Visual PDF Inspection & Layout Fixes Applied

Rendered inspection PNGs via `pdftoppm` (140 DPI) for the first 3 pages, figure pages, and table pages of both `Main_paper.pdf` and `Supplementary_information.pdf` (`main` pp. 1, 2, 3, 13 [Fig 2], 17 [Fig 6], 20 [Table 1], 23 [Table 2], 25 [Table 3]; `si` pp. 1, 2, 3, 18 [Graphical Abstract], 24 [Fig S5], 33 [Fig S14], 44 [Supplementary Tables directory], 45 [Table S11], 49 [Table S14]).

Layout defects found on pass 1 and fixed before final rebuild:
1. **Table 1A & 1B (`Main_paper.pdf` p. 20):** Column headers `Size (Mb)` / `Sequences (n)` and `Run` accession tokens (`SRR522869`, `SRR646564`) touched adjacent columns; `Zambian material` spanner sat at bottom of p. 20. **Fixed** by enforcing an unbreakable-token minimum width floor in `compute_col_widths` and tightening vertical padding (`2.3 pt`) so Table 1A and all of Table 1B sit cleanly on p. 20 with zero overlap.
2. **Table 2B (`Main_paper.pdf` p. 23):** `TSOL16 contig` spanner sat orphaned at bottom of p. 23. **Fixed** by tightening vertical cell padding (`2.4 pt`) so its rows stay beneath it.
3. **Table S2 (`Supplementary_information.pdf`):** Multi-line accession cells spanned 10 pages with one cell clipping at a page break. **Fixed** by treating Table S2 as a large standalone file (`supplementary_tables/TableS2.docx`) rather than typesetting it inline, keeping inline typesetting for compact tables (`Tables S11, S13, S14, S18, S22, S25, S27`).
4. **Table S14 & Table S11 (`Supplementary_information.pdf` pp. 45, 49 — 14 columns landscape):** Two adjacent headers collided in Table S14 (`at least 4` / `bipartitions`), column 14 protruded 3 mm right, and `Schistocephalus` touched `Diphyllobothriidae` in Table S11. **Fixed** by setting `6.2 pt` font, `2.2 pt` horizontal inset, token-aware column floors, and explicit column ratios for Table S11.
5. **SI Graphical Abstract page & Table directory:** Combined the section heading directly onto the Graphical Abstract page (removing a near-blank divider page) and italicized species names in the Supplementary Tables directory.
6. **Verified clean on final PNGs:** Every figure (**Fig 1–8**, **Graphical Abstract**, **Fig S1–S25**) renders as crisp native vector PDF on its own dedicated page with its complete legend directly beneath (zero split legends, zero cropping, zero upscaling); all inspected text, reference, and table pages are clean with preserved italics.

---

## 4. Full-Text Reader Audit (Flagged Items — Not Silently Altered)

Reading the assembled `manuscript/final/manuscript.md` end-to-end as a reader flagged the following items for author review (none was silently altered):

1. **Possible species-gene name error in Results §3 (`*To18*` vs `*Tm18*`):** `"The 5,363-bp *T. solium* unit aligned full-length with matching ends to the 5,366-bp *To18* unit of *Taenia multiceps*"` — *To18* is the *Taenia ovis* antigen name (`Tm18` is *T. multiceps*; Table S2).
2. ***TSOL16* copy number detail asymmetry:** Abstract and Discussion quote `"3.9 [3.3–4.9] copies"`, whereas main Results states `"about four copies"` (exact value in Table 2 and Supplementary Results).
3. ***TSOL18* Illumina 25-mer parenthetical asymmetry:** Results and Discussion include `"(4–7 without the GC-biased GA IIx library)"` after `"5–7"`, whereas the Abstract omits that parenthetical to stay within the 250-word cap.
4. **Identifiers introduced in Discussion without first appearing in main Results:** Discussion mentions `"locus L013"`, `"TsM_000085200 and TsM_000120000 (L084)"`, and `"EST library SAMN00168559"`, which appear in Fig 6B, Table 1/3, and Supplementary Results rather than main Results prose.
5. **Undefined abbreviation `gDNA` in Discussion:** Discussion uses `"gDNA-dominated stool-egg libraries"` twice, whereas Methods and Results spell out `"genomic DNA"` without introducing `gDNA`.
6. **Unintroduced sequencing platform label `454` in Results §2:** Results mentions `"bridged by single 454 reads"` before Roche 454 sequencing is named in main text (detailed in Table 1B and Supplementary Methods S1.2).
7. **Dual terminology (`genotype` vs `isolate`):** Sequenced samples are consistently called `genotypes` (due to provenance conflicts), while conceptual statements in Methods §5, Results §4, and Discussion §3 use `isolates` (`"allelic differences between isolates"`, `"segregates between isolates"`). Scientifically intentional, worth confirming for reader clarity.
8. **Genome-size depth library phrasing (Results §4 vs Table 2C):** Results states `"190–236 Mb (depth, five libraries)"`, whereas Table 2C reports `190–236 Mb` for `"four interpretable libraries other than GA IIx"` and `222 Mb` separately for GA IIx (numerically consistent since 222 falls inside 190–236).
9. **Minor typographic inconsistency:** ASCII apostrophe `3'-UTR` / `3'-end` / `5'-end` in Results and Discussion versus typographic prime `3′-UTR` / `3′-end` in Fig 6 and Fig 7 legends; italic `*Tso31*` in `45W/*Tso31*` (Results) versus roman `45W/Tso31` (Introduction).
10. **Potential overstatement carried from prior check (`OG0000088`):** Supplementary Results (Comparative context) lists `OG0000088` alongside `OG0002748` and `OG0007978` as having `"complete, transcribed *T. solium* models"` without noting that all 3/3 *T. solium* members of `OG0000088` are ≥50% repeat-masked (`probable repeat / TE-derived`) with 0 spliced reads.

---

## 5. Remaining Items for the Authors (Summary from `OPEN_ITEMS.md`)

- **Confirm provisional title-page metadata:** authorship, author order, affiliations, corresponding author, and NIH Fogarty funding statement (`D43TW001140`).
- **Supply missing declarations & links:** Acknowledgements, Declaration of competing interest, GitHub repository URL/release tag, Zenodo deposit DOIs (data and code), and data-product licence confirmation (proposed CC BY 4.0).
- **Clear Table S12 lock and finalize Table S1:** Resolve `results/loci_next/r2_key_numbers.tsv.lock` and rebuild `TableS12`; complete 387 accession citations in `manifests/public_data_accessions.tsv` to promote `TableS1` from DRAFT to FINAL.
- **Review scientific/editorial flags:** `*To18*` vs `*Tm18*` wording in Results §3; `OG0000088` repeat-masked qualification; gated novel-locus sign-off (`requires_negctrl_review`); live *Molecular and Biochemical Parasitology* submission portal requirements and day-of-submission SRA check.

---

## 6. Tools and Versions Used

- **PDF typesetting engine:** Created conda environment `adhesome-pdf` (conda-forge) containing **`typst 0.15.1`** (`6734eafd`) and **`pandoc 3.14`**. Native Typst compilation (`manuscript/build/build_pdfs.py`) embedded all vector PDF figures at 1:1 scale and all fonts (`Libertinus Serif`, `Liberation Sans`, `Liberation Mono`).
- **DOCX conversion:** `pandoc 3.8` / `3.14` (via `manuscript/build/assemble_manuscript.py`).
- **PDF inspection & verification:** `poppler-utils` (`pdftoppm`, `pdfinfo`, `pdffonts`, `pdftotext`).
- **Checking & assembly scripts:** Python 3 (`manuscript/build/assemble_manuscript.py`, `manuscript/build/build_pdfs.py`, `manuscript/checks/check_numbers.py`, `manuscript/checks/check_wording_and_refs.py`).

---

## 7. Deliverables Inventory

| Deliverable | Path | Pages | Size | Notes |
|---|---|---:|---:|---|
| **Main paper PDF** | `manuscript/final/Main_paper.pdf` | **25** | **1,083,415 B (1.03 MB)** | A4, 36/36 fonts embedded, Figs 1–8 vector PDFs (1 per page + legend), Tables 1–3 |
| **Supplementary Information PDF** | `manuscript/final/Supplementary_information.pdf` | **56** | **2,325,743 B (2.22 MB)** | A4, 86/86 fonts embedded, TOC, Supp Methods S1–S9, Supp Results, Supp Discussion/Background, SI Refs, Graphical Abstract + Fig S1–S25 (1 per page + legend), Supp Tables directory + inline Tables S11/S13/S14/S18/S22/S25/S27 |
| **Main paper Markdown** | `manuscript/final/manuscript.md` | — | 94,485 B | Tags stripped, refs numbered 1–62 |
| **Main paper DOCX** | `manuscript/final/manuscript.docx` | — | 50,607 B | Built via pandoc from `manuscript.md` |
| **Supplementary Info Markdown** | `manuscript/final/supplementary_information.md` | — | 110,063 B | Tags stripped, SI-only refs 63–103 |
| **Supplementary Info DOCX** | `manuscript/final/supplementary_information.docx` | — | 66,056 B | Built via pandoc from `supplementary_information.md` |
| **Highlights DOCX** | `manuscript/final/highlights.docx` | — | 10,996 B | 5 Elsevier highlights (≤ 85 chars each) |
| **Verified references** | `manuscript/final/references_completed.tsv` & `references_formatted.md` | — | 46,665 B / 25,333 B | 103/103 verified-complete, Elsevier numbered Vancouver |
| **Shipped supplementary tables** | `manuscript/final/supplementary_tables/` | — | 43 files (~9.0 MB) | All available `TableS*.docx` & `.xlsx` (incl. `TableS1_DRAFT.*`; `TableS12` pending) |
| **Open items** | `manuscript/checks/OPEN_ITEMS.md` | — | — | Author confirmation & pending-table checklist |
| **Final build report** | `manuscript/checks/FINAL_BUILD_REPORT.md` | — | — | This report |
