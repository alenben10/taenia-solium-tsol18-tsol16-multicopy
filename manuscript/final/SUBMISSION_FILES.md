# Submission Files and PLOS Neglected Tropical Diseases Compliance Check

Repository root: `/media/berg/ba5636bc-c880-4dcb-99bf-7ff8711e8633/taenia-solium-adhesome-v2`

## 1. PLOS NTD Requirements Verified from Files

| Requirement | PLOS NTD guideline | Verified status | Value / Details |
|---|---|---|---|
| Abstract length | ≤ 300 words, structured (Background, Methodology/Principal Findings, Conclusions/Significance) | **PASS** | 282 words (`manuscript/final/manuscript.md`) |
| Author Summary length | 150–200 words, non-technical | **PASS** | 180 words (`manuscript/final/manuscript.md`) |
| Main manuscript format | DOCX (`.docx`) or LaTeX/RTF | **PASS** | `manuscript/final/manuscript.docx` (generated via `pandoc` from `manuscript/final/manuscript.md`) |
| Main figures format | TIFF (`.tif`, 300–600 dpi) or EPS; PDF for review | **PASS** | All 8 main figures (`Fig1`–`Fig8`) present as 600-dpi `.tif` and vector `.pdf` in `figures/final/` (`FINAL` in `figures/README.md`) |
| Main figure dimensions | Max width 190.5 mm (7.5 in); max height 222.25 mm (8.75 in) | **PASS** | All 8 main figures are 170 mm wide; heights range 105–205 mm (`figures/README.md`) |
| Main figure file size | ≤ 10 MB per figure file | **PASS** | All 8 main `.tif` files are 1.04–1.51 MB (`.pdf`: 0.03–0.13 MB) |
| Supplementary figures | TIFF/PDF, ≤ 10 MB per file | **PASS** | All 25 supplementary figures (`FigS1`–`FigS25`) `FINAL`; max `.tif` 2.71 MB, max `.pdf` 0.13 MB |
| Main tables | Editable DOCX/text (3 main tables) | **PASS** | `tables/Table1.docx`–`Table3.docx` (`FINAL`) |
| Supplementary tables | DOCX/XLSX/TSV (`TableS1`–`TableS28`) | **26/28 FINAL; 2 BLOCKED** | `TableS1` is currently `DRAFT` (`tables/draft/TableS1.docx`, awaiting upstream accession citations); `TableS12` is `PENDING` (phase B finished; rebuild needed via `workflow/18_figures/build_all.sh --only TableS12`) |
| Graphical abstract | Optional; TIFF/PNG/PDF | **PASS** | `figures/graphical_abstract/GraphicalAbstract.tif` (0.38 MB; 170 × 60 mm), `.pdf`, `1328x531.png`, `920x300.png` (`FINAL`) |
| Reference style | Numbered in order of first appearance (Vancouver/PLOS brackets) | **NEEDS COMPLETION** | Strictly numbered 1–101 in order of first appearance; 29 complete, 3 unverified at source, 72 incomplete (marked `[INCOMPLETE]`; see `manuscript/checks/OPEN_ITEMS.md`) |
| Title page / ethics / funding / DOIs | Complete metadata | **NEEDS OWNER** | Placeholders `[OWNER: authors]`, `[OWNER: affiliations]`, `[OWNER: corresponding author]`, `[OWNER: acknowledgements]`, `[OWNER: funding statement]`, and Zenodo/GitHub DOIs remain in `manuscript/final/manuscript.md` |

---

## 2. Complete Submission File List

### Manuscript and Supplementary Information
- **Main manuscript (DOCX):** `manuscript/final/manuscript.docx`
- **Main manuscript (Markdown source):** `manuscript/final/manuscript.md`
- **Supplementary Information (DOCX):** `manuscript/final/supplementary_information.docx` (Supplementary Methods, SI-only references, Supplementary Figure Legends, Supplementary Table List)
- **Supplementary Information (Markdown source):** `manuscript/final/supplementary_information.md`
- **Merged reference table:** `manuscript/final/references.tsv`

### Main Figures (8 of 8 FINAL; submit `.tif` at 600 dpi; `.pdf` masters alongside)
| Figure | Size (mm) | TIFF path (size) | PDF path (size) | Status |
|---|---|---|---|---|
| Fig 1 | 170 × 190 | `figures/final/Fig1.tif` (1.40 MB) | `figures/final/Fig1.pdf` (0.06 MB) | FINAL |
| Fig 2 | 170 × 185 | `figures/final/Fig2.tif` (1.15 MB) | `figures/final/Fig2.pdf` (0.10 MB) | FINAL |
| Fig 3 | 170 × 185 | `figures/final/Fig3.tif` (1.13 MB) | `figures/final/Fig3.pdf` (0.13 MB) | FINAL |
| Fig 4 | 170 × 190 | `figures/final/Fig4.tif` (1.35 MB) | `figures/final/Fig4.pdf` (0.06 MB) | FINAL |
| Fig 5 | 170 × 205 | `figures/final/Fig5.tif` (1.51 MB) | `figures/final/Fig5.pdf` (0.06 MB) | FINAL |
| Fig 6 | 170 × 195 | `figures/final/Fig6.tif` (1.28 MB) | `figures/final/Fig6.pdf` (0.05 MB) | FINAL |
| Fig 7 | 170 × 150 | `figures/final/Fig7.tif` (1.44 MB) | `figures/final/Fig7.pdf` (0.06 MB) | FINAL |
| Fig 8 | 170 × 105 | `figures/final/Fig8.tif` (1.04 MB) | `figures/final/Fig8.pdf` (0.03 MB) | FINAL |

### Graphical Abstract (FINAL)
- `figures/graphical_abstract/GraphicalAbstract.tif` (0.38 MB; 170 × 60 mm)
- `figures/graphical_abstract/GraphicalAbstract.pdf` (0.04 MB)
- `figures/graphical_abstract/GraphicalAbstract_1328x531.png` (96.7 KB) / `GraphicalAbstract_920x300.png` (56.1 KB)

### Main Tables (3 of 3 FINAL)
- **Table 1:** `tables/Table1.docx` (also `tables/Table1.tsv`) — *Taenia solium* material: assemblies, genomic libraries, and RNA-seq libraries
- **Table 2:** `tables/Table2.docx` (also `tables/Table2.tsv`) — Copy number of the vaccine-antigen loci of *T. solium* by read depth and by k-mers
- **Table 3:** `tables/Table3.docx` (also `tables/Table3.tsv`) — Named members of the family in *T. solium*

### Supplementary Figures (25 of 25 FINAL)
All located in `figures/final/` as `FigS1.tif`–`FigS25.tif` (and `FigS1.pdf`–`FigS25.pdf`):
- `FigS1` (132 × 85 mm), `FigS2` (170 × 200 mm), `FigS3` (170 × 135 mm), `FigS4` (170 × 175 mm), `FigS5` (170 × 210 mm), `FigS6` (85 × 195 mm), `FigS7` (132 × 95 mm), `FigS8` (170 × 170 mm), `FigS9` (170 × 185 mm), `FigS10` (170 × 200 mm), `FigS11` (170 × 170 mm), `FigS12` (170 × 165 mm), `FigS13` (170 × 125 mm), `FigS14` (170 × 140 mm), `FigS15` (170 × 190 mm), `FigS16` (170 × 210 mm), `FigS17` (170 × 175 mm), `FigS18` (170 × 165 mm), `FigS19` (170 × 185 mm), `FigS20` (170 × 145 mm), `FigS21` (170 × 115 mm), `FigS22` (170 × 190 mm), `FigS23` (170 × 190 mm), `FigS24` (170 × 175 mm), `FigS25` (170 × 140 mm).

### Supplementary Tables (26 FINAL, 1 DRAFT, 1 PENDING)
- **Table S1 [DRAFT — do not submit draft]:** `tables/draft/TableS1.docx`, `tables/draft/TableS1.xlsx` (waiting for 387 upstream accession citations in `manifests/public_data_accessions.tsv`)
- **Table S2 (FINAL):** `tables/TableS2.docx`
- **Table S3 (FINAL):** `tables/TableS3.docx`, `tables/TableS3.xlsx`
- **Table S4 (FINAL):** `tables/TableS4.docx`
- **Table S5 (FINAL):** `tables/TableS5.docx`, `tables/TableS5.xlsx`
- **Table S6 (FINAL):** `tables/TableS6.docx`, `tables/TableS6.xlsx`
- **Table S7 (FINAL):** `tables/TableS7.docx`, `tables/TableS7.xlsx`
- **Table S8 (FINAL):** `tables/TableS8.docx`, `tables/TableS8.xlsx`
- **Table S9 (FINAL):** `tables/TableS9.docx`
- **Table S10 (FINAL):** `tables/TableS10.docx`, `tables/TableS10.xlsx`
- **Table S11 (FINAL):** `tables/TableS11.docx`
- **Table S12 [PENDING — not yet rendered]:** awaiting `workflow/18_figures/build_all.sh --only TableS12` now that phase-B locus tables (`results/loci_next/table_S_locus_layer.tsv` and `results/loci_next/r2_key_numbers.tsv`) are complete
- **Table S13 (FINAL):** `tables/TableS13.docx`, `tables/TableS13.xlsx`
- **Table S14 (FINAL):** `tables/TableS14.docx`, `tables/TableS14.xlsx`
- **Table S15 (FINAL):** `tables/TableS15.docx`
- **Table S16 (FINAL):** `tables/TableS16.docx`, `tables/TableS16.xlsx`
- **Table S17 (FINAL):** `tables/TableS17.docx`, `tables/TableS17.xlsx`
- **Table S18 (FINAL):** `tables/TableS18.docx`, `tables/TableS18.xlsx`
- **Table S19 (FINAL):** `tables/TableS19.docx`, `tables/TableS19.xlsx`
- **Table S20 (FINAL):** `tables/TableS20.docx`, `tables/TableS20.xlsx`
- **Table S21 (FINAL):** `tables/TableS21.docx`, `tables/TableS21.xlsx`
- **Table S22 (FINAL):** `tables/TableS22.docx`
- **Table S23 (FINAL):** `tables/TableS23.docx`, `tables/TableS23.xlsx`
- **Table S24 (FINAL):** `tables/TableS24.docx`, `tables/TableS24.xlsx`
- **Table S25 (FINAL):** `tables/TableS25.docx`
- **Table S26 (FINAL):** `tables/TableS26.docx`, `tables/TableS26.xlsx`
- **Table S27 (FINAL):** `tables/TableS27.docx`
- **Table S28 (FINAL):** `tables/TableS28.docx`, `tables/TableS28.xlsx`
