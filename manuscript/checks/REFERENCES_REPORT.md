# Reference Verification and Completion Report

**Retrieved on:** 2026-12-13  
**Input:** `manuscript/final/references.tsv` (104 unique keys: 1–101 main text, 102–104 SI-only), `manuscript/checks/OPEN_ITEMS.md`, `manuscript/sections/*_refs.tsv`, `manuscript/final/manuscript.md`, `manuscript/final/supplementary_information.md`, `envs/*.explicit.txt`, `envs/EXTERNAL_TOOLS.md`, `ENVIRONMENTS.md`, `manifests/public_data_accessions.tsv`, `manifests/library_summary.md`, and `workflow/*/README.md`.  
**Outputs written:**
- `manuscript/final/references_completed.tsv`
- `manuscript/final/references_formatted.md`
- `manuscript/checks/REFERENCES_REPORT.md` (this report)

No files in `manuscript/sections/` or `manuscript/final/manuscript*` were modified.

---

## 1. Summary Counts

| Category | Count | Details |
|---|---:|---|
| **Total unique citation keys** | **104** | 101 main-text (`1`–`101`), 3 SI-only (`102`–`104`) |
| **`verified-complete`** | **103** | 47 `paper` (incl. WHO fact sheet), 46 `software`, 6 `database`, 4 `data` |
| **`unresolved`** | **1** | `[38] sra_ena` (single key bundles two distinct archives: NCBI SRA and EMBL-EBI ENA) |
| **`not-a-citable-item`** | **0** | — |
| **Previously `complete` records re-checked** | **29** | 28 papers + 1 GenBank sequence record (`[30]`) |
| **Previously `complete` records corrected / completed** | **3** | `[21] chow2001_eg95` (truncated DOI), `[22] waterkeyn1997_to45w` (truncated DOI), `[30] genbank_ky270461` (missing submitter author and year) |
| **Previously `unverified at source` records verified** | **3 / 3** | `[1] who2026_factsheet`, `[2] bustos2026_ncc`, `[5] assana2010_field` — all three verified at source |
| **Previously incomplete papers completed** | **16 / 16** | `[29]`, `[31]`–`[35]`, `[45]`–`[51]`, `[98]`, `[100]`, `[101]` — all 16 verified via NCBI PubMed E-utilities |
| **Previously incomplete software/database/data citations completed** | **55 / 56** | 46 software, 6 databases, 3 data records verified-complete; 1 database key (`[38] sra_ena`) marked `unresolved` |
| **References that do NOT support their attached manuscript statement** | **1** | `[101] li2023_prot` (cysticercus + adult proteome cited as an oncosphere proteome; see §5) |

---

## 2. Corrections to Previously "Complete" Records (3 of 29)

All 28 previously `complete` journal articles and 1 `complete (sequence record)` entry were re-checked against live NCBI E-utilities (`efetch` PubMed XML / GenBank flatfile) on 2026-12-13. Twenty-six papers matched PubMed exactly across authors, year, title, journal, volume/issue/pages, DOI, and PMID. Three previously `complete` records required correction or completion:

| Ref # | Key | Field(s) | Previous value in `references.tsv` | Corrected value (authoritative source) | Source |
|---:|---|---|---|---|---|
| 21 | `chow2001_eg95` | `doi` | `10.1016/s0166-6851(01` *(truncated at closing parenthesis)* | `10.1016/s0166-6851(01)00373-5` | PubMed PMID `11704276` |
| 22 | `waterkeyn1997_to45w` | `doi` | `10.1016/s0166-6851(97` *(truncated at closing parenthesis)* | `10.1016/s0166-6851(97)90007-4` | PubMed PMID `9178269` |
| 30 | `genbank_ky270461` | `authors`, `year`, `title` | `authors` blank, `year` blank, title `"Taenia solium vaccine antigen (TSOL18) gene, GenBank accession KY270461.2"` | `authors`: `Gauci CG`; `year`: `2017` (`27-FEB-2017`); exact GenBank definition `"Taenia solium vaccine antigen (TSOL18) gene, complete cds"`, linked to refs `[16]` and `[23]` | NCBI Nuccore `KY270461.2` |

---

## 3. Previously "Unverified at Source" Records (3 / 3 Verified)

1. **`[1] who2026_factsheet`** — **Verified live** at `https://www.who.int/news-room/fact-sheets/detail/taeniasis-cysticercosis` on 2026-12-13. Page metadata confirms `datePublished` / `dateModified` = **24 November 2026** (`2026-11-24T15:32:01Z`), title `"Taeniasis and cysticercosis"`. Verbatim text confirms the manuscript's figure: *"The total number of people with NCC, including symptomatic and asymptomatic cases, is estimated at 2.56–8.30 million."*
2. **`[2] bustos2026_ncc`** — **Verified in PubMed (`PMID 41734210`) and Crossref.** Bustos JA, Coyle CM, Thakur KT, Guzman C, Toribio LM, Arroyo G, Saavedra H, Mwape KE, Rajshekhar V, Garcia HH, Cysticercosis Working Group in Peru (CWGP). *Taenia solium neurocysticercosis: Its current epidemiological, diagnostic, therapeutic, and control landscapes.* *PLoS Negl Trop Dis.* 2026;20(2):e0013937. DOI: `10.1371/journal.pntd.0013937` (published online 2026 Feb 24).
3. **`[5] assana2010_field`** — **Verified in PubMed (`PMID 20138046`) and Crossref.** Assana E, Kyngdon CT, Gauci CG, Geerts S, Dorny P, De Deken R, Anderson GA, Zoli AP, Lightowlers MW. *Elimination of Taenia solium transmission to pigs in a field trial of the TSOL18 vaccine in Cameroon.* *Int J Parasitol.* 2010;40(5):515–9. DOI: `10.1016/j.ijpara.2010.01.006`. Distinct from `[4] assana2010_epitopes` (`PMID 20500670`).

---

## 4. Unresolved Citation Keys (1)

### `[38] sra_ena` — Single key conflates two distinct archives (NCBI SRA and EMBL-EBI ENA)

- **Why unresolved:** In `manuscript/final/references.tsv` and `manuscript/final/manuscript.md` (*"Sources were WormBase ParaSite release 19 (WBPS19) [36], NCBI GenBank/INSDC [37], NCBI SRA/ENA [38], and UniProtKB release 2026_04 (4 November 2026) [39]"*), key `sra_ena` refers to **two separate repositories** with distinct canonical *Nucleic Acids Research* database publications. Because two distinct authoritative records apply (plus an umbrella INSDC paper), this key was not arbitrarily collapsed into one paper.
- **What is needed:** Split `[38]` into two citations (`sra` and `ena`) — **recommended** — or replace with the single umbrella INSDC paper (noting that `[37] genbank` already cites GenBank 2025).
- **Verified candidate records (all retrieved 2026-12-13):**
  1. **NCBI SRA:** Katz K, Shutov O, Lapoint R, Kimelman M, Brister JR, O'Sullivan C. *The Sequence Read Archive: a decade more of explosive growth.* *Nucleic Acids Res.* 2022;50(D1):D387–D390. DOI: `10.1093/nar/gkab1053`; PMID: `34850094`.
  2. **EMBL-EBI ENA:** Yuan D, Ahamed A, Athar A, Devaraj R, Gupta D, Haseeb M, et al. (28 authors). *The European Nucleotide Archive in 2025.* *Nucleic Acids Res.* 2026;54(D1):D120–D127. DOI: `10.1093/nar/gkaf1295`; PMID: `41335099`. *(Note: Crossref `https://api.crossref.org/works/10.1093%2Fnar%2Fgkaf1295` gives the correct author surname/given-name order `Yuan D, Ahamed A, ...`; PubMed XML for PMID 41335099 currently has given and family names inverted as `David Y, Alisha A, ...`.)*
  3. **Umbrella INSDC (alternative single-paper option):** Karsch-Mizrachi I, Arita M, Burdett T, Cochrane G, Nakamura Y, Pruitt KD, et al. (8 authors). *The international nucleotide sequence database collaboration (INSDC): enhancing global participation.* *Nucleic Acids Res.* 2025;53(D1):D62–D66. DOI: `10.1093/nar/gkae1058`; PMID: `39535044`.

---

## 5. Statement-Support Audit (Mismatches and Verification Caveats)

### A. Reference that does NOT support its attached statement

- **`[101] li2023_prot` (`PMID 36699330`, `PMCID PMC9868161`, DOI `10.3389/fvets.2022.934197`)**
  - **Attached statement in `manuscript/final/manuscript.md` (Discussion):**
    > *"Finally, we performed no experiments and did not re-analyse published oncosphere proteomes in which TSOL18 and TSOL45 were undetected [100,101]"*
  - **Why it does not support the statement:** Li L, He W, Fan X, Liu M, Luo B, Yang F, Jiang N, Wang L, Zhou B (*Front Vet Sci.* 2022;9:934197, published online 9 January 2023) is titled ***"Proteomic analysis of Taenia solium cysticercus and adult stages"*** and performed label-free LC-MS/MS exclusively on **cysticerci and adult worms**, **not oncospheres**. Full-text inspection of `PMC9868161` confirms that `TSOL45` does not appear anywhere in the article (0 occurrences), `TSOL18` appears only once in the bibliography (citing Parkhouse et al. 2008), and `oncosphere` appears only twice (once listing life-cycle stages in the Introduction and once citing Santivañez et al. 2010 in the bibliography).
  - **Recommendation (do not edit manuscript here):** Remove `[101]` from the oncosphere-proteome clause, or reword the sentence to distinguish the activated-oncosphere proteome (`[100]`, Santivañez et al. 2010) from the cysticercus/adult proteome (`[101]`, Li et al. 2022).
  - **Publication year note:** PubMed `<PubDate>` and the DOI (`10.3389/fvets.2022.934197`) assign volume 9 to eCollection year **2022**, whereas electronic publication (`ArticleDate` in PubMed / `published-online` in Crossref) occurred on **9 January 2023**. Following PubMed/NLM Vancouver convention, `references_completed.tsv` and `references_formatted.md` record year `2022` (the owner may also note the 2023 online date if citing by author-year or rename the internal key from `li2023_prot` if desired).

### B. Verification caveats and nuance notes on otherwise matching references

1. **`[100] santivanez2010_prot` (`PMID 20144663`, DOI `10.1016/j.molbiopara.2010.01.004`):** Confirmed as an LC-MS/MS proteomic study of activated *T. solium* oncospheres (*"Proteomic study of activated Taenia solium oncospheres"*, *Mol Biochem Parasitol.* 2010;171(1):32–9). However, the PubMed abstract does not explicitly list which proteins were undetected (it mentions adhesion, protein folding, detoxification, proteolysis, and 14-3-3). Confirm the specific claim that *"TSOL18 and TSOL45 were undetected"* against the full text/tables of Santivañez et al. (2010) before submission.
2. **`[5] assana2010_field` (`PMID 20138046`):** Supports *"it eliminated porcine transmission in a Cameroon field trial [5]"* (title and abstract report 0 cysticerci in vaccinated pigs vs 19.6% prevalence in controls, *P* < 0.0001). Note for precision that the field protocol combined three TSOL18 immunisations with a single oxfendazole treatment at the second immunisation.
3. **`[34] aguilardiaz2006_cvalue` (`PMID 16337432`, DOI `10.1016/j.parint.2005.11.020`):** Previously unverified beyond the Animal Genome Size Database record; **now directly confirmed from the PubMed abstract**, which explicitly reports *"size estimates of 270 and 251 Mb, respectively"* from cytofluorometry on isolated cyton nuclei and probabilistic clone/EST calculation.
4. **`[51] xspecies_preza2021` (`PMID 33485950`, DOI `10.1016/j.ygeno.2021.01.005`):** Bibliographic record verified; independent check of NCBI BioProject `PRJNA637398` confirms submitter `UDELAR - Facultad de Ciencias` (matching the authors' affiliation `Facultad de Ciencias, Universidad de la República, Montevideo, Uruguay`) and a 3-stage × 4-biological-replicate design (Adult, Cysticercoid, Oncosphere), corroborating the inferred link already disclosed in Supplementary Information.
5. **`[48] rnaseq_orrego2024` (`PMID 38782926`, DOI `10.1038/s41598-024-61973-9`):** PubMed lists 8 byline authors (7 named individuals + `Cysticercosis Working Group in Peru`) and 33 consortium members in `<InvestigatorList>`, whereas Crossref flattens all 41 names into the `author` array. `references_completed.tsv` uses the PubMed MEDLINE byline author list (`Orrego MA, Szczesniak MW, Vasquez CM, Verastegui MR, Bustos JA, Garcia HH, Nash TE, Cysticercosis Working Group in Peru`).

---

## 6. Assembly and Deduplication Notes

- **Shared primary citation for `[74] samtools` and `[80] bcftools`:** Both the SAMtools and BCFtools official repositories direct users to cite Danecek P et al. (2021) *Twelve years of SAMtools and BCFtools*, *Gigascience* 10(2):giab008 (`PMID 33590861`, DOI `10.1093/gigascience/giab008`). Both keys are preserved in their original positions (`74` and `80`) so key order matches `references.tsv`; the manuscript assembler may optionally merge `[80]` into `[74]` during final renumbering.
- **Bundled multi-accession key `[41] tsol_insdc`:** Covers three NCBI GenBank assemblies from two BioProjects/submitters (`GCA_001870725.1` under `PRJNA170813`, Taenia solium Genome Consortium, 2016, linked to `[31]`; `GCA_002082475.1` and `GCA_002221735.1` under `PRJNA183343`, NIAID, 2017, linked to `[32]`). All three records are verified and included in `[41]`; the assembler may optionally split `[41]` by BioProject if one-accession-per-reference formatting is preferred.
- **Epub ahead of print (`[60] famsa`):** FAMSA 2.4.1 is cited via the author-requested FAMSA2 publication, Gudyś A, Zielezinski A, Notredame C, Deorowicz S (2026) *Nat Biotechnol* (`PMID 41981150`, DOI `10.1038/s41587-026-03095-3`, `Epub ahead of print` 14 Apr 2026). Re-check volume/pages prior to proofs; if a paginated citation is required immediately, the original FAMSA 1 paper is Deorowicz S, Debudaj-Grabysz A, Gudyś A (2016) *Sci Rep* 6:33964 (`PMID 27670777`).
- **Optional companion citations for software/databases (already covered by primary keys):**
  - `[36] wbps19`: Cited via Howe KL et al. (2017) *Mol Biochem Parasitol* 215:2–10 (`PMID 27899279`), the dedicated WormBase ParaSite paper; WormBase's broader 2016 NAR paper is Howe KL et al. (2016) *Nucleic Acids Res* 44(D1):D774–D780 (`PMID 26578572`).
  - `[44] mmseqs2`: Cited via the canonical Steinegger & Söding (2017) *Nat Biotechnol* 35(11):1026–1028 (`PMID 29035372`); because the study also ran MMseqs2-GPU, the companion GPU paper Kallenborn F et al. (2025) *Nat Methods* 22(10):2024–2027 (`PMID 40968302`, DOI `10.1038/s41592-025-02819-8`) may optionally be added.
  - `[70] pysam`: Cited via its GitHub repository (`https://github.com/pysam-developers/pysam`) per `pysam/doc/faq.rst`, which explicitly states *"Pysam has not been published in print"* and also suggests citing `Danecek et al. (2021)` (already `[74]`/`[80]`).
  - `[88] subread`: Cited via the `featureCounts` paper Liao Y, Smyth GK, Shi W (2014) *Bioinformatics* 30(7):923–930 (`PMID 24227677`) because the study used Subread 2.1.1 specifically for `featureCounts`.
  - `[90] interproscan`: Cited via Jones P et al. (2014) *Bioinformatics* 30(9):1236–1240 (`PMID 24451626`); if the authors also wish to cite the InterPro database separately, the 2025 update is Blum M et al. (2025) *Nucleic Acids Res* 53(D1):D444–D456 (`PMID 39565202`).
  - `[95] diamond`: Cited via Buchfink B, Reuter K, Drost HG (2021) *Nat Methods* 18(4):366–368 (`PMID 33828273`) for protein alignment/search (not the 2026 DIAMOND DeepClust paper `10.1038/s41592-026-03030-z`, as DeepClust was not used).

---

## 7. Formatting Reference Style Checked

We inspected Elsevier's official Citation Style Language styles (`elsevier-vancouver.csl` and `dependent/molecular-and-biochemical-parasitology.csl`, which points to `elsevier-with-titles.csl`) on 2026-12-13. `manuscript/final/references_formatted.md` follows **numbered Elsevier Vancouver style** (`elsevier-vancouver.csl`):
- Numbered consecutively in the exact key order of `manuscript/final/references.tsv`.
- Authors formatted `Surname Initials` (no periods in initials), listing up to 6 authors followed by `, et al.` when ≥7 authors (`et-al-min="7"`, `et-al-use-first="6"`).
- NLM/MEDLINE journal abbreviations without periods; `Year;Volume(Issue):Pages` with en-dashes for page ranges; full `https://doi.org/...` links where available.
