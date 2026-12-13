# Open Items Requiring Author Confirmation Before Submission

Updated at final production build (2026-12-13). Every remaining placeholder in `Main_paper.pdf` and `Supplementary_information.pdf` appears as a short neutral phrase in italics so the PDFs read cleanly; each item requiring author action is catalogued below.

---

## 1. Manuscript Metadata, Authorship, Declarations, and DOIs (Must Be Confirmed by the Authors)

1. **Authorship, author order, affiliations, and corresponding author (PROVISIONAL)** — The title page of `Main_paper.pdf`, `manuscript.md`/`manuscript.docx`, and `Supplementary_information.pdf` carries the verbatim provisional author block, affiliations, and corresponding-author details from the authors' earlier document (Mishell Landa, María B. Balta, Alen Zimic, Patricia Sheen, Robert H. Gilman, Hector H. García, and Mirko Zimic, for the Cysticercosis Working Group in Peru CWGP). **Authors must confirm** final authorship, author order, spelling/accents, affiliations, ORCIDs, and corresponding-author contact details.
2. **Funding statement (PROVISIONAL)** — The Funding section carries the verbatim NIH Fogarty International Center grant statement (`D43TW001140` to Universidad Peruana Cayetano Heredia) from the authors' earlier document. **Authors must confirm** whether this statement is complete and current.
3. **Acknowledgements** — Printed in PDF as: *Acknowledgements to be added by the authors.*
4. **Declaration of competing interest** — Printed in PDF as: *Competing-interest statement to be confirmed by the authors.*
5. **Code repository URL and release tag** — Printed in Data availability as: *repository URL and release tag to be added at acceptance* (and in Materials and methods as: *repository DOI to be added at acceptance*).
6. **Zenodo deposit DOIs (derived datasets and code archive)** — Upload Zenodo deposits (UniProtKB 2026_04 reference library first, irreplaceable; translated-search/locus tables; curated gene-model/domain/orthology/expression/structure results; cleaned genomes/proteomes/BAMs/VCFs; code release) and replace the italic placeholders in Materials and methods (*deposit DOI to be added at acceptance*) and Data availability (*DOIs to be added at acceptance*; *code release DOI to be added at acceptance*).
7. **Data-product licence** — Printed in Data availability as: *an open data licence (proposed CC BY 4.0) to be confirmed at acceptance*.

---

## 2. Pending Tables & Upstream Data Checks

8. **Table S12 (`ts_genome_search`) still PENDING** — Running `cd workflow/18_figures && ./build_all.sh --only TableS12` returned `TableS12 PENDING` because `results/loci_next/r2_key_numbers.tsv.lock` exists on disk. Clear/resolve the upstream producer lock and rebuild `TableS12`, then copy `TableS12.docx`/`.xlsx` into `manuscript/final/supplementary_tables/` and update the Table S12 row in Supplementary Information.
9. **Table S1 (`ts_data_sources`) still DRAFT** — Included as `TableS1_DRAFT.docx` and `TableS1_DRAFT.xlsx` because 387 rows in `manifests/public_data_accessions.tsv` carry incomplete accession citations. Populate missing citations and rebuild `TableS1` in strict mode before submission.
10. **Submission-day SRA re-check** — Re-verify NCBI SRA holdings for *Taenia solium* (`taxid 6204`) on the day of submission (last verified 12 December 2026: 28 genomic runs, 0 long-read runs; 61 total runs).

---

## 3. Scientific & Editorial Sign-Offs

11. **Novel WBPS19 translated-search loci without a gene model (`requires_negctrl_review`)** — GPU negative controls finished cleanly (`0` false high-confidence domain-confirmed loci across 20.0 Mb; one-sided 95% upper bound `18.3` per genome), so the text currently reports the negative-control bound without quoting the gated novel-locus counts (`22` total, `11` after TE filter). Authors may decide whether to quote those counts once signed off.
12. ***Taenia multiceps* `18K` gene label in Results (`*To18*` vs `*Tm18*`)** — Results §3 refers to `"the 5,366-bp *To18* unit of *Taenia multiceps*"`, whereas *To18* is the *Taenia ovis* name (`Tm18` is *T. multiceps*). Authors should confirm whether to change `*To18*` to `*Tm18*` or `18K` (flagged, not silently altered).
13. **Repeat-masked status of `OG0000088` in Supplementary Results** — `OG0000088` is listed alongside `OG0002748` and `OG0007978` as having complete, transcribed *T. solium* models; all 3/3 *T. solium* members of `OG0000088` are ≥50% repeat-masked (`probable repeat / TE-derived`) with 0 spliced reads. Authors to decide whether to qualify `OG0000088` explicitly.
14. **Five verified module-table quantities without keys in `results/integrated/key_numbers.tsv`** — Verified directly from repository source tables (in Supplementary Results): single-copy SNV rates (`2.1–3.6/Mb` strict vs `0.011–0.038/kb` in 0.8–1.2× windows), intergenic GT–AG egg control (`0/199,791`), per-gene egg spliced fragment counts for `TsM_000406700`, `TsM_000085200`/`TsM_000120000`, and `TsM_000621200`, per-species GP50 counts (`83`, `75`, `56`), and OAF superfamily share (`186/333`) / root-OG (`9/331`) / Taeniidae N7-HOG (`7/338`) ranks.
15. **TSOL18 vaccine construct residue 69** — Public records (`AF017788.1` Y69 vs `KY270461.2`, `AM774400.1`, `HQ318713.1` H69) do not establish which residue 69 the registered TSOL18 vaccine construct carries; the manuscript makes no claim.
16. **Queries to depositors and primary authors (not sent)** — Pairing of cysticercus scolex and bladder-wall RNA-seq libraries (`GSE266860`); provenance of Peruvian assemblies (`GCA_002082475.1`, `GCA_002221735.1`) and `PRJNA183343` reads; unexplained 28.7× *TSOL18* unit depth in Zambian genomic run `SRR14668031`; whether to notify NCBI regarding the 659 *T. multiceps* contaminant contigs removed from *Dipylidium caninum* (`GCA_017562135.1`).
17. **Literature full-text confirmation & journal scope** — All 103 cited references (62 main, 41 SI-only) are now **103/103 verified-complete** in `manuscript/final/references_completed.tsv` (after removing uncited/mismatched `li2023_prot`, splitting `sra_ena` into `sra` and `ena`, and merging duplicate `samtools`/`bcftools`). Confirm full-text details of Santivañez et al. (2010) if any specific protein-detection statement is later added; verify *Molecular and Biochemical Parasitology* live Guide for Authors (abstract word cap, highlight character cap, and editorial fit for computational comparative genomics) in Editorial Manager before submission; check Epub-ahead-of-print pagination for Gudyś et al. (2026) (`famsa`) before proofs.
18. **Upstream artwork/housekeeping notes (outside `manuscript/` write scope)** — Graphical Abstract artwork footer abbreviates the *TSOL18* copy-number statement slightly (`"joint estimate, five libraries: 4.3, 3.6–5.2; the three Illumina libraries alone give 5–7"`), while its legend names both methods in full; `Fig6C` artwork key writes `probable fragment (5/42)` rather than distinguishing `4` transcript-proven + `1` probable fragment.
