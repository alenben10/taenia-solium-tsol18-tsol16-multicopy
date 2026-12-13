# Discussion, Abstract, and Titles — Writer Notes

## 1. `[CHECK: ...]` Markers Inserted

One inline `[CHECK: ...]` marker was inserted across the drafted sections:

1. **`manuscript/sections/04_discussion.md` (paragraph 7, Limitations):**
   `[CHECK: verify full bibliographic details for Santivañez et al. 2010 (PMID 20144663) and Li et al. 2022/2023 (PMID 36699330)]`
   - **Reason:** `results/integrated/WRITERS_BRIEF.md` (§5.1 S2-17, §5.2 R2-46) and `reviews/round2/reviewer2/review.md` (§6) instruct citing these two published *T. solium* proteome studies in Limitations, but only `Santivañez et al. 2010 (PMID 20144663)` and `Li et al. 2022/2023, Front Vet Sci 9:934197 (PMID 36699330)` are stored in the repository without full author lists, article titles, or definitive publication year for Li et al. (2022 vs 2023). Full bibliographic details should be retrieved before submission.

No numbers are missing a key in `results/integrated/key_numbers.tsv`: every quantitative claim in `04_discussion.md` and `00_abstract.md` carries an `ok`-status `{key:NAME}` tag verified against `results/integrated/key_numbers.tsv` and `workflow/11_integration/synthesis_template.md`.

## 2. Inconsistencies Identified in Repository Sources

1. **Phase-B locus-layer status (`results/loci_next/r2_key_numbers.tsv` vs `results/integrated/key_numbers.tsv` and `results/integrated/SYNTHESIS.md`):**
   - `results/loci_next/r2_key_numbers.tsv` contains completed phase-B values (Peruvian assembly loci and GPU negative-control bounds), whereas `results/integrated/key_numbers.tsv` and `results/integrated/SYNTHESIS.md` still mark those 186 keys as `pending_phase_B` (pending the final module-11 integration run and human sign-off on `requires_negctrl_review` keys).
   - **Action taken:** Respected the frozen `key_numbers.tsv` / `WRITERS_BRIEF.md` rule and omitted all `pending_phase_B` keys and any statement about unannotated/gene-less loci in the translated search; cited only the verified Pfam-gene recall (`240/249` clean, `246/249` high-confidence).

2. **Superseded vs selected-model egg spliced counts (`WRITERS_BRIEF.md` §1 rule 9 & `SYNTHESIS.md` §2.6 vs `WRITERS_BRIEF.md` §5.1 S2-15 & `triage_value.md` §6):**
   - `WRITERS_BRIEF.md` §5.1 (row S2-15, quoting the round-2 triage text before recount) still displays the superseded WBPS19-intron *TSOL18* egg counts (`1,165` and `3,114`), whereas `WRITERS_BRIEF.md` §1 rule 9 and `SYNTHESIS.md` §2.6 / §5.1 explicitly supersede them with the selected-model counts (`1,200` and `2,334` coding introns; `1,798` and `3,856` coding + 3'-UTR introns).
   - **Action taken:** Used the authoritative selected-model keys (`egg_tsol18_coding_introns_unique_rep1`/`rep2` and `egg_tsol18_coding_plus_utr_unique_rep1`/`rep2`) and both readings of the egg classes (`5 / 41` strong and `2 / 41` replicated coding+UTR; `4 / 41` and `1 / 41` coding-only).

3. **L013 deletion length (`4,582` bp vs `4,585` bp):**
   - `read_l013_zero_coverage_block_bp` (`structural_family_loci.tsv`, used in `SYNTHESIS.md` §2.4) is `4,582` bp, whereas `read_l013_deletion_bp_report` (`variants_family_headlines.md` / `SUMMARY.md` §3) reports `4,585` bp.
   - **Action taken:** Used `4,582` bp (`{key:read_l013_zero_coverage_block_bp}`), matching `SYNTHESIS.md` §2.4.

4. **Reference key naming differences between `01_introduction_refs.tsv` and `02_methods_refs.tsv`:**
   - Shared references use different keys in the two existing tables (e.g., `ref:korhonen2022_egran` in `01_introduction_refs.tsv` vs `xspecies_korhonen2022` in `02_methods_refs.tsv`; `ref:gauci1998_tsol18` vs `gauci1998`; `ref:lundstrom2010_est` vs `est_lundstrom2010`).
   - **Action taken:** Followed the prompt instruction to reuse `01_introduction_refs.tsv` keys wherever a reference appears there (including `ref:korhonen2022_egran` for both the long-read *E. granulosus* genome and its activated-oncosphere RNA-seq dataset), and reused `02_methods_refs.tsv` keys (`ref:rnaseq_sadlowski2021`, `ref:xspecies_li2021`, `ref:xspecies_huang2016`) for datasets absent from the Introduction. Final manuscript assembly should unify keys across `01_introduction_refs.tsv`, `02_methods_refs.tsv`, and `04_discussion_refs.tsv`.

5. **Genome-wide heterozygosity figure (`2.1–3.6` per Mb) unkeyed in `results/integrated/key_numbers.tsv`:**
   - `WRITERS_BRIEF.md` §5.1 (S1-27) and `results/read_based/diversity_genomewide.tsv` note `2.1–3.6` heterozygous-looking SNVs/Mb, but no `ok` key for that range exists in `results/integrated/key_numbers.tsv`.
   - **Action taken:** Stated "near-zero heterozygosity" qualitatively in `04_discussion.md` and tagged only the keyed homozygous divergence (`0.034461` per kb, `{key:read_sample_identity_opposite_homozygotes_per_kb}`). If the authors wish to include the numeric heterozygosity figure in the Discussion, a key should be added to `key_numbers.tsv` first.

6. **Ruling 11 cross-species library count wording (`WRITERS_BRIEF.md` §6 open question 4):**
   - Ruling 11 originally referred loosely to "two libraries each", which holds for *T. saginata* (2 short-read runs) and *T. asiatica* (2 short-read runs), whereas *T. multiceps* rests on 1 short-read run plus 3 PacBio runs of the assembled isolate.
   - **Action taken:** Quoted the exact key `{key:r2read_headline_xsp_libraries_per_species}` as instructed by `WRITERS_BRIEF.md` §1 rule 4 and `SYNTHESIS.md` §2.3.

## 3. Additional Verification & Owner-Decision Caveats

- **Abstract-only or partial-record citations:** Several cited references were verified only from abstracts (`waterkeyn1997_to45w`, `gauci2001_tso45`, `gonzalez2007_taf`, `chow2001_eg95`, `gauci2003_tsol16`, `gauci2018_eg95draft`, `gauci1998_tsol18`, `gonzalez2011_var`, `mayta2008_tso31pcr`, `vargascalla2019_tso31`, `cougle1991_onc`, `gauci2006_stage`, `parkhouse2008_hp6`, `jabbar2010_loc`, `olson2012_review`, `korhonen2022_egran`), bibliographic/database records without abstract (`gauci2006_cons`, `aguilardiaz2006_cvalue`), or reviewer notes without full author lists (`pajuelo2015_peru`, `pajuelo2017_self`, `santivanez2010_prot`, `li2023_prot`). Full bibliographic formatting should be checked against PubMed/DOI records at submission.
- **Open owner question 1 (TSOL18 vaccine construct residue 69):** Public records (`AF017788.1` Y69 vs `KY270461.2`/`AM774400.1`/`HQ318713.1` H69; `Flisser et al. 2004`) do not establish which residue 69 is carried by the registered vaccine construct. As ruled, `04_discussion.md` explicitly states this and makes no inference about antigenic consequences or vaccine efficacy.
- **Parallel `03_results.md`:** `manuscript/sections/03_results.md` did not yet exist when these sections were drafted; figure references (`Fig 2`–`Fig 8`) follow `figures/FIGURE_SET_FINAL.md` and should be cross-checked once `03_results.md` is finalised.
