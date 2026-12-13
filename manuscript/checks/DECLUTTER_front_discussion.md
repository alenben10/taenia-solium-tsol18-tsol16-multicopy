# Declutter & Journal-Adaptation Report: Front Matter, Introduction, Discussion, and Main Figure Legends

## 1. Journal Requirements: *Molecular and Biochemical Parasitology* (Elsevier, ISSN 0166-6851)

- **Official URLs checked:**
  - `https://www.sciencedirect.com/journal/molecular-and-biochemical-parasitology/publish/guide-for-authors`
  - `https://www.elsevier.com/journals/molecular-and-biochemical-parasitology/0166-6851/guide-for-authors`
- **Verification status:** **Partially unverified against live page.** Direct HTTP retrieval of ScienceDirect returned an interactive/bot-protected shell rather than the full Guide for Authors text, so exact journal-specific overrides could not be verified directly on the live portal. Web-search summaries of Elsevier's *Molecular and Biochemical Parasitology* (MBP) guidelines corroborate Elsevier's standard defaults below; all items marked `(unverified on live portal)` should be confirmed in Editorial Manager before submission.
- **Applied format (conservative Elsevier MBP defaults):**
  - **Abstract:** One unstructured paragraph, <= 250 words (web search notes 200–250 words depending on article type; `unverified on live portal`). Avoid references and undefined abbreviations. Implemented: 238 words, one unstructured paragraph.
  - **Highlights:** Mandatory in Elsevier submissions; 3–5 bullet points, <= 85 characters each including spaces (`unverified on live portal`; one secondary search source cited 115 characters, so the stricter 85-character Elsevier standard was enforced). Implemented: 5 bullets, 61–83 characters each.
  - **Keywords:** Up to 6 specific indexing keywords immediately after the abstract (4–6 recommended; avoid words from the journal title and complement title terms; `unverified on live portal`). Implemented: 6 keywords.
  - **Section names:** Standard Elsevier structure — Introduction; Materials and methods (or Materials and Methods); Results; Discussion (with Conclusions/Acknowledgments/Declarations).
  - **Graphical abstract:** Optional / encouraged by Elsevier (separate image file; minimum 531 × 1328 px if supplied; `unverified on live portal`). Noted in `figures/FIGURE_SET_FINAL.tsv` (`GraphicalAbstract`), not duplicated in text.
  - **Reference style:** Elsevier numbered style in square brackets (`[1]`, `[1, 2]`) in order of appearance, with Elsevier "Your Paper Your Way" flexibility for initial submission (`unverified on live portal`). All `[ref:key]` tags were preserved intact for the final assembler.
- **Important editorial-scope note surfaced by web search:** Elsevier's MBP Aims & Scope notes that studies restricted purely to *in silico* docking or computational predictions without experimental validation are not accepted. Although this manuscript is a comparative-genomic and read-level analysis of public sequencing datasets (including *T. multiceps* PacBio validation and RNA-seq splice validation) rather than *in silico* docking/drug-target prediction, the author should verify fit with MBP's current Guide for Authors and frame the cover letter accordingly.

---

## 2. Backup & File Ownership

Before editing, unmodified copies of all five edited files were saved to `manuscript/sections_before_declutter/`:
- `00_titles.md`
- `00_abstract.md`
- `01_introduction.md`
- `04_discussion.md`
- `05_main_figure_legends.md`

Only owned files in `manuscript/sections/` (the five above plus new `00_highlights_keywords.md` and `04_discussion_supplementary_notes.md`) and this check report in `manuscript/checks/` were written. No `02_*` or `03_*` files were touched, the assembler was not run, and no git commands were executed.

---

## 3. Word Counts and Number Counts (Before → After)

Word counts are prose words with `{key:...}`, `[ref:...]`, `[CHECK:...]`, and Markdown heading lines (`# ...`) stripped (matching `manuscript/checks/check_wording_and_refs.py`). Number counts report both `{key:...}` tags and standalone numeric tokens (excluding digits inside gene/protein/accession/figure/table/label identifiers such as `TSOL18`, `FnIII`, `18K`, `contig_01408`, `Fig 2`, `Table S26`, `genotype 1`, `residue 69`).

| File | Prose Words (Before → After) | `{key:...}` Tags (Before → After) | Standalone Numeric Tokens (Before → After) | Target / Status |
|---|---:|---:|---:|---|
| `00_titles.md` | 197 → 220 | 0 → 0 | 10 → 11 | Chosen title first + 45-char running title (<= 50 chars) + 5 alternatives |
| `00_abstract.md` (whole file) | 452 → 238 | 10 → 5 | 14 → 10 | Single unstructured paragraph <= 250 words; 5 keyed quantities (<= 6) |
| `00_abstract.md` (abstract text only) | 275 → 238 | 10 → 5 | 14 → 10 | Old Author Summary (177 words) moved verbatim to `00_highlights_keywords.md` |
| `00_highlights_keywords.md` *(NEW)* | — → 251 | — → 0 | — → 0 | 5 highlights (61–83 chars <= 85), 6 keywords, optional plain-language summary |
| `01_introduction.md` | 749 → 620 | 0 → 0 | 4 → 4 | Inside target 550–700 words |
| `04_discussion.md` | 1,747 → 1,286 | 36 → 6 | 53 → 14 | Inside target 1,000–1,300 words; 3 numeric keys + 3 qualitative-verdict keys |
| `04_discussion_supplementary_notes.md` *(NEW)* | — → 837 | — → 35 | — → 44 | Preserves all removed numbered Discussion sentences verbatim + Intro background details |
| `05_main_figure_legends.md` | 2,422 → 908 | 0 → 0 | 102 → 14 | Every legend 100–119 words (all <= 120 words) |

### Per-Figure Legend Word Counts (Before → After)

| Legend | Before | After | Notes |
|---|---:|---:|---|
| Fig 1 | 285 | 115 | Encodings, *n*, Table 1 / S1 / S2 |
| Fig 2 | 315 | 117 | Panels A–D shortened only (structure unchanged for redraw reconciliation) |
| Fig 3 | 320 | 119 | Panels A–F shortened only (structure unchanged for redraw reconciliation) |
| Fig 4 | 347 | 118 | Encodings, Table 2 / S4–S7, ruling-11 caveat kept |
| Fig 5 | 316 | 113 | Encodings, Table S8–S20, assembly-count & *D. caninum* caveats kept |
| Fig 6 | 323 | 110 | Encodings, Table S21–S22 |
| Fig 7 | 281 | 116 | Encodings, Table S23–S24, collapsed-locus sum caveat kept |
| Fig 8 | 235 | 100 | Encodings, Table S25, single-library & stage wording kept |

### Keyed Quantities Remaining in `00_abstract.md` (5 quantities, <= 6)
1. `{key:r2read_headline_tsol18_copy_number}` — ruled *TSOL18* statement (`4–5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6–5.2); the three Illumina libraries alone give 5–7`, using "is present in").
2. `{key:r2read_jl__TSOL16_contig__depth_allele_fraction_five_libraries__continuous_N}` — *TSOL16* copy number (`3.9 [3.3–4.9]`).
3. `{key:oaf_members__tsol_wbps}` — *T. solium* annotated OAF gene models (`42`).
4. `{key:unit_rule_predicted_recall_pct__hymenolepididae}` — predicted recall at the Hymenolepididae split (`5% [1–16%]`, retained to satisfy binding wording rule 7 alongside "not detected").
5. `{key:r2read_dosage__all_OAF_88__all_loci__five}` — raw-read OAF sequence dosage (`2.8–3.7×` the assembled OAF sequence).

*(Note: While these 5 keyed quantities contain 10 individual numeric tokens because the mandatory ruled TSOL18 sentence itself contains four numbers/ranges [`4–5`, `4.3`, `3.6–5.2`, `5–7`] and the two interval estimates carry bounds, only 5 distinct quantitative results appear in the abstract.)*

---

## 4. Moved References (`[ref:...]`) and Verbatim Numbered Sentences (`{key:...}`)

### 4.1 `[ref:...]` Keys Moved from `01_introduction.md` to `04_discussion_supplementary_notes.md` ("Background Details")

All 35 unique `[ref:...]` keys from the original `01_introduction.md` are accounted for (26 kept in `01_introduction.md`; 9 moved to `04_discussion_supplementary_notes.md`; **0 lost**):
1. `[ref:assana2010_epitopes]` — conformational epitopes of protective TSOL18 antibodies.
2. `[ref:gauci2008_tm16]` — *T. multiceps* Tm16 and Tm18 orthologue catalogue entry.
3. `[ref:harrison1996_to18]` — *T. ovis* To18 and To16 orthologue catalogue entry.
4. `[ref:lightowlers1996_tsa]` — *T. saginata* TSA-9 and TSA-18 orthologue catalogue entry.
5. `[ref:lundstrom2010_est]` — muscle cysticercus EST catalogue (*TSOL18*, *Tso31d*, *Tsol15*; still cited in `04_discussion.md`).
6. `[ref:olson2012_review]` — prior tapeworm antigen-expansion survey (still cited in `04_discussion.md`).
7. `[ref:vargascalla2019_tso31]` — *Tso31* nested-PCR *T. multiceps* cross-amplification & survey (still cited in `04_discussion.md`).
8. `[ref:wang2016_tsag]` — *T. saginata* and *T. asiatica* draft genomes and expansion surveys (still cited in `04_discussion.md`).
9. `[ref:waterkeyn1997_to45w]` — *T. ovis* *To45W* family and *ToW3S* cysticercus transcript (still cited in `04_discussion.md`).

All 33 unique `[ref:...]` keys from `04_discussion.md` remain in `04_discussion.md` (**0 lost**), and the inline `[CHECK: verify full bibliographic details for Santivañez et al. 2010 (PMID 20144663) and Li et al. 2022/2023 (PMID 36699330)]` marker remains intact in the Limitations paragraph of `04_discussion.md`.

### 4.2 Verbatim Numbered Sentences and `{key:...}` Tags Moved from `04_discussion.md` to `04_discussion_supplementary_notes.md`

All 34 unique `{key:...}` tags from the original `04_discussion.md` are accounted for (6 kept in `04_discussion.md`, 33 present in verbatim moved sentences in `04_discussion_supplementary_notes.md`; **0 lost**). The 25 verbatim sentences preserved in `04_discussion_supplementary_notes.md` carry these 33 keys:
- **Copy number, repeat structure, and genome collapse:** `{key:r2read_tsol18_unit_length_bp}`, `{key:r2read_headline_genome_size}`, `{key:r2read_dosage__all_OAF_88__all_loci__n_loci}`, `{key:r2read_dosage__all_OAF_88__all_loci__five}`, `{key:r2read_headline_tmul_max_consecutive_HT_units}`, `{key:r2read_headline_tmul_assembled_array_units}`, `{key:r2read_headline_tmul_second_arm}`, `{key:r2read_headline_xsp_libraries_per_species}`.
- **Paralogous and inter-genotype sequence variation:** `{key:r2read_headline_tsa18_forms}`, `{key:read_fixed_mex_vs_peru_sites}`, `{key:read_fixed_mex_vs_peru_sites_in_cds}`.
- **Family distribution, boundary, and synteny:** `{key:oaf_nontaeniid_genomes_searched}` (two original sentences), `{key:unit_rule_predicted_recall_pct__hymenolepididae}`, `{key:r2_recall_TaeHym_iqr_rates_pct}`, `{key:synteny_groups_OAF_in_ge2_genera_positional}`, `{key:r2_boundary_band_bits}`, `{key:struct_verdict_oncA}`, `{key:struct_set_n__Mcorti_candidates}`, `{key:struct_verdict_Mcorti_with_sequence}`.
- **Gene models, stage transcription, and genome-wide context:** `{key:wpe_tsol18_curated_length_aa}` (two original sentences), `{key:oaf_members__tsol_wbps}`, `{key:oaf_distinct_genes_range}`, `{key:egg_detection_power_tpm_poisson__tso31_lengths}`, `{key:oaf_egg_rna_evidence__spliced_replicated_strong}`, `{key:oaf_egg_rna_evidence_coding_only__spliced_replicated_strong}`, `{key:wpe_members_cyst_spliced_no_egg__oaf_genes}`, `{key:wpe_members_cyst_spliced_no_egg__oaf_loci_without_gene_model}`, `{key:xspecies_layer__permissive__log2_taeniidae_vs_otherflat__mlig_raw}`, `{key:ctype_lectin_pfamonly_range__trematodes_cestodes}`, `{key:host_high_identity_full_length_n}`, `{key:host_high_identity_full_length_genes_tested}`, `{key:oaf_models_evidence_class_r2__homology_only}` (plus the unkeyed L060 secondary detail sentence).

---

## 5. Compliance Checks and Open Items / Uncertainties

- **Automated compliance audit (run locally on all 7 owned files):**
  - Forbidden wording patterns (`check_wording_and_refs.py` list): **0 violations**.
  - Topology terms without `"predicted"` (`signal peptide`, `GPI-anchor`, `transmembrane`, `secreted`): **0 violations**.
  - `Table S26`, `Table S27`, and `Fig 2`–`Fig 8` remain cited in `04_discussion.md`.
- **Uncertainties / items for the author and final pass:**
  1. **Live MBP Guide for Authors verification:** Because ScienceDirect blocked direct retrieval, confirm the exact live abstract word limit (200 vs 250 words), highlight character cap (85 vs 115 characters), keyword count limit, and whether MBP accepts purely computational genomic/transcriptomic analyses without new wet-lab experiments.
  2. **Abstract number counting convention:** The abstract has 5 distinct keyed quantitative statements (`TSOL18` ruled estimate, `TSOL16` copy number, `42` OAF models, `5% [1–16%]` recall limit, `2.8–3.7×` OAF dosage), which expand to 10 individual numeric tokens once the four numbers required inside the ruled *TSOL18* statement and the confidence intervals are counted individually. If the author wants even fewer individual numbers (e.g. <= 6 numeric tokens beyond the ruled *TSOL18* sentence), dropping `42` or `2.8–3.7×` from the abstract is straightforward.
  3. **Ruling 10 wording in Abstract vs Discussion:** In `00_abstract.md`, we followed the prompt's exact ruled abstract phrasing (`4–5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6–5.2); the three Illumina libraries alone give 5–7`). In `04_discussion.md`, we retained the full round-2 ruling-10 sentence naming both methods and `(4–7 without the GC-biased GA IIx library)`. Both use `"is present in"` (not `"spans"`).
  4. **Final reconciliation of Fig 2 and Fig 3 legends:** Both legends were shortened to <= 120 words (117 and 119 words) without altering their panel structure or content; the final pass should reconcile them against the redrawn Fig 2 and Fig 3.
  5. **Supplementary notes placement in final assembly:** Decide whether `04_discussion_supplementary_notes.md` will be assembled as a Supplementary Note / Supplementary Text file so that the 9 moved `[ref:...]` citations from `01_introduction.md` remain resolved in the bibliography (5 of those 9—`lundstrom2010_est`, `olson2012_review`, `vargascalla2019_tso31`, `wang2016_tsag`, `waterkeyn1997_to45w`—are already cited in `04_discussion.md`, while 4—`assana2010_epitopes`, `gauci2008_tm16`, `harrison1996_to18`, `lightowlers1996_tsa`—now appear only in `04_discussion_supplementary_notes.md`).
  6. **Pre-existing `[CHECK]` marker:** Full bibliographic details for `[ref:santivanez2010_prot]` (PMID 20144663) and `[ref:li2023_prot]` (PMID 36699330) remain flagged in `04_discussion.md` for pre-submission verification.
