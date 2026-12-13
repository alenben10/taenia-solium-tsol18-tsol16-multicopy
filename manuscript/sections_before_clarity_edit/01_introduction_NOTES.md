# Notes on `01_introduction.md`

## Missing-source `[CHECK]` markers

None (`0` `[CHECK: ...]` markers in `manuscript/sections/01_introduction.md`). Every factual statement about prior work is supported by a source listed in `manuscript/sections/01_introduction_refs.tsv`.

## Verification caveats carried over from repository sources (for pre-submission confirmation)

The following citations used in `01_introduction.md` are recorded in the repository at less than full-text verification and should be verified against primary full texts (and expanded to full author lists/titles for the reference manager) before journal submission:

1. **Unverified references from the earlier draft** (used only for epidemiology and the Cameroon vaccine field trial, as instructed; flagged in `reviews/round1/reviewer2/review.md`, minor concern 15):
   - `[ref:who2026_factsheet]` — WHO (2026) fact sheet (2.56–8.30 million NCC cases).
   - `[ref:bustos2026_ncc]` — Bustos et al. (2026), *PLOS Neglected Tropical Diseases* 20(2):e0013937.
   - `[ref:assana2010_field]` — Assana et al. (2010), *International Journal for Parasitology* 40(5):515–519 (distinct from `[ref:assana2010_epitopes]`, *Parasite Immunology* 32(6):399–405, which is `abstract_read` in `config/literature_facts.tsv` LF12).

2. **Reviewer-cited references needing full-text confirmation and complete bibliographic metadata**:
   - `[ref:aguilardiaz2006_cvalue]` — Aguilar-Díaz et al. (2006), *Parasitol Int* 55:S127: cited from the Animal Genome Size Database record in `reviews/round1/reviewer1/review.md` §8 and `reviews/round2/reviewer1/review.md` §5.2/§10; full paper not read.
   - `[ref:olson2012_review]` — Olson et al. (2012), *Parasite Immunol* 34:130 (PMID 21793855): abstract only (`reviews/round1/reviewer2/review.md` §8 flagged that the full text should be checked to confirm what family counts it already reports).
   - `[ref:pajuelo2015_peru]` — Pajuelo et al. (2015), *PLoS NTD* 9:e0004316 (PMC4689449): journal page only in `reviews/round1/reviewer2/review.md` §5/§8.
   - `[ref:korhonen2022_egran]` — Korhonen et al. (2022), *Commun Biol* 5:199 (PMID 35241789; PMC8894454): abstract-level check in `reviews/round1/reviewer2/review.md` §4–5; full author list needed from PubMed/PMC.
   - `[ref:tsai2013_genomes]` and `[ref:wang2016_tsag]` — full text / main text read by reviewers, but complete author lists and article titles (for Wang et al. 2016) should be populated from PubMed/PMC when compiling the final bibliography.

3. **Abstract-only references from `config/literature_facts.tsv` and `results/integrated/gene_models/nomenclature_synonyms.tsv`**:
   - All remaining citations marked `abstract_read` in `01_introduction_refs.tsv` (`assana2010_epitopes`, `mayta2008_tso31pcr`, `vargascalla2019_tso31`, `gonzalez2011_var`, `gauci1998_tsol18`, `parkhouse2008_hp6`, `johnson1989_to45w`, `harrison1996_to18`, `lightowlers1996_tsa`, `gauci2008_tm16`, `lightowlers1996_eg95`, `gonzalez2007_taf`, `cougle1991_onc`, `gauci2001_tso45`, `chow2001_eg95`, `waterkeyn1997_to45w`, `gauci2003_tsol16`, `gauci2006_stage`, `jabbar2010_loc`, `gauci2018_eg95draft`) are restricted strictly to statements verified in those abstracts.
