## 6. Open owner questions (decide before or during writing)

1. **Vaccine construct, residue 69 of TSOL18.** AF017788.1 / O96346 carry Y69; KY270461.2, AM774400.1, HQ318713.1
   carry H69. Which residue the vaccine construct carries is not established from public records
   (`config/literature_facts.tsv`). The paper says nothing on which copy the vaccine represents until the owner supplies it.
2. **Queries to depositors and authors** (`reviews/round1/owner_decisions.md` section 4; not sent by any agent): pairing
   of the cyst RNA-seq libraries (GEO GSE266860); provenance of the two Peruvian assemblies and their reads
   (section 2 there: wording "genotype", not "isolate"); the Zambian genomic run whose TSOL18 unit is at 29 times its
   single-copy depth; an accession for ToW3S; EM95's primary publication; Jabbar et al. 2010 time points (abstract only).
3. **Reporting the contaminated D. caninum assembly** (GCA_017562135.1: {{dcan_contaminant_contigs_n}} contigs of
   T. multiceps sequence; `results/conservation/dcaninum_contamination/`): report to the submitters / NCBI before
   submission? The paper states the removal either way.
4. **Ruling 11 caveat wording.** "Each species rests on two libraries" is true for T. saginata and T. asiatica;
   T. multiceps rests on one short-read run plus three PacBio runs of the assembled isolate. The brief writes what the
   tables say; confirm.
5. **Ruling 10 wording.** The ruled numbers are kept, with the method of each half named (rule 2 above); confirm
   that the methods may be named in the abstract-level sentence.
6. **Canonical small antigens**: {{oaf_canonical_small_antigen__tsol_wbps}} by annotated architecture,
   {{oaf_canonical_small_antigen_excl_fragments__tsol_wbps}} without proven / probable fragments,
   {{oaf_canonical_small_antigen_incl_completed__tsol_wbps}} if the two models completed from another assembly count.
   Which is quoted?
7. **Egg classes**: canonical reading (coding + UTR introns of the selected model) or the conservative coding-only
   reading in the main text? Three class rises rest on one 3'-UTR intron each (TSOL16A, TsM_000955400, TsM_000621200).
8. **Which published record keeps the name TSO45-4B** (AF267119 / Q9BKD7 by module 11's rule; AF267124 by an earlier
   brief). The label is no longer applied to TsM_001089500 anywhere.
9. **Conservation table rules** (coverage rule, two-unit pairing rule, ties count as reciprocal:
   `results/conservation/conservation_definitions.tsv`) need sign-off.
10. **L084**: one gene or two, and its N-terminus, are undecided; the joined model and the 3' fragment end their coding
    sequence 2 nt apart in the shared exon (one frame is wrong) - limitation unless the owner wants it curated.
11. **Housekeeping**: authors, affiliations, funding, acknowledgements; article citation and DOIs (`CITATION.cff`,
    `README.md`: `TODO(owner)` placeholders); data licence (`LICENSE-DATA.md` is a proposal; rows "to be confirmed" in
    `docs/DATA_LICENCES.md`); the 2025 copyright line in `LICENSE`; deposit upload and record DOIs (UniProt 2026_04
    library first); legacy relocation commit; whether the smoke test stays; SignalP 6 / NetGPI (recommendation:
    decline, keep "predicted"); target journal and figure profile; whether the CAFE5 p-value columns stay removed
    from the orthology tables.

## 7. Pointers
`results/integrated/SYNTHESIS.md` (results brief), `results/integrated/key_numbers.tsv` (single source of numbers),
`results/integrated/FIGURE_INPUTS_HANDOVER.md`, `reviews/round2/response_to_reviewers.tsv` and `response_summary.md`,
`manifests/public_data_accessions.tsv`, `docs/METHODS_STATEMENTS.md`, `manifests/unscripted_statements.tsv`
(sentences that must not be written because no recorded command backs them).
