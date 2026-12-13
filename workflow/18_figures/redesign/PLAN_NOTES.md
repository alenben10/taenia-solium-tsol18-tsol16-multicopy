# Planning notes: conflicts, what did not fit, questions for the lead

Planning editor, 2026-12-13. Companion of `figures/FIGURE_SET_FINAL.md/.tsv`, `figures/review/RESPONSE.tsv` and the WP briefs.

## Conflicts and how they were resolved
1. Art A-025 (new Fig 2 = boundary + recall) and A-032 (T. multiceps panels as own figure or S12 opener) vs the orchestrator's set
   (7.3): the orchestrator wins. Old 2A goes to `s_boundary` with a >= 50-mm data area; old 3D-E + S12A + S12B mini-plots form Fig 3.
2. Art A-048 (comparators as a per-gene main figure) vs science S-028 (per-type sums in main, per-gene to supplement) vs 7.3:
   Fig 8 = per-type sums (science, 7.3); the per-gene heat map uses A-048's layout (two rows, >= 2.2-mm columns) in `s_comparator_oaf_genes`.
3. Science S-024 ("label L084 (TsM_000120000, contig_02710)") and S-017 ("give the group identifiers SG...") vs 7.4 (no internal IDs):
   7.4 wins. Labels by gene model and contig; synteny heads name the object; identifiers stay in the data tables.
4. Science S-006 offers two fixes (recount on selected models, or keep WBPS19 counts with labels): 7.3 says counts on the SELECTED
   models; UTR junctions are shown separately so TSOL16A's 185 3'-UTR fragments stay visible.
5. Science S-026 (mean per library, or a "rows not compared" note): 7.3 asks per-library normalisation -> mean per library + a dot
   where >= 2 libraries are spliced.
6. Art A-037 alternative (draw fractions from n >= 5 with Wilson intervals) vs the plan's "no fraction marker below 20 reads": the
   plan rule stays; the key states it.
7. Art A-093 (print what is coloured) and science S-033 (OAF rows as uncoloured counts) in one matrix: two blocks with their own
   quantity - adhesion families coloured and labelled by rate; family rows uncoloured counts with their own block head.
8. Ruling 11 text ("each species rests on two libraries") vs data (T. multiceps: one short-read run): 7.2 already says "state the
   true number"; briefs require 2, 2, 1 + three PacBio runs.
9. Science S-029 keeps the single-array generic drawing in Fig 1A (with "the simplest case ...") while 7.3 forbids a single-array
   depiction in the graphical abstract: Fig 1A keeps the generic case with the sentence; the GA draws unordered copies.
10. Science S-005 puts the spectrum into old S10; art A-071...A-075 untangle S10: the spectrum goes to the new `s_genome_collapse`,
    GC diagnostics to `s_library_gc` (cited first by the locus figure).
11. Science "Fig S20 can go" vs "nothing scientific disappears": kept as family x stage medians (A-095) + new per-gene table.
12. 7.3 "the control beside the variant panels": with the Fig 4 budget the control (D) sits directly under B-C, sharing row 3 with E;
    a true side-by-side would need 30 mm more height (question 6).

## Content that did not fit and what is proposed
- Science S-035 asks to consider a TSO45-3A/5A strip in Fig 4: no height left (Fig 4 is 176 of 180 mm). Proposed: bracketed rows in
  `s_read_variants`, a Table 3 row, one legend sentence at Fig 4B-C citing `{ref:s_read_variants}`.
- Science S-019 "consider a narrow ratio column" in the family matrix: no width left beside B; the ratios go into the line under
  the matrix.
- Old S9 per-library marks (126 rows x 5 libraries): not drawn (A-069); the values are in `ts_locus_copy_number`.
- Old S20 per-gene cells: in `ts_adhesion_gene_expression`, not in a figure.
- Fig 7 + Fig 8 merged: does not fit stacked (214 mm); the side-by-side variant fits (~132 mm) but interleaves species and puts two
  quantities on one ramp (FIGURE_SET_FINAL.md 2.1).

## Questions for the lead (recommended answer first)
1. Merge Fig 7 and Fig 8? Recommend NO (eight main figures; reasons in 2.1). Fallback if a journal caps main figures at seven:
   the side-by-side layout of 2.1.
2. May supplementary data tables keep locus and group IDs (L050, SG129) as a key column? Recommend YES in TSV/XLSX as "locus
   (data key)", NO in figures, legends and rendered DOCX/Markdown.
3. Orthogroup identifiers (OG..., HOG...) in `s_family_screen`: recommend allowed (external tool names, matching `ts_screen`); 7.4
   does not list them, 4.5 forbids them in main figures only.
4. Graphical abstract result line: recommend the full R10 pair in two short lines ("4-5 complete units per haploid genome (joint
   estimate, five libraries); the three Illumina libraries alone give 5-7, 4-7 without GA IIx"); approve if a shorter form is needed.
5. Graphical abstract pixel size (journal not chosen): recommend exporting 920 x 300 and 1,328 x 531 px until it is.
6. Fig 4D "beside" the variant panels: recommend accepting the row-3 placement directly under B-C (else E moves to the supplement,
   which 7.3 does not allow).
7. Who owns the `{ref:key}` resolver in `textlib`? Recommend WP-TABLES (tooling), with `fs.text.ref` as a thin figstyle wrapper.
8. Register the read team's `results/read_based/r2_key_numbers.tsv` as a numbers table now (prefix `r2read_`) and switch to the
   integration lead's canonical keys when the handover exists? Recommend YES (no typed numbers in the meantime).
9. T. multiceps per-locus value 0.95 (figure data) vs 0.79 (`r2_xsp_named_type_copy_number.tsv`): recommend 0.79 until the handover
   says otherwise, with the difference named in WP-4's report.
10. Canonical variant counting: recommend base quality >= 20, duplicates excluded (`r2_fig_variant_fractions.tsv`; mate-pair 19/77)
    for figures and tables alike.
11. Legends named by key (`figures/legends/<key>.md`) instead of by number: recommend YES (renumbering-proof; old Fig*.md retired).
12. Set size: 8 main + 25 supplementary figures + 3 main + 28 supplementary tables (was 6 + 20 + 3 + 26). Recommend accepting; the
    growth comes only from splits the reviews required (S9, S10, S13 forms, S14B, S20, Fig 6).
13. Fig 8's provisional message ("summed TPM of the named types highest in oncosphere libraries") must be confirmed on the drawn
    sums; recommend WP-9 reports the drawn pattern and the lead approves the sentence.
