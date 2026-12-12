# Fix-back C (wave 2) — comparator loci of the revised family definition, genome-wide BAMs, small clarifications

You continue the work of a previous agent ("agent C") whose code and outputs are on disk. Read first, in this
order: `COMMON.md` (binding rules), `BRIEF_C_xspecies.md` (the original task),
`workflow/13_xspecies_expression/README.md`, `results/xspecies_expression/SUMMARY.md`, and the scripts of
`workflow/13_xspecies_expression/`. The team lead verified the work: archive labels and spot counts checked against
ENA, the published *E. multilocularis* pattern reproduced from your matrices, the family-versus-genome numbers
recomputed independently (tmul 35/60, emul 11/13, egra 17/19 expressed members enriched), steps 08–10 re-run
bit-identically, membership inputs are the current revised tables (md5 equal). The analysis stands. Required
changes below. Same ownership as brief C. CPU: slot wrapper, 2 slots for HISAT2, 1 otherwise. Do NOT re-download
runs and do not re-run salmon.

1. **Locus-level step must survive membership revisions.** Step 04 kept only BAMs restricted to the OAF loci of
   `family_loci.tsv` +- 2 kb, and the genome-wide BAMs were deleted, so a new locus cannot be counted without
   re-alignment. The other team has meanwhile published additional loci:
   `results/antigen_family/family_loci_r1_additions.tsv` (290 rows over all assemblies; columns `tag, locus, contig,
   start, end, strand, exons, family_class, named_type_call, ...`) and the revised classes in `family_loci.tsv`
   (`family_class_r1`, `in_final_OAF_set`, `in_final_oncA_like_set`, `named_type_call_r1`). Re-align the kept first
   10 M pairs of the 14 tmul / emul / egra runs (same HISAT2 command as before) and this time KEEP the genome-wide
   sorted BAMs (expected < 10 GB in total; new end budget for `data/xspecies_expression`: 50 GB) or, if you prefer,
   a genome-wide junction table plus per-base/exon coverage that makes any future locus countable; then count at
   the union of `family_loci.tsv` and `family_loci_r1_additions.tsv` for the three species, keyed on coordinates,
   with the revised class columns carried along, and update `locus_counts.tsv`, `locus_junctions.tsv`,
   `locus_stage_summary.tsv`, the tables T9 and the text. Check that the counts at the previously counted loci are
   unchanged (state the comparison). Take the two locus files as arguments.
2. **Report by the revised classes as well.** The summary tables group members by subfamily label; add the grouping
   by the revised `family_class` (OAF_member / OAF_oncA_mixed / oncA_like) and by `canonical_small_antigen` /
   `nearest_named_type` where the membership tables give them, for genes and for loci, per species, with the genome
   baseline next to each. Keep the existing tables.
3. **Statements to tighten in SUMMARY (script-generated) and README.**
   - The Fisher p-values of `family_vs_baseline.tsv` must not appear in the findings text; keep the column, labelled
     as now. Lead with counts and ratios.
   - Say explicitly, where the *T. multiceps* result is stated, which libraries contain eggs (gravid proglottids,
     whole adult) and give the counts with and without those libraries (`call_excl_egg_libs`), because an
     oncosphere-specific gene is expected in gravid segments too.
   - egra: the only comparator is a library with 6 % salmon mapping that contains eggs; state next to every egra
     number that egra supports "expressed in activated oncospheres", not "oncosphere-enriched". Do a cheap check of
     what the unmapped majority of that library is (e.g. map 200,000 pairs against the dog/host or rRNA sequences
     you have locally, or BLAST-free: report the top over-represented sequences from the fastp JSON, and the share
     of reads on the mitochondrial contig and rDNA) and report it as descriptive, or say it could not be decided.
   - TSOL18 has no *E. multilocularis* orthologue "at the HOG level used": say that this is a property of the
     orthogroup split and that EG95/Em95-type genes of emul are in a different HOG; list which emul and egra members
     fall in the same OrthoFinder orthogroup (not HOG) as TSOL18, TSOL16 and Tso31, so that the round-2 clade-based
     transfer has a starting point.
   - The hmic paper link is inferred; keep it flagged as `paper_link = inferred` in the sample sheet (column, not
     only a note).
4. Re-run steps 06, 08, 09, 10 twice to confirm identical output and hand back: old -> new numbers, new/changed files
   with schema, disk use, exact commands, and anything you could not do.
