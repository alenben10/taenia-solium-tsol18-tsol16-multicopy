# Fix-back B (wave 2) — extend the splice/EST evidence to the revised locus list, EST-library caveat, checks

You continue the work of a previous agent ("agent B") whose code and outputs are on disk. Read first, in this
order: `COMMON.md` (binding rules), `BRIEF_B_splice_EST.md` (the original task),
`workflow/06_expression/README_splice_evidence.md`, `results/expression/splice_evidence/SUMMARY.md`, and the scripts
`20_`–`29_` of `workflow/06_expression/`. The team lead verified the work: junction counts were reproduced by an
independent implementation at L084, L050 and L077 in egg and cyst libraries, steps 28 and 29 re-run bit-identically,
the input rule and commands are recorded. The analysis stands. Required changes below. Same ownership as brief B.
CPU: slot wrapper, 2 slots for HISAT2, 1 otherwise. Do NOT re-run pass 1 or the EST download.

1. **Revised family definition.** Another team revised the membership at 02:30 on 12 Dec. The union locus list
   (`loci.tsv`, built from the pre-revision tables) misses 16 of the 22 `tsol_wbps` loci of
   `results/antigen_family/family_loci_r1_additions.tsv` and 7 `tsol_wbps` genes of
   `results/antigen_family/family_union_genes.tsv` (TsM_000085200, TsM_000235800, TsM_000303600, TsM_000321800,
   TsM_000497000, TsM_000955400, TsM_001169900). Rebuild the union from: (i) `family_loci.tsv` (`tsol_wbps`, 71),
   (ii) `family_loci_r1_additions.tsv` (`tsol_wbps`, 22; the `exons` column is the locus model, to be tested like a
   model: source label `locus_model:<locus>`), (iii) all `tsol_wbps` genes of `family_union_genes.tsv` (60; carry
   `family_class`), (iv) the pre-revision lists already used (keep every locus that was in the first list, e.g.
   TsM_000381700, and mark it `prerevision_only` where it applies), plus the curated models as before. Keep locus
   keys (contig:start-end) stable where the interval did not change, add columns for the revised class
   (`family_class_r1`, `in_final_OAF_set`, `in_final_oncA_like_set` from `family_loci.tsv`; `family_class` from the
   union-gene table) and record the md5 of every input membership file in an `inputs_used.tsv`. Take the input
   files as command-line arguments with these defaults, so that the next revision is one re-run. Then re-run the
   locus-level steps (21, pass 2 for the new loci only if cheap — otherwise mark `pass2_available = False` for them
   — 28, 29) from the existing genome-wide junction table and BAMs, and update SUMMARY and the digest. Report the
   new counts next to the old ones (loci, models, introns tested / supported / contradicted, loci by support
   category) and which of the newly added loci have spliced-read or EST support.
2. **EST library caveat (important).** 128 of the 199 ESTs at the loci come from one library,
   `SAMN00168559 Taenia solium cysticerca cDNA library` (GT889435–GT894161; 4,727 ESTs; Lundstrom et al. 2010,
   PLoS Negl Trop Dis 4:e919, PMID 21200421; dbEST `dev_stage = Cysticerca`), which hits 21 loci and contains 19
   TSOL18 ESTs (0.4 % of the library) and ESTs of other oncosphere-antigen loci, while the 31 cyst RNA-seq
   libraries have at most a few TSOL18 fragments (<= 0.13 TPM). The stage label of this library is therefore in
   conflict with the RNA-seq, and cannot be verified from dbEST. Do not resolve it by guessing: (a) add a table
   `est_support_by_library.tsv` (locus x EST library: ESTs, spliced ESTs, introns supported) and, per EST library,
   the share of its aligned ESTs that fall on OAF / oncA-like loci; (b) add a caveat column to `est_libraries.tsv`
   and carry it into `est_locus_hits.tsv`, `est_intron_support.tsv` and the digest (e.g. `est_stage_caveat`);
   (c) read what the paper itself says about the source material and about oncosphere antigens in the library
   (PMC full text; quote the relevant sentences with section in the README/SUMMARY, or say that you could not
   access it) and state in SUMMARY.md that ESTs of this library are used as evidence for SPLICE STRUCTURE only, not
   for stage of expression, and that "expressed in cysticerci" for any OAF member must rest on the RNA-seq
   (e.g. TsM_001033600), not on these ESTs; (d) give the per-locus EST support with and without this library.
   Correct the earlier sentence "there are no egg or oncosphere ESTs" to "no EST library is labelled egg or
   oncosphere; one library labelled cysticercus has a content that is hard to reconcile with that label".
3. **Thread count.** 29 of 33 libraries ran with `hisat2 -p 1`, 4 with `-p 2`. The lead tested the first 300,000
   pairs of SRR28957005 with `-p 1` and `-p 2`: about 1 % of alignment records differ (HISAT2 learns splice sites
   on the fly, so results depend on read order across threads; typical difference: a 5-base overhang aligned as
   `5M34N145M` or soft-clipped), but with the >= 8-base anchor rule only 13 of 13,526 junctions differ, by 16
   fragments in total, and no junction with >= 2 fragments appears or disappears. Add a small script
   (e.g. `29b_check_thread_determinism.sh`/`.py`) that reproduces this check on one library and writes
   `check_thread_determinism.tsv`, record in `manifests/rnaseq_hisat2_runs.tsv` the thread count each library ran
   with (the commands already show it), and state the result in the README and SUMMARY.
4. **Small things.** `wbps_introns_genomewide.tsv.gz` leaves out the 109 multi-exon `nontranslating_CDS` models of
   the WBPS GFF (e.g. TsM_000244400), which agent A's gene table includes: add them (with a biotype column) or say
   so in the schema. "Contradicted" uses counts pooled over all libraries: add the per-stage-group version to the
   digest or a column that says in which stage group the competing junction dominates. Remove leftovers
   (`data/rnaseq/hisat2/logs_24.txt`, old loop logs) or move them under `logs/`. The locus ids `SE###` will change
   when the list is rebuilt: say in SUMMARY that `locus_key` is the stable key and provide `locus_id_map_v1_v2.tsv`.
5. Re-run steps 28/29 twice to confirm identical output, and hand back: old -> new numbers, new/changed files with
   schema, exact commands, and anything you could not do. The egg-evidence agent builds its own locus table from the
   same four sources; make your `loci.tsv` `sources` column name each source explicitly so the two can be compared.
