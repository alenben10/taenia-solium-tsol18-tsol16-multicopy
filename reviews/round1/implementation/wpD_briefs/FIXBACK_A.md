# Fix-back A (wave 2) — egg evidence scale presentation, revised loci, SUMMARY.md, loose ends

You continue the work of a previous agent ("agent A") whose code and outputs are on disk. Read first, in this
order: `COMMON.md` (binding rules), `BRIEF_A_egg_DE_hostdecoy.md` (the original task), the section "Revision round 1"
of `workflow/06_expression/README.md` (what was done), and the scripts `12_`, `13_`, `17_`, `18_`, `19_`,
`fig_egg_evidence.py` of `workflow/06_expression/`. The team lead re-ran steps 04, 17, 18 and 19: every output was
reproduced bit-identically, and junction counts agree with the independent table of agent B at intron level. The
analysis stands. What follows are the changes required before sign-off. Same ownership as brief A (plus: you may
create `workflow/06_expression/30_summary_md.py`). CPU: slot wrapper, N <= 2. Do not re-run the host-decoy
quantification or anything else that is not needed.

## Verified facts you must build on (do not re-derive differently without saying so)
- 0.79 / 0.84 % of the egg fragments on CDS exons are spliced (33–51 % in clean cyst libraries); intergenic 1-kb
  window counts of the two egg libraries are anti-correlated (Spearman -0.32); the parasite signal is dominated by
  unevenly amplified genomic DNA. Exon coverage is therefore not evidence of transcription; spliced fragments are.
- Unique spliced fragments on annotated introns, genes passing at >= k in rep1 / rep2 / either / both:
  k=1: 729 / 420 / 886 / 263; k=2: 403 / 227 / 536 / 94; k=3: 232 / 167 / 349 / 50; k=5: 99 / 139 / 206 / 32;
  k=10: 44 / 123 / 150 / 17; k=20: 31 / 106 / 126 / 11 (assessable genes; lead's count from your table).
- Exon coverage "above background" (1 % per-library false-positive rate by construction): 204 / 290 genes observed
  per library against ~123 expected under the null among 12,317 assessable genes.
- 1,857 of the 11,034 class-e genes and all 7 c2 genes are single-exon models: no spliced read can exist for them.

## Required changes
1. **The scale must not present exon coverage as the strongest evidence.** Class `a` ("solid") currently needs exon
   coverage above the DNA background, so the best-supported genes after TSOL18 (e.g. TsM_000225700 with 178 / 428
   unique spliced fragments, TsM_000850600, TsM_000406700, TsM_000120000) sit in `b1` ("moderate") while two genes
   with 2–5 spliced fragments on thousands of unspliced ones are "solid". Another team (workflow/14_host_interface,
   `30_egg_specific_table.py`) already reads `egg_evidence_class` and the `evidence_strength` column of the
   definitions table (classes whose strength is not exactly `none` count as egg evidence; a, b1, c1, c2 are taken as
   "replicated"), so: KEEP the column `egg_evidence_class`, its nine values and their rules unchanged, and ADD
   - `splicing_assessable` (model has >= 1 annotated intron), `egg_spliced_min_unique` (minimum over the two
     libraries of unique spliced fragments), `egg_spliced_max_unique`;
   - a second, recommended column `egg_rna_evidence` built on spliced reads only, with a definitions table
     `egg_rna_evidence_definitions.tsv`: `spliced_replicated_strong` (>= K unique spliced fragments in EACH library;
     choose K from the data and justify it — e.g. the smallest K at which the both-library overlap exceeds chance
     overlap by a stated factor or at which the spliced fraction of exon fragments is mRNA-like; report the ladder
     for k = 1, 2, 3, 5, 10, 20, 50 in `egg_spliced_support_ladder.tsv` with the number expected in both libraries
     by chance under independence), `spliced_replicated` (>= 1 in each), `spliced_one_library`,
     `no_spliced_read_multiexon` (not detected; interpret with the detection-power table),
     `not_assessable_single_exon` (coverage is the only possible signal and it is not evidence; say how many of
     these have coverage above the null and that this number is what the null predicts), `not_assessable`.
     Add `egg_rna_evidence` to `gene_stage_summary.tsv` as a new column too.
   - In `egg_evidence_class_definitions.tsv` reword `evidence_strength` so that it is not misleading: a and b1 are
     both "replicated spliced-RNA evidence" (a additionally lies on a DNA-coverage peak, which adds nothing);
     c1/c2/d stay "weak" but the text must say that their number is close to the null expectation (give observed and
     expected). Do not turn any strength into the bare word `none` unless it was `none` before; add a column
     `recommended_use` (count as egg RNA evidence: yes for a, b1, b2; no for the others) that consumers can read.
   - Add a table `egg_class_observed_vs_null.tsv`: for each coverage-based statement (above background per library,
     either, both; classes c1+c2, d) observed number of genes vs number expected under the null with the assessable
     denominator, and the same for the spliced rule (expected 0.86 per library).
   - Add `egg_replicated_spliced_genes.tsv`: every gene with spliced fragments in both libraries, sorted by
     `egg_spliced_min_unique`, with exon and spliced counts, spliced fraction, salmon TPM in eggs and the maximum over
     the 31 cyst libraries, membership flags (OAF current / pre-revision, oncA-like current / pre-revision, adhesome,
     surface candidate, Tier) and any description available in the repository (WBPS GFF `description`/`Name`,
     `results/integrated/tsol_adhesome_master.tsv`, InterPro tables under `data/interpro/`), so that a reader sees
     what the handful of genes with real egg evidence are.
   Update `egg_evidence_summary_counts.tsv` (add the `egg_rna_evidence` levels as columns for every gene set; keep
   the existing columns) and the figure if needed.
2. **Loci must follow the revised family definition** (another team revised it at 02:30 on 12 Dec):
   `egg_evidence_family_loci.tsv` must cover, keyed on coordinates, the union of (i) the 71 `tsol_wbps` loci of
   `results/antigen_family/family_loci.tsv`, (ii) the 22 `tsol_wbps` rows of
   `results/antigen_family/family_loci_r1_additions.tsv` (their `exons` column is the locus model), (iii) every
   `tsol_wbps` gene of `results/antigen_family/family_union_genes.tsv` (60 genes: OAF, OAF/oncA mixed, oncA-like;
   column `family_class`), and (iv) the pre-revision members that left the lists (e.g. TsM_000381700, oncA-like before
   the revision, 166 / 194 unique spliced fragments). Carry the current `family_class` / `family_class_r1` and the
   pre-revision class as columns, plus the new `egg_rna_evidence`. Agent B is rebuilding its union locus list
   `results/expression/splice_evidence/loci.tsv` from the same sources at the same time: when you finish, check that
   every locus interval of that file (if it has been rebuilt; its `sources` column will name the additions) overlaps
   a row of yours and report the comparison. Report loci and WBPS family genes by class under both scales, for the
   current membership (42 OAF/mixed + 18 oncA-like genes) and the pre-revision one (34 + 18).
3. **`results/expression/SUMMARY.md` does not exist.** Create it by a script (`30_summary_md.py`, added to
   `run_all.sh` and the README step table) that renders text and tables from the result TSVs, so that no number is
   typed by hand: what the egg libraries contain; the null and its false-positive rates; both scales with counts;
   the ladder; observed vs null; gene sets old -> new; OAF / oncA-like loci; detection power and how to read "not
   detected" (including single-exon genes and UTR introns such as TSOL16A); the withdrawn statements (R2-42, "3.5k
   genes detected", "antigen loci transcribed specifically in eggs"); DE: thresholded test, activation definition
   and counts, pairing (not verifiable; who could resolve it), racemose/host-decoy sensitivity and recommendation;
   limitations; a list of schema/semantic changes for the integration team (new files, new columns, changed
   `inference` text, the one contrast whose shrunken LFC changed numerically and why, which columns module 08/11
   should read instead of recomputing); pointers to `results/expression/splice_evidence/SUMMARY.md` and
   `results/xspecies_expression/SUMMARY.md`. n per group next to every statement.
4. **Loose ends.**
   - `19_de_designs.R`: its re-fit of the original data differs from `de_results.tsv` by 0–6 calls per contrast
     ("cause not investigated"). Find the cause (sample order, pre-filter, factor levels) and either make the re-fit
     identical or state the cause precisely in the table note and README.
   - Contamination flags: the README says 147 genes are flagged, the table has 673 genes with a flag. State the
     denominators correctly (which classes were screened) in README and SUMMARY.
   - README: the "Disk" section still says 125 GB (now about 150 GB with HISAT2 BAMs, host-decoy index and
     calibration files; give the real numbers per sub-directory); the limitations list is numbered 7, 9, 10, 8;
     state that the gDNA control reads are an input from another work package (`data/reads/trimmed`, md5 recorded)
     and what to do if they are absent.
   - The detection-power paragraph should say in one sentence what "not detected" means for a typical 300–500-nt
     family member (upper bound on TPM under Poisson and with the observed over-dispersion).
5. Re-run what you changed, confirm that `egg_evidence_class` and all pre-existing columns/files are unchanged
   (compare with the files as they are now; state the comparison), and hand back: the new numbers, the new files
   with schema, the exact commands, and anything you could not do.
