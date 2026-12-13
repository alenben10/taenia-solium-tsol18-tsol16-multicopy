# workflow/17_conservation

Round-2 module for conservation and assembly-integrity checks. Results: `results/conservation/`. Shared key numbers of
the module: `results/conservation/r2_key_numbers.tsv` (columns name, value, definition, source_file; each script replaces
only its own rows). Every compute step runs at 1 thread under `nice -n 10`; work files go to `data/conservation/`.

## dcaninum_contamination
Review point S1-23. Evidence that 659 contigs (2,497,541 bp, 2.29 %) of the Dipylidium caninum assembly GCA_017562135.1
are Taenia multiceps sequence, and the family loci they carry.

    nice -n 10 python3 workflow/17_conservation/10_dcaninum_contamination.py      # ~2 min the first time, 1 thread

Inputs (read only; module 10): the D. caninum assembly, module 10's whole-assembly minimap2 asm10 PAFs against
T. multiceps and T. saginata, its list of excluded contigs (re-derived here and checked to be identical), its D. caninum
locus table; the T. multiceps compleasm (metazoa_odb12) table and proteome; OrthoFinder gene counts.
New alignments (cached in `data/conservation/dcan/`, ~130 MB): minimap2 2.28 `-x asm20 -c` of the 659 contigs plus
659 size-matched random windows of the remaining contigs against T. multiceps, and of the 659 contigs plus 659
size-matched random T. multiceps windows against T. saginata (calibration); miniprot 0.18 of 367 single-copy BUSCO
proteins and of 1,931 taeniid single-copy orthogroup proteins of T. multiceps against the 659 contigs and against the
remaining contigs. Seed 20261212. Outputs in `results/conservation/dcaninum_contamination/`:
`dcan_contamination_summary.tsv` (the supplementary table), `dcan_contigs.tsv` (all 1,686 contigs),
`dcan_single_copy_gene_copies.tsv`, `dcan_contaminant_contigs_for_ncbi.tsv` (accession list for a contamination report;
reporting to NCBI is the owner's action and was not done), `run.json` (md5 of inputs, versions, runtimes).
Limitations: no read depth (no D. caninum reads downloaded); no whole-assembly compleasm run; the flagged contigs are
short (median 2.9 kb) and carry no complete conserved single-copy gene, so the duplicated-gene test is uninformative.

## taenia_conservation (S2-19, conservation part)
Review point S2-19: per-member conservation table of the T. solium OAF members and named antigens across
T. saginata, T. asiatica and T. multiceps (outgroup), with genome-only presence in T. hydatigena. Descriptive only:
no cross-protection statement, no epitope prediction, no N-glycosylation sequon column, no ranking.

    # order 10 -> 20 -> 21 (each script appends its own rows to r2_key_numbers.tsv; the order fixes the bytes)
    python3 workflow/17_conservation/20_conservation_definitions.py                 # rules first (no computation)
    nice -n 10 python3 workflow/17_conservation/21_taenia_conservation.py          # env adhesome; ~20 s, 1 thread
    python3 -m pytest -q workflow/17_conservation/tests/test_conservation.py       # 9 tests (3 use EMBOSS needle)

`20_conservation_definitions.py` writes `results/conservation/conservation_definitions.tsv` (scope, counterpart,
orthologue / clade-mate rule, one-to-many, completeness, alignment and identity definitions; every threshold of the
compute script is read from its `parameter` / `value` columns). `21_taenia_conservation.py` reads the member table
`results/integrated/gene_models/family_member_table.tsv` once (md5 at start and end in `run.json`) and the protein of
each row's `r2_model` (models_all / r2_model_catalogue, unit boundaries from the module-10 classifier output
model_features_all / r2_changed_model_features); the other species' members are the frozen gene membership
(`config/frozen/family_membership.tsv` through `workflow/lib/family_membership.py`, OAF genes of each tag) plus OAF loci without a member gene (`locus_membership_r1.tsv`, locus translations
`data/antigen_family/r1/classify/loci_<tag>.faa`). Alignments: Biopython PairwiseAligner global BLOSUM62 10/0.5 with
free end gaps (EMBOSS needle convention), cached in `data/conservation/taenia/alignment_cache.tsv.gz` (~4 MB; delete to
recompute; outputs are identical with and without the cache). No genome-wide search, no GPU.
Outputs in `results/conservation/`: `conservation_table.tsv` (long, T. solium row x species), `conservation_table_wide.tsv`,
`named_antigens_conservation.tsv`, `conservation_sanity_checks.tsv`, `conservation_selfcheck_tsol_gb.tsv`, `SUMMARY.md`
(written by the script), `run.json`; key numbers = rows `taenia_cons_*` of `r2_key_numbers.tsv` (only these rows are
replaced). Re-run after the member table changes: run both scripts again; the test `test_scope_matches_member_table`
skips (with a message) when the member table differs from the one recorded in `run.json`.
