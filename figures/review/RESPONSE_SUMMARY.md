# Response to the two reviews: summary (2026-12-13)

Source: `figures/review/RESPONSE.tsv` (one row per issue, 160 rows; columns `status`, `where`, `note`). Audited by
WP-LEGENDS on 2026-12-13: every row has a status; every `where` names an id of `figures/FIGURE_SET_FINAL.tsv`, a panel
letter that is drawn (single-panel figures are cited without a letter: S5, S6, S7, S12, S13, S15, S19, S20, S24, S25,
Fig 8) and a script that exists; every legend-related "fixed" was checked against the final legend
(`figures/legends.md`); every "deferred" row names the value or key awaited.

## Counts by review and status

| review | fixed | fixed differently | deferred to data handover | total |
|---|---|---|---|---|
| art editor (A-001 ... A-107) | 97 | 10 | 0 | 107 |
| science (S-001 ... S-053) | 41 | 7 | 5 | 53 |
| total | 138 | 17 | 5 | 160 |

By severity: blocking 21 fixed, 4 fixed differently, 2 deferred; should 78 / 8 / 2; polish 39 / 5 / 1.

## Fixed differently (one line each)

- A-002 (module): heads below 5.1-mm pitch are refused by the lint on the live figure, not by `column_heads` raising, so scripts still reach `save()` and fail there.
- A-008 (module): "head states a result" is a lint warning (verb list / > 8 words), not an error: it is semantic.
- A-031 (Fig 2C): junction panel drawn by its script, not by `LocusFigure.junctions` (nested inverted arcs, stubs 0.2–0.7 mm from arc ends); arcs at 6 and 14 mm (10 mm unused).
- A-038 (Fig 4A): marks dodged only where they would touch (2.1 mm), not a fixed dodge that needed ~125 mm.
- A-040 (Fig S7): log labels 0.1, 1, 10 only; "50" is refused by the log-tick rule (STYLE_AMENDMENTS 29); the share beyond 10 is in the legend.
- A-041 (Fig 4B): "1 in 5" / "1 in 4" stand at the outer side of their lines; centred they overlap (lines 1.75 mm apart).
- A-053 (Fig 7C): studies as bold head rows above their stage rows, not brackets at the left (one block of 23 columns at 170 mm).
- A-063 (Fig S15): types named at their blocks (direct labels) instead of a merged key row; one key entry.
- A-073 (Fig S3C): three small panels with range bars and a median tick instead of one shape at three positions.
- A-098 (all tables): DOCX written without python-docx (template by script, OOXML body, open-test of every file).
- S-007 (Fig 4 legend): reviewer's sentence with "may be missing from, or not represented in, that material" in place of "may be absent from ... some isolates" (the wording rules refuse "absent" and "isolate").
- S-017 (Fig 5C): the sharing stands in one evidence row under the heads (strips are 44.5 mm wide); no synteny-group identifiers (lead ruling 2).
- S-018 (Fig S11A, Fig 5B): no table at the requested grid existed: the component is drawn at every join level from one per-unit table, the requested points read off it.
- S-024 (Fig 6B): blocks labelled by gene model and contig, never by locus identifier (lead ruling 2).
- S-026 (Fig 7C): per-library normalised mean (fragments per million mapped fragments), not a raw mean or maximum; dot where ≥ 2 libraries.
- S-029 (Fig 1A): "generic case; the TSOL18 locus is more complex" beside the genome track, not under it.
- S-044 (Fig S15): the 18K row prints the run counts as the data give them; the stability criterion is in the legend (orchestrator: no sentence in the figure).

## Deferred to the data handover — what the integration lead must deliver

`results/integrated/FIGURE_INPUTS_HANDOVER.md` does not exist yet. Each item is drawn now from the table on disk and
marked `# HANDOVER` in its script; the final rebuild needs the canonical key named in the handover:

- S-002 (Table 2 part A; also Fig 4A, graphical abstract): canonical key of the ruled joint estimate 4.3 (3.6–5.2)
  (now `r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N`) and keys for the supported sets
  {5–7} and {4–7} of the k-mer estimates.
- S-005 (Fig S8B, Table 2 part C): canonical genome-size keys for 245–253 Mb, 247–249 Mb and 190–236 Mb (now
  `r2read_headline_genome_size_kmer_Mb`, `r2read_headline_genome_size_genomescope2_Mb`, `r2read_depth_implied_genome_five`,
  status "range").
- S-015 (Fig 2B, graphical abstract): canonical flank-range key, four libraries other than GA IIx (now 1.85–2.66 from
  `copy_number_named_loci`).
- S-025 (Fig 6C): which evidence class of the 42 OAF gene models is canonical (`r2_within_contig_class`, drawn now, or
  `r2_evidence_class`); the counts 11/10/6/11/4 and 5 fragments in figure and legend follow it.
- S-052 (Fig S8A, Table 2 part B): canonical collapsed-share key (now `r2read_frac_assembly_ge1_5_five` = 15.0–17.2 %,
  status "range"; the four-library range 15.0–16.4 % has no key).

## Polish items not done as the reviewer asked, and the rule that conflicts

- A-040 (label "50" on the log axis of Fig S7): log-tick rule, STYLE_AMENDMENTS 29.
- A-041 (labels centred on their lines in Fig 4B): would overlap at 1.75-mm line spacing (collision rule).
- A-053 (study brackets at the left of Fig 7C): no width left at 170 mm for brackets beside word-exact stage labels
  (consistency rules section 5); replaced by head rows.
- S-029 (sentence under the genome track of Fig 1A): placed beside the track (row height of A); same words.
- S-044 (criterion sentence inside Fig S15): orchestrator decision, no sentence in the figure; the criterion is in the legend.
- S-052 is a polish item deferred to the handover (see above), drawn and in the legend now.

## Update at the data handover (2026-12-13)
The five rows that were "deferred to data handover" (S-002, S-005, S-015, S-025, S-052) are closed as fixed: the
canonical keys of `results/integrated/FIGURE_INPUTS_HANDOVER.md` were compared with the printed values (notes in
`RESPONSE.tsv`). Counts now: art 97 fixed, 10 fixed differently; science 46 fixed, 7 fixed differently; 0 deferred.
The counts in the table above are those before the handover.
