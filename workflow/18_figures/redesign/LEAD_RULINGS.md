# Lead's rulings for the revision (2026-12-13) — binding for all work packages

Answers to the planning editor's questions (`PLAN_NOTES.md`) and to the open points of WP-STYLE and WP-TABLES.

1. Fig 7 (stage in T. solium) and Fig 8 (stage in other taeniids) stay two figures.
2. Locus / synteny-group / orthogroup identifiers: never in main figures, legends or rendered (DOCX/Markdown) tables. They are a key
   column in TSV/XLSX only. Exception: a supplementary FIGURE may print the identifier that the supplementary TABLE it cites uses as
   its key (OrthoFinder orthogroup ids in the family-screen figure; WormBase ParaSite gene ids anywhere) — never node prefixes (N7.).
3. Graphical abstract: schematic at the left, real depth step of the TSOL18 contig at the right with gene, species and both halves of
   the ruling-10 statement in two short lines; no single-array drawing. Export 920 × 300 px and 1,328 × 531 px renderings.
4. Fig 4: the control panel (heterozygous-looking sites vs depth) sits directly under or beside the variant panels, whichever keeps
   every panel above its minimum size.
5. Variant read counts: ONE counting rule everywhere (base quality ≥ 20, duplicates excluded; the read team's canonical table) in
   figures, legends and tables; the rule is named in the legend. # HANDOVER: canonical Y69 counts.
6. T. multiceps per-locus value: use the read team's current table (0.79) until the handover; mark `# HANDOVER`.
7. Legend fragments are named by key: `figures/legends/<key>.md`; cross-references are `{ref:key}` / `{ref:key.panel}`.
8. The larger set (8 main + 25 supplementary figures; 3 + 28 tables) is accepted.
9. Heights are multiples of 5 mm: a budget of 172–176 mm in FIGURE_SET_FINAL means 170 or 175 mm (never above 180 for main,
   215 for supplementary); if the content needs more, move a panel to the supplement and tell the lead — do not shrink below the
   minimum sizes.
10. Messages in FIGURE_SET_FINAL are provisional where a redesign changes what the panel shows: the coder checks the message against
    the drawn data and proposes the corrected sentence in the report.
11. A lint or names-check false positive is reported to the lead with the text that triggered it; it is not worked around by
    rewording a scientific statement.
12. Every coder's final message is at most 30 lines: status per product, sizes, RESPONSE rows filled (counts by status), HANDOVER
    spots, what the coder is not satisfied with. Details go to `redesign/<WP>_REPORT.md`.
