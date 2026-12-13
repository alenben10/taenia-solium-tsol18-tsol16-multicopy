Draft notes of WP-8 for `gene_models` (Fig 6); numbers and where they come from (plotted data `Fig6_data.tsv`):
- A stage rows: `unique_spliced_fragments` (element "junction, stage row"); libraries per row: `n_libraries`, `depth_million_pairs`
  (element "libraries per stage group"); egg = the two full-depth egg libraries.
- A scores: element "model score": `introns_supported`/`introns_of_model`, `fragments_on_unsupported_introns`; support = the
  gene-model team's `supported_by_rnaseq` (>= 2 unique spliced fragments in one library); per intron: element "model intron".
- Inset: element "junction" of panel "A inset": `pooled_unique_spliced_fragments` (all libraries; = model_intron_evidence
  `pooled_unique`, asserted); window `window_start`-`window_end` (2,940-3,090).
- GenBank model: introns 2-5 outside or across the window (10.2-kb intron 2414-12617); exons in element "exon".
- B: `block_length_bp` (56) of element "aligned block joining the two fragments"; arcs element "junction" (pooled).
- C: per class `n_class_tiles`, `n_class_oaf_models`; outline `n_fragment_outline_tiles` (15), `n_fragment_outline_oaf_models` (5).
  Fill = r2_within_contig_class (the five evidence classes); the fragment override of r2_evidence_class is the outline.
- S-025 sentence must use these counts, never "most".
- Corrected message (ruling 10): "Spliced reads support the curated 130-aa TSOL18 model: its intron-2 acceptor carries 3,265
  fragments, the WBPS19 acceptor 5 bp downstream none; two family gene models are probable fragments of one gene joined by
  transcripts; for the 42 annotated gene models carrying OAF units the evidence classes are a mix (11, 10, 6, 11, 4)."
