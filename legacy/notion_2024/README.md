# Original 2024 scripts (Notion export)

Verbatim text export of the lab Notion pages holding the scripts used for the
2024 run, retrieved 2026-12-11. Kept as the historical record of what was
actually executed; nothing here is used by the redesigned workflow.

What these establish about the 2024 run:

- BLASTX was run with defaults: `blastx -query <fasta> -db archivo_filtrado.fasta
  -outfmt 5 -num_threads 7`. No `-evalue` (default 10) and no `-max_target_seqs`
  (default 500 subject proteins per query sequence, i.e. per contig).
- The HSP filter was `align_len > 50 and evalue <= 1e-10 and identity > 30`
  (strict inequalities). No query/subject coverage filter was applied.
- Nested-HSP removal was done per hit (per contig x subject protein pair).
- `Count_Best_Hsp.py` sorts ascending by alignment length and takes the first
  element, so it selects the shortest valid HSP rather than the best.
- "Hits" are counted per `<Hit>` element (contig x subject pair), not per
  unique subject protein.
- No page contains the code or UniProt query that produced the reference
  library `archivo_filtrado.fasta`.
