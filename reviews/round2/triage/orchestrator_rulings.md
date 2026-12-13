# Orchestrator rulings for round 2 (binding for all teams; the owner may overrule)

1. Locus rule, fixed before the remaining assemblies are seen: bit-score anchors (anchor >= 63 bits, member >= 43 bits) with support rule v1 (>= 3 support clusters), as implemented in `workflow/04_loci_next`.
2. The genome-wide translated search is a supplementary resource and methods validation, not a core result. The production search is left to finish; nothing on the critical path waits for it.
3. Family naming: two named groups - the "FnIII-like oncosphere-antigen family (OAF)" and the "oncA-like FnIII group".
4. TSOL18 copy number is reported as "4-5 complete units per haploid genome" (no single integer); "joined head to tail" is supported, "a tandem array of five units" is not. "Tandem" is not applied to TSOL16.
5. H69Y and TSOL16B: paralogous sequence variants in the three genotypes where they are seen; Y69 is absent from other material - never "in every isolate", never "not alleles".
6. Membership rule is not re-tuned (floor 32 bits, margin 10); the boundary is reported as a sensitivity band and the Mesocestoides group is "undecided by sequence" unless the structure comparison decides it under a rule written beforehand.
7. No selection analysis, no gene-tree reconciliation, no RepeatModeler2, no whole-genome negative control (10 Mb reversed + 10 Mb shuffled instead).
8. GPU: one short burst for structure prediction is permitted while the search runs (check `nvidia-smi` headroom first; <= 12 GB memory, <= 20 minutes; never disturb other processes). Anything longer waits for the search to end.
9. No git commit without the owner. A tarball snapshot of the working tree is kept outside the repository instead.

## Owner decisions received 2026-12-12 (supersede the corresponding rulings above)
- Commits and tags on branch `redesign` are approved by the owner (checkpoint commit `db8a989`, tag `round1-closed`). Teams still do not commit; the orchestrator does. No pushing.
- Family naming in ruling 3 is confirmed by the owner.
- The 2024 draft was never posted or circulated: the paper does not present itself as a correction of it. The comparison with the 2024 approach is at most one Methods paragraph and a supplementary table.
- The owner declined every option to trade scope for speed (2026-12-12): the search runs to completion on all four assemblies and no round-2 item is cut for time.

## Rulings after the round-2 team reports (2026-12-13)
10. TSOL18 copy number wording (replaces ruling 4's number): "4–5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6–5.2)", ALWAYS stated together with "the three Illumina libraries taken alone give 5–7 (4–7 without the GC-biased GA IIx library)". No single integer anywhere. The arrangement statement is the read team's: units joined head to tail, not one array with one flank; the model compatible with the junction counts is two inverted arms of head-to-tail units with a flank at each outer end; arm sizes and order unresolved.
11. Cross-species copy number is included (Fig 4E, Fig S13): the T. multiceps positive control is accepted as passed — short-read 25-mer estimates (5.8–7.8) agree with long-read depth from the assembled isolate (5.3–6.0) and single molecules carry up to 6 consecutive head-to-tail units — with the caveat, stated on the figure/legend and in the text, that the assembly's ten units in two arms are not supported by reads and that each species rests on two libraries.
12. "Published variants are copies" is limited to what the reads show: H69Y and the TSOL16 A/B pair are paralogous variants in the three T. solium genotypes where they are seen; the T. saginata TSA18 forms are NOT copies within the sample examined — the general claim that sequence surveys mistook copies for alleles stays a hypothesis.
13. Genome size: the 21-mer spectrum of the complete Peruvian run (245–253 Mb) is reported beside the depth-implied range (190–236 Mb) and the 122.4 Mb assembled; no single "true" size is claimed.
14. Locus layer: after the production search ends, phase B (`workflow/03_search_next/run_post_driver.sh`) is run and the migration of the `_next` locus code is APPLIED (with the staged test patches), so the committed code is the code that produced the reported loci.
