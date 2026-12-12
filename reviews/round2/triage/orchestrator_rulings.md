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
