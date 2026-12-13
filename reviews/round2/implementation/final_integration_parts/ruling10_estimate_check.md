# Ruling 10 against what was computed: the three TSOL18 copy-number estimates (agent C2, 2026-12-13)

Source: `results/read_based/r2_copy_number_supported_sets.tsv` (written by `workflow/12_reads/52_joint_copy_number.py`),
rows `target == TSOL18_unit_body`, `tau_mode == 'empirical excess (primary)'`. Re-derived independently from
`r2_copy_number_inputs.tsv` (own code, no import of 52): all four values below reproduced to the last digit.

## Common model (52, header and `stage_fit`)
Target: the unit BODY contig_01408:1-4609 (not the whole 1-5363 unit, which the two partial unit ends inflate).
N = complete units per haploid genome. Per library l: y_l ~ Normal(log2 N, sigma_l^2 + tau^2), sigma_l = the library's
matched single-copy null SD, tau = 0.3429 = between-library random effect (empirical excess over collapsed sequence at
3-7x, 5-kb scale; integrated out). Optional allele term: Y69 fragments / fragments at contig_01408:2240 (canonical
count) ~ beta-binomial(j/N, rho = 0.0175), j = minor-variant copies per genotype group, profiled (max over j).
Continuous estimate = maximum-likelihood N on a grid 1.00-15.00 (step 0.01); interval = 95 % PROFILE-LIKELIHOOD
(likelihood-ratio) interval = every N within 1.92 log-likelihood units of the maximum. Supported set = every INTEGER N
(1-12) within 1.92 log-likelihood units of the maximum. No posterior is used for either.

## The three estimates (each stated ONCE in `r2_key_numbers.tsv`, exact definition in the key)
| | observables | libraries | continuous [95 % profile interval] | supported set | keys (`r2read_jl__TSOL18_unit_body__` + ...) |
|---|---|---|---|---|---|
| (a) | read depth AND Y69 read fraction | five: SRR524725 GA IIx, SRR522869 454 Ti, SRR522868 454 GS20, SRR646564 + SRR650708 Peru | 4.28 [3.56-5.20] | {4, 5} | `depth_allele_fraction_five_libraries__continuous_N` / `__supported_set` |
| (b) | read depth only | the same five | 4.59 [3.59-5.87] | {4, 5} | `depth_five_libraries__continuous_N` / `__supported_set` |
| (c) | 25-mer counts (mapping-free; median count of the body's assembly-unique 25-mers / BUSCO-CDS 25-mer baseline); no allele term | three Illumina: SRR524725, SRR646564, SRR650708 (454 k-mers unusable) | 5.59 [4.04-7.76] | {5-7} | `k_mers_three_Illumina_libraries__continuous_N` / `__supported_set` |
| (c') | as (c) | two Illumina, without GA IIx: SRR646564, SRR650708 | 5.06 [3.43-7.47] | {4-7} | `k_mers_two_Illumina_libraries_without_GA_IIx__continuous_N` / `__supported_set` |

Table row selector: `variant == '<variant>'` with variants 'depth + allele fraction | five libraries', 'depth | five
libraries', 'k-mers | three Illumina libraries', 'k-mers | two Illumina libraries (without GA IIx)'. Pre-declared primary
variants of 52: (a) and (b) only.

## Ruling 10 checked phrase by phrase
1. "4-5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6-5.2)": the numbers are
   estimate (a) exactly - "4-5" = its supported set {4, 5}; "4.3, 3.6-5.2" = its continuous estimate and 95 %
   profile-likelihood interval (4.28, 3.56-5.20 rounded). The WORDING omits the observables: "the joint estimate across
   five libraries" also describes (b), which has the same set {4, 5} but 4.6 (3.6-5.9). The numbers identify (a); the
   words do not. Not wrong, incomplete.
2. "the three Illumina libraries taken alone give 5-7 (4-7 without the GC-biased GA IIx library)": "5-7" and "4-7" are
   the SUPPORTED SETS of the 25-mer estimates (c) and (c'). These differ from (a) in METHOD (25-mer counts, no read
   mapping, no Y69 term) as well as in library set. No depth (or depth + Y69) joint estimate restricted to the three
   Illumina libraries was computed; "taken alone" therefore reads as "estimate (a) restricted to a subset", which is not
   what the numbers are. The two halves also quote different statistics: set + continuous interval for the first, set
   only for the second (the continuous 25-mer values are 5.6 [4.0-7.8] and 5.1 [3.4-7.5]).
3. "GC-biased GA IIx": the GC bias is shown on depth (`r2_gc_diagnostic_summary.tsv`, 43). For 25-mers the same
   adjustment is an assumption (52 applies the depth-derived excess to the k-mer ratio); the adjusted 25-mer estimate is
   5.0 [3.6-7.0], set {4-7}.
Verdict: ruling 10's NUMBERS each correspond to a defined estimate; its WORDING does not correspond one-to-one (the
first half does not name its observables, the second half is a different method presented as a library subset).

## The sentence the tables support (now the value of key `r2read_headline_tsol18_copy_number`)
"4-5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five
libraries (4.3, 3.6-5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives 5-7 (4-7
without the GC-biased GA IIx library)."
It keeps every number and both halves of the ruling (no single integer) and only adds the method of each half. Used in
`results/read_based/SUMMARY.md` (2.3, 7.3, 11), `r2_locus_headlines.md`, `r2_copy_number_headlines.md`,
`r2_xspecies_copy_number_headlines.md`; checked verbatim by `91_r2_notes_lint.py`. If the lead or owner wants the ruling's
literal wording kept, the figure legend must still say which method each half is (S-001: draw the three labelled ticks).
