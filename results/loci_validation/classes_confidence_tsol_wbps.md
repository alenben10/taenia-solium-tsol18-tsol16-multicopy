# Confidence classes, tsol_wbps (rebased high_confidence definition)

Numbers (all contigs; per-region split pilot/rest in the TSV):

| setting | loci | clean | high_confidence | novel_high_confidence | adhesome_set | novel_adhesome_set | family_domain_confirmed | te_domain_loci | self_only | repeat_like |
|---|---|---|---|---|---|---|---|---|---|---|
| production | 5912 | 3779 | 1467 | 50 | 281 | 15 | 238 | 121 | 1717 | 1930 |
| bits_v0 | 5715 | 3771 | 1453 | 50 | 278 | 14 | 237 | 121 | 1539 | 1775 |
| bits_v1 | 5715 | 3771 | 1450 | 47 | 277 | 13 | 237 | 121 | 1539 | 1775 |
| bits_v2 | 5715 | 3771 | 1427 | 24 | 268 | 4 | 237 | 121 | 1539 | 1775 |

Pilot / rest split (high_confidence, novel hc, adhesome set, novel adhesome):

- production: pilot 75/0/19/0; rest 1392/50/262/15
- bits_v0: pilot 76/0/19/0; rest 1377/50/259/14
- bits_v1: pilot 76/0/19/0; rest 1374/47/258/13
- bits_v2: pilot 76/0/19/0; rest 1351/24/249/4

Transitions (classes_transitions TSV):

- prod_hc_to_bits_v1: production_hc = 1467
- prod_hc_to_bits_v1: kept_hc = 1435
- prod_hc_to_bits_v1: lost_hc(matched bits locus not hc) = 32
- prod_hc_to_bits_v1: unmatched(no overlapping bits locus) = 0
- prod_hc_to_bits_v1: lost_reason:tcov<0.3 = 18 (reason on the bits locus (a locus can have several))
- prod_hc_to_bits_v1: lost_reason:repeat_like = 6 (reason on the bits locus (a locus can have several))
- prod_hc_to_bits_v1: lost_reason:evalue>1e-20 = 6 (reason on the bits locus (a locus can have several))
- prod_hc_to_bits_v1: lost_reason:novel_with_<3_nonself_support_clusters = 4 (reason on the bits locus (a locus can have several))
- prod_hc_to_bits_v1: lost_reason:self_only = 1 (reason on the bits locus (a locus can have several))
- prod_hc_to_bits_v1: bits_v1_hc = 1450
- prod_hc_to_bits_v1: gained_hc(matched production locus not hc) = 14
- prod_hc_to_bits_v1: gained_unmatched(no overlapping production locus) = 0
- prod_hc_to_bits_v1: gained_prod_reason:evalue>1e-20 = 7 (reason on the production locus)
- prod_hc_to_bits_v1: gained_prod_reason:tcov<0.3 = 7 (reason on the production locus)
- prod_hc_to_bits_v1: gained_prod_reason:self_only = 1 (reason on the production locus)
- prod_hc_to_bits_v1: gained_prod_reason:low_complexity = 1 (reason on the production locus)
- prod_hc_to_bits_v1: gained_prod_reason:novel_with_<3_nonself_targets = 1 (reason on the production locus)
- family_vote_bits: bits_loci_family_changes_under_cluster_vote = 17
- family_vote_bits: bits_v1_hc_loci_family_changes_under_cluster_vote = 12
- family_vote_matched: production_loci_matched = 5628
- family_vote_matched: production_family != bits family_cluster (matched loci) = 166
- family_vote_matched: production hc loci: family != bits family_cluster = 43
- prod_novel_hc_to_bits_v1: keeps_hc = 45
- prod_novel_hc_to_bits_v1: loses_hc = 5
- prod_novel_hc_to_bits_v1: lost_reason:novel_with_<3_nonself_support_clusters = 4
- prod_novel_hc_to_bits_v1: lost_reason:repeat_like = 1
- prod_novel_hc_to_bits_v1: lost_reason:evalue>1e-20 = 1
- prod_novel_hc_to_bits_v2: loses_hc = 27
- prod_novel_hc_to_bits_v2: keeps_hc = 23
- prod_novel_hc_to_bits_v2: lost_reason:novel_with_<2_taxon_groups_and_<1_nonplaty_targets = 27
- prod_novel_hc_to_bits_v2: lost_reason:repeat_like = 1
- prod_novel_hc_to_bits_v2: lost_reason:evalue>1e-20 = 1
- prod_novel_hc_lost_v1_by_support_rule: loci = 4
- prod_novel_hc_lost_v1_by_support_rule: sum_nonself_targets = 17
- prod_novel_hc_lost_v1_by_support_rule: sum_targets_protected_platyhelminthes = 17 (protected = kept as singleton c50 representatives in the library (flatworm sequences))
- prod_novel_hc_lost_v1_by_support_rule: sum_support_clusters(50% id) = 7
- prod_novel_hc_lost_v1_by_support_rule: sum_protected_targets_collapsed_at_50pct = 10
- prod_novel_hc_lost_v1_by_support_rule: loci_all_nonself_support_platy = 4

Definition: production 12 Dec 02:18: not mito/self_only/repeat_like; LC unless family domain-confirmed; best chain E<=1e-20 (evalue: per-ORF E; bits: standardised E); best_tcov>=0.30; novel: support rule + no TE Pfam domain + not antisense; adhesome_set = hc & (confirmed | no_pfam_signature).
Rows: production = data/loci/<ds>/<ds>.loci_final.tsv (identical to the rebased _next validation of the evalue-anchor loci, see classes_production_equivalence); bits rows = rebased _next validate_loci on the bits-anchor loci (>= 63 bits; standardised E; locus_domains.py on the bits loci). Loci matched by largest same-strand overlap.
