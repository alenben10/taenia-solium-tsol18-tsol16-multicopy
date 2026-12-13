# Fig S5 — Tree collapsed to stable bipartitions

Status: **READY NOW** (data ready; new drawing).
(a) Few stable groups; most stable bipartitions join units of two or more Taenia species; backbone unresolved.
(b) `tree_consensus` (Newick, IQ-TREE contree of the MAFFT gappyout run; internal labels 'SH/UFBoot'); `tree_tips` (518 tips: species, role,
named_types); `stable_bipartitions` (152 splits; tips ';'-joined; maximal; composition_class; genera; named_types_present; synteny_groups;
min_sh, min_ufb); `stable_bipartition_counts`; `reference_clade_checks` (clade '18K': recovered in 7 of 7 runs, min UFBoot 92 -> not stable).
```
split_id  n_tips                         genera              composition_class named_types_present  min_sh  min_ufb  maximal
    S001      35                         Taenia      within_Taenia_ge2_species                 45W    98.0     99.0     True
    S003      32                         Taenia      within_Taenia_ge2_species                none    95.5     99.0     True
    S004      26 Echinococcus;Hydatigera;Taenia Taenia+Echinococcus+Hydatigera                none    99.5     99.0     True
    S005      21 Echinococcus;Hydatigera;Taenia Taenia+Echinococcus+Hydatigera                none    97.4     96.0     True
```
Drawing recipe: collapse every internal node whose tip set (or its complement) is not a stable split to a polytomy; draw each maximal stable
split as a triangle with n_tips printed; colour by genus (Taenia / Hydatigera / Echinococcus; context units grey); mark tips whose named_types
include TSOL18, TSOL16, TSO45 forms, Tso31, EG95, EM95 (published tips: role).
(c) Replaces `workflow/10_antigen_family/fig_tree_r1.py` (518-tip drawing): nothing reusable but the tip-annotation join.
(d) Keys: `stable_splits_ge2_tips` 152, `stable_splits_maximal` 72 (r2_phylogeny_key_numbers), `phylogeny_18K_clade_min_ufboot` 92 /
`refclade_18K_min_ufb` 92; 932 splits ('splits_distinct_rederived' value is text '932 (table 932; ...)').
(e) No best-HMM colours, no clade called 'EG95-type'; tips labels column holds old annotations ('x2 [multi-domain]').
(g) `derive/figS5_collapsed_tree.py` (writes the collapsed Newick + node table) from=tree_consensus,stable_bipartitions,tree_tips.
