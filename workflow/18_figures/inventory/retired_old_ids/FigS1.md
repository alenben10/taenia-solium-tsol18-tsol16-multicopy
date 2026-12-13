# Fig S1 — Embedding of FnIII-like units; join levels between named types

Status: **READY NOW** (module-10 tables, membership-independent; key_numbers only for the 55-81 range, which is pre-freeze).

## Panel A — t-SNE (ready-data)
(a) OAF and oncA-like units lie apart from generic FnIII units (illustration only).
(b) `unit_embedding` (6,068 units): x, y = t-SNE coordinates (arbitrary units); colour = named_type mapped to the canonical type levels
(OAF named types / 'OAF, unnamed' / oncA-like / generic FnIII); ring = named prototype units of the OAF types (named_prototype is also set for generic prototypes such as 'human_TTN_d68': ring only rows whose named_type is an OAF type; 16 OAF prototypes); M. corti candidates:
the 6 units with frozen_unit_class == 'unassigned' in `mcorti_candidates` (MCU_013283/39-130, MCU_000941/169-256, MCU_014664/8-98,
MCU_005639/75-167, MCU_013220/110-201, MCU_005641/33-103 = `structure_candidates` set 'candidate_primary'); the other 3 unit rows of the
same genes are generic/oncA-like context units (not marked).
```
                           unit_id  tag   source named_prototype  named_type        x        y
hsap|HGNC:12403|Q8WZ42/23169-23262 hsap proteome   human_TTN_d68 generic_TTN -50.0063 -35.6980
hsap|HGNC:12403|Q8WZ42/24059-24149 hsap proteome   human_TTN_d75 generic_TTN -41.8398 -14.1546
hsap|HGNC:12403|Q8WZ42/25333-25423 hsap proteome   human_TTN_d84 generic_TTN -49.9066 -35.9898
```
(c) Old: `workflow/10_antigen_family/27_fig_unit_clustering.py` main() lines 35-60 (panel A). Do NOT carry: overlapping prototype labels,
'OAF types' wording, colours. (d) No numbers printed. (e) Caption: embedding is an illustration; the rule uses bit scores.

## Panel B — join-level matrix (ready-data)
(b) `type_join_levels`: matrix type_a x type_b of bottleneck_bits (printed); order 18K, 16K, 45W d1, 45W d2, Tso31 d1, Tso31 d2, EG95, oncB,
oncA-like, generic FnIII (data codes 45W_d1 ..., 'oncA', 'generic').
```
type_a   type_b  bottleneck_bits
   18K      16K             55.0
   18K   45W_d1             56.8
   18K   45W_d2             56.8
   18K Tso31_d1             56.8
```
(c) Old: same script lines 60-72. (d) Values from the data; range key `unit_discreteness_named_types_join_bits` = '55.0-81.0'.
(e) Matrix is symmetric in the data (both orders present). No orthology implied.
