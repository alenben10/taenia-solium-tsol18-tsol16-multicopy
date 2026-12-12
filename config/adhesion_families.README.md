# `adhesion_families.tsv`: adhesion family definitions

There is one row per family. The file is tab-separated with no quoting; fields hold no tabs. It is read by
`workflow/02_library/` and checked against the InterPro API by `01_check_signatures.py`
(results in `manifests/library_signature_check.tsv`, InterPro 111.0 / Pfam 39.0 at the time of the build).

| column | meaning |
|---|---|
| `precedence` | rank used by the primary-family rule (lower wins; see `workflow/02_library/README.md`). Specific signatures come first and promiscuous modules and name-only families come last. |
| `family_id` | stable identifier |
| `family_label` | human-readable label; `[Prokaryotic]` marks the bacterial adhesin/invasin group, `[Legacy, not adhesion]` the retained non-adhesion families |
| `tier` | `core_adhesion` (extracellular cell–cell / cell–matrix adhesion and recognition modules, including the prokaryotic group), `ecm`, `junction_cytoplasmic` (intracellular adhesion-complex components), `legacy_not_adhesion` (kept only to relate the 2024 tables) |
| `b_route` | `yes` = the family's Pfams select library members (route B). `no` = Pfams/InterPro label members only. This is always `no` for `legacy_not_adhesion` (validated) and for families without a Pfam. |
| `pfam_accessions` | `;`-separated Pfam accessions: route-B selection (if `b_route=yes`) plus domain labelling |
| `interpro_accessions` | `;`-separated InterPro accessions, used **only for labelling** (`families_domain`). Each Pfam's integrated InterPro entry must be listed (checked). The broad superfamilies IPR013783 (Ig-like fold) and IPR036116 (FnIII superfamily) are deliberately excluded. |
| `name_query` | UniProt `protein_name:` query (route A; correctly spelled, singular; UniProt tokenises hyphens). Empty for families added in this redesign, because route A is the continuity set with 2024. |
| `legacy_keyword` | the 2024 keyword(s) this family takes over (`;`-separated). All 25 keywords are mapped in `workflow/02_library/legacy_keywords_2024.tsv`. |
| `legacy_regex` | corrected, case-insensitive regex applied to the UniProt protein name, giving `families_name`. It tolerates hyphens and plurals. |
| `rationale` | why the family is included, and its caveats (promiscuity, non-adhesive members) |
| `key_reference` | a representative review or primary reference for the family |

## Mapping of the 25 keywords from 2024

| 2024 keyword | new family | status |
|---|---|---|
| Lectin | `lectin_ctype`, `galectin`, `lectin_other` | split (domain families for C-type lectins and galectins; heterogeneous name-only remainder) |
| Fibronectin | `fn3` (and new `fibronectin_matrix` for fibronectin itself) | kept |
| Adhesin | `prok_adhesin` | kept (prokaryotic group) |
| Bacteria adhesin | `prok_adhesin` | retired (not a UniProt name; duplicate of Adhesin) |
| Cadherin | `cadherin` | kept |
| Protocadherin | `protocadherin` | kept |
| Collagen | `collagen` | kept |
| Triple Helix Repeat | `collagen` | merged (same PF01391 repeat) |
| Adhesion | `cam_named` | narrowed to "adhesion molecule" / "cell adhesion" (the 2024 catch-all also matched focal adhesion kinase etc.) |
| Cell-cell adhesion | `cam_named` | merged |
| Immunoglobulin | `igsf` | kept (promiscuous) |
| Integrin | `integrin` | kept |
| Intercellular adhesion molecule | `icam` | kept |
| Laminin | `laminin` | kept |
| Claudin | `claudin` | kept |
| Selectin | `selectin` | kept |
| Adhesion GPCr | `adhesion_gpcr` | fixed ("Adhesion G protein-coupled receptor") |
| GAIN domain | `adhesion_gpcr` | merged (GAIN/GPS = defining aGPCR domain) |
| Invasin | `prok_invasin_intimin` | kept (+ intimin; prokaryotic group) |
| Aggrecan | `aggrecan_link` | kept; domain family broadened to Link-module proteins |
| Catenin | `catenin` | kept (junction_cytoplasmic) |
| Alpha catulin | `alpha_catulin` | fixed ("Alpha-catulin") |
| Plekstrin Homology Domain | `ph_domain` | retained_not_adhesion (spelling fixed) |
| Vimentin | `vimentin` | retained_not_adhesion |
| Dystrophin | `dystrophin` | retained_not_adhesion |

## Families added in this redesign

These are not in the 2024 list. The rationale for each is in the TSV:

* `taeniid_onco_antigen`: the validated taeniid FnIII-like vaccine antigens, defined by the control list.
* `fibronectin_matrix`: fibronectin itself (type I module).
* `galectin` and `lectin_ctype`: split out of "Lectin".
* `vinculin_talin`
* `tsp1`
* `cub`
* `ldla`: the weakest case for adhesion; it was included because the design brief asked for it.
* `vwa`
* `egf`
* `cam_named`: replaces "Adhesion".

The added families were kept conservative. The following candidates were considered and **not** added because they are
promiscuous or not adhesion-specific: laminin G (LG), FG-GAP, armadillo repeats, discoidin (F5/8 C), Sushi/CCP,
leucine-rich repeats, the TPS (two-partner secretion) domain, and Laminin_II (PF06009, which Pfam has deleted).

## Amendment 2026-12-11: integrin-alpha Ig-like domains 2/3 (PF20805, PF20806)

`integrin` now also lists **PF20805** (Integrin_A_Ig_2, *Integrin alpha Ig-like domain 2*) and **PF20806**
(Integrin_A_Ig_3, *Integrin alpha Ig-like domain 3*), with their integrated InterPro entries **IPR048285** and
**IPR048286**. Accessions and names were checked in the local Pfam 39.0 file (`data/pfam/Pfam-A.hmm.dat.gz`:
PF20805.4, PF20806.4; GA 24 / 23.6 bits) and in the InterPro API (`/api/entry/pfam/PF20805` -> IPR048285,
`/api/entry/pfam/PF20806` -> IPR048286). This merges `workflow/08_adhesome/family_definition_supplement.tsv`
into the config (made by `workflow/11_integration`; the original row is kept in
`results/integrated/work/adhesion_families.tsv.before_integrin_merge`).

Why: the config described integrin-alpha subunits only by Integrin_A_Ig_1 (PF08441) and the cytoplasmic GFFKR motif
(PF00357). Flatworm integrin-alpha chains carry Ig-like domains 2/3 but usually not PF08441, so without the two Pfams
every flatworm appeared to have a single (beta) integrin. Module 08 already applied the supplement, so the adhesome
results (T. solium: 5 integrins = 4 alpha + 1 beta) do not change.

**The reference library (workflow/02_library) was NOT rebuilt.** Integrin-alpha proteins entered it by the name route
(`protein_name:integrin`) and through the other integrin Pfams. Quantified from `data/library/library_metadata.tsv.gz`
and the UniProt REST API (release 2026_04, `X-Total-Results`):

| | entries |
|---|---|
| UniProtKB 2026_04 entries carrying PF20805 or PF20806 | 20,460 |
| ... of which in the main library | 19,848 (97.0 %) |
| ... in the T. solium self set (all labelled integrin) | 4 |
| ... missing from the library | 608 (3.0 %) |
| library entries with PF20805/PF20806 labelled `integrin` (domain or name label) | 19,833 / 19,848 (99.9 %) |
| ... with primary family `integrin` | 19,828 |
| ... selected by route A only (name) / B only (other integrin Pfams) / both | 1,226 / 4,108 / 14,514 |
| Platyhelminthes entries with PF20805/PF20806: UniProtKB / library + self set | 155 / 131 (24 missing) |

**Is a rebuild warranted? No, not for the current search.** 97 % of all PF20805/PF20806 proteins, and 131 of 155
flatworm ones (including the 4 T. solium integrin-alpha entries), are already in the library and correctly labelled
`integrin`, so integrin-alpha loci will be found and labelled; the missing 3 % are sequences that carry neither an integrin name
nor any other integrin Pfam (their taxonomic make-up was not examined). Re-running `workflow/02_library`
with this config WOULD now change the library (route B would add the ~608 entries), so any rebuild must be
versioned as a new library. Revisit only if the genome-wide loci show integrin-alpha loci assigned to another
family or missing in flatworm-specific regions.
