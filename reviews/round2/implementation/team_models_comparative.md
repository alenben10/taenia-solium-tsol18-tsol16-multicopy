# Round 2 implementation: WP2-C (gene models, nomenclature) and WP2-F (comparative items)

Team lead report, 2026-12-12. Six coding agents did the work; their part reports are in
`reviews/round2/implementation/team_models_comparative_parts/` (A gene models, B nomenclature and literature,
C comparative items, D conservation, E mixed architecture). Nothing was committed. The production search
(PID 1132378) was running throughout and was not touched; no GPU was used; all compute ran at one thread per agent.

## 1. Numbers first

**Gene models (95 units = 60 WBPS19 family genes + 35 gene-less family loci).**

| class (six-class vocabulary) | round 1, mapped | round 2 |
|---|---|---|
| RNA_supported_complete | 17 | 14 |
| RNA_supported_partial | 13 | 8 |
| homology_only | 39 | 34 |
| contradicted | 10 | 8 |
| fragment_of_gene_split_across_contigs | 0 | 16 |
| single_exon_not_assessable | 16 | 15 |

- Fragment flags: 6 proven by transcript, 10 probable, 12 possible (contig edge only), 67 none.
- Protein status: 43 complete protein, 12 fragment (no protein prediction), 40 unresolved (not presented as predictions).
- **42 annotated gene models carry OAF units** (frozen membership, unchanged). Of these 4 are transcript-proven
  fragments, 1 is a probable fragment and 2 are possible. They represent **41-42 distinct genes**.
  - 41: the one merge that survives every test, TsM_000085200 + TsM_000120000.
  - 42: L084 is collapsed at about two copies and is joined by transcripts to two different upstream exons, so it
    may stand for two genes, only one of which has an annotated 5' model.
  - Collapsed loci add copies beyond the models; that dosage is WP2-B's (S1-18) and is not joined here.
- Two automatic models withdrawn (the L084 hybrid; the read-corrected TsM_000501100). Three completed or joined
  models are complete proteins.
- Evidence collected: 259 T. solium GenBank records parsed, 51 family-relevant (35 mRNA), aligned to all four
  assemblies; 247 ESTs examined; read pairs, soft clips and junction-spanning reads in 35 RNA-seq libraries.
- 32 membership change requests; none applied by this team.

**Mixed-architecture models (S1-14):** 24 models (21 loci): 5 verified as single transcripts (4 T. multiceps,
1 E. multilocularis), 0 contradicted, 4 partly supported (2 T. solium loci), 3 untested for lack of expression,
12 untested for lack of transcript data (T. saginata, T. asiatica).

**Nomenclature and literature:** 48 names in the synonym table; 108 accession marks (72 verified in local files,
19 verified online today, 17 not verified); 22 literature facts, none quoted unchecked from a referee; 8 members
with published experimental results.

**Conservation (S2-19):** 77 T. solium OAF rows (42 gene models + 35 loci) compared. Clear orthologue or clade-mate:
T. saginata 27, T. asiatica 30, T. multiceps 35; in all three 18. Median identity over the FnIII unit 80.3 / 81.0 /
78.3 %. TSOL18 unit identity to its counterpart 60.8 / 62.9 / 58.8 %; TSOL16A 80.4 / 80.4 / 82.5 %.

## 2. Status per triage id

| id | status | what was done | evidence |
|---|---|---|---|
| S2-03 | done | Every unit re-graded with split ESTs, published cDNAs on four assemblies, read pairs, soft clips, junction-spanning reads and an assembly-colinearity test. L084 re-modelled; unsupported hybrid withdrawn. | `results/integrated/gene_models/r2_model_evidence_classes.tsv`, `r2_cross_contig_evidence.tsv`, `r2_cdna_records.tsv`, `r2_joined_models.*`, `r2_withdrawn_models.tsv`, `R2_GENE_MODELS_REPORT.md` |
| S2-04 | done, one part with another team | Complement stated as annotated models with fragment flags and a gene range with row-by-row reasoning. Read-based dosage beside it is WP2-B's and is only pointed to. | `r2_gene_complement_statement.tsv`, `r2_gene_groups.tsv`, `r2_key_numbers.tsv` |
| S1-14 | done for species with transcript data | Bridge introns of all 24 models recounted from BAMs; classes by a rule written first (one addition after seeing the data, see section 5). | `r2_mixed_architecture_evidence.tsv`, `_introns.tsv`, `_summary.tsv` |
| S2-09 | done | Synonym table completed from a curated, tracked input; family names fixed as ruled. | `config/nomenclature_synonyms_curated.tsv`, `results/integrated/gene_models/nomenclature_synonyms.tsv` |
| S2-10 (facts) | done | Localisation and adhesion statements checked against the sources; wording rules W2 and W18 rewritten. | `config/literature_facts.tsv`, `nomenclature_wording_rules.tsv` |
| S2-18 | done | Member table gains published immunisation and localisation/stage columns with citations, and the anchor wording. | `config/published_experimental_results.tsv`, `family_member_table.tsv` |
| R2-44 | done as ruled | No sequon column. Rule W19 records it; the N73/H69 item belongs to S1-13. | `nomenclature_wording_rules.tsv` |
| S1-15 | done | Seven-row table with all references; sentence corrected and restricted further than the triage wording. | `results/orthology/r2_large_family_share_oaf_table.tsv`, `r2_large_family_share_statement_check.tsv` |
| S3-10 | done (cheap form) | Zero-gene statement defined and recomputed; class counts kept only as a sensitivity table; no new search. | `results/orthology/r2_host_similarity_definition.tsv`, `r2_host_similarity_sensitivity.tsv` |
| S3-11 | done (cheap form) | Cross-species statement moved to the topology-independent layer; strict range labelled supplementary with the caveat in the table. No TMbed runs. | `results/adhesome/r2_cross_species_layers.tsv`, `_summary.tsv` |
| S3-17 | done | "One comparison defined in response to review"; p columns removed; 21-test table moved. | `results/orthology/adhesion_enrichment_review_comparison.tsv`, `results/orthology/superseded/` |
| S3-18 | done; script patched, not re-run | p column removed from table and script; term defined once; E. granulosus wording corrected. | `results/xspecies_expression/family_vs_baseline.tsv`, `definitions.tsv`, `SUMMARY.md` |
| S1-23 | done in reduced form | Contamination evidence table from existing and small new alignments; duplicated-gene test uninformative; no read depth. | `results/conservation/dcaninum_contamination/` |
| S2-19 | done | Conservation table across T. saginata, T. asiatica, T. multiceps, with T. hydatigena at presence level. | `results/conservation/named_antigens_conservation.tsv`, `conservation_table*.tsv`, `SUMMARY.md` |

## 3. Gene models: what happened

**L084 (TsM_000120000).** The round-1 hybrid `revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084` is withdrawn.
Its defining intron 2538-4194 has no spliced read in 35 libraries, no EST and no cDNA.
- GU338867.1 (Tsol15): nt 8-63 = contig_01079:25066-25121 at 100 %, followed by a GT donor; nt 64-688 =
  contig_02710:2223-2537 and 1695-2004 at 99.84 %. EST GT892870.1 shows the same join.
- EST GT892185.1: contig_08084:386-692 and contig_02710:2276-2537, both at 100 %.
- The same split is present in all four assemblies (contig_02710 = MIEF01005995.1, contig_01079 = MIEF01000975.1,
  contig_08084 = MIEF01008269.1), so no assembly confirms or refutes the join.
- RNA-seq does not decide it: 0 junction-spanning fragments of 0 that could show the contig_01079 join, 0 of 59 for
  the contig_08084 join. Egg reads at the locus are 3'-biased.
- The annotated CDS of GU338867.1 (54..473, 139 aa) starts at an ATG that lies inside the upstream FnIII exon of
  TsM_000085200 (contig_01079:25112), in that exon's frame. The record's "complete cds" is therefore the ORF of a
  5'-truncated transcript of a two-FnIII gene.
- TsM_000120000 is now a 135-aa 3' fragment (FnIII exon + tail exon) with no signal-peptide or GPI call.
  The joined model with TsM_000085200 is 326 aa with an unresolved 5' end (440 aa with the alternative upstream
  exon); neither is a protein prediction.
- Not decided: one gene or two; the N-terminus and any signal peptide.

**L060 (TsM_000334200).** Kept, not called "restored". Its signal-peptide intron 5228-7035 rests on one EST
(GT892284.1, caveat library, 100 % over three exons, on one contig in the other three assemblies) and no RNA-seq read;
intron 7351-7569 has 280 unique spliced fragments and 3 ESTs.

**The seven round-1 models kept although contradicted by RNA with no supporting read.** Six are unchanged:
contradicted, coordinates only, not protein predictions (TsM_000303600, TsM_000385700, TsM_000912200, TsM_001003000,
TsM_001033500, TsM_001066600). TsM_000551300 becomes a probable fragment: its 3' end is open 88 bp from a contig
start and the Mexican GenBank assembly continues 788 bp beyond.

**Other split genes.**
- TSO45-1 = locus L119 + TsM_000501100. Gene record AF267123.1 is colinear across two contig ends
  (contig_04413:1-1103 at 99.64 %, contig_00392:74692-75157 at 100 %) with a 166-nt assembly gap. The A-form protein
  cannot be built from WBPS. The read-corrected TsM_000501100 model is withdrawn (its start is an internal ATG).
- TSO45-4 = TsM_001089500. AF267124.1 runs off the contig_00794 start after nt 1301 and is complete on
  MIEF01007009.1 at 99.94 %. A completed 252-aa model from that contig matches the published CDS except one residue.
- TsM_000819700: truncated at its contig end; complete on MIEF01008406.1 (156 aa).
- TsM_001033600: probable; continuation unassembled in WBPS; completion follows paralogue-level ESTs and stays unresolved.

**Corrections I sent back.** The first pass accepted two joins that my checks contradicted:
- TsM_000819700 + TsM_000308000 were called one gene from 15 split ESTs. The ESTs sit on one contig with a 216-bp
  intron in the Mexican GenBank assembly; contig_02230 is a 94 % paralogue with an identical tail exon.
  TsM_000308000 keeps its round-1 status.
- TsM_000833000, TsM_001033600 and L064 were grouped from read pairs. In the Mexican GenBank assembly the first two
  lie about 12.5 kb apart in one array. Read pairs and soft clips no longer merge units or override a class.
- The cDNA table listed GU338867.1 and AF267124.1 as single-contig; both are corrected.

**Member table.** 17 columns added; 16 units changed in existing columns; 79 rows byte-identical in old columns.
`WPE_REPORT.md` carries a banner for the superseded units.

## 4. Membership change requests

`results/integrated/gene_models/membership_change_requests.tsv`, 32 rows, none applied here:
- a fragment-flag column for 5 genes in `proteome_family_members.tsv` and 7 in `family_union_genes.tsv`;
- architecture fields of TsM_000085200 (n_OAF_units 1 -> 2) and TsM_000120000 (canonical_small_antigen True -> False,
  unit order OAF -> OAF-gen-OAF), as a gene-level flag because the N-terminus is unresolved;
- removal of the signal-peptide/GPI values of TsM_000120000 from the egg-specific secreted set and four integrated tables.

For the second freeze: `r2_fragment_flags_for_freeze.tsv` (60 genes) is the `--annotation` input of
`workflow/lib/freeze_membership.py`. A dry run into a scratch directory with `--require-same-sets` passed
(42 / 18 / 3 / 57; `config/frozen/` untouched). `r2_downstream_consumers.tsv` lists 35 lines in 8 files of other
teams that still carry the old statements.

## 5. Mixed-architecture models (S1-14)

| species | models | verified | partly | untested |
|---|---|---|---|---|
| T. solium (3 loci, two annotations) | 6 | 0 | 4 | 2 (no expression) |
| T. saginata | 6 | 0 | 0 | 6 (no transcript data on disk) |
| T. asiatica | 6 | 0 | 0 | 6 (no transcript data on disk) |
| T. multiceps | 5 | 4 | 0 | 1 (no expression) |
| E. multilocularis | 1 | 1 | 0 | 0 |

- Deciding counts (unique spliced fragments, 8-base anchors): Tm4G010478 LG4:17801358-17801536, 1037 in SRR5032914;
  Tm4G010480 LG4:17822197-17822852, 26; EmuJ_000411000 scaffold_07:6755594-6756162, 18 in DRR030365.
  My recount without the anchor rule gave 1096, 30 and 23 fragments.
- Tm4G010476 is verified only under a rule added after the bundle tables were first inspected: reads route around
  the annotated bridge intron through an unannotated in-frame exon. Without it the result is 4 verified in 2 species.
- The T. multiceps result rests mainly on one oncosphere library. EmuJ_000411000's OAF units score 70 and 47.7 bits.
- UniProt A0ACN2YQD6 is an unreviewed predicted entry (existence level 4), the translation of TSMEX_010089 =
  TsM_000495600; it carries no transcript or protein evidence.
- Wording the data allow: "linked by architecture" for T. multiceps and E. multilocularis; for T. solium,
  T. saginata and T. asiatica "gene models that combine both unit types (unverified; adjacent genes in arrays may be
  fused by annotation)".

## 6. Nomenclature and literature

Synonym table: `results/integrated/gene_models/nomenclature_synonyms.tsv`, generated by `e07_nomenclature.py` from
local sequence files plus the curated input `config/nomenclature_synonyms_curated.tsv`. Literature facts:
`config/literature_facts.tsv` (copied to `nomenclature_literature_facts.tsv`). Wording rules W1-W19:
`nomenclature_wording_rules.tsv`.

| fact | as established | verification |
|---|---|---|
| Localisation, Jabbar et al. 2010 | Penetration-gland cells in non-activated oncospheres (TSOL18/TSOL16 mainly type 2, TSOL45 mainly type 1); parenchyma after escape; no surface staining. | abstract only |
| Localisation, Martinez-Ocana et al. 2011 | TSOL18 and TSOL45-1A on the surface of activated oncospheres; adults and cysticerci negative. Purified IgG on fixed, permeabilised, pronase-treated preparations. | full text |
| Adhesion | Reported by one laboratory: Gonzalez et al. 2007 (45W type, T. saginata) and Parkhouse et al. 2008 (TSOL18). Bonay et al. 2002 has no abstract and is not used for the claim. | abstracts |
| Two tsol16 genes | Gauci & Lightowlers 2003; TSOL16A chosen for the construct because its residues match To16 (Gauci et al. 2012). | abstract; full text |
| Residue 69 of TSOL18 | AF017788.1 and O96346 carry Y69; KY270461.2, AM774400.1 and HQ318713.1 carry H69 (I confirmed this from the local translations). Which residue the vaccine construct carries is **not established - for the owner**. | records read |
| Flisser et al. 2004 | TSOL18 100 / 99.5 / 100 % in three trials. TSOL45-1A 97.1 % in trial 2 but not significant in trial 1 (47 % lower, no antibody response). | full text |
| Gauci et al. 2012 | TSOL16 99.8 % (P = 0.008); TSOL45-1A 97.9 % (P = 0.087); TSOL45-1B 18.8 %. | full text |
| Mayta et al. 2007 | Tso31: 2 of 8 pigs free of viable cysts, one with degenerated cysts; 4 control pigs; P = 0.0894. | full text |

Where the sources differ from the referee report or round 1: "TSOL18 and TSOL45-1A protective" is too flat for
Flisser 2004; Mayta's controls are 4 pigs, not 8; round-1 rule W2 said "secreted" without support. I checked the
bibliographic records of 14 of the cited papers in PubMed myself. Not resolved: Jabbar's time points (no open
access), an accession for ToW3S, EM95's primary publication.

## 7. Corrected sentences for the WP2-F items

- **S1-15.** "The lower OAF count of T. solium follows its genome-wide deficit in large families (1.6 times its
  expected share against size-matched Taeniidae-level orthogroups); in Echinococcus and Hydatigera the family is
  larger than size-matched Taeniidae-level orthogroups predict (1.9-6.1 times), but not against root-level
  orthogroups (E. multilocularis 0.71 times). All values are from assembled gene models."
  The triage wording did not carry the last clause; the Echinococcus/Hydatigera part fails under the root-level reference.
- **S3-10.** "No adhesion-domain gene has high identity to a host protein over its full length (0 of 356; identity
  >= 60 % and coverage >= 70 % of query and subject, human or pig)." The highest best-hit identity is 57.6 %.
  Class counts (196 / 111 / 49 at E <= 1e-5; 204 / 102 / 50 under the database-size-independent rule) are a
  supplementary sensitivity table only.
- **S3-11.** "Permissive adhesion-domain genes per 10,000 gene models: Taeniidae 222-358 (T. solium 283, rank 5 of 7);
  other flatworms 220-290; log2 ratio 0.14." The 0.14 uses the raw M. lignano gene set; it is 0.07 with M. lignano as
  95 % clusters and 0.17 without it. Strict cross-species values (log2 0.11) are supplementary, with the caveat
  "topology by a hydrophobicity fallback calibrated on T. solium". The strict T. solium count of 168 stands alone.
- **S3-17.** "One comparison defined in response to review: 2/223 against 120/7,438, odds ratio 0.55 (0.07-2.06) - no
  excess." The variant keeping the oncA-like genes (10/236, odds ratio 2.70) is a labelled descriptive row.
- **S3-18.** "Oncosphere-enriched: two-fold over every other stage; one library per stage; descriptive, not a tested
  difference." T. multiceps 39/64, E. multilocularis 12/14; E. granulosus 17/19 "expressed in activated
  oncospheres". T. multiceps oncospheres are "hatched".
- **S1-23.** "The D. caninum row of the absence table is after removal of 659 contigs (2.5 Mb) of T. multiceps
  sequence. These contigs are 99.9 % identical to T. multiceps over their full length, whereas size-matched windows
  of the remaining contigs barely align (8 of 659); their GC content (43.7 %) matches T. multiceps (43.8 %), not the
  rest of the assembly (46.7 %); all 5 OAF and 4 oncA-like loci lie on them."

## 8. Conservation table (S2-19)

Identity over the FnIII unit, published T. solium protein against the best counterpart (n within 2 points in brackets).

| antigen | T. saginata | T. asiatica | T. multiceps | T. hydatigena (genome only) |
|---|---|---|---|---|
| TSOL18 | 60.8 (1) | 62.9 (2) | 58.8 (11) | 52.6 |
| TSOL16A | 80.4 (1) | 80.4 (1) | 82.5 (4) | 59.8 |
| TSOL45-1A d1 / d2 | 61.9 / 78.3 (4) | 66.2 / 79.4 (1) | 62.9 / 80.4 (1) | 37.8 / 38.1 |
| TSO45-4 | 72.9 | 72.9 | 73.5 | 37.4 |
| Tso31 | 78.9 | 85.6 | 82.0 | 52.6 |
| Tsol15 (no clear counterpart; not reciprocal best) | 81.2 | 81.2 | 82.3 | 59.1 |

- The genome counterpart is the published antigen for TSA-18 (100 %), TASI18 (99.2 %) and TSA16 (99.2 %); Tm18 matches
  a gene-less locus at 100 %. No T. saginata model is TSA-9 (best 84.9 %).
- Counterpart completeness (incomplete / complete / gene-less locus): 22 / 21 / 34, 24 / 22 / 31, 26 / 28 / 23.
- The clear-counterpart counts are lower bounds: about a third of counterparts are gene-less loci, which are not in
  the tree and can pass only by named type.
- My independent alignment of the published sequences gave 61.5 % for TSOL18 against TSA-18 (table 61.1 %, different
  end-gap handling) and 81.2 % for TSOL16A against TSA16 (table 81.2 %).

## 9. Left as stated limitations

- L084: one gene or two, and its N-terminus, are not decided by any public transcript or assembly.
- Fragment flags marked probable from the two Peruvian assemblies alone (L007, L118, L134, L065) may reflect an
  allele or a close paralogue of another isolate.
- Gene-less loci without a row (37) are not graded.
- T. saginata and T. asiatica mixed models are untested. Public RNA-seq exists (SRR2895139, SRR1563157; SRR2895068)
  and was not downloaded.
- D. caninum: no read depth; the duplicated single-copy-gene test is uninformative (0 complete genes on the contigs).
- Jabbar et al. 2010 and several other papers were read at abstract level only; the vaccine-construct residue is open.

## 10. Not verified, substituted, or pending with others

- After my last edits (membership-loader patch, the freeze-annotation step, one wording rule) I ran one clean scratch
  run and one production run of the gene-model chain: 40 tests pass, 1 skipped (needs pysam), and outputs are identical
  apart from the provenance file that records the cache path. The two-clean-runs identity check was done by the agent
  before those edits, not repeated after.
- `workflow/13_xspecies_expression/08_stage_analysis.py` is patched and compiles but was not re-run; the two tables
  had already been brought to the patched state by a helper script.
- The evidence-collection scripts r2a_01-04 were not re-run after the fix-back; their bundle files are unchanged.
- I did not independently recompute the D. caninum numbers or the 0-of-356 host statement; I read the tables.
- The conservation rules include three choices made by the agent (coverage rule, two-unit pairing rule, ties count as
  reciprocal); they are in `conservation_definitions.tsv` and need sign-off.
- Figures were not regenerated (adhesome Fig. 1 strict heat map, Fig. S9 host axis).
- `results/adhesome/SUMMARY.md` keeps the old headline cell inside an HTML comment so that three lint claims still
  anchor; integration must re-anchor and delete it.
- Module 09 step 26 reads a module-11 output (`tsol_adhesome_master.tsv`); the dependency must be declared in the
  two-pass order.
- The summary lint over all modules has 4 missing anchors, all in `results/antigen_family/SUMMARY.md` (another team).
- Requests to the integration team: 67 rows in `team_models_comparative_parts/requests_to_integration.tsv`.

## 11. Files changed

**Gene models (`workflow/11_integration/gene_models/`).** New: `r2lib.py`, `r2a_01..06_*.py`, `run_r2_evidence.sh`,
`e10..e16_*.py`, `inputs_round2/` (bundle with MANIFEST), `tests/test_r2_gene_models.py`,
`tests/test_r2_mixed_architecture.py`. Changed: `gmlib.py`, `e01`, `e04`, `e05`, `e07`, `e08_member_table.py`,
`e08_dictionary.py`, `e09_report.py`, `run_all.sh`, `README.md`, `tests/test_gene_models.py`.
Order in `run_all.sh`: e01-e06, e10-e16, e07, e08, e09, tests.

**Outputs (`results/integrated/gene_models/`).** New: all `r2_*` files, `R2_GENE_MODELS_REPORT.md`,
`membership_change_requests.tsv`, `nomenclature_literature_facts.tsv`. Changed: `family_member_table.tsv` and its
dictionary, `family_member_summary.tsv`, `old_tier1_fate.tsv`, `WPE_REPORT.md`, `definitions.tsv`, `nomenclature_*.tsv`.

**Config.** New: `nomenclature_synonyms_curated.tsv` (+ README), `literature_facts.tsv`, `published_experimental_results.tsv`.

**Module 09.** New: `25_r2_large_family_share_statement.py`, `26_r2_host_similarity_sensitivity.py`. Changed:
`13_enrichment_prespecified.py`, `10_family_and_antigen.py`, `run_all.sh`, `run_round1_screens.sh`, `README.md`,
`tests/test_enrichment_prespecified.py`. Results: four `r2_*` tables, `adhesion_enrichment_review_comparison*`,
`adhesion_enrichment_prespecified*` (no p columns), `SUMMARY.md`; `adhesion_enrichment_tests.tsv` moved to
`superseded/` with a symlink at the old path.

**Module 08.** New: `58_r2_cross_species_layers.py`. Changed: `run_all.sh`, `README.md`. Results: two `r2_*` tables, `SUMMARY.md`.

**Module 13.** Changed: `08_stage_analysis.py` (patch, by me), `10_summary_tables.py`, `README.md`. Results:
`family_vs_baseline.tsv`, `definitions.tsv`, `SUMMARY.md`.

**Module 14.** Results only: one phrase in `SUMMARY.md` and `egg_results.fragment.md` (by me).

**Module 17 (new).** `workflow/17_conservation/` (`10_`, `20_`, `21_` scripts, tests, README) and
`results/conservation/` (contamination tables, conservation tables, `SUMMARY.md`, `r2_key_numbers.tsv`).

**Data.** `data/gene_models_r2/`, `data/conservation/`, `data/literature_r2/` (work files, under 0.5 GB together).

Pre-change copies of every edited results table and summary are in each module's `superseded/r2_*`.
Key numbers: `results/integrated/gene_models/r2_key_numbers.tsv` and `results/conservation/r2_key_numbers.tsv`.
