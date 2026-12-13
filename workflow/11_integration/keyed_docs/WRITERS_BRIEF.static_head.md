# Writers' brief - binding wording rules, nomenclature, claims, writing-stage items, open owner questions

Final integration, review round 2. Rendered by `workflow/11_integration/13_render_keyed_docs.py` from
`keyed_docs/WRITERS_BRIEF.src.md` (composed by `keyed_docs/build_writers_brief_src.py`); every number is a key of
`results/integrated/key_numbers.tsv` (freeze {{membership_freeze_id}}). The results themselves, with evidence files
and strength, are in `results/integrated/SYNTHESIS.md` - this brief says HOW they may be written. The manuscript is
written from scratch (the 2024 draft was never circulated; the paper is not a correction of it). Never type a number:
quote the key. A key with status `pending_phase_B`, `superseded_basis`, `supplement_only` or `not_reported` is not
quoted in the main text.

## 1. Binding wording rules (orchestrator rulings 1-14 and owner decisions; `reviews/round2/triage/orchestrator_rulings.md`)

1. **Family names (ruling 3, confirmed by the owner).** Two named groups: the "FnIII-like oncosphere-antigen family
   (OAF; 45W, EG95, 18K and 16K types; the TAF of Gonzalez et al. 2007)" and the "oncA-like FnIII group". Not one family.
2. **TSOL18 copy number (ruling 10).** Always the full sentence, both halves together, no single integer anywhere:
   "{{r2read_headline_tsol18_copy_number}}". The two halves are different METHODS as well as different library sets
   (first half: joint likelihood of read depth and the Y69 read fraction; second half: mapping-free 25-mer joint
   estimate) - `reviews/round2/implementation/final_integration_parts/ruling10_estimate_check.md`. The depth-only joint
   estimate ({{r2read_jl__TSOL18_unit_body__depth_five_libraries__continuous_N}}) and the 25-mer joint estimate
   ({{r2read_jl__TSOL18_unit_body__k_mers_three_Illumina_libraries__continuous_N}}) are shown in the figure and table,
   labelled; GA IIx values only as that library beside its GC diagnostic; never a range ending at a GA IIx value.
3. **TSOL18 arrangement (ruling 10).** Units joined head to tail ("head-to-tail repeated unit", "tandemly repeated
   unit" are allowed); NOT one array with one flank; the model compatible with the junction counts is two inverted arms
   of head-to-tail units with a flank at each outer end; arm sizes and order unresolved ("compatible, not resolved").
   Never "a tandem array of five units"; never "tandem" for TSOL16.
4. **Cross-species copy number (ruling 11).** Included, with the T. multiceps positive control accepted as passed
   ({{r2read_positive_control_tmul}}): short-read 25-mer estimate {{r2read_headline_tmul_shortread_kmer_array_units}}
   against long-read depth {{r2read_headline_tmul_longread_depth_array_units}}; up to
   {{r2read_headline_tmul_max_consecutive_HT_units}} consecutive head-to-tail units on single molecules. The caveat is
   stated wherever the result is: the assembly's ten units in two arms are not supported by reads, and the evidence per
   species is: {{r2read_headline_xsp_libraries_per_species}} (the ruling's "two libraries each" holds for T. saginata
   and T. asiatica; see owner question 4). Never "one TSOL18-type gene" for another Taenia; no comparison of family
   size between species from assemblies.
5. **Variants (rulings 5 and 12).** H69Y and the TSOL16 A/B pair are paralogous sequence variants in the three
   T. solium genotypes where they are seen; Y69 was not seen in a second Peruvian genotype or in Zambian material.
   Never "in every isolate", "copies, not alleles", "not alleles". The T. saginata TSA18 forms are NOT copies within the
   sample examined ({{r2read_headline_tsa18_forms}}); that sequence surveys mistook copies for alleles stays a hypothesis.
   TSOL16B: "confirms the two tsol16 genes of Gauci & Lightowlers 2003", never "re-interpreted".
6. **Genome size (ruling 13).** {{r2read_headline_genome_size}} (GenomeScope2 {{r2read_headline_genome_size_genomescope2_Mb}} Mb);
   no single "true" size.
7. **Family boundary (ruling 6).** The rule is not re-tuned (floor 32 bits, margin 10); the boundary is a sensitivity
   band; six M. corti genes are "undecided by sequence and by predicted structure". Never "taeniid-specific",
   "restricted to", "absent from/outside"; "not detected in" with the recall statement and its interval.
8. **Gene complement.** "{{oaf_members__tsol_wbps}} annotated gene models carry OAF units", never "{{oaf_members__tsol_wbps}} genes";
   {{oaf_models_fragment_flag__proven_by_transcript}} transcript-proven and {{oaf_models_fragment_flag__probable}} probable
   fragments; {{oaf_distinct_genes_range}} distinct genes; a lower bound for copies. Evidence composition as counts
   (homology only {{oaf_models_evidence_class_r2__homology_only}}, RNA-supported complete
   {{oaf_models_evidence_class_r2__RNA_supported_complete}}, partial {{oaf_models_evidence_class_r2__RNA_supported_partial}},
   contradicted {{oaf_models_evidence_class_r2__contradicted}}, fragments
   {{oaf_models_evidence_class_r2__fragment_of_gene_split_across_contigs}}, single exon
   {{oaf_models_evidence_class_r2__single_exon_not_assessable}}) - never "most models rest on homology only".
   No "restored" models; no signal peptide / GPI call for TsM_000120000; "predicted" before every topology term.
   TsM_000085200 and TsM_000120000 are one gene (count genes, not models, in stage statements).
9. **Stage.** Egg evidence is counted on the selected gene models (rule: `workflow/06_expression/docs/r2_egg_splice_rule.md`):
   TSOL18 {{egg_tsol18_coding_introns_unique_rep1}} and {{egg_tsol18_coding_introns_unique_rep2}} unique spliced fragments
   on the coding introns of the curated model ({{egg_tsol18_coding_plus_utr_unique_rep1}} and
   {{egg_tsol18_coding_plus_utr_unique_rep2}} with its 3'-UTR intron); never the WBPS19-intron counts; never "only
   TSOL18 is expressed in eggs"; give both readings of the classes (all transcript introns / coding introns only);
   nothing about the adult worm; "hatched" for the T. multiceps oncosphere library; "expressed in activated
   oncospheres" for E. granulosus; "oncosphere-enriched" defined once (two-fold over every other stage; one library per
   stage; descriptive).
10. **Statistics.** No p, q or z value for comparisons of loci, families or species; no "pre-specified"; the lineage
    comparison is "one comparison defined in response to review" with its odds ratio and interval.
11. **Census.** "Adhesome" not in title or abstract; cross-species statements on the permissive, topology-independent
    layer; strict cross-species values supplementary; the only host statement is "no adhesion-domain gene has high
    identity to a host protein over its full length". Orthogroup classes of the family-agnostic screen are written as
    "orthogroups with members only in the taeniid gene sets examined", not "Taeniidae-restricted/-specific".
12. **Locus layer (rulings 1, 2, 14).** Supplementary resource and methods validation: one supplementary section, one
    table with a row per assembly, one sentence in the census paragraph; no per-family locus counts; no presence/absence
    between assemblies; the sentence on loci without a gene model only with the negative-control bound (keys of
    `results/loci_next`; pending keys are not quoted).
13. **Material.** "Genotype" and accession, not "isolate", for material of unknown origin; Mexico against Peru is never
    geography; "homozygous differences between the two sequenced genotypes", never "fixed", "diversity", "population".
14. **No selection analysis, no function words** (adhesins, surface location, candidates, targets, rankings), no
    antigenic consequence of H69Y, no statement on which copy the vaccine represents.

## 2. Claims to make
The headline, the six claims and the supplementary locus item, with supported wording, keys, evidence files and
strength: `results/integrated/SYNTHESIS.md` sections 1-2 (authoritative; rendered from keys). The table "what was
withdrawn or restated in round 2" there is binding for anything a writer remembers from round 1.

## 3. Claims NOT to make (verbatim from `reviews/round2/triage/triage_value.md` section 8; a list of forbidden statements)
