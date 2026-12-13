# Discussion Supplementary Notes and Background Details

This file preserves quantitative sentences and secondary detail removed from `04_discussion.md` during decluttering (verbatim, with their `{key:...}` and `[ref:...]` tags), followed by background details and references moved from `01_introduction.md`.

## Supplementary Discussion Notes (Verbatim Keyed Sentences Moved from `04_discussion.md`)

### Copy Number, Repeat Structure, and Genome Collapse

- In raw reads, *TSOL18* sits inside a 5,363-bp {key:r2read_tsol18_unit_length_bp} head-to-tail repeated unit conserved in *Taenia multiceps*.
- Our genome-size estimates—245–253 Mb from the 21-mer spectrum of the complete Peruvian run beside 190–236 Mb from read depth across five libraries and 122.4 Mb assembled {key:r2read_headline_genome_size}—approach earlier cytometric and clone-based estimates [ref:aguilardiaz2006_cvalue].
- Yet short-read drafts compress OAF loci disproportionately: sequence dosage across 88 {key:r2read_dosage__all_OAF_88__all_loci__n_loci} OAF loci reaches 2.8–3.7× {key:r2read_dosage__all_OAF_88__all_loci__five} their assembled span, exceeding other large orthogroups and non-family genes.
- In *T. multiceps*, short-read 25-mers agree with long-read depth and PacBio molecules carrying up to 6 {key:r2read_headline_tmul_max_consecutive_HT_units} consecutive head-to-tail units.
- First, reads do not support the second inverted arm of the assembly's 9.7 (two arms) {key:r2read_headline_tmul_assembled_array_units} array units {key:r2read_headline_tmul_second_arm}.
- Second, cross-species checks rest on limited runs (*T. saginata*, 2 short-read runs; *Taenia asiatica*, 2 short-read runs; *T. multiceps*, 1 short-read run and 3 PacBio runs of the assembled isolate) {key:r2read_headline_xsp_libraries_per_species}.

### Paralogous and Inter-Genotype Sequence Variation

- Crucially, reads of the sequenced *T. saginata* isolate carry only one published *TSA18* form [ref:gonzalez2011_var] (form-B fragment-site fraction 0.008; form-B 25-mers 0.0 [0.0–0.0] copies) {key:r2read_headline_tsa18_forms}.
- Consistent with self-fertilisation [ref:pajuelo2015_peru] [ref:pajuelo2017_self], single-copy heterozygosity is near zero and homozygous divergence between Mexican and Peruvian genotypes is low (4 {key:read_fixed_mex_vs_peru_sites} family differences, 0 {key:read_fixed_mex_vs_peru_sites_in_cds} coding—the number expected by chance, adding no power to prior surveys [ref:gauci2006_cons] [ref:gonzalez2011_var]).

### Family Distribution, Boundary, and Synteny

- OAF occurs in every taeniid gene set examined and was not detected in 12 {key:oaf_nontaeniid_genomes_searched} non-taeniid species.
- Non-detection of OAF in 12 {key:oaf_nontaeniid_genomes_searched} non-taeniid species—after removing contaminant *T. multiceps* contigs from *Dipylidium caninum*—also requires calibrated interpretation (Fig 5).
- At the family's evolutionary rate, predicted recall falls to 5% (95% bootstrap interval 1–16%) {key:unit_rule_predicted_recall_pct__hymenolepididae} at the Taeniidae–Hymenolepididae split (0.4–29% {key:r2_recall_TaeHym_iqr_rates_pct} across pair-rate quartiles).
- Synteny constrains this locally: 2 {key:synteny_groups_OAF_in_ge2_genera_positional} synteny groups (SG023 and SG129) share OAF loci between *Taenia* and *Echinococcus*, and bracketed *Hymenolepis microstoma* intervals carry no OAF or FnIII-like candidate, though dispersed homologues remain possible.
- Across the 28–32-bit {key:r2_boundary_band_bits} boundary band, sequence clustering—not biology—separates the oncA-like FnIII group from the OAF, because *Hydatigera taeniaeformis* oncA is itself an oncosphere antigen [ref:cougle1991_onc].
- Even so, ESMFold places oncA-like units no closer to OAF than to generic FnIII {key:struct_verdict_oncA}, while the 6 {key:struct_set_n__Mcorti_candidates} *Mesocestoides corti* units remain undecided by sequence and by predicted structure {key:struct_verdict_Mcorti_with_sequence}.

### Gene Models, Stage Transcription, and Genome-Wide Context

- Finally, spliced RNA-seq reads validate a curated 130-aa {key:wpe_tsol18_curated_length_aa} *TSOL18* gene model and reveal egg splicing across several OAF genes alongside cysticercus transcription of others (Fig 6; Fig 7).
- The 42 {key:oaf_members__tsol_wbps} annotated OAF gene models represent 41–42 {key:oaf_distinct_genes_range} distinct genes—a lower bound on copies—and include split-gene fragments across contigs.
- Only L060 (TsM_000334200) documents a single-domain transcript with a predicted signal-peptide exon.
- Spliced reads further validate the curated 130-aa {key:wpe_tsol18_curated_length_aa} *TSOL18* model over the wrong WBPS19 and fused GenBank annotations.
- The gDNA-dominated stool-egg libraries [ref:rnaseq_sadlowski2021] cannot exclude expression below 53–110 TPM {key:egg_detection_power_tpm_poisson__tso31_lengths} or test single-exon genes.
- Even so, spliced reads confirm *TSOL18* egg transcription [ref:gauci2006_stage] among 5/41 {key:oaf_egg_rna_evidence__spliced_replicated_strong} strong-class distinct OAF genes (4/41 {key:oaf_egg_rna_evidence_coding_only__spliced_replicated_strong} coding-only) and place *TSOL16A* in the replicated class mainly via its 3'-UTR intron.
- Outside eggs, spliced cysticercus transcription of 14 {key:wpe_members_cyst_spliced_no_egg__oaf_genes} OAF genes and 5 {key:wpe_members_cyst_spliced_no_egg__oaf_loci_without_gene_model} gene-less loci extends the non-oncosphere precedent of *T. ovis* *ToW3S* [ref:waterkeyn1997_to45w], while the discrepancy between cysticercus RNA-seq and EST library SAMN00168559 [ref:lundstrom2010_est] stays unresolved.
- The permissive adhesion-domain repertoire is not expanded in Taeniidae (log2 ratio 0.14 {key:xspecies_layer__permissive__log2_taeniidae_vs_otherflat__mlig_raw}).
- C-type lectin genes are few in cestodes and trematodes (2–9 {key:ctype_lectin_pfamonly_range__trematodes_cestodes}) relative to a monogenean, a planarian, and lophotrochozoans, although parasite lectin counts are a weak proxy for lectin-mediated host interactions.
- No *T. solium* adhesion-domain gene shares high full-length identity with a host protein (0 {key:host_high_identity_full_length_n} of 356 {key:host_high_identity_full_length_genes_tested}), while noting that FnIII domains occur in host proteins.
- Second, annotation and evolutionary analyses face intrinsic limits: 11 {key:oaf_models_evidence_class_r2__homology_only} OAF models rest on homology only, L084 boundaries stay undecided, topology calls are purely computational (DeepSig, TMbed, PredGPI), and collapsed consensuses prevent selection analysis.

## Background Details (Moved from `01_introduction.md`)

- Protective antibodies against TSOL18 act mainly against conformational epitopes [ref:assana2010_epitopes]. Related antigens gave mixed experimental protection: TSOL45-1A protected in one early trial but not significantly in two others [ref:flisser2004_tsol18] [ref:gauci2012_tsol16], and neither TSOL45-1B nor Tso31 protected significantly [ref:gauci2012_tsol16] [ref:mayta2007_tso31].
- The *Tso31* nested-PCR assay also amplifies *Taenia multiceps*, and PCR surveys monitor *Tso31* sequence variation alongside *TSOL18* and *TSA18* [ref:vargascalla2019_tso31].
- Additional named taeniid members of the FnIII-like oncosphere-antigen family (OAF) include *Taenia ovis* To18 and To16 [ref:harrison1996_to18], *Taenia saginata* TSA-9 and TSA-18 [ref:lightowlers1996_tsa], and *Taenia multiceps* Tm16 and Tm18 [ref:gauci2008_tm16]. Earlier cloning also showed modular exons, alternative splicing, and multi-gene families in *To45W* [ref:waterkeyn1997_to45w] and *T. saginata* 45W-type genes [ref:gonzalez2007_taf].
- Non-oncosphere transcripts of family members occur in cysticerci, including *T. ovis* *ToW3S* [ref:waterkeyn1997_to45w], and abundant *TSOL18*, *Tso31d*, and *Tsol15* expressed sequence tags (ESTs) were reported from *T. solium* muscle cysticerci [ref:lundstrom2010_est].
- Draft genomes of *T. saginata* and *Taenia asiatica* also advanced taeniid genomics [ref:wang2016_tsag], and prior comparative surveys noted antigen B, EG95/45W, GP50, tetraspanin, and 8-kDa gene expansions [ref:olson2012_review] [ref:tsai2013_genomes] [ref:wang2016_tsag] without pairing uniform OAF classification with read-based copy numbers and spliced-read gene-model curation.
