#!/usr/bin/env python3
"""S2-19 (conservation part), step 1: write the definitions of the per-member conservation table BEFORE anything is
computed (results/conservation/conservation_definitions.tsv).

The table is descriptive: identity of each Taenia solium OAF member (and of the named antigens) to its nearest family
member in T. saginata (tsag), T. asiatica (tasi) and T. multiceps (tmul, outgroup), plus genome-only presence in
T. hydatigena (thyd). No claim about cross-protection, no epitope prediction, no N-glycosylation sequons, no ranking.

Columns: id, item, definition, parameter, value. 21_taenia_conservation.py reads every numeric threshold from the
`parameter` / `value` columns of this file (so the two scripts cannot drift apart) and records the file's md5 in its
run.json. Re-running this script rewrites the file with the same content (no time stamp inside).

Run from the repository root:  python3 workflow/17_conservation/20_conservation_definitions.py
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/conservation"

D = [
    # ---------------------------------------------------------------- (a) rows
    ("a1", "T. solium rows, block gene",
     "Every gene row of results/integrated/gene_models/family_member_table.tsv (row_type gene) with family_class "
     "OAF_member (39 at the time of writing) or OAF_oncA_mixed (3). One row per member-table unit_id.", "", ""),
    ("a2", "T. solium rows, block gene_less_locus",
     "Every locus_without_gene_model row of the member table with family_class OAF_member (35 at the time of "
     "writing): OAF loci of the WBPS assembly without an annotated gene model. Their sequence is the round-2 "
     "locus translation (r2_model), not a gene model.", "", ""),
    ("a3", "T. solium rows, block named_antigen_part",
     "TsM_000501100 (member-table family_class family_associated_noFnIII; its round-2 model "
     "r2:TsM_000501100:3prime_fragment is the 3' part of the collapsed TSO45-1-type locus and carries a truncated OAF "
     "unit). Included only because it is part of the TSOL45-1A locus.", "", ""),
    ("a4", "T. solium rows, block published_reference",
     "Published T. solium antigen proteins used as references where the assembly does not hold the complete gene or "
     "where the published protein is the vaccine antigen: TSOL18 = AF017788.1 (cDNA of the vaccine antigen; Y69; the "
     "gene record KY270461.2 differs only at residue 69, H69); TSOL16A = AY147841.1; TSOL45-1A = AF267115.1 "
     "(transcript TSO45-1A; identical in protein to the gene record AF267123.1) - the complete A-type protein exists "
     "only as the published record: in the WBPS assembly the locus is split into the 5' part tsol_wbps:L119 (signal "
     "peptide + d1) and the 3' part TsM_000501100 (end of d2 + tail) with an assembly gap between them; "
     "TSO45-4 = AF267124.1 (gene record; the genome model is TsM_001089500 completed on tsol_mex); "
     "Tso31 = AY752889.1 (Tso31a; genome model TsM_000203200); Tsol15 = GU338867.1 (CDS ADH29589.1; genome: L084, "
     "TsM_000120000 3' fragment). Proteins from data/antigen_family/refseqs/published_proteins.faa and, for "
     "GU338867.1, the CDS translation in workflow/11_integration/gene_models/inputs_round2/genbank_family_records.gb.",
     "", ""),
    ("a5", "Out of scope",
     "oncA-like genes (member-table family_class oncA_like) and the other family_associated_noFnIII genes are not "
     "compared; their number is reported as a one-line count. No row is ranked.", "", ""),
    ("a6", "Protein of a T. solium row",
     "The protein of the row's r2_model, taken from results/integrated/gene_models/intermediate/r2_model_catalogue.tsv "
     "(round-2 models) or intermediate/models_all.tsv (all other models), column protein - the same source that "
     "e04_features.py / e12_r2_features.py use. Unit boundaries on that protein: column fn3_units of "
     "r2_changed_model_features.tsv (round-2 models) or model_features_all.tsv (module-10 unit classifier "
     "22_classify_units.py applied to the selected model by e04/e12). Fallback when the r2_model translation carries "
     "no OAF unit (translation with internal stops): the module-10 locus translation "
     "(data/antigen_family/r1/classify/loci_tsol_wbps.faa) and its OAF units (results/antigen_family/"
     "locus_membership_r1.tsv); the row's column unit_source says which was used.", "", ""),
    ("a7", "Full-length comparison only for complete T. solium proteins",
     "pct_identity_full_length is computed only when the member-table protein_prediction_status is complete_protein. "
     "Rows with fragment_no_protein_prediction or unresolved get NA with the reason; their FnIII-unit comparison is "
     "still made.", "", ""),
    # ---------------------------------------------------------------- (b) counterpart
    ("b1", "Defining unit(s)",
     "The OAF-class FnIII units of the protein (module-10 unit classes; generic FnIII and oncA-like units are ignored), "
     "N- to C-terminal. One OAF unit: 'single'. Two or more OAF units: d1, d2 (... dk) in order.", "", ""),
    ("b2", "Candidate members of another species",
     "Gene models: the frozen module-10 membership (config/frozen/family_membership.tsv, read through "
     "workflow/lib/family_membership.py), genes of the species tag with family_class OAF_member or OAF_oncA_mixed "
     "(in_OAF), protein from data/proteomes/<tag>.longest_isoform.faa, "
     "OAF units from column units. Gene-less loci: results/antigen_family/locus_membership_r1.tsv rows of the tag with "
     "family_class OAF_member whose span does not overlap, on the same contig and strand, the CDS span (WBPS19 GFF3) "
     "of a member gene of that species; translation from data/antigen_family/r1/classify/loci_<tag>.faa, OAF units from "
     "column units. A gene-less locus that overlaps a non-member gene model is kept and the gene is named in the note.",
     "", ""),
    ("b3", "Counterpart, single-unit T. solium row",
     "The candidate OAF unit (any position in its protein) with the highest global amino-acid identity to the "
     "T. solium unit among eligible unit pairs (b5); ties broken by alignment score, then gene model before gene-less "
     "locus, then member id. The member carrying that unit is the counterpart.", "", ""),
    ("b4", "Counterpart, two-unit T. solium row (d1 with d1, d2 with d2)",
     "Among candidate members with >= 2 OAF units, every order-preserving pair of their OAF units (p_i, p_j; i < j) is "
     "aligned to (d1, d2): d1 with p_i, d2 with p_j; both unit pairs must be eligible (b5) and each of the two "
     "identities must lie within pair_max_drop points of the best identity of that T. solium unit at any position in "
     "any member of the species (so that a pair is not forced onto an unrelated two-unit protein). The counterpart is "
     "the member with the highest mean of the two identities; both identities are reported. If no candidate has such "
     "a pair, the row falls back to the single-unit rule on the T. solium unit with the higher best identity (flag "
     "no_two_unit_counterpart). The best hit of d1 and of d2 at any position in any member is reported as well.",
     "pair_max_drop", "15"),
    ("b5", "Eligible unit pair",
     "The aligned region (see f1) covers >= min_cov_shorter of the shorter unit and >= min_cov_longer of the longer "
     "unit. Prevents short truncated units from winning on identity over a few residues. When no pair is eligible, "
     "the best identity over all pairs is reported with flag no_eligible_unit_pair.", "min_cov_shorter", "0.70"),
    ("b5b", "Eligible unit pair (longer unit)", "see b5", "min_cov_longer", "0.50"),
    # ---------------------------------------------------------------- (c) orthology rule
    ("c1", "Reciprocal best (single unit)",
     "reciprocal_best = yes if the counterpart unit's best eligible hit among all OAF units of the T. solium "
     "reference set (all rows of blocks gene, gene_less_locus and named_antigen_part; for a published_reference row "
     "the units of the corresponding member row are replaced by the published units) belongs to the query row or to "
     "a row of the same member-table gene_group_id (one gene split over two rows: TsM_000085200 + TsM_000120000 = "
     "L084/Tsol15; tsol_wbps:L119 + TsM_000501100 = TSO45-1) (ties count as yes).", "", ""),
    ("c2", "Reciprocal best (two units)",
     "reciprocal_best = yes if, scoring T. solium two-unit rows against the counterpart's chosen unit pair by the "
     "rule of b4, the best one is the query row (ties count as yes).", "", ""),
    ("c3", "Same named type",
     "T. solium named_type (member table) and the counterpart's module-10 named_type_call are the same type after "
     "removing the domain suffix (_d1/_d2), and neither is divergent_unnamed. Named types are module-10 similarity "
     "labels, not clades.", "", ""),
    ("c4", "Same stable clade",
     "Both units (single: the unit pair; two-unit rows: the d1 pair or the d2 pair) belong to tips of the round-1 "
     "phylogeny (results/antigen_family/phylogeny_r1_tips.tsv, units mapped by gene/locus and sequence) that lie in a "
     "common stable split of results/antigen_family/r2_phylogeny_stable_bipartitions.tsv (recovered in all 7 runs with "
     "SH-aLRT >= 80 and UFBoot >= 95 in every run). The smallest such split is reported. Gene-less loci of the other "
     "species and units excluded from the tree (coverage < 0.7) have no tip: clade test NA.", "", ""),
    ("c5", "orthology_call",
     "clear_orthologue_or_clade_mate if reciprocal_best = yes AND (same named type (c3) OR same stable clade (c4)); "
     "otherwise no_clear_counterpart, with the nearest member still listed as the counterpart. Even when the rule is "
     "met this is a predicted pairing from sequence similarity and tree co-membership, not a demonstration of "
     "orthology; in tandem arrays it is one-to-many (d1).", "", ""),
    # ---------------------------------------------------------------- (d) one-to-many
    ("d1", "One-to-many",
     "n_counterparts_within_2pct = number of members of that species (gene models and gene-less loci) whose identity "
     "to the T. solium row (single: unit identity; two-unit: mean paired identity) lies within within_points "
     "percentage points of the best, counting the counterpart itself; their ids are listed. > 1 marks collapsed or "
     "tandem copies in that assembly / annotation.", "within_points", "2.0"),
    # ---------------------------------------------------------------- (e) completeness
    ("e1", "counterpart_model_complete (gene model)",
     "yes if all of: protein starts with M; the CDS (WBPS19 GFF3 + assembly) ends with a stop codon (the last CDS "
     "codon or the codon after it is TAA/TAG/TGA); no internal stop; no non-standard residue (data/proteomes/"
     "<tag>.flagged.tsv); the defining unit(s) have module-10 HMM coverage >= min_unit_cov; none of the module-10 "
     "integrity flags possible_merged_model, possible_split_model, fragment, no_start_met, unit_truncated; CDS not "
     "within contig_edge_bp of a contig end (module-10 06_call_loci.py convention). Otherwise no, with the reasons.",
     "min_unit_cov", "0.90"),
    ("e1b", "contig edge distance", "see e1", "contig_edge_bp", "100"),
    ("e2", "counterpart_model_complete (gene-less locus)",
     "'locus translation, not a gene model' (value locus_translation_not_gene_model); the locus integrity flags "
     "(frameshift, stop codon, contig edge, module-10 flags) are listed in the reasons column.", "", ""),
    ("e3", "tsol_locus_collapsed",
     "From the member table: copy_number_call (read-depth call of module 12) and depth_ratio_median_5lib. "
     "'collapsed' when copy_number_call starts with 'collapsed'; then the T. solium sequence is a consensus of "
     "collapsed copies (consensus_of_copies = yes).", "", ""),
    # ---------------------------------------------------------------- (f) alignment
    ("f1", "Alignment and identity",
     "Global alignment, Biopython PairwiseAligner (Needleman-Wunsch-Gotoh), BLOSUM62, gap open 10, gap extend 0.5 "
     "(a gap of length L costs 10 + 0.5 (L - 1), EMBOSS needle convention), end gaps free (needle default "
     "-endweight N); the first optimal alignment is used. Aligned region = columns from the first to the last column "
     "in which both sequences have a residue (internal gap columns included, end gaps excluded). "
     "pct_identity = 100 x identical pairs / columns of the aligned region. Coverage of a sequence = its residues in "
     "the aligned region / its length. Unit level: the unit subsequences (module-10 boundaries). Full length: the whole "
     "proteins as modelled (signal peptide included, no maturation). The test file re-checks three identities with "
     "EMBOSS needle 6.6.0 (env adhesome-antigen).", "gap_open", "10"),
    ("f1b", "gap extend", "see f1", "gap_extend", "0.5"),
    ("f2", "Identity of each T. solium row to the vaccine antigens",
     "pct_identity_unit_to_TSOL18 (AF017788.1 unit 22-118), _to_TSOL16A (AY147841.1 28-124), _to_TSOL45-1A_d1 "
     "(AF267115.1 27-123), _to_TSOL45-1A_d2 (AF267115.1 124-220): the highest identity over the row's OAF units "
     "(unit boundaries of the published proteins from the module-10 unit catalogue results/antigen_family/"
     "fn3_units.tsv); the unit used is named.", "", ""),
    ("f3", "T. hydatigena presence (genome only)",
     "Best OAF locus of the T. hydatigena assembly GCA_036345935.2 (module-10 genome-only calls "
     "results/antigen_family/extra_species_family_calls.tsv, tag thyd, family_class OAF_member; translations "
     "data/antigen_family/genome_search_r1/phase2b/classified/loci_thyd.faa) by eligible unit identity to the row's "
     "defining unit(s). Genome-only, unannotated locus translations; module 10 assigned no named type to these loci, "
     "so the match is by unit identity only. 'locus called, no translation' if a locus lacks a translation.", "", ""),
    ("f4", "Published homologues",
     "For each named antigen, published proteins of the same type in the other species (curated synonym table "
     "config/nomenclature_synonyms_curated.tsv): TSOL18 - T. saginata TSA-18 (X95983.2, AJ319900.1, HQ318711.1; two "
     "genotypes), T. asiatica TASI18 (HQ318712.1), T. multiceps Tm18 (UniProt B3FEB8 = EF672034.1; E4W5V7 = "
     "FJ461729.1); TSOL16A - T. saginata TSA16 (JX489220.1), T. multiceps Tm16 (B3FEC0 = EF672036.1), none for "
     "T. asiatica; TSOL45-1A - T. saginata TSA-9 (AY147845.1) and the Ts45W/Ts45S clones (UniProt Q8T8D6, Q708D9, "
     "Q708D7), T. multiceps '45m oncosphere protein' (UniProt E4W679 = FJ514241.1; name as in UniProt, not in the "
     "curated synonym table), none for T. asiatica; TSO45-4, Tso31, Tsol15 - no designated homologue (for TSO45-4 the "
     "nearest published 45W-type record of the species is reported and labelled as such). Two independent numbers are "
     "given side by side: published-vs-published (T. solium published protein vs the homologue) and model-vs-model "
     "(T. solium genome model vs the species' genome counterpart); plus counterpart-vs-published-homologue "
     "(is the genome model the published antigen?).", "", ""),
    ("g1", "Scope of statements",
     "Descriptive only. No inference about cross-protection, no epitope prediction, no N-glycosylation sequon column, "
     "no ranking. 'counterpart' = nearest member by the rule above; 'clade-mate' / 'orthologue' only under c5; "
     "identities are from assembled gene models or locus translations, not from the individual copies; sequences "
     "from collapsed loci are consensus sequences of copies; 'nearest locus' is one-to-many in arrays.", "", ""),
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "conservation_definitions.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "item", "definition", "parameter", "value"])
        for r in D:
            w.writerow(r)
    print(f"wrote {OUT / 'conservation_definitions.tsv'} ({len(D)} rows)")


if __name__ == "__main__":
    main()
