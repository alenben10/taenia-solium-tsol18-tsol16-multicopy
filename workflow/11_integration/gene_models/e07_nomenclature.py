#!/usr/bin/env python3
"""E6: nomenclature, synonyms and wording rules (R2-19; referee 2 M5 items 2 and 7, section 10).

* nomenclature_synonyms.tsv: one row per antigen / gene / transcript / protein name. Accessions are listed only
  when found in manifests/antigen_published_sequences.tsv (GenBank) or manifests/antigen_uniprot_seed_set.tsv
  (UniProt); otherwise accession_not_verified_locally. Nothing is downloaded. The WBPS gene / module-10 locus is
  taken from module 10's own minimap2 alignments of the published CDS to the WBPS assembly
  (data/antigen_family/published_map/cds_vs_tsol_wbps.paf, primary alignments) and the units of this work package.
* label_TsM_001089500.tsv: the sequence comparison behind the corrected label of the 252-aa / contig-edge case.
* nomenclature_wording_rules.tsv: rules for the writers.
* nomenclature_label_occurrences.tsv: every line of module-10 outputs / docs and of the round-0 integration tables
  that uses "TSO45-4B", classified (correct use for the transcript or record name vs. wrong label for the
  two-FnIII model of TsM_001089500 / L011). Files are only read.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

# name, name_type, species, how to find accessions (regex on GenBank product / UniProt protein_name,
# restricted to the species), convention adopted, note
NAMES = [
    ("TSOL18", "protein (vaccine antigen)", "Taenia solium", r"TSOL18", r"TSOL18",
     "protein name TSOL18", "18-kDa type; HP6-Tsol is a laboratory synonym"),
    ("HP6-Tsol", "laboratory synonym (protein)", "Taenia solium", r"^HP6 protein$", None,
     "use TSOL18; give HP6-Tsol once as synonym", "Parkhouse / Bonay laboratory name of the T. solium 18-kDa antigen"),
    ("TSOL16A", "protein (vaccine antigen)", "Taenia solium", r"TSOL16A", r"TSOL16A",
     "protein name TSOL16A (TSOL16 for the type)", "16-kDa type"),
    ("TSOL16B", "protein (published variant)", "Taenia solium", r"TSOL16B", r"TSOL16B",
     "protein name TSOL16B", "read-supported collapsed copy (T37M/Y38H) at the TSOL16 locus (read team)"),
    ("TSOL45-1A", "protein (vaccine antigen)", "Taenia solium", None, None,
     "protein name TSOL45-1A (= product of transcript TSO45-1A)", "protein name used in the vaccine literature; the GenBank/UniProt records are named after the transcript (TSO45-1A)"),
    ("TSO45-1A", "transcript (A-type, two FnIII)", "Taenia solium", r"TSO45-1A$", r"TSO45-1A$",
     "transcript/gene name TSO45-n with splice-form letter", "Gauci et al. 2001"),
    ("TSO45-1B", "transcript (B-type splice variant, one FnIII exon skipped)", "Taenia solium", r"TSO45-1B$", r"TSO45-1B$",
     "transcript name", "152 aa"),
    ("TSO45-1C", "transcript (C-type, both FnIII exons skipped)", "Taenia solium", r"TSO45-1C$", r"TSO45-1C$",
     "transcript name", "55 aa; architecture of the family-associated no-FnIII genes (R2-06)"),
    ("TSO45-1 gene", "gene record", "Taenia solium", r"^TSO45-1A$|TS045-1", None,
     "gene name TSO45-1", "GenBank gene record AF267123 (product TSO45-1A)"),
    ("TSO45-2A", "transcript", "Taenia solium", r"TSO45-2A$", r"TSO45-2A$", "transcript name", ""),
    ("TSO45-3A", "transcript", "Taenia solium", r"TSO45-3A$", r"TSO45-3A$", "transcript name", ""),
    ("TSO45-4B", "transcript (B-type splice variant of gene TSO45-4; 152 aa)", "Taenia solium",
     r"activated oncosphere TSO45-4B", r"Activated oncosphere TSO45-4B",
     "transcript name; NEVER for the 252-aa two-FnIII product or for TsM_001089500 / L011",
     "mRNA AF267119 (Gauci et al. 2001); referee 2 M5 item 7"),
    ("TSO45-4 gene", "gene record (GenBank title 'TSO45-4B (TSO45-4) gene')", "Taenia solium", r"^TSO45-4B$", r"^TSO45-4B$",
     "gene name TSO45-4; its 252-aa two-FnIII CDS is a '4A-type' product that was not among the cloned transcripts",
     "gene record AF267124; UniProt Q9BKD3 carries the record's name 'TSO45-4B' for the 252-aa CDS"),
    ("TSO45-5A", "transcript", "Taenia solium", r"TSO45-5A$", r"TSO45-5A$", "transcript name", ""),
    ("TSO45-5B", "transcript", "Taenia solium", r"TSO45-5B$", r"TSO45-5B$", "transcript name", ""),
    ("TSO45W-A12", "transcript", "Taenia solium", r"TSO45W-A12", r"TSO45W-A12", "transcript name", ""),
    ("TSO45W-C1", "transcript", "Taenia solium", r"TSO45W-C1", r"TSO45W-C1", "transcript name", ""),
    ("TSO45W-4B (glucoprotein clones 1, 2)", "transcript", "Taenia solium", r"TSO45W-4B", None, "transcript name", "AY379478/9, 152 aa"),
    ("TSO45-A1..A7, TSO45-B1..B11 (Chinese isolates)", "transcripts", "Taenia solium", r"^TSO45-[AB]\d+$", r"^TSO45-[AB]\d+$",
     "transcript names as published", "AF5238xx series"),
    ("Tso31a", "protein / transcript (Mayta et al.)", "Taenia solium", r"Tso31a", r"Tso31a",
     "Tso31 as published (45W-type protein of another laboratory)", "4 cDNA variants of one gene (Tso31a-d)"),
    ("Tso31b", "protein / transcript", "Taenia solium", r"Tso31b", r"Tso31b", "as published", ""),
    ("Tso31c", "protein / transcript", "Taenia solium", r"Tso31c", r"Tso31c", "as published", ""),
    ("Tso31d", "protein / transcript", "Taenia solium", r"Tso31d", r"Tso31d", "as published", ""),
    ("Tso22a-e", "protein / transcript", "Taenia solium", r"Tso22", None, "as published", "Mayta et al.; not an FnIII family name"),
    ("TSA-18 (HP6-Tsag)", "protein", "Taenia saginata", r"HP6|^18 kDa oncosphere antigen$", r"Tsa-18|18 kDa oncosphere antigen",
     "TSA-18; HP6-Tsag as synonym", "T. saginata 18-kDa type; two genotypes differ by 21 aa (Gonzalez et al. 2011; literature)"),
    ("TSA-9 (Ts45W)", "protein", "Taenia saginata", r"TSA9", r"Tsa-9|TSA9", "TSA-9", "45W-type of T. saginata"),
    ("TSA16", "protein", "Taenia saginata", r"TSA16", None, "TSA16", "16-kDa type of T. saginata"),
    ("To45W (45W) and 45W genes ToW4, ToW5/7, ToW6", "protein / genes", "Taenia ovis", r"45W", r"45W|45 kDa antigen", "To45W; ToW-n for the genes",
     "first recombinant cestode vaccine antigen; ToW4/5/7/6 are separate 45W-type genes"),
    ("To18", "protein", "Taenia ovis", r"\bTo18\b", None, "To18", "T. ovis 18-kDa type (GenBank gene To18)"),
    ("To16 (TO16)", "protein", "Taenia ovis", r"TO16", r"TO16", "To16", "T. ovis 16-kDa type"),
    ("Tm16", "protein", "Taenia multiceps", None, r"Tm16", "Tm16", ""),
    ("Tm18", "protein", "Taenia multiceps", None, r"Tm18", "Tm18", ""),
    ("TPO18", "protein", "Taenia pisiformis", None, None, "TPO18",
     "the only T. pisiformis 18-kDa entry on disk is UniProt M4QSH9 ('18 kDa protein'); its identity with the name TPO18 is not verified locally"),
    ("EG95", "protein (vaccine antigen)", "Echinococcus granulosus", None, r"^EG95$|Eg95", "EG95",
     "separate clade of the family; not an orthologue of TSOL18/TSOL16/TSOL45 (module 10)"),
    ("EM95", "protein", "Echinococcus multilocularis", None, r"EM95", "EM95", ""),
    ("oncA / oncB", "proteins", "Hydatigera taeniaeformis", None, None, "oncA, oncB as published (Cougle et al. 1991)",
     "oncA-like group = separate FnIII group linked by architecture (module 10)"),
]


def pub_accessions(P, U, gpat, upat, species):
    acc = []
    if gpat:
        hit = P["product"].fillna("").str.contains(gpat, regex=True) | P["gene"].fillna("").str.contains(gpat, regex=True)
        x = P[(P.organism == species) & hit]
        acc += [f"GenBank:{a}({mt},{int(pl) if pd.notna(pl) else 'NA'} aa)" for a, mt, pl in
                zip(x.accession, x.mol_type, x.protein_length)]
    if upat:
        y = U[U.organism.str.startswith(species) & U.protein_name.str.contains(upat, regex=True)]
        acc += [f"UniProt:{a}({int(l)} aa)" for a, l in zip(y.accession, y.length)]
    return sorted(set(acc)), (x.cds_id.tolist() if gpat else [])


def paf_hits():
    out = {}
    for line in open(G.ROOT / "data/antigen_family/published_map/cds_vs_tsol_wbps.paf"):
        f = line.rstrip("\n").split("\t")
        tags = dict((t[:2], t[5:]) for t in f[12:])
        if tags.get("tp") != "P":
            continue
        ident = int(f[9]) / max(1, int(f[10]))
        out.setdefault(f[0], []).append(dict(contig=f[5], start=int(f[7]) + 1, end=int(f[8]), qs=int(f[2]), qe=int(f[3]),
                                             qlen=int(f[1]), ident=ident))
    return out


def locate(hits, S):
    res = []
    for h in hits:
        x = S[(S.contig == h["contig"])]
        units = []
        for r in x.itertuples():
            ex = G.exons_from_str(r.cds_exons)
            if min(h["end"], ex[-1][1]) - max(h["start"], ex[0][0]) > 0:
                units.append(r.unit_id + (f"({r.locus_ids})" if r.row_type == "gene" and isinstance(r.locus_ids, str) else ""))
        res.append(f"{h['contig']}:{h['start']}-{h['end']} (CDS nt {h['qs'] + 1}-{h['qe']}/{h['qlen']}, "
                   f"identity {h['ident']:.3f}) -> {','.join(units) or 'no family unit'}")
    return res


def aln_identity(a, b):
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                               open_gap_score=-11, extend_gap_score=-1)
    x = al.align(a, b)[0]
    s1, s2 = x[0], x[1]
    pairs = [(p, q) for p, q in zip(s1, s2) if p != "-" and q != "-"]
    idn = sum(p == q for p, q in pairs)
    cov_a = sum(1 for p in s1 if p != "-") / len(a)
    cov_b = sum(1 for q in s2 if q != "-") / len(b)
    return dict(aligned_columns=len(s1), identical=idn, identity=round(idn / max(1, len(pairs)), 4),
                query_coverage=round(cov_a, 3), subject_coverage=round(cov_b, 3),
                query_range=f"{x.aligned[0][0][0] + 1}-{x.aligned[0][-1][1]}",
                subject_range=f"{x.aligned[1][0][0] + 1}-{x.aligned[1][-1][1]}")


def main():
    P = G.read_tsv(G.PUB_SEQS, dtype={"protein_length": float})
    U = G.read_tsv(G.UNIPROT_SEEDS)
    S = G.read_tsv(G.OUT / "model_selection.tsv")
    hits = paf_hits()
    rows = []
    for name, ntype, sp, gpat, upat, conv, note in NAMES:
        acc, cds = pub_accessions(P, U, gpat, upat, sp)
        loc = []
        if sp == "Taenia solium":
            for c in cds:
                loc += [f"{c}: {t}" for t in locate(hits.get(c, []), S)]
        rows.append(dict(name=name, name_type=ntype, species=sp,
                         accessions_verified_locally=";".join(acc) if acc else "accession_not_verified_locally",
                         wbps_gene_or_module10_locus=(" | ".join(loc) if loc else ("not_applicable_other_species" if sp != "Taenia solium" else "no_alignment_on_disk")),
                         convention_adopted=conv, note=note))
    # corrected label of TsM_001089500
    pp = G.read_fasta(G.ROOT / "data/antigen_family/refseqs/published_proteins.faa")
    MA = G.read_tsv(G.OUT / "intermediate/models_all.tsv").set_index("model_id")
    lab = []
    for mid in ("WBPS:TsM_001089500", "curated:tsol_wbps:L011"):
        for ref, what in (("AF267124.1_cds1", "TSO45-4 gene record CDS (252 aa, two FnIII)"),
                          ("AF267119.1_cds1", "TSO45-4B mRNA (152 aa, B-type: first FnIII exon skipped)"),
                          ("AF267115.1_cds1", "TSO45-1A mRNA (253 aa)")):
            a = aln_identity(MA.loc[mid].protein, pp[ref])
            lab.append(dict(model=mid, model_length=len(MA.loc[mid].protein), reference=ref, reference_description=what,
                            reference_length=len(pp[ref]), **a))
    L = pd.DataFrame(lab)
    G.write_tsv(L, "label_TsM_001089500.tsv")
    best = L[(L.model == "WBPS:TsM_001089500")].sort_values(["identity", "query_coverage"], ascending=False).iloc[0]
    corrected = "TSO45-4-type two-FnIII product (contig-edge model)"
    r4a = L[(L.model == "curated:tsol_wbps:L011") & (L.reference == "AF267124.1_cds1")].iloc[0]
    r4b = L[(L.model == "curated:tsol_wbps:L011") & (L.reference == "AF267119.1_cds1")].iloc[0]
    rows.append(dict(name=corrected, name_type="descriptive label for a WBPS model (this study)", species="Taenia solium",
                     accessions_verified_locally="none (WBPS TsM_001089500; module-10 locus tsol_wbps:L011)",
                     wbps_gene_or_module10_locus="TsM_001089500 (tsol_wbps:L011, contig_00794 1-1301, contig edge)",
                     convention_adopted="replaces the wrong label 'TSO45-4B (contig edge)'",
                     note=(f"curated L011 vs AF267124 CDS: identity {r4a.identity} over residues {r4a.query_range} of the model "
                           f"(subject {r4a.subject_range}); vs AF267119 (4B): identity {r4b.identity}, subject {r4b.subject_range} only. "
                           f"The model contains the first FnIII exon that 4B skips, so it is a 4A-type (two-FnIII) product of "
                           f"gene TSO45-4 truncated by the contig edge; module-10 CDS alignment: AF267124 nt 1-550 identical "
                           f"to contig_00794:1-1301")))
    T = pd.DataFrame(rows)
    G.write_tsv(T, "nomenclature_synonyms.tsv")

    # wording rules
    W = pd.DataFrame([
        dict(rule_id="W1", do_not_write="surface candidate; surface protein (for any family member)",
             write_instead="predicted secreted (signal peptide, no TM) / predicted GPI-anchored (signal peptide + PredGPI) / predicted membrane / no signal peptide predicted / unknown (N-terminally incomplete model)",
             basis="prediction from DeepSig/TMbed/PredGPI (this work, revised_model_features.tsv); never a localisation",
             source_type="our data (prediction)"),
        dict(rule_id="W2", do_not_write="TSOL18, TSOL16 or TSOL45 are surface proteins / surface antigens",
             write_instead="secreted penetration-gland products (TSOL18/TSOL16 in penetration-gland type 2 cells, TSOL45 mainly type 1 cells; no surface staining of non-activated or recently activated oncospheres)",
             basis="Jabbar et al. 2010, cited by referee 2 (M5 item 2)", source_type="literature, not our data"),
        dict(rule_id="W3", do_not_write="no host homologue; no human homologue",
             write_instead="no host hit at E <= 1e-5 at sequence level; the fold is FnIII-like",
             basis="module-09 host-similarity class is a sequence-search result; FnIII domains occur in host proteins",
             source_type="our data (sequence search) + structural argument"),
        dict(rule_id="W4", do_not_write="TSO45-4B for the 252-aa two-FnIII product or for TsM_001089500 / L011",
             write_instead="TSO45-4-type two-FnIII product (contig-edge model); TSO45-4B only for the 152-aa transcript AF267119",
             basis="label_TsM_001089500.tsv; GenBank AF267119 / AF267124", source_type="our data + GenBank records"),
        dict(rule_id="W5", do_not_write="mixing TSOL / TSO / Tso",
             write_instead="protein (vaccine antigen) names TSOL18, TSOL16(A/B), TSOL45-1A; gene / transcript names TSO45-n plus splice letter (TSO45-1A, -1B, -1C, -4B ...); Tso31a-d as published by Mayta et al.",
             basis="referee 2 M5 item 7; GenBank records", source_type="convention"),
        dict(rule_id="W6", do_not_write="Tier 1 / best-supported candidates / prioritisation / criteria met",
             write_instead="per-member descriptive table (family_member_table.tsv); no ranking",
             basis="R1-33, R2-25, R3-16 (tiers withdrawn as a finding)", source_type="triage decision"),
        dict(rule_id="W7", do_not_write="egg-detected / egg-expressed (TPM >= 1 or exon RPM)",
             write_instead="egg RNA evidence class (calibrated, spliced fragments); absence of reads is uninformative below the detection limit",
             basis="results/expression/egg_rna_evidence_definitions.tsv; egg_detection_power.tsv", source_type="our data"),
        dict(rule_id="W8", do_not_write="9/15 WBPS models have wrong exon boundaries; curated model corrects the annotation (without RNA)",
             write_instead="n WBPS models differ from the homology model; n differences are validated by RNA (wbps_vs_curated_summary.tsv)",
             basis="R2-12", source_type="our data"),
        dict(rule_id="W9", do_not_write="EG95 homologues (meaning orthologues) for TSOL18/TSOL16/TSOL45",
             write_instead="separate named types / clades of one family",
             basis="module 10 phylogeny and named-type rule", source_type="our data"),
    ])
    G.write_tsv(W, "nomenclature_wording_rules.tsv")

    # occurrences of the label in module-10 outputs and round-0 integration outputs (read only). The round-0
    # integration outputs are scanned in their FROZEN copies (inputs_round0/, incl. the round-0 SYNTHESIS.md), never in
    # results/integrated/: every file there is written by module 11 AFTER this sub-module (steps 01-12), so scanning it
    # would make this table depend on the previous run (polish pass, phase 4: a second run was not byte-identical).
    occ = []
    roots = [G.AF, G.MOD10, G.SNAP]
    for root in roots:
        for p in sorted(root.rglob("*")):
            if not p.is_file() or p.suffix not in (".tsv", ".md", ".py", ".txt") or "gene_models" in p.relative_to(root).parts:
                continue
            if p.stat().st_size > 50_000_000:
                continue
            try:
                lines = p.read_text(errors="replace").split("\n")
            except Exception:
                continue
            for i, line in enumerate(lines, 1):
                if "TSO45-4B" not in line and "TSO45W-4B" not in line:
                    continue
                low = line
                if re.search(r"TsM_001089500|tsol_wbps:L011|\bL011\b|contig edge|\(edge\)", low):
                    k = "wrong_label_applied_to_TsM_001089500_or_L011"
                    fix = "replace by 'TSO45-4-type two-FnIII product (contig-edge model)'"
                elif re.search(r"AF267124|Q9BKD3|252[- ]aa", low):
                    k = "record_name_TSO45-4B_used_for_the_252aa_two_FnIII_CDS_of_gene_record_AF267124"
                    fix = "call it 'TSO45-4 gene (AF267124), 252-aa 4A-type two-FnIII CDS'"
                elif re.search(r"AF267119|Q9BKD7|AY37947[89]|TSO45W-4B|\b152\b", low):
                    k = "correct_use_for_the_152aa_transcript"
                    fix = "none"
                elif re.search(r"OG00[34]|tsol_(mex|hua|pun):[LO]\d+|figB", low + str(p)):
                    k = "transcript_name_used_for_a_gene_or_locus"
                    fix = "use 'TSO45-4 (gene)' or 'TSO45-4-type locus'"
                elif re.search(r"FnIII|exons|sequon|cDNA|curated|identical|Tso31a", low):
                    k = "transcript_name_used_for_the_two_FnIII_gene_or_model"
                    fix = "use 'TSO45-4 (gene)' / '4A-type two-FnIII product'"
                else:
                    k = "unclear_check_by_hand"
                    fix = "check context"
                occ.append(dict(file=G.rel(p), line=i, classification=k, suggested_fix=fix, text=line.strip()[:300]))
    O = pd.DataFrame(occ)
    G.write_tsv(O, "nomenclature_label_occurrences.tsv", sort=["file", "line"])
    print(O.classification.value_counts().to_string())


if __name__ == "__main__":
    main()
