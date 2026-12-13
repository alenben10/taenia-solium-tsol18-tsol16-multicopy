#!/usr/bin/env python3
"""E6: nomenclature, synonyms and wording rules (R2-19; referee 2 M5 items 2 and 7, section 10;
round 2: S2-09, S2-10, S2-02, S2-18).

* nomenclature_synonyms.tsv: one row per antigen / gene / transcript / protein / family name. Two sources are
  merged on the name:
  (i) rows derived here from local sequence files - accessions are listed only when found in
      manifests/antigen_published_sequences.tsv (GenBank) or manifests/antigen_uniprot_seed_set.tsv (UniProt),
      otherwise accession_not_verified_locally; nothing is downloaded. The WBPS gene / module-10 locus is taken
      from module 10's own minimap2 alignments of the published CDS to the WBPS assembly
      (data/antigen_family/published_map/cds_vs_tsol_wbps.paf, primary alignments) and the units of this package;
  (ii) the curated input config/nomenclature_synonyms_curated.tsv (+ .README.md): name conventions, names to
      avoid, primary reference and the verification level actually achieved for it, plus accessions whose
      verification mark is checked here against the named local file (round 2, S2-09).
* nomenclature_literature_facts.tsv: copy of config/literature_facts.tsv, the statements the writers rely on with
  their source, the quote or close paraphrase and the verification level (round 2, S2-10 / S2-02).
* label_TsM_001089500.tsv: the sequence comparison behind the corrected label of the 252-aa / contig-edge case.
* nomenclature_wording_rules.tsv: rules for the writers.
* nomenclature_label_occurrences.tsv: every line of module-10 outputs / docs and of the round-0 integration tables
  that uses "TSO45-4B", classified (correct use for the transcript or record name vs. wrong label for the
  two-FnIII model of TsM_001089500 / L011). Files are only read.

Nothing here downloads anything: the records behind verified_online_<date> marks are under data/literature_r2/
(MANIFEST.tsv gives URL, retrieval time and md5) and are treated as untrusted data.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

# ----------------------------------------------------------------------------- curated round-2 inputs (S2-09)
CURATED = G.ROOT / "config/nomenclature_synonyms_curated.tsv"
LIT_FACTS = G.ROOT / "config/literature_facts.tsv"
PUB_RESULTS = G.ROOT / "config/published_experimental_results.tsv"
VERIFICATION_LEVELS = ("bibliographic_record_checked", "abstract_read", "full_text_read",
                       "quoted_from_referee_not_checked")
# names the curated file must carry (S2-09 and the triage guidance); missing name -> the step fails
REQUIRED_CURATED_NAMES = (
    "TSOL18", "HP6-Tsol", "TSA-18 (HP6-Tsag)", "To18", "TASI18", "Tm18", "TPO18",
    "TSOL16A", "TSOL16B", "To16 (TO16)", "TSA16", "Tm16",
    "TSOL45", "TSOL45-1A", "TSO45-1A", "TSO45-1B", "TSO45-1C", "TSO45-2A", "TSO45-3A", "TSO45-4B",
    "TSO45-4 gene", "TSO45-5A", "TSO45-5B", "Tso31", "Tso31a", "Tso31d",
    "Tso31a-j (isolate records MK421576-MK421585)", "Tsol15", "ToW3S", "Ts45W, Ts45S, Ts45W/2",
    "TAF (Taenia adhesion family)", "TSA-9 (Ts45W)", "EG95", "EM95", "eg95 gene family", "oncA / oncB",
    "FnIII-like oncosphere-antigen family (OAF)", "oncA-like FnIII group",
)
CURATED_COLS = ["name", "name_type", "species", "accessions", "name_used_in_paper", "names_to_avoid",
                "primary_reference", "reference_verification_level", "note"]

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


def _name_class(name_type):
    """curated vocabulary (protein / gene / transcript / family name / laboratory synonym) for a derived row"""
    t = (name_type or "").lower()
    if "synonym" in t:
        return "laboratory synonym"
    if "family name" in t:
        return "family name"
    if "transcript" in t:
        return "transcript"
    if "gene" in t:
        return "gene"
    if "protein" in t:
        return "protein"
    if "descriptive" in t:
        return "descriptive label (this study)"
    return "other"


ACC_MARK = re.compile(r"\[(verified_locally|verified_online_[0-9-]{8,10}|not_verified)(?::([^\]]+))?\]")


def check_curated_accessions(C):
    """Every 'verified_locally:<file>' mark must hold: the accession (without version) occurs in that file.
    'verified_online_<date>:<file>' must name a file under data/literature_r2/ that exists. Returns the per-row
    summary string and raises on a false claim (fail loudly: the table must not carry an unchecked mark)."""
    cache, summary, bad = {}, [], []
    for r in C.itertuples():
        n_loc = n_on = n_no = 0
        s = str(r.accessions)
        pos = 0
        marks = list(ACC_MARK.finditer(s))
        if not marks:
            bad.append(f"{r.name}: accessions field carries no verification mark: {s!r}")
        for m in marks:
            head = s[pos:m.start()].strip().strip(";").strip()
            pos = m.end()
            mark, fname = m.group(1), (m.group(2) or "").strip()
            acc = re.sub(r"^(GenBank|UniProt):", "", head).split(".")[0]
            if " " in acc:                       # free text instead of an accession (e.g. 'no record carries ...')
                acc = ""
            if mark == "verified_locally":
                n_loc += 1
                p = G.ROOT / fname
                if not p.is_file():
                    bad.append(f"{r.name}: verified_locally names a file that does not exist: {fname}")
                    continue
                if fname not in cache:
                    cache[fname] = p.read_text(errors="replace")
                if acc and acc not in cache[fname]:
                    bad.append(f"{r.name}: {acc} claimed verified_locally but not found in {fname}")
            elif mark.startswith("verified_online_"):
                n_on += 1
                if not fname.startswith("data/literature_r2/") or not (G.ROOT / fname).is_file():
                    bad.append(f"{r.name}: {acc} marked {mark} but the downloaded record {fname!r} is missing")
            else:
                n_no += 1
        summary.append(f"verified_locally {n_loc}; verified_online {n_on}; not_verified {n_no}")
    if bad:
        raise SystemExit("e07: curated accession verification failed:\n  " + "\n  ".join(bad))
    return summary


def read_curated():
    """config/nomenclature_synonyms_curated.tsv, validated. Fails loudly on a missing or unknown
    reference_verification_level, a missing required name, a duplicate name or a false accession mark."""
    if not CURATED.is_file():
        raise SystemExit(f"e07: curated nomenclature input missing: {G.rel(CURATED)} (see its .README.md)")
    C = G.read_tsv(CURATED, dtype=str, keep_default_na=False)
    missing_cols = [c for c in CURATED_COLS if c not in C.columns]
    if missing_cols:
        raise SystemExit(f"e07: {G.rel(CURATED)} lacks column(s): {', '.join(missing_cols)}")
    dup = sorted(C.name[C.name.duplicated()])
    if dup:
        raise SystemExit(f"e07: duplicate name(s) in {G.rel(CURATED)}: {', '.join(dup)}")
    for r in C.itertuples():
        lvl = (r.reference_verification_level or "").strip()
        if not lvl or lvl.upper() in ("NA", "NONE"):
            raise SystemExit(f"e07: curated name {r.name!r} has no reference_verification_level "
                             f"(one of: {', '.join(VERIFICATION_LEVELS)})")
        if not any(v in lvl for v in VERIFICATION_LEVELS):
            raise SystemExit(f"e07: curated name {r.name!r} has reference_verification_level {lvl!r}, which uses "
                             f"none of: {', '.join(VERIFICATION_LEVELS)}")
        if not (r.primary_reference or "").strip():
            raise SystemExit(f"e07: curated name {r.name!r} has no primary_reference")
    absent = [n for n in REQUIRED_CURATED_NAMES if n not in set(C.name)]
    if absent:
        raise SystemExit(f"e07: required name(s) missing from {G.rel(CURATED)}: {', '.join(absent)}")
    C = C.copy()
    C["accession_verification"] = check_curated_accessions(C)
    return C


def merge_curated(T, C):
    """Merge the curated rows into the derived table on the name. Every derived row and every derived column is
    kept; curated-only names become rows of their own. Column order: the round-1 columns first."""
    cur = C.set_index("name")
    out = []
    for r in T.to_dict("records"):
        c = cur.loc[r["name"]].to_dict() if r["name"] in cur.index else {}
        r = dict(r)
        r["name_class"] = c.get("name_type") or _name_class(r["name_type"])
        r["accessions_curated"] = c.get("accessions", "NA")
        r["accession_verification"] = c.get("accession_verification", "NA")
        r["name_used_in_paper"] = c.get("name_used_in_paper") or r["convention_adopted"]
        r["names_to_avoid"] = c.get("names_to_avoid", "NA")
        r["primary_reference"] = c.get("primary_reference", "NA")
        r["reference_verification_level"] = c.get("reference_verification_level", "not_curated")
        r["row_source"] = "derived_and_curated" if c else "derived_from_local_sequence_files"
        if c.get("note"):
            r["note"] = (r["note"] + " | " if r["note"] not in ("", "NA", None) else "") + c["note"]
        out.append(r)
    have = set(T.name)
    for c in C.to_dict("records"):
        if c["name"] in have:
            continue
        out.append(dict(name=c["name"], name_type=c["name_type"], name_class=c["name_type"], species=c["species"],
                        accessions_verified_locally="see accessions_curated (curated row)",
                        wbps_gene_or_module10_locus="not_applicable_curated_row",
                        convention_adopted=c["name_used_in_paper"], accessions_curated=c["accessions"],
                        accession_verification=c["accession_verification"],
                        name_used_in_paper=c["name_used_in_paper"], names_to_avoid=c["names_to_avoid"],
                        primary_reference=c["primary_reference"],
                        reference_verification_level=c["reference_verification_level"],
                        row_source="curated_round2", note=c["note"]))
    cols = ["name", "name_type", "name_class", "species", "accessions_verified_locally", "accessions_curated",
            "accession_verification", "wbps_gene_or_module10_locus", "convention_adopted", "name_used_in_paper",
            "names_to_avoid", "primary_reference", "reference_verification_level", "row_source", "note"]
    M = pd.DataFrame(out)
    return M[cols]


def copy_literature_facts():
    """config/literature_facts.tsv -> nomenclature_literature_facts.tsv (S2-10). Fails loudly on a row without a
    verification level or without a source."""
    need = ["fact_id", "statement", "must_not_write", "source", "what_the_source_says", "verification_level",
            "checked_on", "note"]
    if not LIT_FACTS.is_file():
        raise SystemExit(f"e07: literature-fact input missing: {G.rel(LIT_FACTS)}")
    L = G.read_tsv(LIT_FACTS, dtype=str, keep_default_na=False)
    miss = [c for c in need if c not in L.columns]
    if miss:
        raise SystemExit(f"e07: {G.rel(LIT_FACTS)} lacks column(s): {', '.join(miss)}")
    for r in L.itertuples():
        lvl = (r.verification_level or "").strip()
        if not any(v in lvl for v in VERIFICATION_LEVELS):
            raise SystemExit(f"e07: literature fact {r.fact_id} has verification_level {lvl!r}, which uses none "
                             f"of: {', '.join(VERIFICATION_LEVELS)}")
        if not (r.source or "").strip() or not (r.what_the_source_says or "").strip():
            raise SystemExit(f"e07: literature fact {r.fact_id} has no source / no quote")
    G.write_tsv(L[need], "nomenclature_literature_facts.tsv", sort=["fact_id"])
    return L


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


# final integration (freeze 2): the relabel script and its log quote the retired label only to remove it / to record
# what was removed (exempt as "withdrawn lists that quote a retired phrase in order to forbid it"); not occurrences
RELABEL_RECORDS = ("workflow/10_antigen_family/r2_relabel_tso45.py", "results/antigen_family/superseded_r2_labels/")


def main():
    P = G.read_tsv(G.PUB_SEQS, dtype={"protein_length": float})
    U = G.read_tsv(G.UNIPROT_SEEDS)
    S = G.read_round1("model_selection.tsv")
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
    MA = G.read_round1("intermediate/models_all.tsv").set_index("model_id")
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
    C = read_curated()                                   # fails loudly on a missing verification level etc.
    M = merge_curated(T, C)
    G.write_tsv(M, "nomenclature_synonyms.tsv")
    L = copy_literature_facts()
    print(f"nomenclature_synonyms.tsv: {len(M)} names "
          f"({int((M.row_source == 'derived_from_local_sequence_files').sum())} derived, "
          f"{int((M.row_source == 'derived_and_curated').sum())} derived+curated, "
          f"{int((M.row_source == 'curated_round2').sum())} curated only); "
          f"literature facts: {len(L)}")

    # wording rules
    W = pd.DataFrame([
        dict(rule_id="W1", do_not_write="surface candidate; surface protein (for any family member)",
             write_instead="predicted secreted (predicted signal peptide, no predicted TM segment) / predicted signal peptide with a C-terminal hydrophobic segment, predicted GPI-anchor signal (wording of rule W11; table column secretion_prediction_wording) / predicted membrane / no signal peptide predicted / unknown (N-terminally incomplete model) / fragment or unresolved model: no call (round 2)",
             basis="prediction from DeepSig/TMbed/PredGPI (this work, revised_model_features.tsv, r2_changed_model_features.tsv); never a localisation",
             source_type="our data (prediction)"),
        dict(rule_id="W2", do_not_write="TSOL18, TSOL16 or TSOL45 are surface proteins / surface antigens; "
                                        "'no surface localisation' citing Jabbar et al. 2010 alone (the round-1 wording of this rule)",
             write_instead="penetration-gland products in non-activated oncospheres (TSOL18/TSOL16 predominantly in the penetration gland type 2 cell, TSOL45 mainly type 1; parenchyma-wide after escape from the oncospheral membrane; no staining of the surface of non-activated or recently activated oncospheres; Jabbar et al. 2010); staining of the surface of activated oncospheres, and nothing in adult worms or cysticerci, reported by another group (Martinez-Ocana et al. 2011, on fixed and permeabilised preparations with IgG of vaccinated pigs); the location at the time of antibody attack is unresolved",
             basis="config/literature_facts.tsv LF01-LF03 (Jabbar et al. 2010, PMID 20691020, abstract read; "
                   "Martinez-Ocana et al. 2011, PMID 21211050, full text PMC3024966); referee 2 S2-10",
             source_type="literature, not our data"),
        dict(rule_id="W3", do_not_write="no host homologue; no human homologue; counts of genes with 'no host hit "
                                        "at E <= 1e-5'; 'no host homologue' fractions (e.g. '33 / 42 OAF genes "
                                        "without host hit'); the shared-peptide flag",
             write_instead="no adhesion-domain gene has high identity to a host protein over its full length (0 genes); the fold is FnIII-like and FnIII domains occur in host proteins",
             basis="triage S3-10: the E-value-based host-similarity classes depend on each species' database size "
                   "and serve no claim; only the 0-gene statement stays",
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
        # ------------------------------------------------------------------ round 2 (S2-09, S2-10, S2-18, S2-02)
        dict(rule_id="W10", do_not_write="'adhesome' in the title or abstract; one family name for both groups; "
                                         "'TAF' or 'Taenia adhesion family' as this paper's family name; "
                                         "'adhesion family'; a family name that changes between sections",
             write_instead="two named groups: the 'FnIII-like oncosphere-antigen family (OAF; 45W, EG95, 18K and 16K types; the TAF of Gonzalez et al. 2007)' and, as its neighbour, the 'oncA-like FnIII group'. TAF is given once, at first use. One sentence: oncA is itself an oncosphere antigen (Cougle et al. 1991); its group is separated from the OAF by sequence clustering, not by biology",
             basis="orchestrator ruling 3 (round 2), confirmed by the owner 2026-12-12; referee 2 S2-09; "
                   "config/literature_facts.tsv LF17, LF22",
             source_type="convention + literature"),
        dict(rule_id="W11", do_not_write="GPI-anchored; transmembrane; membrane-anchored (for any family member, "
                                         "without 'predicted'); presenting the GPI and the transmembrane "
                                         "description as a contradiction this study resolves",
             write_instead="C-terminal hydrophobic segment, predicted GPI-anchor signal; neither anchoring mode (GPI or transmembrane) has been shown experimentally. The TSO45 C-terminus was described as GPI-type (Gauci & Lightowlers 2001) and the Tso31 C-terminus as a transmembrane domain (Mayta et al. 2007); both are sequence predictions",
             basis="config/literature_facts.tsv LF13; referee 2 S2-18", source_type="literature + our predictions"),
        dict(rule_id="W12", do_not_write="any topology term without 'predicted' (signal peptide, GPI anchor, "
                                         "transmembrane helix, secreted, surface)",
             write_instead="'predicted' before every topology term, every time (predicted signal peptide, predicted GPI-anchor signal, predicted transmembrane segment)",
             basis="referee 2 section 7 ('Words'); triage S2-18", source_type="convention"),
        dict(rule_id="W13", do_not_write="TSOL16B was re-interpreted from an allele to a copy; a new tsol16 gene; "
                                         "'TSOL16B allele'; 'the published TSOL16B is an artefact'",
             write_instead="a copy carrying the two coding differences of TSOL16B; the result confirms the two tsol16 genes of Gauci & Lightowlers 2003 and shows that both are collapsed onto one assembled locus of about four copies (the third, synonymous difference of AY147842 is in no read)",
             basis="config/literature_facts.tsv LF06 (Gauci & Lightowlers 2003 abstract; Gauci et al. 2012 full "
                   "text PMC3383989); referee 2 S2-02", source_type="literature, not our data"),
        dict(rule_id="W14", do_not_write="H69Y is in every isolate; 'copies, not alleles'; 'variation is "
                                         "paralogous, not allelic' as a general statement; which copy the vaccine "
                                         "represents; antigenic consequences of H69Y; vaccine escape",
             write_instead="H69Y and the TSOL16B form are paralogous sequence variants in the three genotypes where they are seen; Y69 is absent from other material, so the copy that carries it may be absent from some isolates. The difference between the published cDNA (AF017788, Y69) and the published gene record (KY270461, H69) is a difference between copies. Which residue 69 the registered vaccine construct carries is not established (config/literature_facts.tsv LF07)",
             basis="orchestrator ruling 5; referee 2 S2-01 and S2-02; config/literature_facts.tsv LF07",
             source_type="our data + literature"),
        dict(rule_id="W15", do_not_write="restored gene models; restored genes; 'the restored L084 model'",
             write_instead="joined transcript model / re-joined model across contigs, with its evidence class; for L084: a two-domain 45W/Tso31-type gene split across contigs, 5' end unresolved",
             basis="referee 2 S2-03/S2-04 and section 7 ('Claims not to make'); triage ruling on claim 5",
             source_type="convention"),
        dict(rule_id="W16", do_not_write="42 genes; 'the family has 42 genes'",
             write_instead="42 annotated gene models carry OAF units (some are fragments of one gene, some stand for several collapsed copies; a lower bound for copies)",
             basis="referee 2 section 7; triage claim 5", source_type="convention"),
        dict(rule_id="W17", do_not_write="Tsol15 as a 45W orthologue; Tsol15 as a surface protein; Tsol15 as a "
                                         "separate gene from the L084 locus",
             write_instead="Tsol15 (GU338867.1) is the published cDNA of the L084 locus: its 5' 56 nt lie on contig_01079 in the last exon of TsM_000085200 and the rest on TsM_000120000; the record's annotated 139-aa CDS starts at an internal Met of a 5'-truncated two-FnIII transcript. Lundstrom et al. 2010 call it 'a novel proposed surface protein with homology to T. ovis 45W antigen, ToW5/7', from a BLAST hit and a predicted signal peptide, with no experiment",
             basis="config/literature_facts.tsv LF16; results/integrated/gene_models/r2_cdna_records.tsv and "
                   "R2_GENE_MODELS_REPORT.md; referee 2 S2-09", source_type="our data + literature"),
        dict(rule_id="W18", do_not_write="'adhesion molecules' or 'adhesins' as a property of the family; "
                                         "'cell adhesion has been demonstrated for the family'; 'not reported for "
                                         "TSO45' (the round-1 statement); attributing the T. saginata 45W result "
                                         "to T. solium",
             write_instead="cell adhesion of recombinant 18-kDa and 45W-type proteins was reported by one group (Gonzalez et al. 2007 for the 45W type of T. saginata; Parkhouse et al. 2008 for TSOL18/HP6-Tsol); it is not independently confirmed and the function of the native proteins is unknown",
             basis="config/literature_facts.tsv LF04, LF05; referee 2 S2-10 (correcting their own round-1 "
                   "statement). Bonay et al. 2002 has no abstract in PubMed or Crossref and is cited only as the "
                   "genomic and functional characterisation of the T. saginata 18-kDa secreted antigen",
             source_type="literature, not our data"),
        dict(rule_id="W19", do_not_write="a family-wide N-glycosylation sequon column; 'sequon' as a result; "
                                         "epitope predictions or 'surface patches'",
             write_instead="no family-wide sequon column is made (triage R2-44); the only descriptive item kept is the position of N73 relative to H69 on the TSOL18 model, which belongs to the structure work package (S1-13)",
             basis="triage R2-44 (superseded by S1-13); referee 2 S2-20", source_type="triage decision"),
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
            if G.rel(p).startswith(RELABEL_RECORDS):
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
