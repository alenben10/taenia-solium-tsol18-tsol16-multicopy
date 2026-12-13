#!/usr/bin/env python
"""51: what the GenBank records of the named T. solium oncosphere antigens say about their own source
(round 2, sub-team B1-copy-number; S2-02 / S1-04 support).

Reads only files on disk (no network): data/antigen_family/refseqs/published_nuccore.gb (93 GenBank flat-file
records; summary published_records.tsv). Every Taenia solium record whose definition / product names TSOL18 (or
its HP6 / "18 kDa oncosphere antigen" / "vaccine antigen" names), TSOL16, TSO45 (incl. TSO45W), Tso31 or the
Peruvian Tso22 oncosphere proteins, plus any other T. solium record whose primary alignment falls on the TSOL18,
TSOL16, TSO45-type or Tso31 loci, is listed with what the record itself states about the source and a derived
class:
  cDNA clone                       mol_type mRNA and a /clone or /clone_lib qualifier, or 'clone' in the definition
  cDNA (cloning/PCR not stated in the record)   mol_type mRNA, nothing else stated
  PCR product                      /PCR_primers qualifier, or 'PCR_primers' in a /note
  genomic clone                    genomic DNA and /clone, /clone_lib or 'clone' in the definition
  genomic DNA (cloning/PCR not stated in the record)
The exact qualifier text behind the class is in `class_evidence`. Paper titles are copied from the record's
REFERENCE blocks but are NOT used to assign the class (the papers themselves are not read here).

Variant states at the diagnostic sites of 50_variant_counts_all_material.py (data/reads/r2_copy_number/sites.tsv)
come from re-aligning the records with the module's own routine (39_family_common.published_alignments, minimap2
asm20 / splice, primary alignments only) into data/reads/r2_copy_number/published/.

Command:  nice -n 10 $PY workflow/12_reads/51_genbank_record_types.py      (seconds; needs stage 'counts' of 50)
Output:   results/read_based/r2_genbank_record_types.tsv
"""
from __future__ import annotations

import importlib.util
import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("fc", HERE / "39_family_common.py")
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)
REPO = fc.ROOT
GB = REPO / "data/antigen_family/refseqs/published_nuccore.gb"
SITES = REPO / "data/reads/r2_copy_number/sites.tsv"
WORK = REPO / "data/reads/r2_copy_number/published"
OUT = REPO / "results/read_based/r2_genbank_record_types.tsv"

NAME_RE = re.compile(r"TSOL18|TSOL16|TSO45|Tso31|Tso22|HP6|18 kDa oncosphere antigen|vaccine antigen|"
                     r"oncosphere protein gene", re.I)
LOCUS_CONTIGS = {"pathogen_TSM_contig_01408": "TSOL18 (L050)", "pathogen_TSM_contig_02541": "TSOL16 (L079)",
                 "pathogen_TSM_contig_04413": "TSO45-type (L119)", "pathogen_TSM_contig_00794": "TSO45-type L011/L014; Tso31 L012",
                 "pathogen_TSM_contig_01377": "TSO45-type (L047)", "pathogen_TSM_contig_09015": "TSO45-type (O185)"}
KEY_SITES = {"H69Y_contig_01408_2240": ("pathogen_TSM_contig_01408", 2240, {"C": "H69", "T": "Y69"}),
             "TSOL16_4602_T37M": ("pathogen_TSM_contig_02541", 4602, {"C": "T37 (A-type)", "T": "M37 (B-type)"}),
             "TSOL16_4604_Y38H": ("pathogen_TSM_contig_02541", 4604, {"T": "Y38 (A-type)", "C": "H38 (B-type)"}),
             "TSOL16_4615_syn": ("pathogen_TSM_contig_02541", 4615, {"C": "reference base", "T": "TSOL16B 3rd difference"}),
             "TSO45_L119_652_E91K": ("pathogen_TSM_contig_04413", 652, {"C": "E91", "T": "K91"}),
             "TSO45_L119_1046_E20K": ("pathogen_TSM_contig_04413", 1046, {"C": "E20", "T": "K20"})}


def q1(f, k):
    v = f.qualifiers.get(k)
    return "; ".join(v) if v else ""


def classify(rec, src):
    mol = q1(src, "mol_type")
    defin = rec.description
    pcr = q1(src, "PCR_primers")
    notes = q1(src, "note")
    clone = q1(src, "clone")
    clib = q1(src, "clone_lib")
    if pcr:
        return "PCR product", f'/PCR_primers="{pcr}"'
    if "PCR_primers" in notes:
        return "PCR product", f'/note="{notes}"'
    cl_ev = (f'/clone="{clone}"' if clone else (f'/clone_lib="{clib}"' if clib else
             (f'DEFINITION "{defin}"' if re.search(r"\bclone\b", defin, re.I) else "")))
    if mol == "mRNA":
        if cl_ev:
            return "cDNA clone", f'/mol_type="mRNA"; {cl_ev}'
        return "cDNA (cloning/PCR not stated in the record)", f'/mol_type="mRNA"; no /clone, /clone_lib or /PCR_primers'
    if cl_ev:
        return "genomic clone", f'/mol_type="{mol}"; {cl_ev}'
    return "genomic DNA (cloning/PCR not stated in the record)", f'/mol_type="{mol}"; no /clone, /clone_lib or /PCR_primers'


def main():
    sites = pd.read_csv(SITES, sep="\t")
    contigs = sorted(LOCUS_CONTIGS)
    alns = fc.published_alignments(contigs, WORK)
    prim = {}
    for a in alns:
        if not a["primary"] or a.get("kind") != "record":
            continue
        if a["pub_id"] not in prim or a["alen"] > prim[a["pub_id"]]["alen"]:
            prim[a["pub_id"]] = a
    rows = []
    for rec in SeqIO.parse(str(GB), "genbank"):
        if rec.annotations.get("organism") != "Taenia solium":
            continue
        src = [f for f in rec.features if f.type == "source"][0]
        prods = sorted({p for f in rec.features if f.type in ("CDS", "mRNA") for p in f.qualifiers.get("product", [])})
        genes = sorted({p for f in rec.features if f.type in ("CDS", "gene") for p in f.qualifiers.get("gene", [])})
        a = prim.get(rec.id)
        named = bool(NAME_RE.search(rec.description + " " + " ".join(prods)))
        on_locus = a is not None and a["contig"] in LOCUS_CONTIGS
        if not (named or on_locus):
            continue
        cls, ev = classify(rec, src)
        refs = rec.annotations.get("references", [])
        pubs = [r for r in refs if r.title and r.title != "Direct Submission"]
        subs = [r for r in refs if r.title == "Direct Submission"]
        other_src = {k: "; ".join(v) for k, v in src.qualifiers.items()
                     if k not in ("organism", "mol_type", "db_xref", "clone", "clone_lib", "isolate", "strain",
                                  "geo_loc_name", "country", "tissue_type", "dev_stage", "PCR_primers", "note", "host")}
        cds_notes = sorted({n for f in rec.features if f.type == "CDS" for n in f.qualifiers.get("note", [])})
        row = dict(accession=rec.id, definition=rec.description, mol_type=q1(src, "mol_type"),
                   product=";".join(prods), gene=";".join(genes), seq_length=len(rec.seq),
                   clone=q1(src, "clone"), clone_lib=q1(src, "clone_lib"), isolate=q1(src, "isolate"),
                   strain=q1(src, "strain"), country=q1(src, "geo_loc_name") or q1(src, "country"),
                   host=q1(src, "host"), tissue_type=q1(src, "tissue_type"), dev_stage=q1(src, "dev_stage"),
                   PCR_primers=q1(src, "PCR_primers"), source_note=q1(src, "note"),
                   other_source_qualifiers="; ".join(f"{k}={v}" for k, v in other_src.items()),
                   cds_note=" | ".join(cds_notes),
                   comment=re.sub(r"\s+", " ", rec.annotations.get("comment", ""))[:300],
                   publication_titles=" | ".join(r.title for r in pubs),
                   publication_journals=" | ".join(r.journal for r in pubs),
                   pmids=";".join(r.pubmed_id for r in pubs if r.pubmed_id),
                   direct_submission=" | ".join(r.journal for r in subs),
                   derived_class=cls, class_evidence=ev,
                   class_rule="from the record's own qualifiers only (mol_type, clone, clone_lib, PCR_primers, note, "
                              "definition); paper titles not used",
                   aligned_contig=a["contig"] if a else "", aligned_span=f"{a['tstart0'] + 1}-{a['tend']}" if a else "",
                   aligned_identity=a["ident"] if a else "", aligned_locus=LOCUS_CONTIGS.get(a["contig"], "") if a else "")
        # states at the key sites
        for key, (c, p, lab) in KEY_SITES.items():
            if a is None or a["contig"] != c or p not in a["subs"]:
                row[key] = "not covered"
            else:
                b = a["subs"][p]
                row[key] = f"{b}: {lab.get(b, 'other base' if b != '-' else 'deleted')}"
        # all diagnostic sites of 50 covered by this record
        st = []
        if a is not None:
            for s in sites[sites.contig == a["contig"]].itertuples():
                if s.diff_type == "SNV":
                    if s.pos in a["subs"]:
                        b = a["subs"][s.pos]
                        st.append(f"{s.pos}:{b}{'=ALT' if b == s.alt else ('=ref' if b == s.ref else '')}")
                elif s.diff_type == "insertion":
                    if s.pos in a["subs"]:
                        st.append(f"{s.pos}:{'ins ' + a['ins'][s.pos] + ('=ALT' if '+' + a['ins'][s.pos] == s.alt else '') if s.pos in a['ins'] else 'no insertion=ref'}")
                else:
                    if s.pos in a["subs"]:
                        st.append(f"{s.pos}:{'deleted=ALT' if a['subs'][s.pos] == '-' else a['subs'][s.pos] + '=ref'}")
        row["diagnostic_site_states"] = "; ".join(st) if st else ("no diagnostic site of 50 covered" if a else
                                                                   "record does not align to the named-antigen contigs")
        row["n_diagnostic_sites_alt"] = sum("=ALT" in x for x in st)
        row["n_diagnostic_sites_covered"] = len(st)
        rows.append(row)
    D = pd.DataFrame(rows)
    D["_k"] = D.aligned_locus.replace("", "zz") + D.accession
    D = D.sort_values("_k").drop(columns="_k")
    D.to_csv(OUT, sep="\t", index=False)
    print(f"wrote {OUT} ({len(D)} records)")
    print(D.groupby("derived_class").size().to_string())
    print(D[["accession", "mol_type", "derived_class", "H69Y_contig_01408_2240", "TSOL16_4602_T37M",
             "TSOL16_4615_syn", "TSO45_L119_652_E91K", "TSO45_L119_1046_E20K"]].to_string())


if __name__ == "__main__":
    main()
