#!/usr/bin/env python3
"""Step 4: assemble the library from the verified downloads.

  main library = (A u B u C) minus taxid 6204
  self set     = (A u B) n taxid 6204  u  T. solium controls (route C)

Outputs (data/library/)
  library_metadata.tsv.gz      one row per accession of the main library
  library_main.fasta.gz        all main-library accessions
  library_nr100.fasta.gz       one representative per identical sequence
  library_nr100_groups.tsv.gz  rep -> identical-sequence members (+ protected flag)
  self_set.fasta / self_set_metadata.tsv
"""
import gzip
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import libcommon as lc  # noqa: E402

QDIR = lc.DATA / "queries"
RDIR = lc.DATA / "records"

META_COLS = [
    "accession", "entry_name", "reviewed", "protein_name", "length", "organism_name", "taxid",
    "taxon_group", "pfam", "interpro", "families_domain", "families_name", "families_legacy2024",
    "tiers", "primary_family", "primary_tier", "primary_basis", "routes", "selection_queries",
    "is_control", "ft_signal", "has_signal_peptide", "cc_subcellular_location", "sequence_sha1",
    "fasta_header_2024style",
]

PE = {"Evidence at protein level": 1, "Evidence at transcript level": 2, "Inferred from homology": 3,
      "Predicted": 4, "Uncertain": 5}


def legacy2024_patterns(legacy_rows):
    pats = []
    for r in legacy_rows:
        fam = r["legacy_keyword"]
        if fam == "Adhesion":
            pat = rf"\b{fam.lower()}s?\b"
        else:
            pat = r"\b" + re.escape(fam.lower()) + r"\b"
        pats.append((fam, re.compile(pat)))
    return pats


def first_name(pn: str) -> str:
    # UniProt "Protein names": recommended name first, alternatives in (...) / [...]
    i = pn.find(" (")
    j = pn.find(" [")
    cut = min([k for k in (i, j) if k > 0], default=len(pn))
    return pn[:cut]


def header2024(rec) -> str:
    db = "sp" if rec["Reviewed"] == "reviewed" else "tr"
    h = f"{db}|{rec['Entry']}|{rec['Entry Name']} {first_name(rec['Protein names'])} OS={rec['Organism']} OX={rec['Organism (ID)']}"
    if rec.get("Gene Names (primary)"):
        h += f" GN={rec['Gene Names (primary)']}"
    h += f" PE={PE.get(rec.get('Protein existence', ''), '')} SV={rec.get('Sequence version', '')}"
    return h


def main():
    plan = lc.load_plan()
    fams = lc.load_families()
    fam_by_id = {f["family_id"]: f for f in fams}
    sig2fam = defaultdict(list)
    for f in fams:
        for s in f["pfam"] + f["interpro"]:
            sig2fam[s].append(f["family_id"])
    legacy_pats = legacy2024_patterns(lc.read_tsv(lc.LEGACY_TSV))
    controls = {c["accession"]: c for c in lc.load_controls()}

    # route membership from the per-query accession lists
    sel = defaultdict(list)
    for qid in list(plan["A_queries"]) + list(plan["B_queries"]):
        for a in lc.read_accession_list(QDIR / f"{qid}.acc.txt.gz"):
            sel[a].append(qid)
    for a in lc.read_accession_list(QDIR / "C_controls.acc.txt.gz"):
        sel[a].append("C_controls")

    rec_files = [RDIR / "C_controls.tsv.gz"] + [RDIR / f"P_{p['id']}.tsv.gz" for p in plan["partition"] if p["count"]]
    seen = set()
    out_meta = gzip.open(lc.DATA / "library_metadata.tsv.gz", "wt")
    out_fa = gzip.open(lc.DATA / "library_main.fasta.gz", "wt")
    self_meta = open(lc.DATA / "self_set_metadata.tsv", "w")
    self_fa = open(lc.DATA / "self_set.fasta", "w")
    for fh in (out_meta, self_meta):
        fh.write("\t".join(META_COLS) + "\n")

    groups = defaultdict(list)  # sha1 -> [(priority, acc, protected)]
    stats = defaultdict(int)
    for path in rec_files:
        with gzip.open(path, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                v = line.rstrip("\n").split("\t")
                rec = dict(zip(header, v))
                acc = rec["Entry"]
                if acc in seen:
                    continue
                seen.add(acc)
                taxid = int(rec["Organism (ID)"])
                lin = lc.lineage_set(rec["Taxonomic lineage (Ids)"], taxid)
                group = lc.taxon_group(lin)
                pfam = lc.split_multi(rec["Pfam"])
                ipr = lc.split_multi(rec["InterPro"])
                pn = rec["Protein names"]
                is_ctrl = acc in controls
                fd = sorted({fid for s in pfam + ipr for fid in sig2fam.get(s, [])},
                            key=lambda x: fam_by_id[x]["precedence"])
                fn = [f["family_id"] for f in fams if f["regex"] and f["regex"].search(pn)]
                h2024 = header2024(rec)
                fl = [kw for kw, p in legacy_pats if p.search(h2024.lower())]
                # primary family (documented precedence rule, see README)
                if is_ctrl:
                    primary, basis = "taeniid_onco_antigen", "control"
                else:
                    cands = []
                    for fid in fd:
                        f = fam_by_id[fid]
                        cands.append((f["tier"] == "legacy_not_adhesion", 0, f["precedence"], fid))
                    for fid in fn:
                        f = fam_by_id[fid]
                        cands.append((f["tier"] == "legacy_not_adhesion", 1, f["precedence"], fid))
                    if cands:
                        c = min(cands)
                        primary, basis = c[3], ("domain" if c[1] == 0 else "name")
                    else:
                        primary, basis = "unassigned", "none"
                ptier = fam_by_id[primary]["tier"] if primary in fam_by_id else ""
                tiers = sorted({fam_by_id[x]["tier"] for x in fd + fn} | ({ptier} if ptier else set()))
                qs = sel.get(acc, [])
                routes = "".join(r for r in "ABC" if any(q.startswith(r + "_") for q in qs))
                if not routes:
                    raise SystemExit(f"{acc} has no selection route - inconsistent inputs")
                seq = rec["Sequence"].strip().upper()
                if not seq or int(rec["Length"]) != len(seq):
                    raise SystemExit(f"{acc}: sequence/length mismatch")
                sha1 = hashlib.sha1(seq.encode()).hexdigest()
                row = {
                    "accession": acc, "entry_name": rec["Entry Name"],
                    "reviewed": "true" if rec["Reviewed"] == "reviewed" else "false",
                    "protein_name": pn, "length": rec["Length"], "organism_name": rec["Organism"],
                    "taxid": taxid, "taxon_group": group, "pfam": ";".join(pfam), "interpro": ";".join(ipr),
                    "families_domain": ";".join(fd), "families_name": ";".join(fn),
                    "families_legacy2024": ";".join(fl), "tiers": ";".join(tiers),
                    "primary_family": primary, "primary_tier": ptier, "primary_basis": basis,
                    "routes": routes, "selection_queries": ";".join(qs),
                    "is_control": "true" if is_ctrl else "false",
                    "ft_signal": rec["Signal peptide"],
                    "has_signal_peptide": "true" if rec["Signal peptide"].startswith("SIGNAL") else "false",
                    "cc_subcellular_location": rec["Subcellular location [CC]"],
                    "sequence_sha1": sha1, "fasta_header_2024style": h2024,
                }
                line_out = "\t".join(str(row[c]).replace("\t", " ") for c in META_COLS) + "\n"
                fasta = f">{acc} {rec['Entry Name']} {first_name(pn)} OS={rec['Organism']} OX={taxid}\n"
                fasta += "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n"
                if taxid == lc.SELF_TAXID:
                    if routes == "C" and not is_ctrl:
                        raise SystemExit("unexpected")
                    self_meta.write(line_out)
                    self_fa.write(fasta)
                    stats["self"] += 1
                    continue
                out_meta.write(line_out)
                out_fa.write(fasta)
                stats["main"] += 1
                protected = is_ctrl or group.startswith("Platyhelminthes")
                prio = (0 if is_ctrl else 1, 0 if group.startswith("Platyhelminthes") else 1,
                        0 if row["reviewed"] == "true" else 1, 0 if fd else 1, acc)
                groups[sha1].append((prio, acc, protected))
    for fh in (out_meta, out_fa, self_meta, self_fa):
        fh.close()

    missing_ctrl = set(controls) - seen
    if missing_ctrl:
        raise SystemExit(f"controls missing from records: {missing_ctrl}")
    expected = set(sel)
    if seen != expected:
        raise SystemExit(f"record set != selection set ({len(seen)} vs {len(expected)})")

    # identical-sequence groups
    rep_of = {}
    with gzip.open(lc.DATA / "library_nr100_groups.tsv.gz", "wt") as g:
        g.write("rep_accession\tsequence_sha1\tprotected\tn_accessions\tmember_accessions\n")
        for sha1, mem in groups.items():
            mem.sort()
            rep = mem[0][1]
            prot = any(m[2] for m in mem)
            for m in mem:
                rep_of[m[1]] = rep
            g.write(f"{rep}\t{sha1}\t{'true' if prot else 'false'}\t{len(mem)}\t{';'.join(m[1] for m in mem)}\n")
    reps = {v for v in rep_of.values()}
    n_out = 0
    with gzip.open(lc.DATA / "library_main.fasta.gz", "rt") as fin, gzip.open(lc.DATA / "library_nr100.fasta.gz", "wt") as fout:
        keep = False
        for line in fin:
            if line.startswith(">"):
                keep = line[1:].split(None, 1)[0] in reps
                n_out += keep
            if keep:
                fout.write(line)
    assert n_out == len(reps), (n_out, len(reps))
    stats["nr100"] = len(reps)
    stats["nr100_protected"] = sum(1 for mem in groups.values() if any(m[2] for m in mem))
    stats["accessions_total_incl_self"] = len(seen)
    (lc.MANIFESTS / "library_assemble_stats.json").write_text(json.dumps(stats, indent=2) + "\n")
    lc.log(dict(stats))


if __name__ == "__main__":
    main()
