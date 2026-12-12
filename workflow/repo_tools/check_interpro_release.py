#!/usr/bin/env python3
"""InterPro release consistency of config/adhesion_families.tsv (review point R3-26).

InterProScan calls (module 08) use InterProScan 5.78-109.0; the config check and the library labels used the
InterPro API / UniProt 2026_04 (InterPro 111.0). For every accession in the `interpro_accessions` column this
script compares, offline:

  109.0  data/interpro/interproscan-5.78-109.0/work/template/interpro.zip (H2 script.sql, table RELEASE = '109.0'):
         ENTRY (accession, name, type) and SIGNATURE (member signatures via ENTRY_ID, library via
         SIGNATURE_LIBRARY_RELEASE). Cross-check: work/kvs/idb/entries.json of the same install (its
         databases.json is labelled InterPro 108.0).
  111.0  data/interpro/api/<IPR>.json (InterPro API, metadata.member_databases; release 111.0 per
         manifests/library_signature_versions.json), manifests/library_signature_check.tsv (status/name/type),
         and the UniProt 2026_04 InterPro cross-references of human and pig (data/interpro/ascertainment/uniprot).
  usage  number of proteins with the entry in the InterProScan outputs data/interpro/*.ips.tsv.gz.

Output: manifests/repo_interpro_release_check.tsv. Read-only otherwise; no network.

    python -B workflow/repo_tools/check_interpro_release.py
"""
from __future__ import annotations

import csv
import gzip
import json
import re
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "config" / "adhesion_families.tsv"
IPS = REPO / "data" / "interpro" / "interproscan-5.78-109.0"
H2ZIP = IPS / "work" / "template" / "interpro.zip"
KVS = IPS / "work" / "kvs" / "idb"
API = REPO / "data" / "interpro" / "api"
SIGCHECK = REPO / "manifests" / "library_signature_check.tsv"
SIGVERS = REPO / "manifests" / "library_signature_versions.json"
XREFS = sorted((REPO / "data" / "interpro" / "ascertainment" / "uniprot").glob("*.xrefs.tsv"))
IPS_OUT = sorted((REPO / "data" / "interpro").glob("*.ips.tsv.gz"))
OUT = REPO / "manifests" / "repo_interpro_release_check.tsv"
README = REPO / "config" / "adhesion_families.README.md"

# H2 ENTRY.TYPE ordinal -> InterPro type (verified on all 52,895 entries shared with entries.json, 2026-12-12)
H2_TYPES = {0: "active_site", 1: "binding_site", 2: "conserved_site", 3: "domain", 4: "family",
            5: "homologous_superfamily", 6: "ptm", 7: "repeat"}  # alphabetical; cross-tabulated with entries.json
API_DB = {"pfam": "PFAM", "smart": "SMART", "profile": "PROSITE_PROFILES", "prosite": "PROSITE_PATTERNS",
          "cdd": "CDD", "panther": "PANTHER", "cathgene3d": "GENE3D", "ssf": "SUPERFAMILY", "prints": "PRINTS",
          "pirsf": "PIRSF", "hamap": "HAMAP", "ncbifam": "NCBIFAM", "sfld": "SFLD", "antifam": "ANTIFAM"}


def sql_values(line: str):
    """Parse one H2 INSERT row '(v1, 'str', NULL, ...),' into a list of Python values."""
    s = line.strip()
    if s.endswith((",", ";")):
        s = s[:-1]
    if not (s.startswith("(") and s.endswith(")")):
        return None
    s = s[1:-1]
    out, i, n = [], 0, len(s)
    while i < n:
        while i < n and s[i] == " ":
            i += 1
        if s.startswith("STRINGDECODE(", i):
            i += len("STRINGDECODE(")
            closing = True
        else:
            closing = False
        if i < n and s[i] == "'":
            j, buf = i + 1, []
            while j < n:
                if s[j] == "'" and j + 1 < n and s[j + 1] == "'":
                    buf.append("'"); j += 2; continue
                if s[j] == "'":
                    break
                buf.append(s[j]); j += 1
            val, i = "".join(buf), j + 1
            if closing:
                i += 1  # ')'
        else:
            j = s.find(",", i)
            j = n if j < 0 else j
            tok = s[i:j].strip()
            val = None if tok == "NULL" else (int(tok) if re.fullmatch(r"-?\d+", tok) else tok)
            i = j
        out.append(val)
        while i < n and s[i] in " ":
            i += 1
        if i < n and s[i] == ",":
            i += 1
    return out


def load_h2():
    release, entries, sigs, libs = None, {}, [], {}
    table = None
    with zipfile.ZipFile(H2ZIP) as z, z.open("script.sql") as fh:
        for raw in fh:
            line = raw.decode("utf-8", "replace")
            if line.startswith("INSERT INTO "):
                m = re.match(r'INSERT INTO "PUBLIC"\."(\w+)"', line)
                table = m.group(1) if m else None
                continue
            if not line.startswith("("):
                table = None if not line.startswith("(") else table
                continue
            if table == "RELEASE":
                v = sql_values(line); release = v[1]
            elif table == "ENTRY":
                v = sql_values(line)
                if v:
                    entries[v[0]] = (v[2], v[4], v[5], H2_TYPES.get(v[6], str(v[6])))  # acc, full name, short name, type
            elif table == "SIGNATURE":
                v = sql_values(line)
                if v and v[10] is not None:
                    sigs.append((v[2], v[10], v[11]))
            elif table == "SIGNATURE_LIBRARY_RELEASE":
                v = sql_values(line); libs[v[0]] = f"{v[1]}:{v[2]}"
    by_acc = {acc: (eid, full, short, typ) for eid, (acc, full, short, typ) in entries.items()}
    members = defaultdict(set)
    for sacc, eid, lib in sigs:
        if eid in entries:
            members[entries[eid][0]].add(sacc)
    return release, by_acc, members, libs, len(entries), len(sigs)


def load_kvs(wanted):
    txt = (KVS / "entries.json").read_text()
    dec = json.JSONDecoder()
    info = {}
    for acc in wanted:
        i = txt.find(f'"{acc}": {{')
        if i >= 0:
            obj, _ = dec.raw_decode(txt, i + len(acc) + 4)
            info[acc] = obj
    members = defaultdict(set)
    for m in re.finditer(r'"([^"]+)": \{"name": (?:"(?:[^"\\]|\\.)*"|null), "description": (?:"(?:[^"\\]|\\.)*"|null), '
                         r'"type": (?:"[^"]*"|null), "integrated": "(IPR\d{6})"', txt):
        if m.group(2) in wanted:
            members[m.group(2)].add(m.group(1))
    label = json.loads((KVS / "databases.json").read_text()).get("InterPro", "?")
    return label, info, members


def load_api(acc):
    p = API / f"{acc}.json"
    if not p.exists():
        return None
    md = json.loads(p.read_text())["metadata"]
    name = md["name"]["name"] if isinstance(md.get("name"), dict) else md.get("name")
    mem = set()
    for db, d in (md.get("member_databases") or {}).items():
        mem.update(d.keys())
    return name, md.get("type"), mem


def main():
    fam = defaultdict(list)
    for r in csv.DictReader(open(CONFIG), delimiter="\t"):
        for a in (r.get("interpro_accessions") or "").split(";"):
            a = a.strip()
            if a:
                fam[a].append(r["family_id"])
    wanted = set(fam)
    rel, h2, h2_mem, libs, n_e, n_s = load_h2()
    kvs_label, kvs, kvs_mem = load_kvs(wanted)
    v111 = json.loads(SIGVERS.read_text())["interpro"]["version"] if SIGVERS.exists() else "?"
    chk = {}
    for r in csv.DictReader(open(SIGCHECK), delimiter="\t"):
        if r["db"] == "interpro":
            chk[r["accession"]] = r
    xref = defaultdict(int)
    for f in XREFS:
        for r in csv.DictReader(open(f), delimiter="\t"):
            for a in (r.get("InterPro") or "").split(";"):
                if a:
                    xref[a] += 1
    ips_n = defaultdict(set)
    for f in IPS_OUT:
        with gzip.open(f, "rt") as fh:
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) > 11 and c[11] in wanted:
                    ips_n[c[11]].add((f.name, c[0]))
    readme = README.read_text() if README.exists() else ""
    rows = []
    pf111 = {}
    for acc in sorted(wanted):
        e109 = h2.get(acc)
        api = load_api(acc)
        c = chk.get(acc)
        in109 = "yes" if e109 else "no"
        if api:
            in111, name111, mem111 = "yes", api[0], api[2]
            src111 = "InterPro API json"
        elif c and c.get("status") == "ok":
            in111, name111, mem111, src111 = "yes", c["name"], None, "library_signature_check.tsv (no member list)"
        elif acc in readme and xref.get(acc):
            pf = sorted(set(re.findall(r"/api/entry/pfam/(PF\d+)`? -> " + acc, readme)))
            in111, name111, mem111 = "yes", "", None
            src111 = ("config/adhesion_families.README.md (API check pfam->entry: " + (",".join(pf) or "?") + " -> " + acc
                      + ") + UniProt 2026_04 xrefs; no InterPro 111.0 entry record (full member list) on disk")
            if pf:
                pf111[acc] = set(pf)
        else:
            in111, name111, mem111, src111 = "unknown", "", None, "no 111.0 record on disk"
        mem109 = h2_mem.get(acc, set())
        same = "n/a" if mem111 is None else ("yes" if mem109 == mem111 else "no")
        if acc in pf111:
            p109 = {m for m in mem109 if m.startswith("PF")}
            same = "pfam_members_identical" if p109 == pf111[acc] else "pfam_members_differ"
        notes = [f"111 source: {src111}"]
        if mem111 is not None and mem109 != mem111:
            notes.append(f"only in 109: {','.join(sorted(mem109 - mem111)) or '-'}; only in 111: {','.join(sorted(mem111 - mem109)) or '-'}")
        k = kvs.get(acc)
        kvs_ok = (k is not None and kvs_mem.get(acc, set()) == mem109 and k.get("description") == (e109[1] if e109 else None)
                  and k.get("name") == (e109[2] if e109 else None))
        notes.append(f"IPS kvs entries.json (labelled {kvs_label}): {'agrees' if kvs_ok else ('absent' if k is None else 'differs: ' + ','.join(sorted(kvs_mem.get(acc, set()) ^ mem109)))}")
        if e109 and name111 and e109[1] != name111:
            notes.append("name differs")
        notes.append(f"UniProt 2026_04 hsap+sscr proteins with xref: {xref.get(acc, 0)}")
        notes.append(f"InterProScan-109 output proteins (all species): {len(ips_n.get(acc, ()))}")
        rows.append({"accession": acc, "family": ";".join(fam[acc]), "in_109": in109, "in_111": in111,
                     "name_109": e109[1] if e109 else "", "name_111": name111,
                     "type_109": e109[3] if e109 else "", "type_111": (api[1] if api else (c["type"] if c else "")),
                     "member_signatures_109": ";".join(sorted(mem109)),
                     "member_signatures_111": (";".join(sorted(pf111[acc])) + " (Pfam only)") if acc in pf111 else ("" if mem111 is None else ";".join(sorted(mem111))),
                     "same_members": same, "note": " | ".join(notes)})
    # consequence of a member present only in 111.0: proteins matched by that signature in the 109.0 outputs
    # that did not receive the entry
    extra = {r["accession"]: set(r["note"].split("only in 111: ")[1].split(" |")[0].split(",")) - {"-"}
             for r in rows if "only in 111: " in r["note"]}
    if extra:
        sig_hits, ent_hits = defaultdict(set), defaultdict(set)
        allsig = set().union(*extra.values())
        for f in IPS_OUT:
            with gzip.open(f, "rt") as fh:
                for line in fh:
                    c = line.rstrip("\n").split("\t")
                    if len(c) > 11:
                        if c[4] in allsig:
                            sig_hits[c[4]].add((f.name, c[0]))
                        if c[11] in extra:
                            ent_hits[c[11]].add((f.name, c[0]))
        for r in rows:
            if r["accession"] in extra:
                for sgn in sorted(extra[r["accession"]]):
                    lost = sig_hits[sgn] - ent_hits[r["accession"]]
                    r["note"] += (f" | {sgn} (integrated only in 111.0): {len(sig_hits[sgn])} proteins matched in the 109.0 "
                                  f"outputs, {len(lost)} of them without {r['accession']}")
    cols = ["accession", "family", "in_109", "in_111", "name_109", "name_111", "type_109", "type_111",
            "member_signatures_109", "member_signatures_111", "same_members", "note"]
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    n = len(rows)
    print(f"H2 template release {rel}: {n_e} entries, {n_s} integrated signatures; libraries: {', '.join(libs.values())}")
    print(f"kvs databases.json labels InterPro {kvs_label}; config check release {v111}")
    print(f"{n} config accessions: in_109 yes {sum(r['in_109'] == 'yes' for r in rows)}; "
          f"in_111 yes {sum(r['in_111'] == 'yes' for r in rows)}; same_members yes "
          f"{sum(r['same_members'] == 'yes' for r in rows)}, no {sum(r['same_members'] == 'no' for r in rows)}, "
          f"n/a {sum(r['same_members'] == 'n/a' for r in rows)}; names differ "
          f"{sum('name differs' in r['note'] for r in rows)}; never in InterProScan output "
          f"{sum('output proteins (all species): 0' in r['note'] for r in rows)}")
    for acc in ("IPR048285", "IPR048286"):
        r = next((x for x in rows if x["accession"] == acc), None)
        if r:
            print(f"{acc}: in_109={r['in_109']} name_109='{r['name_109']}' members_109={r['member_signatures_109']} "
                  f"in_111={r['in_111']} same_members={r['same_members']}")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
