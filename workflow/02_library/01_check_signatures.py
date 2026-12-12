#!/usr/bin/env python3
"""Step 1: validate every Pfam / InterPro accession in config/adhesion_families.tsv
against the InterPro REST API, and the config itself.

Writes manifests/library_signature_check.tsv (one row per family x accession)
and manifests/library_signature_versions.json (InterPro/Pfam/UniProt versions
reported by the InterPro API). Exits non-zero if any accession is missing /
obsolete, or if a Pfam is integrated into an InterPro entry that the same family
does not list (inconsistent definition), or if any legacy regex fails to compile.
"""
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import libcommon as lc  # noqa: E402

API = "https://www.ebi.ac.uk/interpro/api"


def fetch(acc: str):
    db = "pfam" if acc.startswith("PF") else "interpro"
    url = f"{API}/entry/{db}/{acc}"
    for attempt in range(5):
        try:
            d = lc.get_json(url)
            return url, d["metadata"] if d else None, None
        except lc.urllib.error.HTTPError as e:
            if e.code in (404, 410):
                return url, None, f"HTTP {e.code}"
            err = str(e)
        except Exception as e:  # noqa: BLE001
            err = str(e)
        time.sleep(5 * (attempt + 1))
    return url, None, err


def main():
    fams = lc.load_families()
    tiers = {"core_adhesion", "ecm", "junction_cytoplasmic", "legacy_not_adhesion"}
    problems = []
    for f in fams:
        if f["tier"] not in tiers:
            problems.append(f"{f['family_id']}: bad tier {f['tier']}")
        if f["b_route"] not in ("yes", "no"):
            problems.append(f"{f['family_id']}: bad b_route")
        if f["tier"] == "legacy_not_adhesion" and f["b_route"] == "yes":
            problems.append(f"{f['family_id']}: legacy_not_adhesion families must not select (b_route=no)")
        for a in f["pfam"]:
            if not re.fullmatch(r"PF\d{5}", a):
                problems.append(f"{f['family_id']}: malformed Pfam {a}")
        for a in f["interpro"]:
            if not re.fullmatch(r"IPR\d{6}", a):
                problems.append(f"{f['family_id']}: malformed InterPro {a}")
    # legacy keyword coverage
    legacy = lc.read_tsv(lc.LEGACY_TSV)
    fam_ids = {f["family_id"] for f in fams}
    for r in legacy:
        for fid in lc.split_multi(r["family_id"]):
            if fid not in fam_ids:
                problems.append(f"legacy keyword {r['legacy_keyword']} -> unknown family {fid}")
    if len(legacy) != 25:
        problems.append(f"expected 25 legacy keywords, found {len(legacy)}")

    versions = lc.get_json(f"{API}/")["databases"]
    vers = {k: {"version": versions[k]["version"], "releaseDate": versions[k].get("releaseDate")}
            for k in ("interpro", "pfam", "uniprot", "reviewed", "unreviewed") if k in versions}
    (lc.MANIFESTS / "library_signature_versions.json").write_text(json.dumps(vers, indent=2) + "\n")
    lc.log("InterPro API versions:", vers)

    out = lc.MANIFESTS / "library_signature_check.tsv"
    cols = ["family_id", "tier", "accession", "db", "status", "type", "short_name", "name",
            "integrated_into", "integration_listed_in_family", "url", "checked_utc"]
    rows = []
    cache = {}
    for f in fams:
        for acc in f["pfam"] + f["interpro"]:
            if acc not in cache:
                cache[acc] = fetch(acc)
            url, md, err = cache[acc]
            db = "pfam" if acc.startswith("PF") else "interpro"
            row = {"family_id": f["family_id"], "tier": f["tier"], "accession": acc, "db": db,
                   "url": url, "checked_utc": lc.utcnow()}
            if md is None:
                row.update(status=f"ERROR {err}")
                problems.append(f"{f['family_id']}: {acc} not retrievable ({err})")
            else:
                integ = md.get("integrated") or ""
                listed = ""
                if db == "pfam":
                    listed = "yes" if integ and integ in f["interpro"] else ("n/a" if not integ else "NO")
                    if listed == "NO":
                        problems.append(f"{f['family_id']}: {acc} integrated into {integ} which the family does not list")
                row.update(status="ok", type=md["type"], short_name=md["name"].get("short", ""),
                           name=md["name"].get("name", ""), integrated_into=integ,
                           integration_listed_in_family=listed)
            rows.append(row)
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    lc.log(f"wrote {out} ({len(rows)} rows, {len(cache)} distinct accessions)")
    if problems:
        for p in problems:
            lc.log("PROBLEM:", p)
        sys.exit(1)
    lc.log("all signatures verified")


if __name__ == "__main__":
    main()
