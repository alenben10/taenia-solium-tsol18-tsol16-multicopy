#!/usr/bin/env python3
"""Check every PMID cited in config/host_interface_families.tsv (key_reference '[PMID n]') and in the outgroup
README against PubMed (NCBI E-utilities esummary; generic user agent, no API key, no personal data).

    python -I workflow/14_host_interface/01_verify_references.py

For each PMID the first author, year, journal, volume and first page returned by PubMed are compared with the
citation text: author surname, year, volume and first page must all occur in the citation string.
Output: results/host_interface/reference_check.tsv (pmid, cited_in, citation_text, pubmed_first_author,
pubmed_year, pubmed_journal, pubmed_volume, pubmed_pages, pubmed_title, status = verified | MISMATCH | not_found).
Needs the network; re-running changes only if PubMed metadata change.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
import time
import unicodedata
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hilib  # noqa: E402

REPO = hilib.REPO
UA = "Mozilla/5.0 (compatible; generic-bioinformatics-client)"
EXTRA = {  # references used in the outgroup README / tree justification (not in the panel config)
    "23254933": "Simakov O et al. (2013) Nature 493:526", "22992520": "Zhang G et al. (2012) Nature 490:49",
    "24732282": "Hahn C et al. (2014) Genome Biol Evol 6:1105", "25887684": "Cwiklinski K et al. (2015) Genome Biol 16:71",
    "26212884": "Laumer CE et al. (2015) Curr Biol 25:2000", "25764302": "Laumer CE et al. (2015) eLife 4:e05503",
    "25866392": "Egger B et al. (2015) Curr Biol 25:1347", "24748651": "Struck TH et al. (2014) Mol Biol Evol 31:1833",
    "23485966": "Tsai IJ et al. (2013) Nature 496:57", "24013640": "Zheng H et al. (2013) Nat Genet 45:1168",
    "27653464": "Wang S et al. (2016) Nat Commun 7:12845",
}


def ascii(s: str) -> str:
    return unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower()


def main() -> int:
    cites = {}
    for r in hilib.read_tsv(REPO / "config/host_interface_families.tsv"):
        for part in r["key_reference"].split(";"):
            m = re.search(r"\[PMID (\d+)\]", part)
            if m:
                cites.setdefault(m.group(1), (part.strip(), set()))[1].add(f"panel:{r['family_id']}")
    for pmid, txt in EXTRA.items():
        cites.setdefault(pmid, (txt, set()))[1].add("outgroup_README")
    ids = ",".join(sorted(cites))
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={ids}"
    res = json.loads(subprocess.run(["curl", "-fsS", "-A", UA, "--retry", "5", "--retry-all-errors", url],
                                    check=True, capture_output=True, text=True, timeout=300).stdout)["result"]
    rows = []
    for pmid in sorted(cites, key=int):
        txt, where = cites[pmid]
        d = res.get(pmid)
        if not d or "error" in d:
            rows.append(dict(pmid=pmid, cited_in=";".join(sorted(where)), citation_text=txt, status="not_found"))
            continue
        au = d.get("sortfirstauthor", "")
        year = d.get("pubdate", "")[:4]
        vol, pages = d.get("volume", ""), d.get("pages", "")
        first_page = pages.split("-")[0]
        surname = au.split()[0] if au else ""
        ok = all(x and ascii(x) in ascii(txt) for x in (surname, year, vol)) and \
            (not first_page or ascii(first_page) in ascii(txt) or ascii(d.get("elocationid", "")) in ascii(txt))
        rows.append(dict(pmid=pmid, cited_in=";".join(sorted(where)), citation_text=txt, pubmed_first_author=au,
                         pubmed_year=year, pubmed_journal=d.get("source", ""), pubmed_volume=vol, pubmed_pages=pages,
                         pubmed_title=d.get("title", ""), status="verified" if ok else "MISMATCH"))
    cols = ["pmid", "cited_in", "citation_text", "pubmed_first_author", "pubmed_year", "pubmed_journal",
            "pubmed_volume", "pubmed_pages", "pubmed_title", "status"]
    hilib.write_tsv(REPO / "results/host_interface/reference_check.tsv", rows, cols)
    for r in rows:
        print(r["status"], r["pmid"], r["citation_text"])
    time.sleep(0.4)
    return 0 if all(r["status"] == "verified" for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
