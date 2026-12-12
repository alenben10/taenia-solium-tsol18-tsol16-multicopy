#!/usr/bin/env python3
"""Step 2: count-only UniProtKB queries; decide whether route B must be restricted;
define the taxonomic partition used to download full records.

Outputs
  manifests/library_counts.tsv   every count (query id, query, n)
  data/library/plan.json         queries used by step 3 (A, B, C, union, partition)

Rule (design decision 2): if |A u B| > MAX_UNION (3,000,000) route B (not A) is
restricted to Swiss-Prot u reference-proteome entries.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import libcommon as lc  # noqa: E402

MAX_UNION = 3_000_000
B_RESTRICT = "(reviewed:true OR keyword:KW-1185)"
MAX_CHUNK = 900_000

# Taxonomic partition of the union for record downloads (mutually exclusive,
# exhaustive; verified by summing).  Further splits are applied when a part
# exceeds MAX_CHUNK.
PARTITION = [  # "{U}" is replaced by the union query
    ("bacteria_pseudomonadota", "({U}) AND taxonomy_id:2 AND taxonomy_id:1224"),
    ("bacteria_other", "({U}) AND taxonomy_id:2 NOT taxonomy_id:1224"),
    ("archaea", "({U}) AND taxonomy_id:2157"),
    ("viruses", "({U}) AND taxonomy_id:10239"),
    ("mammalia", "({U}) AND taxonomy_id:40674"),
    ("actinopterygii", "({U}) AND taxonomy_id:7898"),
    ("chordata_other", "({U}) AND taxonomy_id:7711 NOT taxonomy_id:40674 NOT taxonomy_id:7898"),
    ("arthropoda", "({U}) AND taxonomy_id:6656"),
    ("metazoa_other", "({U}) AND taxonomy_id:33208 NOT taxonomy_id:7711 NOT taxonomy_id:6656"),
    ("eukaryota_nonmetazoa", "({U}) AND taxonomy_id:2759 NOT taxonomy_id:33208"),
    ("unclassified_other", "({U}) NOT taxonomy_id:2 NOT taxonomy_id:2157 NOT taxonomy_id:10239 NOT taxonomy_id:2759"),
]


def main():
    up = lc.UniProt(step="02_count")
    fams = lc.load_families()
    controls = lc.load_controls()
    legacy = lc.read_tsv(lc.LEGACY_TSV)
    rows = []

    def cnt(qid, q, note=""):
        n = up.count(q, qid, note=note)
        rows.append((qid, q, n, note))
        lc.log(f"{qid:45s} {n:>12,d}")
        return n

    cnt("uniprotkb_total", "*")
    cnt("swissprot_total", "reviewed:true")

    a_queries = {f["family_id"]: f["name_query"] for f in fams if f["name_query"]}
    b_pfams = lc.b_route_pfams(fams)

    for fid, q in a_queries.items():
        cnt(f"A_{fid}", q, "route A name query")
    for p in b_pfams:
        cnt(f"B_{p}", f"xref:pfam-{p}", "route B Pfam")
    for f in fams:  # per-family domain counts (Pfam only; info, incl. non-selecting families)
        if f["pfam"]:
            cnt(f"F_{f['family_id']}_pfam", lc.or_join([f"xref:pfam-{p}" for p in f["pfam"]]),
                "family Pfam count (UniProtKB-wide)")

    A = lc.or_join(list(a_queries.values()))
    B = lc.or_join([f"xref:pfam-{p}" for p in b_pfams])
    nA = cnt("A_union", A)
    nB = cnt("B_union", B)
    AB = f"({A}) OR ({B})"
    nAB = cnt("AB_union", AB)
    restricted = nAB > MAX_UNION
    if restricted:
        B_used = f"({B}) AND {B_RESTRICT}"
        nBr = cnt("B_union_restricted", B_used)
        AB_used = f"({A}) OR ({B_used})"
        nAB_used = cnt("AB_union_restricted", AB_used)
        if nAB_used > MAX_UNION:
            lc.log("WARNING: even with B restricted the union exceeds the threshold; proceeding (A is never restricted)")
    else:
        B_used, AB_used, nAB_used = B, AB, nAB
        cnt("B_union_restricted_info", f"({B}) AND {B_RESTRICT}", "information only (not applied)")
    cnt("AB_used_selfTaxid6204", f"({AB_used}) AND taxonomy_id:{lc.SELF_TAXID}")
    cnt("AB_used_platyhelminthes", f"({AB_used}) AND taxonomy_id:6157")

    # legacy comparison (verbatim 2024 keyword as a phrase vs corrected query)
    for r in legacy:
        kw = r["legacy_keyword"].replace(" ", "_")
        cnt(f"L_verbatim_{kw}", r["verbatim_query"], "2024 keyword verbatim (phrase)")
        cnt(f"L_corrected_{kw}", r["corrected_query"], "corrected keyword query")

    # partition of the union for full-record downloads
    parts = []
    total = 0
    for pid, pq in PARTITION:
        q = pq.replace("{U}", AB_used)
        n = cnt(f"P_{pid}", q, "partition of union")
        if n > MAX_CHUNK:
            lc.log(f"ERROR: partition {pid} has {n} > {MAX_CHUNK}; refine PARTITION in 02_count_queries.py")
            sys.exit(2)
        parts.append({"id": pid, "query": q, "count": n})
        total += n
    if total != nAB_used:
        lc.log(f"ERROR: partition sum {total} != union {nAB_used}; partition not exhaustive/exclusive")
        sys.exit(2)

    c_query = " OR ".join(f"accession:{c['accession']}" for c in controls)
    nC = cnt("C_controls", c_query)
    if nC != len(controls):
        lc.log(f"ERROR: {len(controls)} control accessions but {nC} found")
        sys.exit(2)

    plan = {
        "uniprot_release": up.pinned,
        "max_union": MAX_UNION,
        "b_restricted": restricted,
        "b_restriction_clause": B_RESTRICT if restricted else None,
        "counts": {"A": nA, "B": nB, "AB": nAB, "AB_used": nAB_used},
        "A_queries": {f"A_{k}": v for k, v in a_queries.items()},
        "B_queries": {f"B_{p}": (f"(xref:pfam-{p}) AND {B_RESTRICT}" if restricted else f"xref:pfam-{p}")
                      for p in b_pfams},
        "C_query": c_query,
        "A_union": A,
        "B_union_used": B_used,
        "AB_union_used": AB_used,
        "partition": parts,
    }
    lc.plan_path().write_text(json.dumps(plan, indent=2) + "\n")
    out = lc.MANIFESTS / "library_counts.tsv"
    with open(out, "w") as fh:
        fh.write("query_id\tcount\tnote\tquery\n")
        for qid, q, n, note in rows:
            fh.write(f"{qid}\t{n}\t{note}\t{q}\n")
    lc.log(f"A={nA:,} B={nB:,} AuB={nAB:,} restricted={restricted} used={nAB_used:,}")


if __name__ == "__main__":
    main()
