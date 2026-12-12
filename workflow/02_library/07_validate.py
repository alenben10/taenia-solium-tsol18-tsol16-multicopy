#!/usr/bin/env python3
"""Step 7: check invariants of the built library; writes manifests/library_validation.txt
and exits non-zero if any check fails."""
import csv
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import libcommon as lc  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append((name, bool(ok), detail))
    lc.log(("PASS " if ok else "FAIL ") + name + (f" ({detail})" if detail else ""))


def fasta_ids(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        return [l[1:].split(None, 1)[0] for l in fh if l.startswith(">")]


def main():
    controls = {c["accession"]: c for c in lc.load_controls()}
    astats = json.loads((lc.MANIFESTS / "library_assemble_stats.json").read_text())
    cstats = json.loads((lc.MANIFESTS / "library_cluster_stats.json").read_text())

    # manifest: every accepted download has received == expected
    bad = []
    with open(lc.QUERY_MANIFEST) as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            if r["kind"].startswith("download:") and not r["kind"].endswith("REJECTED"):
                if r["expected_count"] != r["received_count"]:
                    bad.append(r["query_id"])
    check("manifest: accepted downloads have received == expected", not bad, ",".join(bad))
    rels = set()
    with open(lc.QUERY_MANIFEST) as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            if r["uniprot_release"]:
                rels.add(r["uniprot_release"])
    check("manifest: single UniProt release", len(rels) == 1, ",".join(sorted(rels)))

    main_meta = {}
    with gzip.open(lc.DATA / "library_metadata.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            main_meta[r["accession"]] = r
    self_meta = {r["accession"]: r for r in lc.read_tsv(lc.DATA / "self_set_metadata.tsv")}
    check("metadata: main rows == assemble stats", len(main_meta) == astats["main"], f"{len(main_meta)}")
    check("metadata: no taxid 6204 in main library", all(r["taxid"] != str(lc.SELF_TAXID) for r in main_meta.values()))
    check("metadata: self set is all taxid 6204", all(r["taxid"] == str(lc.SELF_TAXID) for r in self_meta.values()), f"{len(self_meta)}")
    check("metadata: main and self disjoint", not (set(main_meta) & set(self_meta)))
    fa = fasta_ids(lc.DATA / "library_main.fasta.gz")
    check("fasta: library_main ids == metadata accessions", len(fa) == len(set(fa)) and set(fa) == set(main_meta))
    sfa = fasta_ids(lc.DATA / "self_set.fasta")
    check("fasta: self_set ids == self metadata", set(sfa) == set(self_meta) and len(sfa) == len(self_meta))
    badc = []
    for acc, c in controls.items():
        where = main_meta.get(acc) or self_meta.get(acc)
        ok = where is not None and where["is_control"] == "true" and where["primary_family"] == "taeniid_onco_antigen" \
            and where["taxid"] == c["expected_taxid"]
        if c["expected_taxid"] == str(lc.SELF_TAXID):
            ok = ok and acc in self_meta
        else:
            ok = ok and acc in main_meta
        if not ok:
            badc.append(acc)
    check(f"controls: all {len(controls)} present in the right set with expected taxid", not badc, ",".join(badc))
    check("metadata: every row has a route", all(r["routes"] for r in main_meta.values()))
    prim = Counter(r["primary_family"] for r in main_meta.values())
    check("metadata: primary family assigned (unassigned share < 1%)", prim.get("unassigned", 0) < 0.01 * len(main_meta),
          f"unassigned={prim.get('unassigned', 0)}")

    # nr100
    seen = Counter()
    prot = set()
    with gzip.open(lc.DATA / "library_nr100_groups.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            for a in r["member_accessions"].split(";"):
                seen[a] += 1
            if r["protected"] == "true":
                prot.add(r["rep_accession"])
    check("nr100: every main accession in exactly one identical-sequence group",
          set(seen) == set(main_meta) and max(seen.values()) == 1)
    flat = {a for a, r in main_meta.items() if r["taxon_group"].startswith("Platyhelminthes") or r["is_control"] == "true"}
    nr100_ids = fasta_ids(lc.DATA / "library_nr100.fasta.gz")
    check("nr100: fasta has one sequence per group", len(nr100_ids) == len(set(nr100_ids)) == cstats["nr100"]["unique_sequences"])

    for L in (90, 70, 50):
        mem = Counter()
        rep_of = {}
        reps = set()
        with gzip.open(lc.DATA / "clusters" / f"library_c{L}_members.tsv.gz", "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
                mem[r["member_accession"]] += 1
                rep_of[r["member_accession"]] = r["rep_accession"]
                reps.add(r["rep_accession"])
        check(f"c{L}: members cover every main accession exactly once", set(mem) == set(main_meta) and max(mem.values()) == 1)
        ids = fasta_ids(lc.DATA / "clusters" / f"library_c{L}.fasta.gz")
        check(f"c{L}: representative fasta == reps in members table", set(ids) == reps and len(ids) == len(reps),
              f"{len(ids)}")
        # every flatworm / control accession is represented by a protected rep that is identical to it
        badf = [a for a in flat if rep_of[a] not in prot]
        check(f"c{L}: flatworm/control sequences never absorbed into an unprotected representative", not badf,
              f"{len(badf)} violations")
        # protected reps represent only identical sequences
        nonflat_in_prot = [a for a, rp in rep_of.items() if rp in prot and a not in flat]
        check(f"c{L}: protected representatives absorb nothing but identical sequences",
              all(main_meta[a]["sequence_sha1"] == main_meta[rep_of[a]]["sequence_sha1"] for a in nonflat_in_prot),
              f"{len(nonflat_in_prot)} identical non-flatworm copies")
        idx = lc.DATA / "mmseqs" / f"library_c{L}.index"
        n_idx = sum(1 for _ in open(idx)) if idx.exists() else -1
        check(f"c{L}: mmseqs DB entries == representatives", n_idx == len(reps), f"{n_idx}")
    idx = lc.DATA / "mmseqs" / "self_set.index"
    n_idx = sum(1 for _ in open(idx)) if idx.exists() else -1
    check("self_set: mmseqs DB entries == self set", n_idx == len(self_meta), f"{n_idx}")

    with open(lc.MANIFESTS / "library_validation.txt", "w") as fh:
        fh.write(f"# library validation {lc.utcnow()}\n")
        for name, ok, detail in results:
            fh.write(f"{'PASS' if ok else 'FAIL'}\t{name}\t{detail}\n")
    if not all(ok for _, ok, _ in results):
        sys.exit("validation FAILED")
    lc.log("all validation checks passed")


if __name__ == "__main__":
    main()
