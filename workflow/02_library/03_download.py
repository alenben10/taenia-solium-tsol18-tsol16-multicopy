#!/usr/bin/env python3
"""Step 3: download, verified by count.

  * per-query accession lists (route A name queries, route B Pfam queries,
    route C controls) -> data/library/queries/<query_id>.acc.txt.gz
  * full records (TSV incl. sequence) of the union A u B, in a taxonomic
    partition -> data/library/records/P_<part>.tsv.gz
  * full records of the controls -> data/library/records/C_controls.tsv.gz

Every download is streamed (gzip), retried, and accepted only if the number of
records received equals x-total-results of the same query issued immediately
before and after the download. Finally the accession set of the partitioned
record files must equal the union of the per-query accession lists.

Re-running skips files already accepted in manifests/library_queries.tsv whose
sha256 still matches (use --force to re-download everything).
"""
import argparse
import gzip
import json
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import libcommon as lc  # noqa: E402

QDIR = lc.DATA / "queries"
RDIR = lc.DATA / "records"


def job_list(plan):
    jobs = []
    for qid, q in list(plan["A_queries"].items()) + list(plan["B_queries"].items()):
        jobs.append((qid, q, QDIR / f"{qid}.acc.txt.gz", "list", None))
    jobs.append(("C_controls", plan["C_query"], QDIR / "C_controls.acc.txt.gz", "list", None))
    jobs.append(("C_controls_records", plan["C_query"], RDIR / "C_controls.tsv.gz", "tsv", lc.RECORD_FIELDS))
    # largest record partitions first
    for p in sorted(plan["partition"], key=lambda p: -p["count"]):
        if p["count"] == 0:
            continue
        jobs.append((f"P_{p['id']}", p["query"], RDIR / f"P_{p['id']}.tsv.gz", "tsv", lc.RECORD_FIELDS))
    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    plan = lc.load_plan()
    up = lc.UniProt(step="03_download")
    if plan["uniprot_release"] != up.pinned:
        sys.exit(f"plan.json was made for {plan['uniprot_release']} but pinned release is {up.pinned}")
    done = up.manifest.verified_outputs()
    jobs = []
    for qid, q, out, fmt, fields in job_list(plan):
        rel = lc.relpath(out)
        if not args.force and out.exists() and done.get(rel) == lc.sha256_file(out):
            lc.log(f"skip {qid} (already verified)")
            continue
        jobs.append((qid, q, out, fmt, fields))
    lc.log(f"{len(jobs)} downloads to do")

    failures = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(up.download, q, qid, out, fmt, fields): qid for qid, q, out, fmt, fields in jobs}
        for f in as_completed(futs):
            try:
                f.result()
            except lc.ReleaseChanged:
                raise
            except Exception as e:  # noqa: BLE001
                failures.append((futs[f], str(e)))
                lc.log(f"FAILED {futs[f]}: {e}")
    if failures:
        sys.exit(f"{len(failures)} downloads failed: {failures}")

    # consistency: partition records == union of per-query lists
    union = set()
    per_query = {}
    for qid in list(plan["A_queries"]) + list(plan["B_queries"]):
        accs = lc.read_accession_list(QDIR / f"{qid}.acc.txt.gz")
        per_query[qid] = len(accs)
        union.update(accs)
    rec = set()
    dup = 0
    for p in plan["partition"]:
        path = RDIR / f"P_{p['id']}.tsv.gz"
        if p["count"] == 0:
            continue
        with gzip.open(path, "rt") as fh:
            next(fh)
            for line in fh:
                a = line.split("\t", 1)[0]
                if a in rec:
                    dup += 1
                rec.add(a)
    ctrl = set(lc.read_accession_list(QDIR / "C_controls.acc.txt.gz"))
    check = {
        "union_of_query_lists": len(union),
        "partition_records": len(rec),
        "duplicate_accessions_across_partitions": dup,
        "in_lists_not_records": len(union - rec),
        "in_records_not_lists": len(rec - union),
        "expected_AB_used": plan["counts"]["AB_used"],
        "controls": len(ctrl),
        "controls_already_in_AB": len(ctrl & rec),
        "per_query_counts": per_query,
    }
    (lc.MANIFESTS / "library_download_check.json").write_text(json.dumps(check, indent=2) + "\n")
    ok = (union == rec and dup == 0 and len(rec) == plan["counts"]["AB_used"])
    lc.log(json.dumps({k: v for k, v in check.items() if k != "per_query_counts"}))
    if not ok:
        sys.exit("CONSISTENCY CHECK FAILED: record partitions do not match the per-query accession lists")
    lc.log("download consistency check passed")


if __name__ == "__main__":
    main()
