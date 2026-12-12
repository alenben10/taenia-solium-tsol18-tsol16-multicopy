#!/usr/bin/env python3
"""Write manifests/data_manifest.tsv: one row per file under the data-layer directories.

    python -I workflow/01_data/make_manifest.py

Downloaded files take their URL / release / published md5 / retrieval time from
manifests/data_fetch_log.tsv (retrieval time = the 'downloaded' event whose md5 equals
the file's current md5). Derived files (proteomes, cleaned genomes, decompressed HMMs)
are labelled with the script that produced them. md5 and sha256 are always recomputed.
"""
import csv
import datetime as dt
import gzip
import hashlib
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DIRS = ["data/genomes", "data/annotation", "data/proteomes", "data/pfam"]
LOG = REPO / "manifests" / "data_fetch_log.tsv"
OUT = REPO / "manifests" / "data_manifest.tsv"
FASTA_EXT = (".fa", ".fna", ".faa", ".fasta", ".fa.gz", ".fna.gz", ".faa.gz", ".fasta.gz")
DERIVED = {
    ".longest_isoform.faa": "workflow/01_data/build_proteomes.py",
    ".gene_map.tsv": "workflow/01_data/build_proteomes.py",
    ".flagged.tsv": "workflow/01_data/build_proteomes.py",
    ".crosswalk.tsv": "workflow/01_data/crosswalk_tsol.py",
    ".fcs_clean.fna.gz": "workflow/01_data/fcs_clean.py",
    ".fcs_actions.tsv": "workflow/01_data/fcs_clean.py",
    "Pfam-A.hmm": "workflow/05_domains/pfam_scan.py (gunzip of Pfam-A.hmm.gz)",
    "Pfam-A.hmm.source_md5": "workflow/05_domains/pfam_scan.py",
}
COLS = ["local_path", "kind", "source_url", "source_release", "bytes", "md5", "published_md5",
        "md5_matches_published", "sha256", "n_sequences", "total_residues_or_bases",
        "retrieval_timestamp_utc", "produced_by"]


def hashes(p):
    m, s = hashlib.md5(), hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            m.update(chunk)
            s.update(chunk)
    return m.hexdigest(), s.hexdigest()


def fasta_stats(p):
    op = gzip.open if p.name.endswith(".gz") else open
    n = tot = 0
    with op(p, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
            else:
                tot += len(line.strip())
    return n, tot


def hmm_stats(p):
    op = gzip.open if p.name.endswith(".gz") else open
    n = 0
    with op(p, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("NAME  "):
                n += 1
    return n, ""


def main():
    log = []
    if LOG.exists():
        with open(LOG) as fh:
            log = list(csv.DictReader(fh, delimiter="\t"))
    rows = []
    for d in DIRS:
        for p in sorted((REPO / d).rglob("*")):
            if not p.is_file() or p.name.endswith((".part", ".tmp")) or p.name.startswith("."):
                continue
            rel = str(p.relative_to(REPO))
            md5, sha = hashes(p)
            ev = [r for r in log if r["dest"] == rel]
            row = dict(local_path=rel, bytes=p.stat().st_size, md5=md5, sha256=sha, n_sequences="",
                       total_residues_or_bases="", source_url="", source_release="", published_md5="",
                       md5_matches_published="", retrieval_timestamp_utc="", produced_by="")
            if ev:
                last = ev[-1]
                got = [r for r in ev if r["action"] == "downloaded" and r["md5"] == md5] or \
                      [r for r in ev if r["md5"] == md5]
                row.update(kind="publisher_checksum_file" if last["group"] == "checksum_file" else "download",
                           source_url=last["url"], source_release=last["release"],
                           published_md5=last["expected_md5"] or "none_published",
                           md5_matches_published=("yes" if last["expected_md5"] == md5 else "NO")
                           if last["expected_md5"] else "n/a",
                           retrieval_timestamp_utc=got[0]["timestamp_utc"] if got else "UNKNOWN",
                           produced_by="workflow/01_data/fetch.py")
            else:
                prod = next((v for k, v in DERIVED.items() if p.name.endswith(k)), "")
                row.update(kind="derived" if prod else "other", produced_by=prod or "unknown",
                           retrieval_timestamp_utc=dt.datetime.fromtimestamp(p.stat().st_mtime, dt.timezone.utc)
                           .strftime("%Y-%m-%dT%H:%M:%SZ") + " (created)")
            if p.name.endswith(FASTA_EXT):
                row["n_sequences"], row["total_residues_or_bases"] = fasta_stats(p)
            elif p.name in ("Pfam-A.hmm", "Pfam-A.hmm.gz"):
                row["n_sequences"], _ = hmm_stats(p)
            rows.append(row)
            print(rel, file=sys.stderr)
    tmp = OUT.with_suffix(".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    os.replace(tmp, OUT)
    bad = [r["local_path"] for r in rows if r["md5_matches_published"] == "NO"]
    print(f"{len(rows)} files; {sum(r['md5_matches_published']=='yes' for r in rows)} match published md5; "
          f"{len(bad)} mismatches {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
