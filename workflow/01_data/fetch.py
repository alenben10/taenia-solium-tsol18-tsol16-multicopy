#!/usr/bin/env python3
"""Idempotent, checksum-verified downloader for the adhesome v2 input data.

Run with an isolated interpreter (downloaded files are untrusted data):
    python -I workflow/01_data/fetch.py workflow/01_data/sources.tsv [--only GROUP ...]

For every row of the plan (TSV: group, species_tag, url, dest, checksum_type,
checksum_url, release):
  * the publisher's checksum file is (re)fetched and the expected md5 parsed;
  * if `dest` exists it is NOT trusted: its md5 is recomputed and compared;
  * otherwise (or on mismatch) the file is downloaded with curl to
    `<dest>.part` (resume with -C -, retries), verified, then atomically renamed;
  * where no published checksum exists, gzip integrity + remote size are checked;
  * every outcome is appended to manifests/data_fetch_log.tsv.
Exit status is non-zero if any file could not be verified.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import os
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
LOG = REPO / "manifests" / "data_fetch_log.tsv"
UA = "Mozilla/5.0 (compatible; generic-bioinformatics-client)"
LOG_COLS = ["timestamp_utc", "group", "species_tag", "dest", "url", "release",
            "bytes", "md5", "expected_md5", "checksum_source", "checksum_status", "action"]


def utcnow() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def md5sum(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def curl(url: str, out: Path, resume: bool = True) -> None:
    cmd = ["curl", "-fsSL", "-A", UA, "--retry", "8", "--retry-delay", "10",
           "--retry-all-errors", "--connect-timeout", "60",
           "--speed-limit", "1024", "--speed-time", "120", "-o", str(out)]
    if resume:
        cmd[1:1] = ["-C", "-"]
    cmd.append(url)
    subprocess.run(cmd, check=True)


def fetch_small(url: str, dest: Path, attempts: int = 6) -> Path:
    """Fetch a small (checksum/metadata) file fresh, atomically."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    for i in range(attempts):
        try:
            if tmp.exists():
                tmp.unlink()
            curl(url, tmp, resume=False)
            os.replace(tmp, dest)
            return dest
        except subprocess.CalledProcessError as e:
            print(f"  [retry {i+1}/{attempts}] {url}: {e}", file=sys.stderr)
            time.sleep(15 * (i + 1))
    raise RuntimeError(f"could not fetch {url}")


def remote_size(url: str) -> int | None:
    try:
        r = subprocess.run(["curl", "-sIL", "-A", UA, "--retry", "5", "--retry-all-errors", url],
                           check=True, capture_output=True, text=True, timeout=300)
    except Exception:
        return None
    sizes = re.findall(r"(?im)^content-length:\s*(\d+)", r.stdout)
    return int(sizes[-1]) if sizes else None


_ck_memo: dict[str, Path] = {}


def checksum_file(ck_url: str, dest: Path) -> Path:
    """Fetch a publisher checksum file once per run into data/<category>/checksums/."""
    if ck_url not in _ck_memo:
        rel = dest.resolve().relative_to(REPO / "data")
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", ck_url.split("://", 1)[-1])
        cdest = fetch_small(ck_url, REPO / "data" / rel.parts[0] / "checksums" / safe)
        _ck_memo[ck_url] = cdest
        log({"timestamp_utc": utcnow(), "group": "checksum_file", "species_tag": "",
             "dest": str(cdest.relative_to(REPO)), "url": ck_url, "release": "", "bytes": cdest.stat().st_size,
             "md5": md5sum(cdest), "expected_md5": "", "checksum_source": "publisher checksum list (fetched fresh)",
             "checksum_status": "n/a", "action": "downloaded"})
    return _ck_memo[ck_url]


def expected_md5(ck_type: str, ck_url: str, url: str, dest: Path) -> str | None:
    if ck_type in ("", "none"):
        return None
    fname = url.rstrip("/").rsplit("/", 1)[-1]
    path = checksum_file(ck_url, dest)
    if ck_type in ("ncbi_md5file", "pfam_md5", "wbps_checksums"):
        # "<md5>  <path>" lines; match on basename
        for line in path.read_text(errors="replace").splitlines():
            parts = line.split()
            if len(parts) >= 2 and parts[-1].rsplit("/", 1)[-1] == fname:
                if re.fullmatch(r"[0-9a-f]{32}", parts[0]):
                    return parts[0]
        raise KeyError(f"{fname} not listed in {ck_url}")
    if ck_type == "uniprot_metalink":
        ns = {"m": "http://www.metalinker.org/"}
        root = ET.parse(path).getroot()
        for f in root.iter("{http://www.metalinker.org/}file"):
            if f.get("name") == fname:
                h = f.find(".//m:hash[@type='md5']", ns)
                if h is not None:
                    return h.text.strip()
        raise KeyError(f"{fname} not listed in {ck_url}")
    raise ValueError(f"unknown checksum type {ck_type}")


def gzip_ok(path: Path) -> bool:
    if not path.name.endswith(".gz"):
        return True
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(1 << 22):
                pass
        return True
    except Exception:
        return False


def log(row: dict) -> None:
    LOG.parent.mkdir(parents=True, exist_ok=True)
    new = not LOG.exists()
    with open(LOG, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=LOG_COLS, delimiter="\t", lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in LOG_COLS})


def process(rec: dict) -> bool:
    url, dest = rec["url"], REPO / rec["dest"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    ck_type, ck_url = rec.get("checksum_type", ""), rec.get("checksum_url", "")
    try:
        exp = expected_md5(ck_type, ck_url, url, dest)
    except Exception as e:  # checksum source unreachable / file not listed
        print(f"  WARNING: no published md5 for {url}: {e}", file=sys.stderr)
        exp = None
        ck_url = f"UNAVAILABLE ({e})"
    base = dict(group=rec["group"], species_tag=rec["species_tag"], dest=rec["dest"],
                url=url, release=rec.get("release", ""), expected_md5=exp or "",
                checksum_source=ck_url or "none")
    rsize = None if exp else remote_size(url)

    def verify(p: Path) -> tuple[bool, str, str]:
        m = md5sum(p)
        if exp:
            return (m == exp, m, "match" if m == exp else "MISMATCH")
        okz = gzip_ok(p)
        oks = rsize is None or p.stat().st_size == rsize
        return (okz and oks, m, f"no_published_md5;gzip_ok={okz};size_ok={oks if rsize else 'unknown'}")

    if dest.exists():
        ok, m, status = verify(dest)
        if ok:
            print(f"  ok (verified existing) {rec['dest']}")
            log({**base, "timestamp_utc": utcnow(), "bytes": dest.stat().st_size, "md5": m,
                 "checksum_status": status, "action": "verified_existing"})
            return True
        print(f"  existing file failed verification ({status}); re-downloading {rec['dest']}")
    part = dest.with_name(dest.name + ".part")
    for attempt in range(3):
        try:
            if attempt > 0 and part.exists():
                part.unlink()  # a corrupt partial must not be resumed again
            curl(url, part, resume=True)
        except subprocess.CalledProcessError as e:
            print(f"  curl failed (attempt {attempt+1}/3): {e}", file=sys.stderr)
            time.sleep(30 * (attempt + 1))
            continue
        ok, m, status = verify(part)
        if ok:
            os.replace(part, dest)
            print(f"  downloaded + verified {rec['dest']} ({status})")
            log({**base, "timestamp_utc": utcnow(), "bytes": dest.stat().st_size, "md5": m,
                 "checksum_status": status, "action": "downloaded"})
            return True
        print(f"  verification failed after download ({status})", file=sys.stderr)
    log({**base, "timestamp_utc": utcnow(), "bytes": "", "md5": "",
         "checksum_status": "FAILED", "action": "failed"})
    return False


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("plan")
    ap.add_argument("--only", nargs="*", help="restrict to these groups")
    a = ap.parse_args()
    with open(a.plan) as fh:
        rows = [r for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")]
    if a.only:
        rows = [r for r in rows if r["group"] in a.only]
    failed = []
    for r in rows:
        print(f"[{r['group']}/{r['species_tag']}] {r['url']}")
        if not process(r):
            failed.append(r["dest"])
    if failed:
        print("FAILED:\n  " + "\n  ".join(failed), file=sys.stderr)
        return 1
    print(f"All {len(rows)} files verified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
