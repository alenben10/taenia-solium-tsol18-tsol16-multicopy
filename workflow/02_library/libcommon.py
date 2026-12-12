"""Shared helpers for the 02_library workflow (stdlib only).

* UniProt REST client with retries, release pinning and a provenance manifest.
* Streamed, compressed downloads that are verified by record count.
* Config readers.

All downloaded content is treated as untrusted *data*: it is only parsed as
TSV / text, never executed.
"""
from __future__ import annotations

import csv
import datetime as _dt
import gzip
import hashlib
import json
import os
import re
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CONFIG_FAMILIES = REPO / "config" / "adhesion_families.tsv"
WF = Path(__file__).resolve().parent
CONTROLS_TSV = WF / "positive_controls.tsv"
LEGACY_TSV = WF / "legacy_keywords_2024.tsv"
DATA = REPO / "data" / "library"
MANIFESTS = REPO / "manifests"
QUERY_MANIFEST = MANIFESTS / "library_queries.tsv"
RELEASE_PIN = DATA / "uniprot_release.json"

UA = "generic-protein-library-builder/1.0 (python-urllib)"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
SELF_TAXID = 6204  # Taenia solium

# Fields downloaded for every library record.
RECORD_FIELDS = [
    "accession", "id", "reviewed", "protein_name", "gene_primary",
    "protein_existence", "sequence_version", "organism_name", "organism_id",
    "lineage_ids", "length", "xref_pfam", "xref_interpro", "ft_signal",
    "cc_subcellular_location", "sequence",
]

MANIFEST_COLS = [
    "utc_timestamp", "step", "query_id", "kind", "url", "uniprot_release",
    "http_status", "expected_count", "received_count", "output_file",
    "sha256", "attempts", "note",
]

csv.field_size_limit(sys.maxsize)


def utcnow() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(*a):
    print(f"[{utcnow()}]", *a, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------
# config
# --------------------------------------------------------------------------
def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
    return rows


def split_multi(s: str) -> list[str]:
    return [x.strip() for x in (s or "").split(";") if x.strip()]


def load_families() -> list[dict]:
    rows = read_tsv(CONFIG_FAMILIES)
    for r in rows:
        r["precedence"] = int(r["precedence"])
        r["pfam"] = split_multi(r["pfam_accessions"])
        r["interpro"] = split_multi(r["interpro_accessions"])
        r["legacy"] = split_multi(r["legacy_keyword"])
        r["regex"] = re.compile(r["legacy_regex"], re.I) if r["legacy_regex"] else None
    rows.sort(key=lambda r: r["precedence"])
    ids = [r["family_id"] for r in rows]
    assert len(ids) == len(set(ids)), "duplicate family_id"
    return rows


def b_route_pfams(families: list[dict]) -> list[str]:
    out = []
    for f in families:
        if f["b_route"] == "yes":
            for p in f["pfam"]:
                if p not in out:
                    out.append(p)
    return out


def load_controls() -> list[dict]:
    return read_tsv(CONTROLS_TSV)


def or_join(clauses: list[str]) -> str:
    return " OR ".join(f"({c})" for c in clauses)


def plan_path() -> Path:
    return DATA / "plan.json"


def load_plan() -> dict:
    with open(plan_path()) as fh:
        return json.load(fh)


# --------------------------------------------------------------------------
# HTTP
# --------------------------------------------------------------------------
class ReleaseChanged(RuntimeError):
    pass


class DownloadError(RuntimeError):
    pass


def _open(url: str, timeout: int = 600):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept-Encoding": "identity"})
    return urllib.request.urlopen(req, timeout=timeout)


def http_get(url: str, retries: int = 6, timeout: int = 600):
    """Open URL with retries on transient errors; returns the response object."""
    last = None
    for attempt in range(1, retries + 1):
        try:
            return _open(url, timeout=timeout), attempt
        except urllib.error.HTTPError as e:  # 4xx are not retried except 429
            last = e
            if e.code not in (429, 500, 502, 503, 504):
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
            last = e
        wait = min(300, 10 * 2 ** (attempt - 1))
        log(f"  transient error ({last}); retry {attempt}/{retries} in {wait}s")
        time.sleep(wait)
    raise DownloadError(f"giving up on {url}: {last}")


def get_json(url: str):
    r, _ = http_get(url, timeout=120)
    with r:
        body = r.read()
    if not body.strip():
        return None
    return json.loads(body)


class Manifest:
    def __init__(self, path: Path = QUERY_MANIFEST):
        self.path = path
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            with open(path, "w") as fh:
                fh.write("\t".join(MANIFEST_COLS) + "\n")

    _lock = threading.Lock()

    def add(self, **kw):
        row = {c: str(kw.get(c, "")) for c in MANIFEST_COLS}
        for c in row:
            row[c] = row[c].replace("\t", " ").replace("\n", " ")
        with self._lock, open(self.path, "a") as fh:
            fh.write("\t".join(row[c] for c in MANIFEST_COLS) + "\n")

    def verified_outputs(self) -> dict:
        """{output_file: sha256} of downloads previously accepted (received == expected)."""
        ok = {}
        with open(self.path) as fh:
            for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
                if r["kind"].startswith("download:") and not r["kind"].endswith("REJECTED") and r["sha256"]:
                    ok[r["output_file"]] = r["sha256"]
        return ok


class UniProt:
    """UniProtKB REST client pinned to one release."""

    def __init__(self, step: str, manifest: Manifest | None = None):
        self.step = step
        self.manifest = manifest or Manifest()
        self.pinned = None
        if RELEASE_PIN.exists():
            self.pinned = json.loads(RELEASE_PIN.read_text())["release"]

    def _check_release(self, headers):
        rel = headers.get("x-uniprot-release")
        if rel is None:
            raise DownloadError("response lacks X-UniProt-Release header")
        if self.pinned is None:
            DATA.mkdir(parents=True, exist_ok=True)
            RELEASE_PIN.write_text(json.dumps({
                "release": rel,
                "release_date": headers.get("x-uniprot-release-date"),
                "pinned_at_utc": utcnow(),
            }, indent=2) + "\n")
            self.pinned = rel
            log(f"pinned UniProt release {rel}")
        elif rel != self.pinned:
            raise ReleaseChanged(
                f"UniProt release changed from pinned {self.pinned} to {rel}. ABORTING. "
                "Delete data/library/ and manifests/library_queries.tsv and re-run the workflow end to end.")
        return rel

    @staticmethod
    def search_url(query: str, **params) -> str:
        p = {"query": query}
        p.update(params)
        return f"{UNIPROT}/search?" + urllib.parse.urlencode(p, quote_via=urllib.parse.quote)

    @staticmethod
    def stream_url(query: str, **params) -> str:
        p = {"query": query}
        p.update(params)
        return f"{UNIPROT}/stream?" + urllib.parse.urlencode(p, quote_via=urllib.parse.quote)

    def count(self, query: str, query_id: str, note: str = "") -> int:
        url = self.search_url(query, size=0)
        r, attempts = http_get(url, timeout=300)
        with r:
            r.read()
            rel = self._check_release(r.headers)
            n = int(r.headers["x-total-results"])
            status = r.status
        self.manifest.add(utc_timestamp=utcnow(), step=self.step, query_id=query_id, kind="count",
                          url=url, uniprot_release=rel, http_status=status, expected_count=n,
                          received_count="", output_file="", sha256="", attempts=attempts, note=note)
        return n

    def download(self, query: str, query_id: str, out: Path, fmt: str, fields: list[str] | None = None,
                 max_tries: int = 4, note: str = "") -> int:
        """Stream query results (gzip) to `out`; verify received == expected.

        expected = x-total-results of a size=0 search issued immediately before
        (and re-checked after) the stream. fmt: 'list' (accessions) or 'tsv'.
        Falls back to cursor pagination if the stream keeps failing.
        """
        out.parent.mkdir(parents=True, exist_ok=True)
        params = {"format": fmt, "compressed": "true"}
        if fields:
            params["fields"] = ",".join(fields)
        url = self.stream_url(query, **params)
        tmp = out.with_suffix(out.suffix + ".part")
        last_err = None
        for attempt in range(1, max_tries + 1):
            expected = self.count(query, query_id + ":expected", note="pre-download count")
            method = "stream"
            try:
                if attempt < max_tries:
                    status, rel = self._stream_to(url, tmp)
                else:  # last resort: cursor pagination (small pages, per-page retries)
                    method = "paginate"
                    status, rel = self._paginate_to(query, fmt, fields, tmp)
                received = count_records(tmp, fmt)
            except (DownloadError, OSError, EOFError, urllib.error.URLError, gzip.BadGzipFile) as e:
                last_err = e
                log(f"  {query_id}: attempt {attempt} failed: {e}")
                time.sleep(30 * attempt)
                continue
            expected_after = self.count(query, query_id + ":expected_after", note="post-download count")
            if received == expected == expected_after:
                os.replace(tmp, out)
                sha = sha256_file(out)
                self.manifest.add(utc_timestamp=utcnow(), step=self.step, query_id=query_id,
                                  kind=f"download:{fmt}:{method}", url=url, uniprot_release=rel,
                                  http_status=status, expected_count=expected, received_count=received,
                                  output_file=relpath(out), sha256=sha, attempts=attempt, note=note)
                log(f"  {query_id}: OK {received} records -> {out.name}")
                return received
            last_err = DownloadError(
                f"{query_id}: count mismatch received={received} expected={expected} expected_after={expected_after}")
            log(f"  {last_err}; retrying")
            self.manifest.add(utc_timestamp=utcnow(), step=self.step, query_id=query_id,
                              kind=f"download:{fmt}:{method}:REJECTED", url=url, uniprot_release=rel,
                              http_status=status, expected_count=expected, received_count=received,
                              output_file="", sha256="", attempts=attempt, note="short/long read rejected")
            time.sleep(30 * attempt)
        if tmp.exists():
            tmp.unlink()
        raise DownloadError(f"{query_id}: failed after {max_tries} attempts: {last_err}")

    def _stream_to(self, url: str, tmp: Path):
        r, _ = http_get(url, retries=4, timeout=900)
        with r:
            rel = self._check_release(r.headers)
            status = r.status
            with open(tmp, "wb") as fh:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    fh.write(chunk)
        return status, rel

    def _paginate_to(self, query: str, fmt: str, fields, tmp: Path):
        params = {"format": fmt, "size": 500}
        if fields:
            params["fields"] = ",".join(fields)
        url = self.search_url(query, **params)
        first = True
        status = rel = None
        with gzip.open(tmp, "wt") as out:
            while url:
                r, _ = http_get(url, retries=8, timeout=300)
                with r:
                    rel = self._check_release(r.headers)
                    status = r.status
                    text = r.read().decode("utf-8")
                    link = r.headers.get("Link", "")
                lines = text.splitlines(keepends=True)
                if fmt == "tsv" and not first and lines:
                    lines = lines[1:]
                out.writelines(lines)
                first = False
                m = re.search(r'<([^>]+)>;\s*rel="next"', link)
                url = m.group(1) if m else None
        return status, rel


def count_records(path: Path, fmt: str) -> int:
    n = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.strip():
                n += 1
    if fmt == "tsv":
        n -= 1  # header
    return n


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_accession_list(path: Path) -> list[str]:
    with gzip.open(path, "rt") as fh:
        return [l.strip() for l in fh if l.strip()]


# --------------------------------------------------------------------------
# taxonomy
# --------------------------------------------------------------------------
TAXON_GROUPS = [
    # (group label, test on set of lineage taxids), evaluated in order
    ("Bacteria", lambda s: 2 in s),
    ("Archaea", lambda s: 2157 in s),
    ("Viruses", lambda s: 10239 in s),
    ("Fungi", lambda s: 4751 in s),
    ("Viridiplantae", lambda s: 33090 in s),
    ("Chordata-Mammalia", lambda s: 40674 in s),
    ("Chordata-other", lambda s: 7711 in s),
    ("Arthropoda", lambda s: 6656 in s),
    ("Nematoda", lambda s: 6231 in s),
    ("Platyhelminthes-Cestoda", lambda s: 6199 in s),
    ("Platyhelminthes-other", lambda s: 6157 in s),
    ("other Metazoa", lambda s: 33208 in s),
    ("other non-metazoan eukaryote", lambda s: 2759 in s),
]
TAXON_GROUP_ORDER = [g for g, _ in TAXON_GROUPS] + ["unclassified/other"]


def lineage_set(lineage_ids: str, taxid: int) -> set[int]:
    s = {int(m) for m in re.findall(r"(\d+) \(", lineage_ids or "")}
    s.add(int(taxid))
    return s


def taxon_group(lin: set[int]) -> str:
    for g, test in TAXON_GROUPS:
        if test(lin):
            return g
    return "unclassified/other"


def relpath(p: Path) -> str:
    try:
        return str(Path(p).resolve().relative_to(REPO))
    except ValueError:
        return str(p)
