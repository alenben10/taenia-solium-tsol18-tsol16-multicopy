#!/usr/bin/env python3
"""Download the outgroup proteomes (checksum-verified, idempotent).

    python -I workflow/08_adhesome/outgroups/00_fetch_outgroups.py [--only GROUP ...]

Thin wrapper around workflow/01_data/fetch.py (imported, not copied): same curl call (generic
user agent, retries, resume), same publisher-checksum verification (WBPS19 CHECKSUMS, UniProt
RELEASE.metalink md5), same atomic rename. The only change is the log destination:
manifests/outgroup_fetch_log.tsv instead of manifests/data_fetch_log.tsv. Publisher checksum
lists are stored under data/outgroups/checksums/. Plan: workflow/08_adhesome/outgroups/sources.tsv.
"""
from __future__ import annotations

import importlib.util
import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]


def load_fetch():
    spec = importlib.util.spec_from_file_location("fetch01", REPO / "workflow" / "01_data" / "fetch.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.LOG = REPO / "manifests" / "outgroup_fetch_log.tsv"
    return mod


if __name__ == "__main__":
    fetch = load_fetch()
    sys.argv = [sys.argv[0], str(HERE / "sources.tsv"), *sys.argv[1:]]
    sys.exit(fetch.main())
