#!/usr/bin/env python3
"""List what the next commit would contain relative to the owner's checkpoint commit, and the notable ignored items.

Since the checkpoint commit (db8a989, 12 Dec 13:22) tracks the whole v2 tree, the candidates are the changes SINCE that
commit under the current .gitignore: modified / deleted / type-changed tracked files (`git diff --name-status BASE`)
and new files that are not ignored (`git ls-files -o --exclude-standard`). Read-only on the repository (no `git add`,
not even `-n`, which may refresh the index); writes only
  manifests/repo_commit_candidates.tsv   path, status, bytes, top_level_area, owner (best effort), recommendation, note
  manifests/repo_ignored_notable.tsv     ignored files/directories with size, reason and destination
and prints the per-area / per-owner / per-recommendation summary and the files > 5 MB (docs/COMMIT_PLAN.md).
Nothing under data/search/ is stat-ed while the production driver is alive (data/search/driver.pid).

    python -B workflow/repo_tools/commit_candidates.py [--base db8a989]
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
OUT_C = REPO / "manifests" / "repo_commit_candidates.tsv"
OUT_I = REPO / "manifests" / "repo_ignored_notable.tsv"

# notable ignored items: (glob relative to REPO, reason, destination)
NOTABLE = [
    ("data/topology/predgpi", "nested third-party git repository (PredGPI, GPL-3, github.com/BolognaBiocomp/predgpi "
     "commit 35ac13788771); would be added as a gitlink", "not redistributed; cite URL + commit in Methods"),
    ("data/topology/hf_cache", "HuggingFace model cache (ProtT5 weights for TMbed)", "not redistributed; pin model revision"),
    ("data/interpro/interproscan-5.78-109.0", "third-party InterProScan 5.78-109.0 install (data + binaries)",
     "not redistributed; tarball md5 tracked (data/interpro/dist/*.md5)"),
    ("data/interpro/dist/interproscan-5.78-109.0-64-bit.tar.gz", "third-party tarball", "not redistributed"),
    ("data/interpro/compleasm_lib", "compleasm/BUSCO lineage downloads", "not redistributed; regenerable"),
    ("data/interpro/*.ips.tsv.gz", "InterProScan outputs per species (module 08 input)", "deposit: gene-level tables"),
    ("data/interpro/out", "InterProScan raw outputs", "deposit (gene-level tables) or regenerable"),
    ("data/library/library_main.fasta.gz", "production library (UniProt 2026_04)", "deposit: library block"),
    ("data/library/library_metadata.tsv.gz", "library metadata", "deposit: library block"),
    ("data/library/clusters", "c90/c70/c50 representatives and members", "deposit: library block"),
    ("data/library/records", "UniProt records per query", "deposit: library block (or regenerable only until UniProt 2027_01)"),
    ("data/library/mmseqs", "clustering work files", "regenerable"),
    ("data/search/tsol_*/*.hits.tsv.gz", "production search hit tables", "deposit: search-results block"),
    ("data/search/tsol_*/*.alnseq.tsv.gz", "production search alignment strings", "deposit: search-results block"),
    ("data/search/tsol_*/result", "mmseqs resultDB", "deposit if size allows (re-extraction without GPU)"),
    ("data/search/tsol_*/aln", "mmseqs alignment DBs", "regenerable"),
    ("data/search/tsol_*/db", "mmseqs query/ORF DBs", "regenerable"),
    ("data/search/targetdb", "mmseqs target DBs (manifests tracked)", "regenerable from the library"),
    ("data/search_validation", "validation search/locus runs (summaries, params, run records tracked)",
     "regenerable; summaries tracked"),
    ("data/genomes", "assemblies (checksums tracked)", "public (WBPS19/NCBI); FCS-cleaned FASTA to deposit"),
    ("data/annotation", "gene models (checksums tracked)", "public (WBPS19/NCBI)"),
    ("data/proteomes", "proteomes (checksums tracked)", "public (UniProt/WBPS)"),
    ("data/outgroups", "outgroup proteomes (checksums tracked)", "public"),
    ("data/pfam", "Pfam 39.0 HMMs (checksums tracked)", "public"),
    ("data/orthology", "OrthoFinder working directories", "deposit: Orthogroups/ and trees only"),
    ("data/antigen_family", "antigen-family searches and alignments", "deposit: OAF block (HMMs, trees); rest regenerable"),
    ("data/topology", "DeepSig/TMbed/PredGPI predictions", "deposit: gene-level tables (predictions only)"),
    ("data/rnaseq", "RNA-seq reads, salmon outputs (meta tracked)", "reads: SRA/ENA; quant.sf to deposit (expression block)"),
    ("data/reads", "genomic reads and BAMs (meta tracked)", "SRA/ENA; BAMs regenerable"),
    ("data/xspecies_expression", "cross-species RNA-seq (meta tracked)", "SRA/ENA; quant to deposit"),
    ("data/assembly_qc", "compleasm runs", "regenerable; summary in results/assembly_qc"),
    ("data/*/meta/papers", "full-text paper downloads (licence not checked)", "not redistributed"),
    ("results/integrated/work", "regenerable work files (DIAMOND DBs, SAM, FASTA copies)", "regenerable (module 11)"),
    ("results/integrated/gene_models/work", "gene-model tool caches and logs (DeepSig/PredGPI/TMbed/hmmer; machine paths; "
     "ignored since round 2, S3-06)", "regenerable (workflow/11_integration/gene_models); cache reused in place"),
    ("data/smoke", "module-11 smoke-test input bundle (S3-26; tests/smoke/BUNDLE.tsv)", "deposit item (Z5); make smoke-bundle"),
    ("results/expression/splice_evidence/junctions_genomewide.tsv.gz", "> 10 MB table (ignored since round 2)",
     "deposit: expression block"),
    ("results/loci_next/*.lock", "transient lock file of a concurrent writer", "never tracked"),
    ("results/domains/*.pfam*.tsv", "Pfam per-domain tables", "deposit: gene-level tables; regenerable (05_domains)"),
    ("results/adhesome/outgroups/clansubset_validation/*.pfam.clansubset*.tsv", "Pfam per-domain tables (outgroups)",
     "deposit: gene-level tables; regenerable"),
    ("results/expression/de_results.tsv", "> 10 MB gene-level table (read by module 11 in place)", "deposit: expression block"),
    ("results/expression/host_decoy_gene_effect.tsv", "> 10 MB gene-level table", "deposit: expression block"),
    ("results/expression/de_racemose_sensitivity_genes.tsv", "> 10 MB gene-level table", "deposit: expression block"),
    ("results/expression/salmon_*.tsv", "salmon count/TPM matrices", "deposit: expression block"),
    ("results/read_based/targets.tsv", "> 10 MB table", "deposit: gene-level tables"),
    ("results/read_based/locus_depth_copy_number.tsv", "> 10 MB table", "deposit: gene-level tables"),
    ("results/orthology/taeniid_expansion_screen_units.tsv", "> 10 MB table", "deposit: orthology block"),
    ("results/antigen_family/blast_presence_bitscore_rethreshold.tsv", "> 10 MB table", "deposit: OAF block"),
    ("manifests/rnaseq_est_records.tsv", "22.8 MB per-record EST table", "deposit: expression block"),
    ("reviews/*/*/scratch", "reviewer scratch (reviewer3/scratch/repo is a full repository copy)", "not tracked"),
]


def git(*args) -> str:
    return subprocess.run(["git", "-c", "core.quotepath=off", *args], cwd=REPO, capture_output=True, text=True,
                          check=True).stdout


def du(path: Path):
    if path.is_file():
        return path.stat().st_size, 1
    n = b = 0
    for root, dirs, files in os.walk(path):
        dirs[:] = [d for d in dirs if d != ".git"] if path.name != "predgpi" else dirs
        for f in files:
            try:
                b += os.lstat(os.path.join(root, f)).st_size
                n += 1
            except OSError:
                pass
    return b, n


CHECKPOINT = "db8a989"
# best-effort ownership in round 2 (BRIEF_COMMON.md "Ownership"); first matching prefix wins
OWNERS = [
    ("workflow/11_integration/gene_models/", "WP2-C"), ("results/integrated/gene_models/", "WP2-C"),
    ("data/gene_models_r2/", "WP2-C"),
    ("workflow/11_integration/join_loci.py", "WP2-E"), ("workflow/04_loci_next/", "WP2-E"),
    ("workflow/03_search_next/", "WP2-E"), ("results/loci_next/", "WP2-E"), ("results/loci/", "WP2-E"),
    ("results/loci_validation/", "WP2-E"), ("data/loci_next/", "WP2-E"), ("data/search_validation/", "WP2-E"),
    ("workflow/10_antigen_family/", "WP2-A"), ("workflow/15_structure/", "WP2-A"), ("results/antigen_family/", "WP2-A"),
    ("results/structure/", "WP2-A"), ("data/antigen_family/", "WP2-A"), ("data/structure/", "WP2-A"),
    ("data/literature_r2/", "WP2-A"),
    ("workflow/12_reads/", "WP2-B"), ("workflow/16_", "WP2-B"), ("workflow/17_conservation/", "WP2-B"),
    ("results/read_based/", "WP2-B"), ("results/conservation/", "WP2-B"), ("data/reads", "WP2-B"),
    ("data/conservation/", "WP2-B"), ("manifests/reads_", "WP2-B"),
    ("workflow/18_figures/", "figures team"), ("figures/", "figures team"), ("tables/", "figures team"),
    ("workflow/08_adhesome/", "WP2-D (code) / wording team (tables, SUMMARY)"),
    ("workflow/09_orthology/", "WP2-D (code) / wording team (tables, SUMMARY)"),
    ("workflow/14_host_interface/", "WP2-D (code) / wording team (tables, SUMMARY)"),
    ("results/adhesome/", "WP2-D / wording team"), ("results/orthology/", "WP2-D / wording team"),
    ("results/host_interface/", "WP2-D / wording team"),
    ("reviews/round2/", "review round 2 (all teams)"), ("reviews/", "review round 1"),
    ("workflow/", "WP2-D"), ("config/", "WP2-D"), ("tests/", "WP2-D"), ("manifests/", "WP2-D"), ("docs/", "WP2-D"),
    ("envs/", "WP2-D"), ("results/integrated/", "WP2-D"), ("results/", "module owner"), ("data/", "module owner"),
    ("src/", "legacy 2024"), ("analysis/", "legacy 2024"), ("scripts/", "legacy 2024"), ("notebooks/", "legacy 2024"),
    ("legacy/", "legacy 2024"),
]


def owner_of(path: str) -> str:
    for pre, who in OWNERS:
        if path.startswith(pre):
            return who
    return "WP2-D (top level)" if "/" not in path else "unknown"


def recommend(path: str, status: str, size: int) -> tuple[str, str]:
    name = path.rsplit("/", 1)[-1]
    if status == "deleted" and path.startswith("results/loci_validation/"):
        return ("resolve first", "results/loci_validation/ is the canonical tracked path again (moved back by the "
                "integration lead on 2026-12-13; all code reads it there): a deletion under it is unexpected - restore "
                "the file or confirm the deletion with WP2-E")
    if status == "deleted":
        return "commit (deletion)", "check that the deletion is intended"
    if "__pycache__" in path or name.endswith((".pyc", ".pyo", ".lock")):
        return "ignore", "byte-code / lock file"
    if "/scratch/" in path or path.startswith(("tmp/", "scratch/")):
        return "scratch", "scratch file"
    if "/tests/out/" in path:
        return "scratch", "test output directory (owner confirms; proposed .gitignore line in docs/COMMIT_PLAN.md)"
    if size > 50_000_000:
        return "too large - deposit", "> 50 MB"
    if size > 10_000_000:
        return "too large - deposit", "> 10 MB (repository policy, .gitignore header)"
    if name.endswith((".bam", ".bai", ".cram", ".sam", ".dmnd")):
        return "ignore", "alignment / DB binary"
    if status == "typechange":
        return "commit (check)", "file type changed (e.g. regular file -> symlink)"
    return "commit", ""


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--base", default=CHECKPOINT, help=f"commit the candidates are relative to (default {CHECKPOINT})")
    a = ap.parse_args()
    smap = {"M": "modified", "D": "deleted", "T": "typechange", "A": "added"}
    rows = []
    for line in git("diff", "--name-status", "--no-renames", a.base).splitlines():
        st, path = line.split("\t", 1)
        rows.append((path, smap.get(st[0], st)))
    for path in git("ls-files", "-o", "--exclude-standard").splitlines():
        rows.append((path, "new"))
    out_rows = []
    for path, status in sorted(set(rows)):
        p = REPO / path
        size = p.stat().st_size if (status != "deleted" and p.is_file()) else 0
        rec, note = recommend(path, status, size)
        out_rows.append({"path": path, "status": status, "bytes": size,
                         "top_level_area": path.split("/", 1)[0] if "/" in path else "(root)",
                         "owner": owner_of(path), "recommendation": rec, "note": note})
    cols = ["path", "status", "bytes", "top_level_area", "owner", "recommendation", "note"]
    with open(OUT_C, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)
    tot_b = sum(r["bytes"] for r in out_rows)
    print(f"# generated {dt.datetime.now().astimezone().isoformat(timespec='seconds')}; base {a.base}")
    st = defaultdict(int)
    for r in out_rows:
        st[r["status"]] += 1
    print(f"candidates: {len(out_rows)} paths ({', '.join(f'{v} {k}' for k, v in sorted(st.items()))}), "
          f"{tot_b / 1e6:.1f} MB")
    for key in ("top_level_area", "owner", "recommendation"):
        by = defaultdict(lambda: [0, 0])
        for r in out_rows:
            by[r[key]][0] += 1
            by[r[key]][1] += r["bytes"]
        print(f"| {key} | paths | MB |\n|---|---:|---:|")
        for k, (n, b) in sorted(by.items(), key=lambda kv: (-kv[1][1], kv[0])):
            print(f"| {k} | {n} | {b / 1e6:.1f} |")
    print("files > 5 MB:")
    for r in sorted(out_rows, key=lambda r: -r["bytes"]):
        if r["bytes"] > 5e6:
            print(f"  {r['bytes'] / 1e6:.1f} MB  {r['path']}  [{r['recommendation']}]")

    driver_alive = False
    pid_f = REPO / "data" / "search" / "driver.pid"
    try:
        driver_alive = pid_f.is_file() and Path(f"/proc/{int(pid_f.read_text().split()[0])}").exists()
    except (OSError, ValueError, IndexError):
        driver_alive = False
    out = []
    for pat, reason, dest in NOTABLE:
        if driver_alive and pat.startswith("data/search/"):
            out.append({"path": pat, "bytes": "", "files": "", "ignored": "yes", "reason": reason,
                        "destination": dest + " (not inspected: production driver running)"})
            continue
        for p in sorted(REPO.glob(pat)) or []:
            b, n = du(p)
            ign = subprocess.run(["git", "check-ignore", "-q", "--no-index", str(p.relative_to(REPO))],
                                 cwd=REPO).returncode == 0
            out.append({"path": str(p.relative_to(REPO)) + ("/" if p.is_dir() else ""), "bytes": b, "files": n,
                        "ignored": "yes" if ign else "partly (whitelisted provenance files tracked)",
                        "reason": reason, "destination": dest})
    with open(OUT_I, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["path", "bytes", "files", "ignored", "reason", "destination"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"wrote {OUT_C.relative_to(REPO)} ({len(out_rows)} rows) and {OUT_I.relative_to(REPO)} ({len(out)} rows)")


if __name__ == "__main__":
    main()
