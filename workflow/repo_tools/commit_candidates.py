#!/usr/bin/env python3
"""List exactly what `git add -A` would stage under the current .gitignore, and the notable ignored items.

Read-only on the repository (uses `git add -n -A`, a dry run, and `git ls-files`); writes only
  manifests/repo_commit_candidates.tsv   path, bytes, top_level_area, tracked_now, action
  manifests/repo_ignored_notable.tsv     ignored files/directories with size, reason and destination
and prints the per-area summary and the files > 5 MB (used in docs/COMMIT_PLAN.md).

    python -B workflow/repo_tools/commit_candidates.py
"""
from __future__ import annotations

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


def main():
    tracked = set(git("ls-files").splitlines())
    rows = []
    for line in git("add", "-n", "-A").splitlines():
        m = re.match(r"(add|remove) '(.*)'$", line)
        if not m:
            continue
        action, path = m.groups()
        p = REPO / path
        size = p.stat().st_size if p.is_file() else 0
        area = path.split("/", 1)[0] if "/" in path else "(root)"
        rows.append({"path": path, "bytes": size, "top_level_area": area,
                     "tracked_now": "yes" if path in tracked else "no", "action": action})
    rows.sort(key=lambda r: r["path"])
    with open(OUT_C, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["path", "bytes", "top_level_area", "tracked_now", "action"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    by = defaultdict(lambda: [0, 0])
    for r in rows:
        by[r["top_level_area"]][0] += 1
        by[r["top_level_area"]][1] += r["bytes"]
    tot_b = sum(r["bytes"] for r in rows)
    print(f"# generated {dt.datetime.now().astimezone().isoformat(timespec='seconds')}")
    print(f"candidates: {len(rows)} files ({sum(r['tracked_now'] == 'yes' for r in rows)} modified tracked, "
          f"{sum(r['tracked_now'] == 'no' for r in rows)} new), {tot_b / 1e6:.1f} MB")
    print("| area | files | MB |\n|---|---:|---:|")
    for k, (n, b) in sorted(by.items(), key=lambda kv: -kv[1][1]):
        print(f"| {k} | {n} | {b / 1e6:.1f} |")
    print("files > 5 MB:")
    for r in sorted(rows, key=lambda r: -r["bytes"]):
        if r["bytes"] > 5e6:
            print(f"  {r['bytes'] / 1e6:.1f} MB  {r['path']}")

    out = []
    for pat, reason, dest in NOTABLE:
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
    print(f"wrote {OUT_C} ({len(rows)} rows) and {OUT_I} ({len(out)} rows)")


if __name__ == "__main__":
    main()
