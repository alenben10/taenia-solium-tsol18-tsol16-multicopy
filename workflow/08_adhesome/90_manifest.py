#!/usr/bin/env python
"""manifests/adhesome_outputs.tsv (every file in results/adhesome with md5, bytes, rows) and
manifests/adhesome_runs.tsv (tool versions, inputs and per-species coverage of each method)."""
import hashlib, gzip, json, re
from pathlib import Path
import pandas as pd
R = Path(__file__).resolve().parents[2]
O = R / "results/adhesome"; M = R / "manifests"
rows = []
for p in sorted(O.rglob("*")):
    if p.is_file():
        b = p.read_bytes()
        n = b.count(b"\n") - 1 if p.suffix in (".tsv",) else ""
        rows.append(dict(path=str(p.relative_to(R)), bytes=len(b), md5=hashlib.md5(b).hexdigest(), data_rows=n))
pd.DataFrame(rows).to_csv(M / "adhesome_outputs.tsv", sep="\t", index=False)
TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
cand = pd.read_csv(R / "data/interpro/candidates/candidates.tsv", sep="\t")
cov = []
for t in TAGS:
    ips = R / f"data/interpro/{t}.ips.tsv.gz"
    tm = R / f"data/topology/tmbed/{t}.tmbed.tsv"
    cov.append(dict(species_tag=t, interproscan_candidates=int((cand.species_tag == t).sum()),
                    interproscan_done=ips.exists(),
                    interproscan_rows=(sum(1 for _ in gzip.open(ips, "rt")) if ips.exists() else 0),
                    tmbed_proteins=(sum(1 for _ in open(tm)) - 1 if tm.exists() else 0),
                    deepsig=(R / f"data/topology/deepsig/{t}.deepsig.gff3").exists(),
                    predgpi=(R / f"data/topology/predgpi_out/{t}.predgpi.gff3").exists(),
                    compleasm=(R / f"data/interpro/compleasm/{t}/summary.txt").exists()))
pd.DataFrame(cov).to_csv(M / "adhesome_method_coverage.tsv", sep="\t", index=False)
ver = [("InterProScan", "5.78-109.0 (InterPro 109.0; SMART 9.0, ProSiteProfiles 2026_01, CDD 3.21, Gene3D 4.3.0, SUPERFAMILY 1.75, PANTHER 19.0)", "EBI FTP, md5 3bb9a0794e9d69a0418a5298cdb04445"),
       ("Pfam", "39.0 (workflow/05_domains)", "results/domains"),
       ("pyhmmer", "0.12.3 (HMMER 3.4)", "env adhesome"),
       ("DeepSig", "1.2.5 bioconda pyhca03a8a_1", "env adhesome-deepsig"),
       ("TMbed", "1.0.2 (git tag v1.0.2, e87e5dd), ProtT5-XL-U50 half encoder", "env adhesome-tmbed"),
       ("PredGPI", "BolognaBiocomp/predgpi 35ac13788771aaf06b7174852476baea9321ae36", "data/topology/predgpi"),
       ("compleasm", "0.2.10, metazoa_odb12 2026-05-22", "env adhesome"),
       ("UniProt", "2026_04 (REST)", "data/topology/uniprot/*.headers"),
       ("InterPro API", "entry metadata, InterPro 111.0", "data/interpro/api")]
pd.DataFrame(ver, columns=["tool", "version", "source"]).to_csv(M / "adhesome_tool_versions.tsv", sep="\t", index=False)
print("manifest written", len(rows))
