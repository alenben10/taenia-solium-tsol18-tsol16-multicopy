"""Fetch AlphaFold DB models for the UniProt accessions of the named (published) proteins whose units are in the
structure set (16 prototype units = 12 accessions, plus the published oncA-like units incl. oncA P22080).

API: https://alphafold.ebi.ac.uk/api/prediction/<ACC> -> current model file URL. 404 = no model (recorded).
Generic user agent, no credentials. Re-runnable: existing files are kept unless --force.
Output: data/structure/afdb/<ACC>.pdb, results/structure/afdb_models.tsv
"""
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DAT, RES  # noqa: E402

FORCE = "--force" in sys.argv
OUT = DAT / "afdb"; OUT.mkdir(parents=True, exist_ok=True)
S = pd.read_csv(RES / "structure_set.tsv", sep="\t")
pub = S[S.tag == "ref_uniprot"]
accs = sorted(set(pub.protein.str.split("|").str[1]) | {"P22080"})
# generic UA without any identifying detail. AFDB (2026-12-12) answers 403 to curl-style UAs on /files/ (and to
# bare "curl" on /api/), but accepts this generic one.
HDR = {"User-Agent": "Mozilla/5.0"}


def get(url):
    req = urllib.request.Request(url, headers=HDR)
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()


rows = []
for acc in accs:
    is_proto = bool(((pub.protein.str.split("|").str[1] == acc) & (pub.set == "OAF") & pub.is_prototype).any())
    meta_f = OUT / f"{acc}.api.json"
    try:
        if FORCE or not meta_f.exists():
            meta_f.write_bytes(get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}"))
            time.sleep(0.5)
        meta = json.loads(meta_f.read_text())
    except urllib.error.HTTPError as e:
        rows.append(dict(accession=acc, is_prototype=is_proto, afdb_status=f"none (HTTP {e.code})"))
        print(acc, "HTTP", e.code); continue
    if not meta:
        rows.append(dict(accession=acc, is_prototype=is_proto, afdb_status="none (empty API answer)")); continue
    m = [x for x in meta if x.get("uniprotAccession") == acc] or meta
    m = m[0]
    url = m.get("pdbUrl")
    pdb_f = OUT / f"{acc}.pdb"
    if FORCE or not pdb_f.exists():
        try:
            pdb_f.write_bytes(get(url)); time.sleep(0.5)
        except urllib.error.HTTPError as e:
            rows.append(dict(accession=acc, is_prototype=is_proto, afdb_status=f"model listed, file HTTP {e.code}"))
            print(acc, "file HTTP", e.code); continue
    rows.append(dict(accession=acc, is_prototype=is_proto, afdb_status="model", entry_id=m.get("entryId"),
                     model_version=m.get("latestVersion"), model_created=m.get("modelCreatedDate"),
                     uniprot_start=m.get("uniprotStart"), uniprot_end=m.get("uniprotEnd"),
                     afdb_sequence_len=len(m.get("uniprotSequence") or m.get("sequence") or ""),
                     global_plddt=m.get("globalMetricValue"), pdb_url=url, local_file=str(pdb_f.relative_to(DAT.parents[1])),
                     sha256=hashlib.sha256(pdb_f.read_bytes()).hexdigest(),
                     afdb_sequence=m.get("uniprotSequence") or m.get("sequence")))
    print(acc, "model", m.get("entryId"), "v", m.get("latestVersion"))
T = pd.DataFrame(rows)
T.to_csv(RES / "afdb_models.tsv", sep="\t", index=False, na_rep="NA")
print(T.afdb_status.value_counts().to_string())
