#!/usr/bin/env python3
"""Pfam-A 39.0 GA scan restricted to the clan-complete subset T (10_clansubset_families.py).

    python -I workflow/08_adhesome/outgroups/11_clansubset_scan.py [--cpus 1] [--only TAG ...] [--force]

Default tags: the 5 outgroups (mgig lgig ctel gsal fhep; proteomes in data/outgroups/) and the 3 calibration
sets (tsol_wbps smed hsap; proteomes in data/proteomes/, compared with their full scans by 12_clansubset_check.py).

Method = workflow/05_domains/pfam_scan.py restricted to the HMMs of T:
  * the HMMs of T are copied, in Pfam-A.hmm file order, from data/pfam/Pfam-A.hmm (read-only) to
    data/outgroups/pfam_clansubset/Pfam-A.clansubset.hmm (rebuilt when T or the Pfam source md5 changes);
  * pyhmmer.hmmer.hmmsearch with bit_cutoffs="gathering" (= --cut_ga) and Z = domZ = 53,275 (the number of
    Pfam-A 39.0 models, i.e. the SAME E-value scale as the full scan, so the i-Evalue ranking used by the clan
    resolution is the same);
  * clan-overlap resolution with pfam_scan.resolve() and the clan/nesting tables of pfam_scan.load_clans()
    (IMPORTED, not copied); rows are written with pfam_scan.write_tsv() (same columns/formatting).
  The per-hit -> row conversion below mirrors the loop in pfam_scan.main() field by field (that loop is not
  a function in pfam_scan.py and cannot be imported).
Outputs
  outgroups:   results/domains/<tag>.pfam.clansubset.raw.tsv and <tag>.pfam.clansubset.tsv
  calibration: results/adhesome/outgroups/clansubset_validation/<tag>.pfam.clansubset[.raw].tsv
  run record:  results/domains/pfam_clansubset.run.json
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
import time
from pathlib import Path

import pyhmmer

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
PFAM = REPO / "data" / "pfam"
T_TABLE = REPO / "results" / "adhesome" / "outgroups" / "clansubset_families.tsv"
SUBSET_DIR = REPO / "data" / "outgroups" / "pfam_clansubset"
SUBSET_HMM = SUBSET_DIR / "Pfam-A.clansubset.hmm"
OUTGROUPS = ["gsal", "fhep", "lgig", "ctel", "mgig"]
CALIBRATION = ["tsol_wbps", "smed", "hsap"]
N_PFAM_MODELS = 53275  # Pfam-A 39.0; checked against Pfam.version.gz at run time
RUNJSON = REPO / "results" / "domains" / "pfam_clansubset.run.json"


def load_pfam_scan():
    spec = importlib.util.spec_from_file_location("pfam_scan05", REPO / "workflow" / "05_domains" / "pfam_scan.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def md5_of(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def t_accessions() -> list[str]:
    with open(T_TABLE) as fh:
        next(fh)
        return [l.split("\t", 1)[0] for l in fh if l.strip()]


def build_subset_hmm(accs: list[str]) -> tuple[Path, dict]:
    """Copy the HMMs of T from Pfam-A.hmm, keeping file order. Idempotent via a stamp file."""
    src = PFAM / "Pfam-A.hmm"
    src_stamp = (PFAM / "Pfam-A.hmm.source_md5").read_text().strip()   # md5 of Pfam-A.hmm.gz, written by pfam_scan.py
    t_md5 = hashlib.md5("\n".join(accs).encode()).hexdigest()
    stamp = SUBSET_DIR / "Pfam-A.clansubset.stamp.json"
    want = dict(pfam_hmm_gz_md5=src_stamp, t_list_md5=t_md5, n_families=len(accs))
    if SUBSET_HMM.exists() and stamp.exists() and json.loads(stamp.read_text()) == want:
        return SUBSET_HMM, want
    SUBSET_DIR.mkdir(parents=True, exist_ok=True)
    need = set(accs)
    tmp = SUBSET_HMM.with_name(SUBSET_HMM.name + ".tmp")
    n = 0
    # byte-exact text copy of each selected record (no parse/re-serialise round trip of the parameters)
    with open(src, "rb") as fh, open(tmp, "wb") as out:
        rec, keep = [], False
        for line in fh:
            rec.append(line)
            if line.startswith(b"ACC "):
                keep = line.split()[1].decode().split(".")[0] in need
            elif line.startswith(b"//"):
                if keep:
                    out.writelines(rec)
                    n += 1
                rec, keep = [], False
    if n != len(need):
        raise RuntimeError(f"subset HMM has {n} models, T has {len(need)}")
    os.replace(tmp, SUBSET_HMM)
    stamp.write_text(json.dumps(want, indent=2))
    return SUBSET_HMM, want


def proteome(tag: str) -> Path:
    return (REPO / "data" / "outgroups" / f"{tag}.longest_isoform.faa") if tag in OUTGROUPS \
        else (REPO / "data" / "proteomes" / f"{tag}.longest_isoform.faa")


def out_paths(tag: str) -> tuple[Path, Path]:
    d = (REPO / "results" / "domains") if tag in OUTGROUPS else \
        (REPO / "results" / "adhesome" / "outgroups" / "clansubset_validation")
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{tag}.pfam.clansubset.raw.tsv", d / f"{tag}.pfam.clansubset.tsv"


def scan(ps, hmms, tag: str, cpus: int, fam2clan, nested):
    alphabet = pyhmmer.easel.Alphabet.amino()
    block, meta = ps.read_proteome(proteome(tag), alphabet)
    rows = []
    dec = ps.dec
    for hits in pyhmmer.hmmer.hmmsearch(hmms, block, cpus=cpus, bit_cutoffs="gathering",
                                        Z=N_PFAM_MODELS, domZ=N_PFAM_MODELS):
        q = hits.query
        acc_v = dec(q.accession)
        acc = acc_v.split(".")[0]
        clan = fam2clan.get(acc, ("", ""))
        for hit in hits:
            if not hit.included:
                continue
            sid = dec(hit.name)
            gid, pid, plen = meta[sid]
            for d in hit.domains:
                if not d.included:
                    continue
                al = d.alignment
                rows.append(dict(species_tag=tag, seq_id=sid, gene_id=gid, protein_id=pid, protein_length=plen,
                                 pfam_acc=acc, pfam_acc_version=acc_v, pfam_name=dec(q.name),
                                 pfam_description=dec(q.description or b""), clan_acc=clan[0] or "",
                                 clan_name=fam2clan.get(acc, ("", ""))[1] or "",
                                 i_evalue=d.i_evalue, c_evalue=d.c_evalue, domain_score=d.score,
                                 domain_bias=d.bias, seq_score=hit.score, seq_evalue=hit.evalue,
                                 env_from=d.env_from, env_to=d.env_to, ali_from=al.target_from,
                                 ali_to=al.target_to, hmm_from=al.hmm_from, hmm_to=al.hmm_to,
                                 hmm_len=q.M, ga_seq=q.cutoffs.gathering[0], ga_dom=q.cutoffs.gathering[1]))
    return rows, ps.resolve(rows, nested), meta


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpus", type=int, default=1)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    ps = load_pfam_scan()
    import gzip
    version = gzip.open(PFAM / "Pfam.version.gz", "rt").read()
    release = [l.split(":", 1)[1].strip() for l in version.splitlines() if l.startswith("Pfam release")][0]
    nmod = int([l.split(":", 1)[1] for l in version.splitlines() if l.startswith("Pfam-A families")][0])
    if nmod != N_PFAM_MODELS:
        raise SystemExit(f"Pfam-A model count {nmod} != {N_PFAM_MODELS}")
    accs = t_accessions()
    hmm_path, stamp = build_subset_hmm(accs)
    with pyhmmer.plan7.HMMFile(str(hmm_path)) as hf:
        hmms = list(hf)
    fam2clan, nested = ps.load_clans()
    run = json.loads(RUNJSON.read_text()) if RUNJSON.exists() else {}
    run.update(pfam_release=release, n_pfam_models_full=nmod, n_models_subset=len(hmms),
               subset_definition="results/adhesome/outgroups/clansubset_families.tsv (10_clansubset_families.py)",
               subset_t_list_md5=stamp["t_list_md5"], pfam_hmm_gz_md5=stamp["pfam_hmm_gz_md5"],
               pyhmmer=pyhmmer.__version__, cut="gathering (--cut_ga)", Z=N_PFAM_MODELS, domZ=N_PFAM_MODELS,
               clan_resolution="workflow/05_domains/pfam_scan.py resolve() imported", cpus=a.cpus)
    run.setdefault("species", {})
    tags = [t for t in OUTGROUPS + CALIBRATION if not a.only or t in a.only]
    for tag in tags:
        faa = proteome(tag)
        if not faa.exists():
            print(f"[{tag}] proteome missing ({faa}), skipped", file=sys.stderr)
            continue
        raw_p, res_p = out_paths(tag)
        fmd5 = md5_of(faa)
        prev = run["species"].get(tag, {})
        if raw_p.exists() and res_p.exists() and not a.force and prev.get("proteome_md5") == fmd5 \
                and prev.get("subset_t_list_md5") == stamp["t_list_md5"]:
            print(f"[{tag}] up to date, skipping (use --force)")
            continue
        ts = time.time()
        rows, res, meta = scan(ps, hmms, tag, a.cpus, fam2clan, nested)
        ps.write_tsv(raw_p, rows)
        ps.write_tsv(res_p, res)
        dt = time.time() - ts
        run["species"][tag] = dict(proteome=str(faa.relative_to(REPO)), proteome_md5=fmd5, n_proteins=len(meta),
                                   n_residues=sum(m[2] for m in meta.values()), n_domains_raw=len(rows),
                                   n_domains_resolved=len(res), runtime_s=round(dt, 1), cpus=a.cpus,
                                   subset_t_list_md5=stamp["t_list_md5"],
                                   outputs=[str(raw_p.relative_to(REPO)), str(res_p.relative_to(REPO))],
                                   finished_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        print(f"[{tag}] {len(meta)} proteins, {len(rows)} raw / {len(res)} resolved, {dt:.0f}s", flush=True)
        tmp = RUNJSON.with_name(RUNJSON.name + ".tmp")
        tmp.write_text(json.dumps(run, indent=2))
        os.replace(tmp, RUNJSON)
    return 0


if __name__ == "__main__":
    sys.exit(main())
