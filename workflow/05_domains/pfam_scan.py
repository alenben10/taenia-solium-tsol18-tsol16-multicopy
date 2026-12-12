#!/usr/bin/env python3
"""Pfam-A domain annotation of the one-protein-per-gene proteomes with pyhmmer.

    python -I workflow/05_domains/pfam_scan.py [--cpus 24] [--only TAG ...] [--force]

Method (hmmscan/pfam_scan.pl-equivalent):
  * pyhmmer.hmmer.hmmsearch of every Pfam-A HMM against each proteome with the
    gathering thresholds (`bit_cutoffs="gathering"` == HMMER `--cut_ga`: per-sequence
    GA1 and per-domain GA2 bit-score cut-offs). Only domains passing both are kept.
  * E-values are made hmmscan-like and independent of proteome size/batching by
    fixing Z = domZ = number of Pfam-A models (as hmmscan would use Z = n models).
    Inclusion never depends on E-values, only on GA bit scores.
  * Clan-overlap resolution as in pfam_scan.pl: within a protein, when two domains
    from the same clan overlap (envelope coordinates), keep the one with the
    best (lowest) i-Evalue, ties -> higher bit score; families declared nested in
    Pfam-A.hmm.dat (#=GF NE) are allowed to overlap. Families without a clan are
    not resolved.
Outputs (results/domains/):
  <tag>.pfam.raw.tsv       all GA-passing domains
  <tag>.pfam.tsv           clan-resolved domains
  pfam_scan.run.json       Pfam release, model count, software versions, runtimes
  pfam_family_counts.tsv   proteins/genes per species for adhesion-related families
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import shutil
import sys
import time
from collections import defaultdict
from pathlib import Path

import pyhmmer

REPO = Path(__file__).resolve().parents[2]
PFAM = REPO / "data" / "pfam"
PROT = REPO / "data" / "proteomes"
OUT = REPO / "results" / "domains"
TABLE = REPO / "workflow" / "01_data" / "proteomes.tsv"
FAMILIES = {  # adhesion-related families summarised in pfam_family_counts.tsv
    "PF00041": "fn3", "PF00028": "Cadherin", "PF00059": "Lectin_C", "PF00337": "Gal-bind_lectin",
    "PF00362": "Integrin_beta", "PF01391": "Collagen", "PF07679": "I-set", "PF13927": "Ig_3",
    "PF00047": "ig", "PF13895": "Ig_2", "PF07686": "V-set", "PF00092": "VWA", "PF00008": "EGF",
    "PF07645": "EGF_CA", "PF00090": "TSP_1", "PF01403": "Sema", "PF00754": "F5_F8_type_C",
    "PF02210": "Laminin_G_2", "PF00054": "Laminin_G_1", "PF00053": "Laminin_EGF", "PF01839": "FG-GAP",
    "PF08441": "Integrin_alpha2", "PF00357": "Integrin_alpha", "PF00560": "LRR_1", "PF13855": "LRR_8",
}
COLS = ["species_tag", "seq_id", "gene_id", "protein_id", "protein_length", "pfam_acc", "pfam_acc_version",
        "pfam_name", "pfam_description", "clan_acc", "clan_name", "i_evalue", "c_evalue", "domain_score",
        "domain_bias", "seq_score", "seq_evalue", "env_from", "env_to", "ali_from", "ali_to",
        "hmm_from", "hmm_to", "hmm_len", "ga_seq", "ga_dom"]


def ensure_hmm() -> Path:
    """Decompress Pfam-A.hmm.gz once (atomic) for fast repeated parsing."""
    gz, hmm = PFAM / "Pfam-A.hmm.gz", PFAM / "Pfam-A.hmm"
    stamp = PFAM / "Pfam-A.hmm.source_md5"
    import hashlib
    h = hashlib.md5()
    with open(gz, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    md5 = h.hexdigest()
    if hmm.exists() and stamp.exists() and stamp.read_text().strip() == md5:
        return hmm
    tmp = hmm.with_name(hmm.name + ".tmp")
    with gzip.open(gz, "rb") as src, open(tmp, "wb") as dst:
        shutil.copyfileobj(src, dst, 1 << 24)
    os.replace(tmp, hmm)
    stamp.write_text(md5 + "\n")
    return hmm


def file_md5(path: Path) -> str:
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def load_clans():
    """Return (fam2clan, nested).

    fam2clan: {pfam_acc: (clan_acc, clan_name)} from Pfam-A.clans.tsv.gz.
    nested:   {pfam_acc: {pfam_acc, ...}} symmetric, from the `#=GF NE` lines of Pfam-A.hmm.dat.gz.

    `#=GF NE` lines give the nested family's ID (name, e.g. `2-Hacid_dh_C`), not its accession, whereas
    resolve() compares accessions. Before 2026-12-12 the raw ID was stored, so the nested-family exemption
    never fired (round-1 fix, workflow/05_domains/README.md). The IDs are now translated to accessions
    through the `#=GF ID` / `#=GF AC` lines of the same file (fallback: the name column of Pfam-A.clans.tsv);
    an ID that cannot be translated is kept as is (inert, as before) and reported on stderr.
    """
    fam2clan, nested = {}, defaultdict(set)
    name2acc = {}
    with gzip.open(PFAM / "Pfam-A.clans.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                fam2clan[f[0]] = (f[1], f[2])
                name2acc.setdefault(f[3], f[0])
    # nested families from Pfam-A.hmm.dat (#=GF ID / #=GF AC / #=GF NE)
    id2acc, ne_pairs = {}, []
    with gzip.open(PFAM / "Pfam-A.hmm.dat.gz", "rt", errors="replace") as fh:
        cur_id = cur = None
        for line in fh:
            if line.startswith("# STOCKHOLM"):
                cur_id = cur = None
            elif line.startswith("#=GF ID"):
                cur_id = line.split()[2]
            elif line.startswith("#=GF AC"):
                cur = line.split()[2].split(".")[0]
                if cur_id:
                    id2acc[cur_id] = cur
            elif line.startswith("#=GF NE") and cur:
                ne_pairs.append((cur, line.split()[2].strip(";").split(".")[0]))
    unresolved = []
    for cur, raw in ne_pairs:
        other = raw if (raw.startswith("PF") and raw[2:].isdigit()) else id2acc.get(raw, name2acc.get(raw))
        if other is None:
            unresolved.append(raw)
            other = raw
        nested[cur].add(other)
        nested[other].add(cur)
    if unresolved:
        print(f"[pfam_scan.load_clans] {len(unresolved)} #=GF NE name(s) not translatable to an accession "
              f"(kept inert): {sorted(set(unresolved))[:5]}", file=sys.stderr)
    return fam2clan, nested


def read_proteome(path: Path, alphabet):
    seqs, meta = [], {}
    with pyhmmer.easel.SequenceFile(str(path), digital=True, alphabet=alphabet) as sf:
        for s in sf:
            name = s.name.decode() if isinstance(s.name, bytes) else s.name
            parts = name.split("|")
            meta[name] = (parts[1] if len(parts) == 3 else name, parts[2] if len(parts) == 3 else name, len(s))
            seqs.append(s)
    return pyhmmer.easel.DigitalSequenceBlock(alphabet, seqs), meta


def dec(x):
    return x.decode() if isinstance(x, bytes) else x


def resolve(rows, nested):
    by_prot = defaultdict(list)
    for r in rows:
        by_prot[r["seq_id"]].append(r)
    kept = []
    for sid, rs in by_prot.items():
        rs = sorted(rs, key=lambda r: (r["i_evalue"], -r["domain_score"]))
        keep = []
        for r in rs:
            clash = False
            if r["clan_acc"]:
                for k in keep:
                    if (k["clan_acc"] == r["clan_acc"] and r["env_from"] <= k["env_to"]
                            and r["env_to"] >= k["env_from"]
                            and k["pfam_acc"] not in nested.get(r["pfam_acc"], ())):
                        clash = True
                        break
            if not clash:
                keep.append(r)
        kept.extend(sorted(keep, key=lambda r: (r["env_from"], r["pfam_acc"])))
    return kept


def write_tsv(path: Path, rows):
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["seq_id"], r["env_from"], r["pfam_acc"])):
            w.writerow({**r, "i_evalue": f"{r['i_evalue']:.3g}", "c_evalue": f"{r['c_evalue']:.3g}",
                        "seq_evalue": f"{r['seq_evalue']:.3g}", "domain_score": f"{r['domain_score']:.1f}",
                        "domain_bias": f"{r['domain_bias']:.1f}", "seq_score": f"{r['seq_score']:.1f}"})
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpus", type=int, default=24)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--force", action="store_true", help="rerun species whose output already exists")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    version = gzip.open(PFAM / "Pfam.version.gz", "rt").read()
    release = [l.split(":", 1)[1].strip() for l in version.splitlines() if l.startswith("Pfam release")][0]
    t0 = time.time()
    hmm_path = ensure_hmm()
    fam2clan, nested = load_clans()
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.plan7.HMMFile(str(hmm_path)) as hf:
        hmms = list(hf)
    n_models = len(hmms)
    t_load = time.time() - t0
    print(f"Pfam {release}: {n_models} models loaded in {t_load:.0f}s", flush=True)
    with open(TABLE) as fh:
        tags = [r["species_tag"] for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")]
    if a.only:
        tags = [t for t in tags if t in a.only]
    runp = OUT / "pfam_scan.run.json"
    run = json.loads(runp.read_text()) if runp.exists() else {}
    run.update(pfam_release=release, pfam_version_file=version.strip(), n_pfam_models=n_models,
               pyhmmer=pyhmmer.__version__, hmmer=pyhmmer.__hmmer_version__ if hasattr(pyhmmer, "__hmmer_version__") else "3.4",
               cut="gathering (--cut_ga)", Z=n_models, domZ=n_models, cpus=a.cpus,
               clan_resolution="pfam_scan.pl style; envelope overlap; lowest i-Evalue kept; NE nesting allowed",
               nested_exemption="NE IDs translated to accessions (fix of 2026-12-12; tables written before "
                                "that date were resolved without the exemption)")
    run.setdefault("species", {})
    for tag in tags:
        faa = PROT / f"{tag}.longest_isoform.faa"
        out_raw, out_res = OUT / f"{tag}.pfam.raw.tsv", OUT / f"{tag}.pfam.tsv"
        faa_md5 = file_md5(faa)
        prev = run["species"].get(tag, {})
        if out_res.exists() and out_raw.exists() and not a.force and prev.get("pfam_release") == release \
                and prev.get("proteome_md5") == faa_md5:
            print(f"[{tag}] up to date (same proteome md5 and Pfam release), skipping (use --force)")
            continue
        ts = time.time()
        block, meta = read_proteome(faa, alphabet)
        rows = []
        for hits in pyhmmer.hmmer.hmmsearch(hmms, block, cpus=a.cpus, bit_cutoffs="gathering",
                                            Z=n_models, domZ=n_models):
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
        res = resolve(rows, nested)
        write_tsv(out_raw, rows)
        write_tsv(out_res, res)
        dt = time.time() - ts
        run["species"][tag] = dict(n_proteins=len(meta), n_residues=sum(m[2] for m in meta.values()),
                                   n_domains_raw=len(rows), n_domains_resolved=len(res),
                                   n_proteins_with_domain=len({r["seq_id"] for r in res}),
                                   runtime_s=round(dt, 1), proteome_md5=faa_md5, pfam_release=release,
                                   finished_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        print(f"[{tag}] {len(meta)} proteins, {len(rows)} raw / {len(res)} resolved domains, {dt:.0f}s", flush=True)
        tmp = runp.with_name(runp.name + ".tmp")
        tmp.write_text(json.dumps(run, indent=2))
        os.replace(tmp, runp)
    summarise(run)


def summarise(run):
    out = OUT / "pfam_family_counts.tsv"
    tags = [t for t in run["species"] if (OUT / f"{t}.pfam.tsv").exists()]
    counts = {}
    for t in tags:
        prots = defaultdict(set)
        with open(OUT / f"{t}.pfam.tsv") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["pfam_acc"] in FAMILIES:
                    prots[r["pfam_acc"]].add(r["gene_id"])
        counts[t] = prots
    tmp = out.with_name(out.name + ".tmp")
    with open(tmp, "w") as fh:
        fh.write("pfam_acc\tpfam_name\t" + "\t".join(tags) + "\n")
        for acc, name in FAMILIES.items():
            fh.write(f"{acc}\t{name}\t" + "\t".join(str(len(counts[t].get(acc, ()))) for t in tags) + "\n")
    os.replace(tmp, out)
    print(open(out).read())


if __name__ == "__main__":
    sys.exit(main())
