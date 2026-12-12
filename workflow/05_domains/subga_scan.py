#!/usr/bin/env python3
"""Sensitivity companion to pfam_scan.py: sub-gathering-threshold hits for the
adhesion-related families listed in pfam_scan.FAMILIES.

    python -I workflow/05_domains/subga_scan.py [--cpus 24] [--evalue 0.01]

Pfam GA thresholds are deliberately conservative; short or divergent domains (e.g. the
fn3-like domain of the TSOL18/45W oncosphere antigens) can score below GA. This script
searches only the selected families with an independent-E-value cut-off (default
i-Evalue <= 0.01, same Z = domZ = number of Pfam-A models as the main scan) and writes
every domain that does NOT pass GA, so it can be used as an explicitly-labelled
lower-confidence evidence tier. It never alters the GA tables.

Output: results/domains/<tag>.pfam.subGA_adhesion.tsv (same columns as pfam_scan plus
`passes_ga`=0 and `overlaps_ga_domain_same_clan`).
"""
import argparse
import csv
import os
import sys
import time
from pathlib import Path

import pyhmmer

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))  # sibling module; -I does not add the script dir
import pfam_scan as ps  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpus", type=int, default=24)
    ap.add_argument("--evalue", type=float, default=0.01)
    a = ap.parse_args()
    hmm_path = ps.ensure_hmm()
    fam2clan, _ = ps.load_clans()
    with pyhmmer.plan7.HMMFile(str(hmm_path)) as hf:
        all_hmms = list(hf)
    n_models = len(all_hmms)
    hmms = [h for h in all_hmms if ps.dec(h.accession).split(".")[0] in ps.FAMILIES]
    del all_hmms
    alphabet = pyhmmer.easel.Alphabet.amino()
    with open(ps.TABLE) as fh:
        tags = [r["species_tag"] for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")]
    for tag in tags:
        t0 = time.time()
        block, meta = ps.read_proteome(ps.PROT / f"{tag}.longest_isoform.faa", alphabet)
        ga_rows = []
        gp = ps.OUT / f"{tag}.pfam.tsv"
        if gp.exists():
            with open(gp) as fh:
                ga_rows = list(csv.DictReader(fh, delimiter="\t"))
        rows = []
        for hits in pyhmmer.hmmer.hmmsearch(hmms, block, cpus=a.cpus, E=1e3, domE=a.evalue,
                                            Z=n_models, domZ=n_models):
            q = hits.query
            acc_v = ps.dec(q.accession); acc = acc_v.split(".")[0]
            ga1, ga2 = q.cutoffs.gathering
            clan = fam2clan.get(acc, ("", ""))
            for hit in hits:
                sid = ps.dec(hit.name)
                gid, pid, plen = meta[sid]
                for d in hit.domains:
                    if d.i_evalue > a.evalue:
                        continue
                    if hit.score >= ga1 and d.score >= ga2:
                        continue  # passes GA -> already in the main tables
                    al = d.alignment
                    ov = [g["pfam_acc"] for g in ga_rows if g["seq_id"] == sid and clan[0]
                          and g["clan_acc"] == clan[0] and int(g["env_from"]) <= d.env_to
                          and int(g["env_to"]) >= d.env_from]
                    rows.append(dict(species_tag=tag, seq_id=sid, gene_id=gid, protein_id=pid, protein_length=plen,
                                     pfam_acc=acc, pfam_acc_version=acc_v, pfam_name=ps.dec(q.name),
                                     pfam_description=ps.dec(q.description or b""), clan_acc=clan[0] or "",
                                     clan_name=clan[1] or "", i_evalue=d.i_evalue, c_evalue=d.c_evalue,
                                     domain_score=d.score, domain_bias=d.bias, seq_score=hit.score,
                                     seq_evalue=hit.evalue, env_from=d.env_from, env_to=d.env_to,
                                     ali_from=al.target_from, ali_to=al.target_to, hmm_from=al.hmm_from,
                                     hmm_to=al.hmm_to, hmm_len=q.M, ga_seq=ga1, ga_dom=ga2, passes_ga=0,
                                     overlaps_ga_domain_same_clan=",".join(sorted(set(ov)))))
        out = ps.OUT / f"{tag}.pfam.subGA_adhesion.tsv"
        cols = ps.COLS + ["passes_ga", "overlaps_ga_domain_same_clan"]
        tmp = out.with_name(out.name + ".tmp")
        with open(tmp, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in sorted(rows, key=lambda r: (r["seq_id"], r["env_from"])):
                w.writerow({**r, "i_evalue": f"{r['i_evalue']:.3g}", "c_evalue": f"{r['c_evalue']:.3g}",
                            "seq_evalue": f"{r['seq_evalue']:.3g}", "domain_score": f"{r['domain_score']:.1f}",
                            "domain_bias": f"{r['domain_bias']:.1f}", "seq_score": f"{r['seq_score']:.1f}"})
        os.replace(tmp, out)
        print(f"[{tag}] {len(rows)} sub-GA domains in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    sys.exit(main())
