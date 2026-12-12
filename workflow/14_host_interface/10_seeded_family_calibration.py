#!/usr/bin/env python3
"""Outgroup calibration of the two taeniid-seeded panel families (GP50 = PF18997/DUF5727, 8-kDa = PF05596)
and reproduction of reviewer 2's GP50 blastp count.

    python -I workflow/14_host_interface/10_seeded_family_calibration.py

1. Unthresholded hmmsearch (no GA, E <= 10 reporting, Z = domZ = 53,275 as in the Pfam scans) of the two HMMs
   (byte-exact copies inside data/outgroups/pfam_clansubset/Pfam-A.clansubset.hmm) against all 20 gene sets.
   Per family x gene set: n proteins >= GA (sequence GA1), best sequence bit score, best score of a protein
   below GA. Per family: lowest-scoring GA member, best NON-CESTODE score anywhere (the 'ceiling'), and its
   margin below GA. GA is Pfam's curated threshold; it is reported against the ceiling, NOT tuned.
2. blastp (BLAST+, default scoring, E <= 1e-10, as reviewer 2) of the published GP50 sequences
   (data/outgroups/gp50_seeds/gp50_seeds.fasta; Q6XR71 + isoforms a/b/c) against tsol_wbps; per gene: PF18997
   GA membership vs blastp hit (Q6XR71 alone, any seed).
Outputs (results/host_interface/): taeniid_seeded_family_calibration.tsv (per family x gene set + a summary row
per family with species_tag = ALL), gp50_blastp_vs_pfam_tsol.tsv, taeniid_seeded_family_calibration.run.json
"""
from __future__ import annotations

import json
import subprocess
import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
import tempfile
from collections import defaultdict
from pathlib import Path

import pyhmmer

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hilib  # noqa: E402

REPO = hilib.REPO
OUT = REPO / "results" / "host_interface"
HMMFILE = REPO / "data/outgroups/pfam_clansubset/Pfam-A.clansubset.hmm"
SEEDS = REPO / "data/outgroups/gp50_seeds/gp50_seeds.fasta"
FAMS = {"PF18997": "gp50", "PF05596": "taeniidae_antigen_8kDa"}
CESTODES = set(hilib.TAEN) | {"tsol_gb", "hmic", "mcor"}
Z = 53275


def load_hmms():
    out = {}
    with pyhmmer.plan7.HMMFile(str(HMMFILE)) as hf:
        for h in hf:
            acc = hilib_dec(h.accession).split(".")[0]
            if acc in FAMS:
                out[acc] = h
    if set(out) != set(FAMS):
        raise SystemExit(f"HMMs missing from {HMMFILE}: {set(FAMS) - set(out)}")
    return out


def hilib_dec(x):
    return x.decode() if isinstance(x, bytes) else x


def main() -> int:
    hmms = load_hmms()
    alphabet = pyhmmer.easel.Alphabet.amino()
    rows, best_noncest, min_member = [], defaultdict(lambda: (float("-inf"), "")), {}
    for tag in hilib.ALL20:
        with pyhmmer.easel.SequenceFile(str(hilib.proteome_path(tag)), digital=True, alphabet=alphabet) as sf:
            block = sf.read_block()
        mem = defaultdict(set)
        for r in hilib.read_tsv(OUT / "panel_membership_all_species.tsv"):
            if r["species_tag"] == tag:
                mem[r["family_id"]].add(r["gene_id"])
        for hits in pyhmmer.hmmer.hmmsearch(list(hmms.values()), block, cpus=1, E=10.0, Z=Z, domZ=Z):
            acc = hilib_dec(hits.query.accession).split(".")[0]
            ga = hits.query.cutoffs.gathering[0]
            scores = [(h.score, hilib_dec(h.name).split("|")[1]) for h in hits]
            above = [s for s in scores if s[0] >= ga]
            below = [s for s in scores if s[0] < ga]
            members = mem[FAMS[acc]]
            ms = [s for s in scores if s[1] in members]
            rows.append(dict(family_id=FAMS[acc], pfam_acc=acc, species_tag=tag, group=hilib.GROUP[tag],
                             ga_seq_bits=ga, n_reported_hits_E10=len(scores), n_seq_score_ge_GA=len(above),
                             n_panel_members_clan_resolved_GA=len(members),
                             best_seq_bits=round(max(scores)[0], 1) if scores else "NA",
                             best_seq_gene=max(scores)[1] if scores else "",
                             best_below_GA_bits=round(max(below)[0], 1) if below else "NA",
                             best_below_GA_gene=max(below)[1] if below else "",
                             min_member_seq_bits=round(min(ms)[0], 1) if ms else "NA"))
            if tag not in CESTODES and scores and max(scores)[0] > best_noncest[acc][0]:
                best_noncest[acc] = (max(scores)[0], f"{tag}|{max(scores)[1]}")
            if tag in CESTODES and ms:
                cur = min_member.get(acc, (float("inf"), ""))
                if min(ms)[0] < cur[0]:
                    min_member[acc] = (min(ms)[0], f"{tag}|{min(ms)[1]}")
        print(tag, flush=True)
    for acc, fid in FAMS.items():
        ga = hmms[acc].cutoffs.gathering[0]
        bn = best_noncest[acc]
        cm = hilib.ceiling_margin(ga, bn[0] if bn[1] else None)
        rows.append(dict(family_id=fid, pfam_acc=acc, species_tag="ALL", group="summary", ga_seq_bits=ga,
                         n_reported_hits_E10="", n_seq_score_ge_GA=sum(r["n_seq_score_ge_GA"] for r in rows
                                                                       if r["pfam_acc"] == acc and r["species_tag"] != "ALL"),
                         n_panel_members_clan_resolved_GA="",
                         best_seq_bits="", best_seq_gene="",
                         best_below_GA_bits="", best_below_GA_gene="",
                         min_member_seq_bits=round(min_member[acc][0], 1) if acc in min_member else "NA",
                         lowest_scoring_cestode_member=min_member.get(acc, ("", ""))[1],
                         best_noncestode_bits=(round(bn[0], 1) if bn[1] else "none reported (E <= 10)"),
                         best_noncestode_hit=bn[1],
                         ga_minus_best_noncestode_bits=cm["margin"], calibration_status=cm["status"]))
    cols = ["family_id", "pfam_acc", "species_tag", "group", "ga_seq_bits", "n_reported_hits_E10", "n_seq_score_ge_GA",
            "n_panel_members_clan_resolved_GA", "best_seq_bits", "best_seq_gene", "best_below_GA_bits",
            "best_below_GA_gene", "min_member_seq_bits", "lowest_scoring_cestode_member", "best_noncestode_bits",
            "best_noncestode_hit", "ga_minus_best_noncestode_bits", "calibration_status"]
    hilib.write_tsv(OUT / "taeniid_seeded_family_calibration.tsv", rows, cols)

    # ---- blastp of the published GP50 sequences against T. solium (reviewer 2: Q6XR71, E <= 1e-10)
    with tempfile.TemporaryDirectory() as td:
        res = subprocess.run(["blastp", "-query", str(SEEDS), "-subject", str(hilib.proteome_path("tsol_wbps")),
                              "-evalue", "1e-10", "-max_target_seqs", "1000",
                              "-outfmt", "6 qseqid sseqid pident length evalue bitscore"],
                             check=True, capture_output=True, text=True, cwd=td)
        ver = subprocess.run(["blastp", "-version"], capture_output=True, text=True).stdout.splitlines()[0]
    hits = defaultdict(dict)
    for line in res.stdout.splitlines():
        q, s, pid, ln, ev, bs = line.split("\t")
        q = q.split("|")[1] if "|" in q else q
        g = s.split("|")[1]
        if q not in hits[g] or float(ev) < hits[g][q][0]:
            hits[g][q] = (float(ev), float(bs), float(pid))
    mem = {r["gene_id"]: r for r in hilib.read_tsv(OUT / "panel_membership_all_species.tsv")
           if r["species_tag"] == "tsol_wbps" and r["family_id"] == "gp50"}
    out = []
    for g in sorted(set(hits) | set(mem)):
        h71 = hits.get(g, {}).get("Q6XR71")
        anyb = min(hits.get(g, {}).values(), default=None)
        out.append(dict(gene_id=g, pf18997_member="yes" if g in mem else "no",
                        pf18997_best_domain_bits=mem[g]["score"] if g in mem else "",
                        pf18997_n_domains=mem[g]["n_domains"] if g in mem else "",
                        blastp_Q6XR71_evalue=f"{h71[0]:.2g}" if h71 else "", blastp_Q6XR71_bits=h71[1] if h71 else "",
                        blastp_Q6XR71_pident=h71[2] if h71 else "",
                        blastp_any_seed_best_evalue=f"{anyb[0]:.2g}" if anyb else "",
                        category=("both" if (g in mem and h71) else "pfam_only" if g in mem else
                                  "blastp_Q6XR71_only" if h71 else "blastp_isoform_seed_only")))
    hilib.write_tsv(OUT / "gp50_blastp_vs_pfam_tsol.tsv", out, list(out[0].keys()))
    n71 = sum(1 for r in out if r["blastp_Q6XR71_evalue"])
    summary = dict(pf18997_members=len(mem), blastp_Q6XR71_hits_E1e10=n71,
                   blastp_any_seed_hits_E1e10=sum(1 for r in out if r["blastp_any_seed_best_evalue"]),
                   both=sum(1 for r in out if r["category"] == "both"),
                   pfam_only=sum(1 for r in out if r["category"] == "pfam_only"),
                   blastp_Q6XR71_only=sum(1 for r in out if r["category"] == "blastp_Q6XR71_only"))
    run = dict(script="workflow/14_host_interface/10_seeded_family_calibration.py", blastp=ver,
               pyhmmer=pyhmmer.__version__, Z=Z, hmm_file=hilib.rel(HMMFILE), hmm_file_md5=hilib.md5(HMMFILE),
               seeds=hilib.rel(SEEDS), seeds_md5=hilib.md5(SEEDS), gp50_tsol_summary=summary)
    (OUT / "taeniid_seeded_family_calibration.run.json").write_text(json.dumps(run, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
