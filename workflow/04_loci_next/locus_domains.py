#!/usr/bin/env python3
"""Pfam domains encoded by each locus (independent check of the family label).

Why: hsp_to_loci assigns a locus the `primary_family` of its best library proteins. Many library
proteins are multidomain (or chimeric gene models) and were selected for an adhesion domain they carry
elsewhere, so a genomic gene that matches only their kinase / helicase / RT part inherits an adhesion
family label (observed on the pilot slice and on the WBPS genome). This script translates what each
locus actually aligns to and scans it with Pfam-A (GA thresholds, clan-resolved, as 05_domains).

  python workflow/07_run/locus_domains.py --dataset tsol_wbps --genome <genome.fa.gz> [--cpus 6]

Locus protein = translation of the union of the HSP segments of all chains assigned to the locus
(non-bridging), intervals merged only when in the same frame (start offset divisible by 3), ordered
along the strand and concatenated (exons joined; no stop codons kept: '*' -> 'X').
Outputs in data/loci/<ds>/:
  <ds>.locus_protein.faa      translated locus regions
  <ds>.locus_pfam.tsv         clan-resolved GA-passing Pfam domains per locus (05_domains columns)
  <ds>.locus_domains.tsv      per locus: pfam architecture, adhesion families whose Pfam signature is
                              present, family_domain_status (confirmed / not_confirmed / no_pfam_signature),
                              domain_family (highest-precedence family with a signature present)
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import time
from collections import defaultdict
from pathlib import Path

import pandas as pd
import pyhmmer

REPO = Path(__file__).resolve().parents[2]
CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def translate(nt):
    nt = nt.upper()
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3)).replace("*", "X")


def read_fasta(path, keep):
    seqs, name, buf = {}, None, []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name in keep:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name in keep:
                buf.append(line.strip())
    if name in keep:
        seqs[name] = "".join(buf)
    return seqs


def parse_segs(s):
    out = []
    for t in str(s).split(","):
        if "-" in t:
            a, b = t.split("-")
            out.append((int(a), int(b)))
    return out


def locus_intervals(segs):
    """merge same-frame overlapping intervals; for overlaps across frames keep the longer one."""
    segs = sorted(set(segs))
    merged = []
    for s, e in segs:
        for m in merged:
            if s <= m[1] and e >= m[0] and (s - m[0]) % 3 == 0:
                m[0], m[1] = min(m[0], s), max(m[1], e)
                break
        else:
            merged.append([s, e])
    merged.sort(key=lambda m: -(m[1] - m[0]))
    kept = []
    for s, e in merged:
        if not any(s <= k[1] and e >= k[0] for k in kept):
            kept.append([s, e])
    return sorted(kept)


LOCUS_DOMAINS_COLS = ["locus_id", "protein_aa", "n_pfam", "pfam_architecture", "pfam_accessions",
                      "adhesion_families_with_domain", "domain_family", "family", "family_domain_status"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--loci-dir")
    ap.add_argument("--cpus", type=int, default=6)
    ap.add_argument("--families", default=str(REPO / "config/adhesion_families.tsv"))
    a = ap.parse_args()
    ds = a.dataset
    ldir = Path(a.loci_dir or REPO / "data/loci" / ds)
    spec = importlib.util.spec_from_file_location("pfam_scan", REPO / "workflow/05_domains/pfam_scan.py")
    ps = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ps)

    loci = pd.read_csv(ldir / f"{ds}.loci.tsv", sep="\t", low_memory=False)
    chains = pd.read_csv(ldir / f"{ds}.chains.tsv", sep="\t", usecols=["locus_id", "segments", "bridging"], low_memory=False)
    chains = chains[chains.locus_id.notna() & ~chains.bridging.astype(str).str.lower().eq("true")]
    segs = defaultdict(list)
    for r in chains.itertuples(index=False):
        segs[r.locus_id].extend(parse_segs(r.segments))
    genome = read_fasta(a.genome, set(loci.contig))
    faa = ldir / f"{ds}.locus_protein.faa"
    prot = {}
    with open(faa, "w") as fh:
        for r in loci.itertuples(index=False):
            ivs = locus_intervals(segs.get(r.locus_id) or parse_segs(r.segments))
            g = genome[r.contig]
            if r.strand == "+":
                p = "".join(translate(g[s - 1:e]) for s, e in ivs)
            else:
                p = "".join(translate(g[s - 1:e].translate(COMP)[::-1]) for s, e in reversed(ivs))
            prot[r.locus_id] = p
            fh.write(f">{r.locus_id}\n{p}\n")
    t0 = time.time()
    fam2clan, nested = ps.load_clans()
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.plan7.HMMFile(str(ps.ensure_hmm())) as hf:
        hmms = list(hf)
    if prot:
        with pyhmmer.easel.SequenceFile(str(faa), digital=True, alphabet=alphabet) as sf:
            block = sf.read_block()
    else:  # zero loci (a RESULT, e.g. a negative control): empty FASTA, header-only tables below
        block = pyhmmer.easel.DigitalSequenceBlock(alphabet)
    rows = []
    for hits in pyhmmer.hmmer.hmmsearch(hmms, block, cpus=a.cpus, bit_cutoffs="gathering", Z=len(hmms), domZ=len(hmms)):
        qy = hits.query
        acc_v = ps.dec(qy.accession)
        acc = acc_v.split(".")[0]
        clan = fam2clan.get(acc, ("", ""))
        for hit in hits:
            if not hit.included:
                continue
            sid = ps.dec(hit.name)
            for d in hit.domains:
                if not d.included:
                    continue
                al = d.alignment
                rows.append(dict(species_tag=ds, seq_id=sid, gene_id=sid, protein_id=sid, protein_length=len(prot[sid]),
                                 pfam_acc=acc, pfam_acc_version=acc_v, pfam_name=ps.dec(qy.name),
                                 pfam_description=ps.dec(qy.description or b""), clan_acc=clan[0] or "", clan_name=clan[1] or "",
                                 i_evalue=d.i_evalue, c_evalue=d.c_evalue, domain_score=d.score, domain_bias=d.bias,
                                 seq_score=hit.score, seq_evalue=hit.evalue, env_from=d.env_from, env_to=d.env_to,
                                 ali_from=al.target_from, ali_to=al.target_to, hmm_from=al.hmm_from, hmm_to=al.hmm_to,
                                 hmm_len=qy.M, ga_seq=qy.cutoffs.gathering[0], ga_dom=qy.cutoffs.gathering[1]))
    res = ps.resolve(rows, nested)
    ps.write_tsv(ldir / f"{ds}.locus_pfam.tsv", res)
    print(f"[locus_domains] {len(prot)} loci, {sum(map(len, prot.values()))} aa, {len(res)} domains, {time.time() - t0:.0f}s")

    fam = pd.read_csv(a.families, sep="\t").sort_values("precedence")
    fam_pf = {r.family_id: set(str(r.pfam_accessions).split(";")) - {"nan", ""} for r in fam.itertuples()}
    order = list(fam.family_id)
    dom = defaultdict(list)
    for r in sorted(res, key=lambda r: (r["seq_id"], r["env_from"])):
        dom[r["seq_id"]].append((r["pfam_acc"], r["pfam_name"]))
    out = []
    for r in loci.itertuples(index=False):
        d = dom.get(r.locus_id, [])
        accs = {x for x, _ in d}
        fams = [f for f in order if fam_pf.get(f) and fam_pf[f] & accs]
        sig = fam_pf.get(r.family, set())
        status = "no_pfam_signature" if not sig else ("confirmed" if sig & accs else "not_confirmed")
        out.append(dict(locus_id=r.locus_id, protein_aa=len(prot[r.locus_id]), n_pfam=len(d),
                        pfam_architecture=";".join(n for _, n in d), pfam_accessions=";".join(x for x, _ in d),
                        adhesion_families_with_domain=";".join(fams), domain_family=fams[0] if fams else "",
                        family=r.family, family_domain_status=status))
    pd.DataFrame(out, columns=LOCUS_DOMAINS_COLS).to_csv(ldir / f"{ds}.locus_domains.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
