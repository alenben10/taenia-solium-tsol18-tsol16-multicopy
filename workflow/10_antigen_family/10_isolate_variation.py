#!/usr/bin/env python3
"""Orthologous loci between the four T. solium assemblies and their sequence differences.

Orthology: every curated core locus (gene span +- 1 kb) is compared with blastn against the loci of
the other assemblies. Edges = reciprocal best hits with identity >= 95 % over >= 50 % of the
shorter region; orthogroups = connected components. A hit is flagged paralogue-ambiguous when the
second-best locus in the same target assembly scores >= 98 % of the best bit score.
Variants: the reference member (priority tsol_wbps > tsol_mex > tsol_hua > tsol_pun) gene region
is aligned (MAFFT, global) to each other member; differences inside the reference CDS are reported
with codon / amino-acid consequence and protein region (signal peptide / FnIII / other).
Assemblies: tsol_wbps and tsol_mex are two assemblies of the same Mexican isolate (TsM) -> their
differences estimate assembly/consensus error; tsol_hua = Huancayo worm; tsol_pun = pooled reads of
two Peruvian worms (one of them the Huancayo worm), so hua and pun are NOT independent.
Outputs: data/antigen_family/variation/{orthogroups.tsv,variants.tsv,pairs.tsv}
"""
import collections, subprocess, re
from pathlib import Path
import pandas as pd
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
C = ROOT / "data/antigen_family/curation"
O = ROOT / "data/antigen_family/variation"; O.mkdir(parents=True, exist_ok=True)
PRI = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
FL = 1000


def sh(c, **kw):
    return subprocess.run(c, shell=True, check=True, executable="/bin/bash", **kw)


def fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def rc(s):
    return str(Seq(s).reverse_complement())


def main():
    M = pd.read_csv(C / "tsol_models.tsv", sep="\t")
    F = pd.read_csv(C / "tsol_protein_features.tsv", sep="\t").set_index("id")
    G = {t: fasta(ROOT / f"data/antigen_family/genomes_tsol/{t}.fa") for t in PRI}
    reg = {}
    info = {}
    for r in M.itertuples():
        ctg = G[r.assembly][r.contig]
        s0, e0 = max(1, r.start - FL), min(len(ctg), r.end + FL)
        seq = ctg[s0 - 1:e0]
        if r.strand == "-":
            seq = rc(seq)
        reg[r.locus] = seq
        cds = [tuple(map(int, x.split("-"))) for x in r.exons.split(",")]
        # CDS positions in region coordinates (gene orientation, 0-based)
        if r.strand == "+":
            pos = [p - s0 for s, e in cds for p in range(s, e + 1)]
        else:
            pos = [e0 - p for s, e in cds[::-1] for p in range(e, s - 1, -1)]
        info[r.locus] = dict(assembly=r.assembly, cdspos=pos, s0=s0, e0=e0, strand=r.strand, contig=r.contig)
    with open(O / "regions.fna", "w") as f:
        for k, s in reg.items():
            f.write(f">{k}\n{s}\n")
    sh(f"source ${{ADHESOME_CONDA_BASE:-$(conda info --base)}}/etc/profile.d/conda.sh && conda activate adhesome && "
       f"blastn -query {O}/regions.fna -subject {O}/regions.fna -outfmt '6 qseqid sseqid pident length qlen slen bitscore sstrand' "
       f"-evalue 1e-20 -max_hsps 1 > {O}/regions.bln")
    best = collections.defaultdict(list)
    for l in open(O / "regions.bln"):
        q, s, pid, ln, ql, sl, b, st = l.split()
        if q.split(":")[0] == s.split(":")[0]:
            continue
        best[(q, s.split(":")[0])].append((float(b), s, float(pid), int(ln) / min(int(ql), int(sl)), st))
    top = {}
    for k, v in best.items():
        v.sort(reverse=True)
        amb = len(v) > 1 and v[1][0] >= 0.98 * v[0][0]
        top[k] = (v[0][1], v[0][2], v[0][3], amb, v[0][0], v[0][4])
    par = {k: k for k in reg}

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]; a = par[a]
        return a
    pairs = []
    for (q, ta), (s, pid, cov, amb, b, st) in top.items():
        back = top.get((s, q.split(":")[0]))
        rbh = back is not None and back[0] == q
        pairs.append(dict(query=q, target_assembly=ta, best_target=s, pident=pid, cov=round(cov, 3), rbh=rbh,
                          paralog_ambiguous=amb, bits=b, strand=st))
        if rbh and pid >= 95 and cov >= 0.5 and st == "plus":
            par[find(q)] = find(s)
    P = pd.DataFrame(pairs); P.to_csv(O / "pairs.tsv", sep="\t", index=False)
    og = collections.defaultdict(list)
    for k in reg:
        og[find(k)].append(k)
    rows, vrows = [], []
    n = 0
    for members in sorted(og.values(), key=lambda m: min(PRI.index(info[x]["assembly"]) for x in m)):
        n += 1
        ogid = f"OG{n:03d}"
        members.sort(key=lambda x: PRI.index(info[x]["assembly"]))
        ref = members[0]
        amb = any(P[(P["query"] == x)].paralog_ambiguous.any() for x in members)
        for x in members:
            rows.append(dict(orthogroup=ogid, locus=x, assembly=info[x]["assembly"], reference=ref,
                             n_members=len(members), assemblies=",".join(sorted({info[y]["assembly"] for y in members}, key=PRI.index)),
                             paralog_ambiguous=amb))
        # variants vs reference
        rcds = info[ref]["cdspos"]; rcds_set = {p: i for i, p in enumerate(rcds)}
        rseq = reg[ref]
        cds_nt = "".join(rseq[p] for p in rcds).upper()
        feats = F.loc[ref] if ref in F.index else None
        sp_end = int(feats.sp_deepsig_cleave_after) if feats is not None and str(feats.sp_deepsig_cleave_after) not in ("", "nan") else 0
        fn3 = [tuple(map(int, d.split("-"))) for d in str(feats.fn3_oaf_domains).split(";") if "-" in d] if feats is not None else []
        for x in members[1:]:
            tmp = O / "tmp_pair.fa"
            with open(tmp, "w") as f:
                f.write(f">r\n{rseq}\n>q\n{reg[x]}\n")
            out = sh(f"source ${{ADHESOME_CONDA_BASE:-$(conda info --base)}}/etc/profile.d/conda.sh && conda activate adhesome && mafft --quiet --globalpair --maxiterate 100 {tmp}",
                     capture_output=True, text=True).stdout
            al = {}
            for blk in out.split(">")[1:]:
                h, *sq = blk.split("\n"); al[h.strip()] = "".join(sq).upper()
            a, b = al["r"], al["q"]
            ri = -1
            # restrict to the overlap of the two sequences (ignore flank ends not covered)
            first = max(re.search(r"[^-]", a).start(), re.search(r"[^-]", b).start())
            last = min(len(a) - re.search(r"[^-]", a[::-1]).start(), len(b) - re.search(r"[^-]", b[::-1]).start())
            n_sub = n_ind = covered = 0
            for i, (ca, cb) in enumerate(zip(a, b)):
                if ca != "-":
                    ri += 1
                if i < first or i >= last:
                    continue
                incds = ri in rcds_set and ca != "-"
                if incds:
                    covered += 1
                if ca == cb or not (ri in rcds_set or (ca == "-" and ri + 1 in rcds_set)):
                    continue
                if "N" in (ca, cb):
                    continue
                kind = "indel" if "-" in (ca, cb) else "SNV"
                cpos = rcds_set.get(ri, rcds_set.get(ri + 1, -1))
                codon_i = cpos // 3
                aa_pos = codon_i + 1
                ref_codon = cds_nt[codon_i * 3: codon_i * 3 + 3]
                aa_ref = str(Seq(ref_codon).translate()) if len(ref_codon) == 3 else ""
                aa_alt, conseq = "", "frameshift_or_inframe_indel"
                if kind == "SNV":
                    alt = list(ref_codon); alt[cpos % 3] = cb; alt = "".join(alt)
                    aa_alt = str(Seq(alt).translate())
                    conseq = "synonymous" if aa_alt == aa_ref else ("stop_gained" if aa_alt == "*" else "missense")
                    n_sub += 1
                else:
                    n_ind += 1
                region = "signal_peptide" if aa_pos <= sp_end else ("FnIII" if any(s_ <= aa_pos <= e_ for s_, e_ in fn3) else "other")
                vrows.append(dict(orthogroup=ogid, reference=ref, compared=x, compared_assembly=info[x]["assembly"],
                                  type=kind, cds_pos=cpos + 1, aa_pos=aa_pos, ref_nt=ca, alt_nt=cb, ref_codon=ref_codon,
                                  aa_ref=aa_ref, aa_alt=aa_alt, consequence=conseq, protein_region=region))
            rows[-len(members) + members.index(x)].update(cds_bp_compared=covered, cds_len=len(rcds), n_snv=n_sub, n_indel_cols=n_ind)
    OG = pd.DataFrame(rows); OG.to_csv(O / "orthogroups.tsv", sep="\t", index=False)
    pd.DataFrame(vrows).to_csv(O / "variants.tsv", sep="\t", index=False)
    print(OG.groupby("assemblies").orthogroup.nunique())


if __name__ == "__main__":
    main()
