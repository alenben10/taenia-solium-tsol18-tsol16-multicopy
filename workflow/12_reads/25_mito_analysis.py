"""25_mito_analysis.py (agent C1) -- mitochondrial consensus, variants, heteroplasmy-like sites, lineage.

Inputs: data/reads/variants/mito/pileup/<RUN>.raw.bcf (25_mito.sh; raw mpileup allele counts vs NC_004022.1),
        data/reads/variants/mito/published/{tsol_mitogenomes.fa, nakao2002_cox1_cytb.fa} (GenBank, plain curl),
        data/reads/ref/tsol_wbps_mt.fa (NUMT candidate scaffold_01048:15835-20377).
Outputs: results/read_based/mito_variants.tsv        per run x position: SNVs (consensus != NC_004022.1),
                                                     indels (Illumina, fraction >= 0.5), heteroplasmy-like sites
         results/read_based/mito_pairwise.tsv        pairwise SNV differences among the 7 runs and published
                                                     mitogenomes, in NC_004022.1 coordinates (indels ignored)
         results/read_based/mito_summary.tsv         per run: depth, consensus bp, differences to NC and to
                                                     published genomes, nearest published genome, lineage,
                                                     cox1/cytb nearest Nakao et al. 2002 haplotype
         data/reads/variants/mito/consensus_<RUN>.fa  SNV-only consensus in NC_004022.1 coordinates (N = not called)
Rules: consensus base = major allele when position depth (high-quality bases, MAPQ>=20, BQ>=20) >= 10 and major
fraction >= 0.8; otherwise N. Heteroplasmy-like: depth >= 100, second allele >= 2 % and >= 5 reads with >= 2 reads
on each strand. NUMT check: is the second allele the base of the NUMT candidate at the aligned position?
"""
from __future__ import annotations

import re
import importlib.util
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
_es = importlib.util.spec_from_file_location("_env", Path(__file__).with_name("_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)  # ENVBIN; override: ADHESOME_READS_BIN
E = Path(_env.ENVBIN)
M = REPO / "data/reads/variants/mito"
PUB = M / "published"
RES = REPO / "results/read_based"
RUNS = ["SRR524725", "SRR522868", "SRR522869", "SRR646564", "SRR650708", "SRR644531", "SRR14668031"]
LAB = {"SRR524725": "Mexico TsM Illumina", "SRR522868": "Mexico TsM 454 GS20", "SRR522869": "Mexico TsM 454 Ti",
       "SRR646564": "Peru HiSeq PE", "SRR650708": "Peru HiSeq MP", "SRR644531": "Peru 454",
       "SRR14668031": "Zambia MiSeq"}
IS454 = {"SRR522868", "SRR522869", "SRR644531"}
L = 13709
B = "ACGT"
MIN_DP, MIN_MAJ = 10, 0.8
HP_DP, HP_FRAC, HP_N, HP_STRAND = 100, 0.02, 5, 2
LINEAGE = {  # verified from GenBank geo_loc_name and the cited papers (see README_variants_genomewide.md)
    "NC_004022.1": "Asian (China; Nakao et al. 2003 J Parasitol 89:633)",
    "AB086256.1": "Asian (China; same isolate as NC_004022)",
    "BK061219.1": "Afro/American (Mexico, from SRR524725; Jimenez-Avalos et al. 2023 Parasit Vectors 16:349)",
    "OM967033.1": "Afro/American (Peru 'Puno', from SRR650708; Jimenez-Avalos et al. 2023)",
    "KT591612.2": "Afro/American (Peru 'Huancayo', from SRR644531; Jimenez-Avalos et al. 2023; partial)",
    "MW718881.1": "Afro/American? (Zambia, human feces; unpublished GenBank record)",
    "LC847175.1": "Japan wild boar haplogroup (Hayashi et al. 2025 Int J Parasitol 55:497)",
    "QB322156.1": "Turkey, brown bear (unpublished GenBank record, 2026)",
}


def counts(run):
    fmt = "%POS\t%REF\t%ALT\t%INFO/INDEL[\t%AD\t%ADF\t%ADR]\n"
    out = subprocess.run([str(E / "bcftools"), "query", "-f", fmt, str(M / f"pileup/{run}.raw.bcf")],
                         capture_output=True, text=True, check=True).stdout
    C = np.zeros((L, 4), int)
    CF = np.zeros((L, 4), int)
    CR = np.zeros((L, 4), int)
    ind = []
    for line in out.splitlines():
        pos, ref, alt, isind, ad, adf, adr = line.split("\t")
        p = int(pos) - 1
        al = [ref] + alt.split(",")
        ad, adf, adr = ([int(x) for x in v.split(",")] for v in (ad, adf, adr))
        if isind == "1":
            tot = sum(ad)
            for a, n in zip(al[1:], ad[1:]):
                if a != "<*>" and n > 0:
                    ind.append((p + 1, ref, a, n, tot))
            continue
        for a, n, nf, nr in zip(al, ad, adf, adr):
            if a in B:
                k = B.index(a)
                C[p, k] += n
                CF[p, k] += nf
                CR[p, k] += nr
    return C, CF, CR, ind


def read_fa(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def project(fa: Path, ref: Path):
    """minimap2 -cx asm20 --cs: return {query: array L of bases ('' = not aligned)} in NC coordinates."""
    out = subprocess.run([str(E / "minimap2"), "-cx", "asm20", "--cs", "-t", "1", str(ref), str(fa)],
                         capture_output=True, text=True, check=True).stdout
    tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|\+[a-z]+|\-[a-z]+)")
    res, ident = {}, {}
    refseq = read_fa(ref)["NC_004022.1"]
    for line in out.splitlines():
        f = line.split("\t")
        q, ts = f[0], int(f[7])
        cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
        arr = res.setdefault(q, np.array([""] * L, dtype=object))
        r = ts
        for op in tok.findall(cs):
            if op[0] == ":":
                n = int(op[1:])
                for k in range(r, r + n):
                    if arr[k] == "":
                        arr[k] = refseq[k]
                r += n
            elif op[0] == "*":
                if arr[r] == "":
                    arr[r] = op[2].upper()
                r += 1
            elif op[0] == "-":
                n = len(op) - 1
                for k in range(r, r + n):
                    if arr[k] == "":
                        arr[k] = "-"
                r += n
    return res


def main():
    ref = read_fa(M / "ref/NC_004022.1.fa")["NC_004022.1"]
    # NUMT candidate projected onto NC coordinates
    numt_fa = M / "numt_scaffold_01048_15835-20377.fa"
    subprocess.run(f"{E}/samtools faidx {REPO}/data/reads/ref/tsol_wbps_mt.fa pathogen_TSM_scaffold_01048:15835-20377 > {numt_fa}",
                   shell=True, check=True)
    numt = project(numt_fa, M / "ref/NC_004022.1.fa")
    numt = next(iter(numt.values())) if numt else np.array([""] * L, dtype=object)
    wbps_fa = M / "wbps_mito_contigs.fa"
    subprocess.run(f"{E}/samtools faidx {REPO}/data/reads/ref/tsol_wbps_mt.fa pathogen_TSM_contig_02247 pathogen_TSM_contig_03534 "
                   f"pathogen_TSM_contig_03831:454-3030 > {wbps_fa}", shell=True, check=True)
    wb = project(wbps_fa, M / "ref/NC_004022.1.fa")
    wbps = np.array([""] * L, dtype=object)
    for arr in wb.values():
        wbps = np.where(wbps == "", arr, wbps)
    pub = project(PUB / "tsol_mitogenomes.fa", M / "ref/NC_004022.1.fa")
    pub = {k: v for k, v in pub.items() if k != "NC_004022.1"}
    pub["NC_004022.1"] = np.array(list(ref), dtype=object)
    pub["WBPS19_mito_contigs (TsM assembly)"] = wbps

    cons, var, summ = {}, [], []
    CNT = {run: counts(run) for run in RUNS}
    for run in RUNS:  # consensus first (needed to annotate minor alleles with other runs' consensus)
        C = CNT[run][0]
        dp = C.sum(1)
        mj = np.argmax(C, axis=1)
        fr = C[np.arange(L), mj] / np.maximum(dp, 1)
        cons[run] = np.where((dp >= MIN_DP) & (fr >= MIN_MAJ), np.array(list(B))[mj], "N")
    for run in RUNS:
        C, CF, CR, ind = CNT[run]
        dp = C.sum(1)
        order = np.argsort(-C, axis=1)
        maj, sec = order[:, 0], order[:, 1]
        r_ = np.arange(L)
        majn, secn = C[r_, maj], C[r_, sec]
        frac = np.where(dp > 0, majn / np.maximum(dp, 1), 0)
        ok = (dp >= MIN_DP) & (frac >= MIN_MAJ)
        seq = np.where(ok, np.array(list(B))[maj], "N")
        cons[run] = seq
        with open(M / f"consensus_{run}.fa", "w") as fh:
            fh.write(f">{run}_NC_004022.1_coordinates SNV-only consensus depth>={MIN_DP} major>={MIN_MAJ}\n")
            s = "".join(seq)
            for k in range(0, L, 70):
                fh.write(s[k:k + 70] + "\n")
        for p in np.where(ok & (seq != np.array(list(ref))))[0]:
            var.append(dict(run=run, isolate=LAB[run], pos=p + 1, ref=ref[p], alt=seq[p], type="SNV_consensus",
                            major_allele=seq[p], depth=int(dp[p]), allele_fraction=float(frac[p]), numt_base=numt[p], wbps_mito_base=wbps[p],
                            note=""))
        # heteroplasmy-like
        sf = (CF[r_, sec] >= HP_STRAND) & (CR[r_, sec] >= HP_STRAND)
        hp = (dp >= HP_DP) & (secn >= HP_N) & (secn / np.maximum(dp, 1) >= HP_FRAC) & sf
        for p in np.where(hp)[0]:
            a2 = B[sec[p]]
            others = [o for o in RUNS if o != run and o in cons and cons[o][p] == a2]
            var.append(dict(run=run, isolate=LAB[run], pos=p + 1, ref=ref[p], alt=a2, type="heteroplasmy_like_minor_allele",
                            major_allele=B[maj[p]],
                            depth=int(dp[p]), allele_fraction=float(secn[p] / dp[p]), numt_base=numt[p],
                            wbps_mito_base=wbps[p],
                            note=("minor allele = NUMT base; " if numt[p] == a2 else "") +
                                 (f"minor allele = consensus of {','.join(others)}" if others else "")))
        nind = 0
        for pos, r0, a, n, tot in ind:
            if tot >= MIN_DP and n / tot >= 0.5 and run not in IS454:
                nind += 1
                var.append(dict(run=run, isolate=LAB[run], pos=pos, ref=r0, alt=a, type="indel_consensus", depth=tot,
                                allele_fraction=n / tot, numt_base="", wbps_mito_base="", note="Illumina only"))
        summ.append(dict(run=run, isolate=LAB[run], median_depth=float(np.median(dp)), min_depth=int(dp.min()),
                         consensus_bp=int(ok.sum()), n_SNV_vs_NC_004022=int((ok & (seq != np.array(list(ref)))).sum()),
                         n_heteroplasmy_like=int(hp.sum()),
                         n_heteroplasmy_like_numt_compatible=int(sum(numt[p] == B[sec[p]] for p in np.where(hp)[0])),
                         n_indels_vs_NC_Illumina=nind if run not in IS454 else np.nan))
    V = pd.DataFrame(var)
    V.to_csv(RES / "mito_variants.tsv", sep="\t", index=False, float_format="%.4g")

    # pairwise differences (SNV, positions called in both; '-' and N excluded)
    allseq = {r: np.array(cons[r], dtype=object) for r in RUNS}
    allseq.update(pub)
    names = list(allseq)
    pw = []
    for a in names:
        for b in names:
            x, y = allseq[a], allseq[b]
            okk = np.isin(x, list(B)) & np.isin(y, list(B))
            pw.append(dict(seq_a=a, seq_b=b, compared_bp=int(okk.sum()), snv_differences=int((x[okk] != y[okk]).sum()),
                           p_distance=float((x[okk] != y[okk]).mean()) if okk.sum() else np.nan))
    P = pd.DataFrame(pw)
    P = P[P.seq_a != P.seq_b]
    P.to_csv(RES / "mito_pairwise.tsv", sep="\t", index=False, float_format="%.5g")

    # Nakao 2002 cox1/cytb haplotypes
    nk = project(PUB / "nakao2002_cox1_cytb.fa", M / "ref/NC_004022.1.fa")
    gbinfo = {}
    cur = None
    for line in open(PUB / "nakao2002_cox1_cytb.gb"):
        if line.startswith("ACCESSION"):
            cur = line.split()[1]
        if line.startswith("DEFINITION"):
            gbinfo.setdefault("def", {})
        if "/country=" in line or "/geo_loc_name=" in line:
            gbinfo[cur] = line.split("=", 1)[1].strip().strip('"')
    S = pd.DataFrame(summ)
    for k, row in S.iterrows():
        x = allseq[row.run]
        best = []
        for pn in pub:
            y = pub[pn]
            okk = np.isin(x, list(B)) & np.isin(y, list(B))
            best.append((int((x[okk] != y[okk]).sum()), int(okk.sum()), pn))
        best.sort()
        S.loc[k, "nearest_published"] = f"{best[0][2]} ({best[0][0]} diffs / {best[0][1]} bp)"
        S.loc[k, "diffs_to_NC_004022.1_Asian"] = next(f"{d} / {n}" for d, n, pn in best if pn == "NC_004022.1")
        for pn in ("BK061219.1", "OM967033.1", "KT591612.2", "MW718881.1", "LC847175.1", "QB322156.1",
                   "WBPS19_mito_contigs (TsM assembly)"):
            S.loc[k, f"diffs_to_{pn}"] = next((f"{d} / {n}" for d, n, q in best if q == pn), "")
        for gene, prefix in (("cox1", "AB0664"), ("cytb", "AB0665")):
            hb = []
            for q, y in nk.items():
                acc = q.split(".")[0]
                if not acc.startswith(prefix):
                    continue
                okk = np.isin(x, list(B)) & np.isin(y, list(B))
                hb.append((int((x[okk] != y[okk]).sum()), int(okk.sum()), q, gbinfo.get(acc, "")))
            hb.sort()
            if hb:
                S.loc[k, f"nearest_Nakao2002_{gene}"] = "; ".join(f"{q} {c} ({d}/{n})" for d, n, q, c in hb[:3])
    S.to_csv(RES / "mito_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 120)
    print(S.T.to_string())
    print(P[P.seq_a.isin(RUNS) & P.seq_b.isin(RUNS)].pivot(index="seq_a", columns="seq_b", values="snv_differences").to_string())


if __name__ == "__main__":
    main()
