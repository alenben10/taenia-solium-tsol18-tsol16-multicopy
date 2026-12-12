#!/usr/bin/env python3
"""05_classify_host.py <run> <PE 0|1> - classify the sampled T. solium-unmapped reads as pig / human / ambiguous /
unclassified from data/reads/host/screen/<run>.host.sam.gz (see 05_host_screen.sh for the rules) and update
results/read_based/host_fraction.tsv. Unclassified reads get a small local composition check (no database search)."""
import csv, gzip, importlib.util, math, os, subprocess, sys
from collections import Counter, defaultdict

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
S = os.path.join(REPO, "data/reads/host/screen")
OUT = os.path.join(REPO, "results/read_based/host_fraction.tsv")
ORDER = ["SRR14668031", "SRR524725", "SRR646564", "SRR650708", "SRR644531", "SRR522868", "SRR522869", "SRR522870"]
DIFF = 10
_es = importlib.util.spec_from_file_location("_env", os.path.join(os.path.dirname(os.path.abspath(__file__)), "_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)  # ENVBIN; override: ADHESOME_READS_BIN
ADAPTERS = ("AGATCGGAAGAGC", "CTGTCTCTTATACACATCT", "GCTCTTCCGATCT")


def read_fastq(path):
    with open(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().rstrip(); fh.readline(); fh.readline()
            yield h[1:].split()[0], s


def entropy3(s):
    c = Counter(s[i:i + 3] for i in range(len(s) - 2))
    n = sum(c.values())
    return -sum(v / n * math.log2(v / n) for v in c.values()) if n else 0.0


def main():
    run, pe = sys.argv[1], sys.argv[2] == "1"
    files = [f"{run}.sample_1.fq", f"{run}.sample_2.fq"] if pe else [f"{run}.sample_SE.fq"]
    seqs = defaultdict(dict)
    for mate, fn in enumerate(files, start=1):
        for name, s in read_fastq(os.path.join(S, fn)):
            seqs[name][mate if pe else 1] = s
    best = defaultdict(lambda: {"ssc": {}, "hsa": {}})
    with gzip.open(os.path.join(S, f"{run}.host.sam.gz"), "rt") as fh:
        for line in fh:
            if line[0] == "@":
                continue
            f = line.split("\t", 12)
            flag = int(f[1])
            if flag & 4:
                continue
            mate = 2 if flag & 0x80 else 1
            sp = f[2][:3]
            AS = None
            for t in f[11].split("\t") if len(f) > 11 else []:
                if t.startswith("AS:i:"):
                    AS = int(t[5:]); break
            if AS is None:
                for t in f[12].split("\t") if len(f) > 12 else []:
                    if t.startswith("AS:i:"):
                        AS = int(t[5:]); break
            if AS is None:
                continue
            L = len(seqs.get(f[0], {}).get(mate, ""))
            if L == 0 or AS < L:
                continue
            d = best[f[0]][sp]
            d[mate] = max(d.get(mate, -10**9), AS)
    cls = Counter(); uncl = []
    for name, ms in seqs.items():
        b = best.get(name)
        sp_ = sum(b["ssc"].values()) if b else 0
        hs_ = sum(b["hsa"].values()) if b else 0
        if sp_ == 0 and hs_ == 0:
            cls["unclassified"] += 1; uncl.append(ms)
        elif sp_ - hs_ >= DIFF:
            cls["pig"] += 1
        elif hs_ - sp_ >= DIFF:
            cls["human"] += 1
        else:
            cls["ambiguous"] += 1
    n = len(seqs)
    # composition of unclassified
    gc = []; lowc = adap = polyn = 0; dup = Counter()
    for ms in uncl:
        s = ms.get(1) or next(iter(ms.values()))
        if not s:
            continue
        gc.append((s.count("G") + s.count("C")) / len(s))
        if entropy3(s) < 4.0:
            lowc += 1
        if any(a in s for m in ms.values() for a in ADAPTERS):
            adap += 1
        if s.count("N") > 0.1 * len(s):
            polyn += 1
        dup[s] += 1
    nu = len(uncl)
    # PhiX174 (Illumina spike-in) check: unclassified pairs sharing >= 3 25-mers with NC_001422.1 (either strand)
    phix_n = None
    pf = os.path.join(REPO, "data/reads/host/phix/NC_001422.1.fa")
    if os.path.exists(pf):
        g = "".join(l.strip() for l in open(pf) if not l.startswith(">")).upper()
        rc = g[::-1].translate(str.maketrans("ACGT", "TGCA"))
        K = 25
        ks = set()
        for x in (g + g[:K - 1], rc + rc[:K - 1]):  # circular genome
            ks.update(x[i:i + K] for i in range(len(x) - K + 1))
        phix_n = 0
        for ms in uncl:
            hits = 0
            for s in ms.values():
                hits += sum(1 for i in range(0, len(s) - K + 1, 5) if s[i:i + K] in ks)
            if hits >= 3:
                phix_n += 1
    gc.sort()
    hist = Counter(int(g * 10) for g in gc)
    note = "none unclassified" if nu == 0 else (
        f"unclassified n={nu}: median GC={gc[len(gc)//2]:.3f} (T. solium genome GC ~0.43; GC deciles "
        + ",".join(f"{k*10}-{k*10+10}%:{hist[k]}" for k in sorted(hist)) + f"); low-complexity (trinucleotide "
        f"entropy <4 bits) {100*lowc/nu:.1f}%; containing an Illumina/Nextera adapter 13-19-mer {100*adap/nu:.2f}%; "
        f">10% N {100*polyn/nu:.2f}%; sequences seen >1x within the sample {100*sum(v for v in dup.values() if v>1)/nu:.1f}%; "
        + (f"PhiX174 (NC_001422.1, >=3 shared 25-mers) {100*phix_n/nu:.2f}%. " if phix_n is not None else "")
        + f"Most frequent unclassified read-1 sequence seen {dup.most_common(1)[0][1] if dup else 0}x. "
        "No database search done (identity of unclassified reads not examined beyond this).")

    # denominators from the BAM
    fs = {}
    for line in open(os.path.join(REPO, f"data/reads/bam/stats/{run}.flagstat.tsv")):
        a, b, key = line.rstrip("\n").split("\t")[:3]
        if a.isdigit():
            fs[key] = int(a)
    k = 2 if pe else 1
    total = fs["primary"] // k
    samp = dict(l.rstrip("\n").split("\t") for l in open(os.path.join(S, f"{run}.sample.done")))
    unm = int(samp["unmapped_units"])
    fu = unm / total
    row = dict(run=run, unit="read pair" if pe else "read", total_units_after_fastp=total,
               units_tsol_mapped=total - unm, frac_tsol_mapped=f"{(total-unm)/total:.5f}",
               units_unmapped=unm, frac_unmapped=f"{fu:.5f}",
               sample_units=n, sample_fraction=samp["subsample_fraction"], sample_seed=samp["seed"],
               sample_pig=cls["pig"], sample_human=cls["human"], sample_ambiguous=cls["ambiguous"],
               sample_unclassified=cls["unclassified"])
    for c in ("pig", "human", "ambiguous", "unclassified"):
        row[f"frac_all_{c}"] = f"{fu * cls[c] / n:.6f}" if n else "NA"
        row[f"pct_of_unmapped_{c}"] = f"{100 * cls[c] / n:.2f}" if n else "NA"
    # host-like contigs inside the T. solium reference (05_host_screen.sh refcheck): pig/human reads mapping there
    # are counted as 'T. solium-mapped' above, so count them separately (primary reads, and MAPQ>=20)
    hl = os.path.join(S, "reference_host_like_contigs.tsv")
    if os.path.exists(hl):
        ctg = [r["contig"] for r in csv.DictReader(open(hl), delimiter="\t") if r["flag_host_like_ge50pct"] == "yes"]
        bam = os.path.join(REPO, f"data/reads/bam/{run}.bam")
        sam = os.path.join(_env.ENVBIN, "samtools")
        n_all = int(subprocess.run([sam, "view", "-c", "-F", "0x904", bam] + ctg, capture_output=True, text=True, check=True).stdout)
        n_q20 = int(subprocess.run([sam, "view", "-c", "-F", "0x904", "-q", "20", bam] + ctg, capture_output=True, text=True, check=True).stdout)
        row["n_ref_contigs_host_like"] = len(ctg)
        row["reads_on_host_like_ref_contigs"] = n_all
        row["reads_on_host_like_ref_contigs_mapq20"] = n_q20
        row["frac_all_reads_on_host_like_ref_contigs"] = f"{n_all / (total * k):.6f}"
    row["frac_all_unclassified_phix"] = f"{fu * phix_n / n:.6f}" if (phix_n is not None and n) else "NA"
    row["unclassified_note"] = note
    row["rules"] = (f"unmapped = both mates unmapped to tsol_wbps_mt.fa; minimap2 -ax sr vs Sscrofa11.1+GRCh38 (Ensembl 116); "
                    f"mate counts if AS >= read length; pig/human if summed-AS difference >= {DIFF}, else ambiguous")
    rows = {}
    if os.path.exists(OUT):
        for r in csv.DictReader(open(OUT), delimiter="\t"):
            rows[r["run"]] = r
    rows[run] = row
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows.values(), key=lambda r: ORDER.index(r["run"]) if r["run"] in ORDER else 99):
            w.writerow(r)
    print(row)


if __name__ == "__main__":
    main()
