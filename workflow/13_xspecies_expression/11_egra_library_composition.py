#!/usr/bin/env python3
"""Module 13, step 11 (fix-back C wave 2): what is the unmapped majority of the E. granulosus adult library
(SRR15522579; ~6 % salmon mapping, ~35 % HISAT2 overall alignment)? A cheap, DESCRIPTIVE composition check on the
first 200,000 read pairs of the kept FASTQ, with the E. granulosus oncosphere library (SRR15522578, same study) as a
control. No BLAST; hierarchical assignment of each read pair (fragment):

  1. HISAT2 to the egra WBPS19 genome (same index and parameters as step 4, unaligned pairs kept):
       egra_genome_rRNA_genes  a primary alignment of either mate overlaps an Rfam SSU/LSU/5.8S rRNA match of the
                               WBPS19 GFF3 (cmscan, score >= 100; the egra chromosome 2 carries the rDNA array)
       egra_genome_mito_like   overlaps a segment of the genome aligned to the E. granulosus G1 mitogenome
                               (AF297617.1, minimap2 -x asm10); empty if the assembly has no mitochondrial sequence
       egra_genome_other       any other egra genome alignment
  2. pairs unaligned in 1 -> minimap2 -x sr to small references:
       egra_mito (AF297617.1), dog_mito (NC_002008.4, Canis lupus familiaris = definitive host),
       mammalian_rRNA (human 45S rDNA U13369.1, a proxy: 18S/28S are highly conserved among mammals),
       taenia_rRNA (data/rnaseq/ref/host/Taenia_rRNA.fa), phiX (NC_001422.1)
  3. pairs unaligned in 2 -> minimap2 -x sr to the human GRCh38 + pig Sscrofa11.1 index of module 12
       (mammalian_nuclear_proxy: no dog genome on disk; dog reads align only partly to human/pig, so this is a lower bound)
  4. unclassified: described by GC content, share of low-complexity reads and the most frequent sequences.
Downloads (2 small NCBI records, efetch): logged with md5 and length in manifests/xspecies_aux_sequences.tsv.
Threads: hisat2 -p 2 / minimap2 -t 2 -> run through slots.py 2.
Usage: python3 -I 11_egra_library_composition.py <repo_root>
Outputs: results/xspecies_expression/egra_library_composition.tsv, egra_library_top_sequences.tsv
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import collections, csv, gzip, hashlib, itertools, re, subprocess, sys, time, urllib.request
from pathlib import Path

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env name from config/paths.yml, S3-23)
ENVBIN = Path(_ap.env_bin("adhesome-quant"))
D = root / "data/xspecies_expression"; W = D / "egra_check"; W.mkdir(exist_ok=True)
OUT = root / "results/xspecies_expression"
RUNS = [("SRR15522579", "adult"), ("SRR15522578", "oncosphere_activated (control)")]
N = 200_000
AUX = {"AF297617.1": ("egra_mito", 13588), "NC_002008.4": ("dog_mito", 16727)}
LOCAL = {"mammalian_rRNA": root / "data/rnaseq/ref/host/Hsapiens_45S_rDNA_U13369.fa",
         "taenia_rRNA": root / "data/rnaseq/ref/host/Taenia_rRNA.fa",
         "phiX": root / "data/reads/host/phix/NC_001422.1.fa"}
HOST_MMI = root / "data/reads/host/host_ssc11_grch38.sr.I1G.mmi"
GENOME = root / "data/antigen_family/genomes"
GFF = root / "data/annotation/raw/wbps/echinococcus_granulosus.PRJNA754835/echinococcus_granulosus.PRJNA754835.WBPS19.annotations.gff3.gz"
IDX = D / "index/hisat2_egra/genome"


def fetch_aux():
    rows = []
    for acc, (lab, ln) in AUX.items():
        f = W / f"{acc}.fa"
        if not f.exists():
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            txt = urllib.request.urlopen(req, timeout=60).read().decode()
            f.write_text(txt); time.sleep(1)
        txt = f.read_text()
        seqlen = len("".join(l.strip() for l in txt.splitlines() if not l.startswith(">")))
        if seqlen != ln:
            sys.exit(f"{acc}: length {seqlen} != expected {ln} (NCBI esummary)")
        rows.append(dict(path=str(f.relative_to(root)), accession=acc, label=lab, length_expected_esummary=ln,
                         length_observed=seqlen, md5=hashlib.md5(f.read_bytes()).hexdigest(),
                         url=f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text",
                         date=time.strftime("%Y-%m-%d", time.gmtime(f.stat().st_mtime)),
                         used_by="workflow/13_xspecies_expression/11_egra_library_composition.py"))
    with open(root / "manifests/xspecies_aux_sequences.tsv", "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


def egra_genome_fasta():
    c = sorted(GENOME.glob("*granulosus*PRJNA754835*genomic.fa*")) + sorted(GENOME.glob("egra*.fa*"))
    if not c:
        sys.exit("egra genome FASTA not found in data/antigen_family/genomes")
    return c[0]


def intervals():
    """Rfam rRNA intervals (score >= 100, SSU/LSU/5.8S) and genome segments aligned to the egra mitogenome."""
    rr = collections.defaultdict(list)
    for l in gzip.open(GFF, "rt"):
        p = l.split("\t")
        if len(p) > 8 and p[2] == "nucleotide_match" and "rRNA" in p[8]:
            nm = [a.split("=", 1)[1] for a in p[8].split(";") if a.startswith("Name=")][0]
            if nm != "5S_rRNA" and float(p[5]) >= 100:
                rr[p[0]].append((int(p[3]), int(p[4])))
    mito = collections.defaultdict(list)
    paf = W / "egra_mito_vs_genome.paf"
    if not paf.exists():
        with open(str(paf) + ".part", "w") as fh:
            subprocess.run([str(ENVBIN / "minimap2"), "-t", "2", "-x", "asm10", "-c", str(egra_genome_fasta()),
                            str(W / "AF297617.1.fa")], stdout=fh, stderr=subprocess.DEVNULL, check=True)
        Path(str(paf) + ".part").replace(paf)
    for l in open(paf):
        p = l.split("\t")
        if int(p[10]) >= 200:
            mito[p[5]].append((int(p[7]) + 1, int(p[8])))
    return rr, mito


def overl(iv, ctg, a, b):
    return any(s <= b and e >= a for s, e in iv.get(ctg, ()))


def sam_pairs(cmd):
    """Run an aligner writing SAM to stdout; yield (qname, mate_index, ref or None, start1, end1) for primary records."""
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    for l in p.stdout:
        if l.startswith("@"):
            continue
        f = l.split("\t", 6)
        flag = int(f[1])
        if flag & 0x900:
            continue
        mate = 1 if flag & 0x40 else 2
        if flag & 0x4:
            yield f[0], mate, None, 0, 0
        else:
            st = int(f[3]); ln = sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", f[5]))
            yield f[0], mate, f[2], st, st + ln - 1
    if p.wait() != 0:
        sys.exit(f"aligner failed: {' '.join(cmd[:3])}")


def head_fastq(run):
    out = []
    for m in (1, 2):
        dst = W / f"{run}_sub_{m}.fastq"
        if not dst.exists():
            with gzip.open(D / f"fastq/{run}/{run}_{m}.fastq.gz", "rt") as fh, open(str(dst) + ".part", "w") as o:
                o.writelines(itertools.islice(fh, 4 * N))
            Path(str(dst) + ".part").replace(dst)
        out.append(dst)
    return out


def write_subset(src, names, dst):
    for m in (1, 2):
        with open(src[m - 1]) as fh, open(dst[m - 1], "w") as o:
            for rec in zip(*[fh] * 4):
                if rec[0][1:].split()[0].rsplit("/", 1)[0] in names:
                    o.writelines(rec)


def main():
    fetch_aux()
    rr, mito = intervals()
    small = W / "aux_small.fa"
    txt = "".join((W / f"{a}.fa").read_text() for a in AUX) + "".join(Path(p).read_text() for p in LOCAL.values())
    if not small.exists() or small.read_text() != txt:
        small.write_text(txt)
    ref2lab = {}
    for a, (lab, _) in AUX.items():
        ref2lab[a] = lab
    for lab, p in LOCAL.items():
        for l in open(p):
            if l.startswith(">"):
                ref2lab[l[1:].split()[0]] = lab
    comp, tops = [], []
    for run, stage in RUNS:
        fq = head_fastq(run)
        cat = {}
        hits = collections.defaultdict(list)
        # same index and parameters as step 4 (--max-intronlen 20000), unaligned pairs kept (no --no-unal)
        cmd = [str(ENVBIN / "hisat2"), "-p", "2", "-x", str(IDX), "-1", str(fq[0]), "-2", str(fq[1]), "--max-intronlen", "20000"]
        for q, m, ref, a, b in sam_pairs(cmd):
            hits[q].append((ref, a, b))
        for q, h in hits.items():
            al = [x for x in h if x[0]]
            if not al:
                continue
            if any(overl(rr, c, a, b) for c, a, b in al):
                cat[q] = "egra_genome_rRNA_genes"
            elif any(overl(mito, c, a, b) for c, a, b in al):
                cat[q] = "egra_genome_mito_like"
            else:
                cat[q] = "egra_genome_other"
        allq = list(hits)
        un = {q for q in allq if q not in cat}
        sub = [W / f"{run}_un1_{m}.fastq" for m in (1, 2)]
        write_subset(fq, un, sub)
        h2 = collections.defaultdict(list)
        for q, m, ref, a, b in sam_pairs([str(ENVBIN / "minimap2"), "-t", "2", "-a", "-x", "sr", "--secondary=no", str(small),
                                          str(sub[0]), str(sub[1])]):
            h2[q].append((m, ref))
        for q, h in h2.items():
            refs = [r for m, r in sorted(h) if r]
            if refs:
                cat[q] = ref2lab.get(refs[0], "aux_other")
        un2 = {q for q in un if q not in cat}
        sub2 = [W / f"{run}_un2_{m}.fastq" for m in (1, 2)]
        write_subset(sub, un2, sub2)
        for q, m, ref, a, b in sam_pairs([str(ENVBIN / "minimap2"), "-t", "2", "-a", "-x", "sr", "--secondary=no", str(HOST_MMI),
                                          str(sub2[0]), str(sub2[1])]):
            if ref and q not in cat:
                cat[q] = "mammalian_nuclear_proxy"
        for q in allq:
            cat.setdefault(q, "unclassified")
        cnt = collections.Counter(cat.values())
        order = ["egra_genome_rRNA_genes", "egra_genome_mito_like", "egra_genome_other", "egra_mito", "dog_mito", "mammalian_rRNA",
                 "taenia_rRNA", "phiX", "aux_other", "mammalian_nuclear_proxy", "unclassified"]
        for k in order:
            comp.append(dict(run=run, stage=stage, category=k, n_pairs=cnt.get(k, 0), frac_pairs=round(cnt.get(k, 0) / len(allq), 4),
                             n_pairs_total=len(allq), note="first 200,000 pairs of the run; DESCRIPTIVE"))
        # describe the unclassified reads (R1) and the most frequent sequences of the whole subset
        seqs = {}
        with open(fq[0]) as fh:
            for rec in zip(*[fh] * 4):
                seqs[rec[0][1:].split()[0].rsplit("/", 1)[0]] = rec[1].strip()
        for subset, names in [("all_pairs", allq), ("unclassified", [q for q in allq if cat[q] == "unclassified"])]:
            ss = [seqs[q] for q in names if q in seqs]
            gc = sum(s.count("G") + s.count("C") for s in ss) / max(1, sum(len(s) for s in ss))
            lowc = sum(1 for s in ss if s and collections.Counter(s).most_common(1)[0][1] >= 0.5 * len(s)) / max(1, len(ss))
            c50 = collections.Counter(s[:50] for s in ss)
            catof = {}
            for q in names:
                catof.setdefault(seqs.get(q, "")[:50], collections.Counter())[cat[q]] += 1
            for i, (s50, n) in enumerate(sorted(c50.items(), key=lambda x: (-x[1], x[0]))[:10], 1):
                tops.append(dict(run=run, stage=stage, subset=subset, n_reads_subset=len(ss), gc_subset=round(gc, 4),
                                 frac_low_complexity_subset=round(lowc, 4), rank=i, seq_first50=s50, n=n, frac_of_subset=round(n / len(ss), 5),
                                 gc_seq=round((s50.count("G") + s50.count("C")) / max(1, len(s50)), 3),
                                 assigned_categories=";".join(f"{k}={v}" for k, v in sorted(catof[s50].items()))))
        for f in fq + sub + sub2:
            f.unlink()
    import pandas as pd
    pd.DataFrame(comp).to_csv(OUT / "egra_library_composition.tsv", sep="\t", index=False)
    pd.DataFrame(tops).to_csv(OUT / "egra_library_top_sequences.tsv", sep="\t", index=False)
    print("egra library composition written", file=sys.stderr)


if __name__ == "__main__":
    main()
