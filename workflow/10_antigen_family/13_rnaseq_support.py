#!/usr/bin/env python3
"""RNA-seq support for the curated WBPS-assembly models (egg vs cyst libraries, HISAT2 BAMs of 07).

Per curated locus (tsol_wbps) and library:
  * exon_reads: primary alignments (any MAPQ; MAPQ>=10 counted separately) overlapping a curated
    CDS exon, per million genome-mapped fragments (RPM, denominator from 07);
  * span_reads: primary alignments in gene span +- 500 bp (captures UTR/intron reads);
  * per curated intron: spliced reads whose N-gap matches the intron exactly;
  * per annotated (WBPS19) intron of the overlapping TsM gene: same count;
  * other junctions inside the gene span supported by >= 2 reads (alternative / unmodelled splicing).
Caveats are in SUMMARY.md: egg libraries = 2 eggs each from stool, ~1.5 % parasite mRNA, unstranded.
Outputs: results/antigen_family/rnaseq_locus_support.tsv, rnaseq_intron_support.tsv
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import collections, re, subprocess
from pathlib import Path
import pandas as pd
import sys  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "data/antigen_family/rnaseq"; RES = ROOT / "results/antigen_family"
SAMTOOLS = _ap.env_tool("samtools", "adhesome-antigen")
LIBS = {"SRR14668032": "egg_rep1", "SRR14668033": "egg_rep2", "SRR32203151": "cyst_noncultured_rep1",
        "SRR28956998": "scolex_rep3", "SRR28957002": "vesicular_bladderwall_rep1"}


def reads(bam, ctg, s, e):
    out = subprocess.run(f"{SAMTOOLS} view -F 0x904 {bam} {ctg}:{s}-{e}", shell=True, capture_output=True, text=True).stdout
    for l in out.splitlines():
        x = l.split("\t")
        pos, cig, mq = int(x[3]), x[5], int(x[4])
        blocks, juncs, p = [], [], pos
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cig):
            n = int(n)
            if op in "M=X":
                blocks.append((p, p + n - 1)); p += n
            elif op == "D":
                p += n
            elif op == "N":
                juncs.append((p, p + n - 1)); p += n
        yield x[0], mq, blocks, juncs


def main():
    M = pd.read_csv(ROOT / "data/antigen_family/curation/tsol_models.tsv", sep="\t")
    M = M[M.assembly == "tsol_wbps"]
    import importlib.util, sys
    spec = importlib.util.spec_from_file_location("cur", Path(__file__).parent / "08_curate_tsol.py")
    cur = importlib.util.module_from_spec(spec); spec.loader.exec_module(cur)
    ann = cur.annot_models("tsol_wbps")
    rows, irows = [], []
    for run, lab in LIBS.items():
        bam = R / f"{run}.tsol_wbps.bam"
        if not Path(str(bam) + ".bai").exists():
            print("missing", run); continue
        mf = pd.read_csv(R / f"{run}.tsol_wbps.mapped_fragments.tsv", sep="\t")
        denom = int(mf.parasite_mapped_fragments[0]); note = mf.input_pairs_note[0]
        for r in M.itertuples():
            cds = [tuple(map(int, x.split("-"))) for x in r.exons.split(",")]
            cint = [(cds[i][1] + 1, cds[i + 1][0] - 1) for i in range(len(cds) - 1)]
            aint = []
            if isinstance(r.existing_model, str) and r.existing_model and "," not in r.existing_model:
                ac = dict(ann[(r.contig, r.strand)]).get(r.existing_model, [])
                aint = [(ac[i][1] + 1, ac[i + 1][0] - 1) for i in range(len(ac) - 1)]
            s, e = max(1, r.start - 500), r.end + 500
            exon_names, exon_q10, span_names = set(), set(), set()
            jc = collections.Counter()
            for name, mq, blocks, juncs in reads(bam, r.contig, s, e):
                span_names.add(name)
                if any(a <= ee and b >= ss for a, b in blocks for ss, ee in cds):
                    exon_names.add(name)
                    if mq >= 10:
                        exon_q10.add(name)
                for j in juncs:
                    if s <= j[0] <= e:
                        jc[j] += 1
            sup = [jc.get(i, 0) for i in cint]
            asup = [jc.get(i, 0) for i in aint]
            other = {j: c for j, c in jc.items() if c >= 2 and j not in cint and j not in aint}
            rows.append(dict(locus=r.locus, library=lab, run=run, input=note, genome_mapped_fragments=denom,
                             exon_reads=len(exon_names), exon_reads_mapq10=len(exon_q10), span_reads=len(span_names),
                             exon_rpm=round(1e6 * len(exon_names) / denom, 3), span_rpm=round(1e6 * len(span_names) / denom, 3),
                             curated_introns=len(cint), curated_introns_supported=sum(1 for x in sup if x > 0),
                             curated_intron_reads=";".join(map(str, sup)),
                             annotated_model=r.existing_model if isinstance(r.existing_model, str) else "",
                             annotated_introns=len(aint), annotated_introns_supported=sum(1 for x in asup if x > 0),
                             annotated_intron_reads=";".join(map(str, asup)),
                             other_junctions_ge2=";".join(f"{a}-{b}:{c}" for (a, b), c in sorted(other.items()))))
            for k, i in enumerate(cint):
                irows.append(dict(locus=r.locus, library=lab, model="curated", intron=k + 1, start=i[0], end=i[1],
                                  length=i[1] - i[0] + 1, spliced_reads=jc.get(i, 0)))
            for k, i in enumerate(aint):
                irows.append(dict(locus=r.locus, library=lab, model=f"annotated:{r.existing_model}", intron=k + 1, start=i[0],
                                  end=i[1], length=i[1] - i[0] + 1, spliced_reads=jc.get(i, 0)))
    pd.DataFrame(rows).to_csv(RES / "rnaseq_locus_support.tsv", sep="\t", index=False)
    pd.DataFrame(irows).to_csv(RES / "rnaseq_intron_support.tsv", sep="\t", index=False)
    d = pd.DataFrame(rows)
    print(d.pivot_table(index="locus", columns="library", values="exon_rpm").round(2).to_string())


if __name__ == "__main__":
    main()
