#!/usr/bin/env python3
"""Apply NCBI FCS-GX contamination reports to the NCBI T. solium genomes.

    python -I workflow/01_data/fcs_clean.py

For each assembly in ASSEMBLIES:
  EXCLUDE      -> the whole sequence is dropped
  TRIM         -> span at a sequence end is cut off; an internal span is hard-masked
                  with N (keeps coordinates; FCS-GX itself would split the sequence)
  FIX / other  -> span hard-masked with N
The original genomic.fna.gz is left untouched in data/genomes/raw/ncbi/. Writes
  data/genomes/<tag>.<acc>.fcs_clean.fna.gz
  data/genomes/<tag>.<acc>.fcs_actions.tsv   (one row per report line, what was done,
                                              and, for the Mexico GenBank annotation,
                                              which annotated genes sat on the sequence)
and appends a summary to manifests/data_fcs_summary.tsv.
"""
import gzip
import os
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "data" / "genomes" / "raw" / "ncbi"
ASSEMBLIES = [
    ("tsol_mex", "GCA_001870725.1", "GCA_001870725.1_MEX_genome_complete.1-6-13",
     REPO / "data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.gff.gz"),
    ("tsol_hua", "GCA_002082475.1", "GCA_002082475.1_Taenia_v01", None),
    ("tsol_pun", "GCA_002221735.1", "GCA_002221735.1_solium_assembly_v2.54", None),
]


def read_fasta_gz(p):
    hdr, seq = None, []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(seq)
                hdr, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if hdr is not None:
        yield hdr, "".join(seq)


def genes_by_seq(gff):
    d = defaultdict(list)
    if gff is None:
        return d
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] == "gene":
                lt = [kv.split("=", 1)[1] for kv in f[8].split(";") if kv.startswith("locus_tag=")]
                d[f[0]].append(lt[0] if lt else f[8].split(";")[0])
    return d


def main():
    summary = []
    for tag, acc, stem, gff in ASSEMBLIES:
        report = RAW / acc / f"{stem}_fcs_report.txt"
        fna = RAW / acc / f"{stem}_genomic.fna.gz"
        actions = defaultdict(list)  # seq_id -> [(start, end, action, row)]
        rows = []
        with open(report) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                seq_id, start, end, slen, action = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
                rec = dict(seq_id=seq_id, start=start, end=end, seq_len=slen, action=action,
                           contam_type=f[5], coverage=f[6], contam_details=f[7] if len(f) > 7 else "")
                actions[seq_id].append(rec)
                rows.append(rec)
        gmap = genes_by_seq(gff)
        out = REPO / "data" / "genomes" / f"{tag}.{acc}.fcs_clean.fna.gz"
        tmp = out.with_name(out.name + ".tmp")
        n_in = n_out = bp_in = bp_out = 0
        seen = set()
        with gzip.open(tmp, "wt", compresslevel=6) as oh:
            for hdr, seq in read_fasta_gz(fna):
                sid = hdr.split()[0]
                n_in += 1
                bp_in += len(seq)
                todo = actions.get(sid, [])
                if todo:
                    seen.add(sid)
                if any(r["action"] == "EXCLUDE" for r in todo):
                    for r in todo:
                        r["done"] = "sequence_removed"
                        assert r["seq_len"] == len(seq), (sid, r["seq_len"], len(seq))
                    continue
                s = list(seq)
                trim_left = trim_right = 0
                for r in todo:
                    a, b = r["start"], r["end"]
                    if r["action"] == "TRIM" and a == 1:
                        trim_left = max(trim_left, b); r["done"] = f"trimmed_5prime_1-{b}"
                    elif r["action"] == "TRIM" and b == len(seq):
                        trim_right = max(trim_right, len(seq) - a + 1); r["done"] = f"trimmed_3prime_{a}-{b}"
                    else:
                        s[a - 1:b] = "N" * (b - a + 1); r["done"] = f"hard_masked_N_{a}-{b}"
                seq = "".join(s)[trim_left:len(s) - trim_right]
                if not seq:
                    continue
                n_out += 1
                bp_out += len(seq)
                oh.write(f">{hdr}\n")
                for i in range(0, len(seq), 80):
                    oh.write(seq[i:i + 80] + "\n")
        missing = [r["seq_id"] for r in rows if r["seq_id"] not in seen]
        if missing:
            raise SystemExit(f"{acc}: FCS seq_ids not found in genome: {missing[:5]}")
        os.replace(tmp, out)
        tsv = REPO / "data" / "genomes" / f"{tag}.{acc}.fcs_actions.tsv"
        cols = ["assembly", "seq_id", "start", "end", "seq_len", "fcs_action", "contam_type", "coverage",
                "contam_details", "applied", "n_genbank_genes_on_seq", "genbank_genes_on_seq"]
        with open(tsv.with_suffix(".tmp"), "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                g = gmap.get(r["seq_id"], [])
                fh.write("\t".join(map(str, [acc, r["seq_id"], r["start"], r["end"], r["seq_len"], r["action"],
                                             r["contam_type"], r["coverage"], r["contam_details"], r["done"],
                                             len(g) if gff else "NA", ",".join(g)])) + "\n")
        os.replace(tsv.with_suffix(".tmp"), tsv)
        bycat = defaultdict(lambda: [0, 0])
        for r in rows:
            bycat[(r["action"], r["contam_details"])][0] += 1
            bycat[(r["action"], r["contam_details"])][1] += r["end"] - r["start"] + 1
        summary.append(dict(species_tag=tag, assembly=acc, seqs_in=n_in, bp_in=bp_in, seqs_out=n_out, bp_out=bp_out,
                            report_rows=len(rows),
                            n_exclude=sum(r["action"] == "EXCLUDE" for r in rows),
                            n_trim=sum(r["action"] == "TRIM" for r in rows),
                            genbank_genes_on_removed=sum(len(gmap.get(s, [])) for s in {r["seq_id"] for r in rows})
                            if gff else "NA",
                            by_contaminant="; ".join(f"{k[0]}:{k[1]}={v[0]} seqs/{v[1]} bp"
                                                     for k, v in sorted(bycat.items(), key=lambda kv: -kv[1][0]))))
        print(summary[-1])
    sp = REPO / "manifests" / "data_fcs_summary.tsv"
    cols = list(summary[0].keys())
    with open(sp.with_suffix(".tmp"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in summary:
            fh.write("\t".join(str(s[c]) for c in cols) + "\n")
    os.replace(sp.with_suffix(".tmp"), sp)


if __name__ == "__main__":
    sys.exit(main())
