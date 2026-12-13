#!/usr/bin/env python3
"""Brief B, step 27: EST metadata table, minimap2 spliced alignment of all T. solium ESTs to WBPS19, and the
per-EST alignment / junction tables.  Run under `slots.py 1` (minimap2 -t 1).

Metadata (from the GBSeq XML of 26_est_fetch.py; downloaded data, parsed with ElementTree, python3 -I):
  manifests/rnaseq_est_records.tsv: accession, gi, dbest_id, length, definition, clone_lib, dev_stage,
     tissue_type, strain, isolate, sex, clone, note, est_end (5'/3' from the dbEST comment, if stated),
     bioproject, create_date, stage_stated (= dev_stage as deposited; dbEST library field), stage_group_est
     (normalised: cysticercus / adult / egg_oncosphere / mixed_or_other / unstated, rule below), stage_source.
  results/expression/splice_evidence/est_libraries.tsv: one row per clone_lib with n ESTs and the fields above.
  Normalisation rule (case-insensitive, on dev_stage, else tissue_type, else clone_lib, else definition):
     'cyst' -> cysticercus; 'adult' or 'proglottid' or 'strobil' or 'scolex of adult' -> adult;
     'egg' or 'oncosphere' -> egg_oncosphere; more than one -> mixed_or_other; none -> unstated.
Alignment: minimap2 2.31, `minimap2 -x splice -G 20000 -c --secondary=yes -N 5 -t 1 genome.fa tsol_est.fa`
  -x splice: spliced long-read preset (k=15, w=5, splice scoring; ESTs are unoriented: default -ub tries both
  transcript strands and decides from GT-AG signals, reported as ts:A); -G 20000 = maximum intron length as in
  HISAT2; -c = base-level alignment with CIGAR (cg:Z) for exact intron coordinates; no annotation / junction BED
  is given (WBPS and curated models are treated symmetrically).
  Per alignment: identity = matching bases / alignment block length (PAF col10/col11); query coverage =
  (qend-qstart)/qlen; introns = every N in cg:Z (1-based inclusive first/last intronic base), with the same
  >= 8 aligned bases anchor rule as for RNA-seq (anchors reported).
Outputs: data/rnaseq/est/tsol_est.minimap2.paf.gz; results/expression/splice_evidence/est_alignments.tsv.gz
  (one row per PAF line: accession, primary flag, contig, start, end, strand, transcript strand, mapq, identity,
  query_coverage, n_introns, introns), est_junctions.tsv.gz (one row per EST x intron, primary alignments,
  anchors, splice dinucleotides), est_alignment_summary.tsv.
Stage caveat (fix-back B, item 2): est_stage_caveat / est_stage_caveat_note (columns of rnaseq_est_records.tsv and
  est_libraries.tsv; carried by 28/29 into est_locus_hits, est_intron_support and the digest) flag a library whose
  deposited stage label conflicts with other evidence. Only one library is flagged (STAGE_CAVEAT below):
  `SAMN00168559 Taenia solium cysticerca cDNA library` (GT889435-GT894161; Lundstrom et al. 2010, PMID 21200421),
  dbEST dev_stage `Cysticerca`, whose ESTs include TSOL18 and other oncosphere-antigen ESTs at a frequency not
  seen in the 31 cyst RNA-seq libraries (numbers: est_library_locus_share.tsv and SUMMARY.md section 5, made by
  29_summary.py). The label is NOT changed and the conflict is NOT resolved here; ESTs of this library are evidence
  for splice structure only, not for the stage of expression.
Usage: python3 -I 27_est_align.py [REPO_ROOT]
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import collections, glob, gzip, re, subprocess, sys
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd
import pysam

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env name from config/paths.yml, S3-23)
ENVBIN = _ap.env_bin("adhesome-quant")
E = ROOT / "data/rnaseq/est"; OUT = ROOT / "results/expression/splice_evidence"
FA = ROOT / "data/antigen_family/genomes_tsol/tsol_wbps.fa"
MM2 = ["-x", "splice", "-G", "20000", "-c", "--secondary=yes", "-N", "5", "-t", "1"]
RC = str.maketrans("ACGTN", "TGCAN")
MIN_ANCHOR = 8
STAGE_CAVEAT = {
    "SAMN00168559 Taenia solium cysticerca cDNA library": (
        "stage_label_conflicts_with_rnaseq",
        "dbEST dev_stage Cysticerca, but the library contains TSOL18 and other oncosphere-antigen ESTs at a frequency "
        "not seen in the 31 cyst RNA-seq libraries; the label cannot be verified from dbEST; use these ESTs as "
        "evidence for splice structure only, not for stage of expression"),
}
GZ = {"method": "gzip", "mtime": 0}   # reproducible gzip bytes
DSTR = {"GT-AG": "+", "GC-AG": "+", "AT-AC": "+", "CT-AC": "-", "CT-GC": "-", "GT-AT": "-"}


def norm_stage(txt):
    t = (txt or "").lower(); hits = set()
    if "cyst" in t: hits.add("cysticercus")
    if any(k in t for k in ("adult", "proglottid", "strobil")): hits.add("adult")
    if "egg" in t or "oncospher" in t: hits.add("egg_oncosphere")
    return hits


def records():
    rows = []
    for f in sorted(glob.glob(str(E / "raw/gbseq/batch_*.xml"))):
        for g in ET.parse(f).getroot().findall("GBSeq"):
            ids = [x.text for x in g.findall("GBSeq_other-seqids/GBSeqid")]
            src = [x for x in g.find("GBSeq_feature-table") if x.findtext("GBFeature_key") == "source"][0]
            q = collections.defaultdict(list)
            for x in src.findall("GBFeature_quals/GBQualifier"):
                q[x.findtext("GBQualifier_name")].append(x.findtext("GBQualifier_value") or "")
            qq = lambda k: "; ".join(q.get(k, []))
            com = g.findtext("GBSeq_comment") or ""
            m = re.search(r"mRNA (5'|3')-end", com)
            r = dict(accession=g.findtext("GBSeq_accession-version"),
                     gi=next((i[3:] for i in ids if i.startswith("gi|")), ""),
                     dbest_id=next((i.split("|")[-1] for i in ids if i.startswith("gnl|dbEST|")), ""),
                     length=int(g.findtext("GBSeq_length")), definition=g.findtext("GBSeq_definition"),
                     clone_lib=qq("clone_lib"), dev_stage=qq("dev_stage"), tissue_type=qq("tissue_type"),
                     strain=qq("strain"), isolate=qq("isolate"), sex=qq("sex"), clone=qq("clone"), note=qq("note"),
                     est_end=(m.group(1) if m else ""), bioproject=g.findtext("GBSeq_project") or "",
                     create_date=g.findtext("GBSeq_create-date"))
            r["stage_stated"] = r["dev_stage"]
            for fld in ("dev_stage", "tissue_type", "clone_lib", "definition"):
                h = norm_stage(r[fld])
                if h:
                    r["stage_group_est"] = h.pop() if len(h) == 1 else "mixed_or_other"; r["stage_source"] = fld; break
            else:
                r["stage_group_est"] = "unstated"; r["stage_source"] = ""
            r["est_stage_caveat"], r["est_stage_caveat_note"] = STAGE_CAVEAT.get(r["clone_lib"], ("", ""))
            rows.append(r)
    return pd.DataFrame(rows)


def introns_from_cg(tstart0, cg):
    """[(s1, e1, left_anchor, right_anchor)] from a minimap2 cg:Z CIGAR (target forward strand)."""
    pos = tstart0; cur = 0; blocks = []; js = []
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cg):
        n = int(n)
        if op in "M=X": cur += n; pos += n
        elif op == "D": pos += n
        elif op == "N": blocks.append(cur); cur = 0; js.append((pos + 1, pos + n)); pos += n
    blocks.append(cur)
    return [(s, e, blocks[i], blocks[i + 1]) for i, (s, e) in enumerate(js)]


def main():
    R = records()
    R.to_csv(ROOT / "manifests/rnaseq_est_records.tsv", sep="\t", index=False)
    lib = (R.groupby(["clone_lib", "dev_stage", "tissue_type", "strain", "bioproject", "stage_group_est", "stage_source",
                      "est_stage_caveat", "est_stage_caveat_note"],
                     dropna=False).agg(n_est=("accession", "size"), median_length=("length", "median"),
                                       est_end_values=("est_end", lambda x: ",".join(sorted(set(x) - {""}))),
                                       first_created=("create_date", "min")).reset_index())
    cav = ["est_stage_caveat", "est_stage_caveat_note"]   # appended after the original columns
    lib = lib[[c for c in lib.columns if c not in cav] + cav]
    lib.to_csv(OUT / "est_libraries.tsv", sep="\t", index=False)
    paf = E / "tsol_est.minimap2.paf.gz"
    if not paf.exists():
        cmd = [f"{ENVBIN}/minimap2"] + MM2 + [str(FA), str(E / "tsol_est.fa")]
        (E / "minimap2.cmd.txt").write_text(" ".join(cmd).replace(str(ROOT) + "/", "") + "\n")
        with gzip.open(str(paf) + ".tmp", "wt") as out, open(E / "minimap2.log", "w") as log:
            p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log, text=True)
            for l in p.stdout:
                out.write(l)
            if p.wait() != 0:
                sys.exit("minimap2 failed")
        Path(str(paf) + ".tmp").rename(paf)
    fa = pysam.FastaFile(str(FA))
    arows, jrows = [], []
    with gzip.open(paf, "rt") as f:
        for l in f:
            x = l.rstrip("\n").split("\t")
            tags = dict((t[:2], t[5:]) for t in x[12:])
            prim = tags.get("tp") == "P"
            ql, qs, qe = int(x[1]), int(x[2]), int(x[3]); ts0 = int(x[7])
            ints = introns_from_cg(ts0, tags.get("cg", ""))
            # genomic transcript strand from the splice dinucleotides of the introns (majority; '.' if unspliced or
            # tied); minimap2's own ts:A tag is kept as given
            vote = collections.Counter(DSTR.get(f"{fa.fetch(x[5], s - 1, s + 1).upper()}-{fa.fetch(x[5], e - 2, e).upper()}", ".")
                                       for s, e, _, _ in ints)
            vote.pop(".", None)
            gstr = "." if not vote or (len(vote) == 2 and vote["+"] == vote["-"]) else vote.most_common(1)[0][0]
            ok_ints = [(s, e, a, b) for s, e, a, b in ints if a >= MIN_ANCHOR and b >= MIN_ANCHOR]
            arows.append(dict(accession=x[0], primary=prim, contig=x[5], start=ts0 + 1, end=int(x[8]),
                              read_strand=x[4], ts_tag=tags.get("ts", ""), transcript_strand_genomic=gstr, mapq=int(x[11]),
                              identity=round(int(x[9]) / int(x[10]), 4), query_coverage=round((qe - qs) / ql, 4),
                              n_introns=len(ints), n_introns_anchor8=len(ok_ints),
                              introns=",".join(f"{s}-{e}" for s, e, _, _ in ints)))
            if prim:
                for s, e, a, b in ints:
                    don = fa.fetch(x[5], s - 1, s + 1).upper(); acc = fa.fetch(x[5], e - 2, e).upper()
                    fwd = f"{don}-{acc}"
                    jrows.append(dict(accession=x[0], contig=x[5], intron_start=s, intron_end=e, strand=gstr,
                                      left_anchor=a, right_anchor=b, anchor_ok=(a >= MIN_ANCHOR and b >= MIN_ANCHOR),
                                      dinuc_fwd=fwd, mapq=int(x[11]), identity=round(int(x[9]) / int(x[10]), 4)))
    A = pd.DataFrame(arows); Jn = pd.DataFrame(jrows)
    A.to_csv(OUT / "est_alignments.tsv.gz", sep="\t", index=False, compression=GZ)
    Jn.to_csv(OUT / "est_junctions.tsv.gz", sep="\t", index=False, compression=GZ)
    P = A[A.primary]
    spliced = set(Jn[Jn.anchor_ok].accession)
    S = []
    for grp, sub in [("all", R)] + list(R.groupby("stage_group_est")) + list(R.groupby("clone_lib")):
        acc = set(sub.accession); pa = P[P.accession.isin(acc)]
        S.append(dict(group=grp if grp == "all" else (f"stage:{grp}" if grp in set(R.stage_group_est) else f"lib:{grp}"),
                      n_est=len(acc), aligned=pa.accession.nunique(),
                      aligned_id90_cov80=pa[(pa.identity >= 0.9) & (pa.query_coverage >= 0.8)].accession.nunique(),
                      aligned_mapq_ge10=pa[pa.mapq >= 10].accession.nunique(),
                      with_ge1_intron_anchor8=len(spliced & acc)))
    S = pd.DataFrame(S); S.to_csv(OUT / "est_alignment_summary.tsv", sep="\t", index=False)
    print(S.to_string())


if __name__ == "__main__":
    main()
