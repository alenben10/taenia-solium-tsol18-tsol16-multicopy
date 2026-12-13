#!/usr/bin/env python3
"""HSP table (workflow/03_search output) -> chains -> non-redundant genomic loci.  [04_loci_next revision copy]

Revision options (see README.md / MIGRATION.md in this directory):
  --anchor-mode bits|evalue   bits (default): anchor bits >= --min-bits 63, member bits >= --member-min-bits 43
                              evalue: original per-ORF E-value rule (--evalue 1e-10, --member-evalue 1e-3)
  --db-residues SRC=N         database residues per hit source (for best_*_evalue_std; defaults c50/self set)
  --support-clusters FILE     build_support_clusters.py output -> n_nonself_clusters, family_cluster
  --pilot-contigs FILE        region column (pilot / rest) + <prefix>.summary_region.tsv
  --output-columns legacy     write exactly the original columns (with --anchor-mode evalue: original output)

Usage (typical):
  hsp_to_loci.py --hits data/search/mexico/mexico.hits.tsv.gz \
                 --hits self=data/search/mexico_self/mexico_self.hits.tsv.gz \
                 --metadata data/library/library_metadata.tsv.gz \
                 --genome data/raw/genomes/mexico_GCA_001870725.1.fna \
                 --outdir data/loci/mexico --prefix mexico

Streaming: the hit table is read in chunks (--chunksize rows) and processed contig by contig
(MMseqs2 writes all rows of a contig together; input order = genome FASTA order). Memory is
bounded by the largest contig's HSPs plus the chain table (one row per chain, typically
10-100x fewer than HSPs). Unsorted input is detected and rejected unless --unsorted is given
(then the whole table is loaded).

Steps and the rules behind them are documented in workflow/04_loci/README.md.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import loci_lib as LL  # noqa: E402

# column name candidates (first present wins); matches data/library/library_metadata.tsv.gz of
# workflow/02_library (accession, primary_family, taxon_group, organism_name, protein_name, taxid)
# residues of the production databases (manifests/library_cluster_stats.json; data/library/self_set.fasta)
DB_RESIDUES_DEFAULT = {"main": 268_904_741, "self": 237_604}
REF_DB_RESIDUES_DEFAULT = 268_904_741   # E-values are standardised to the c50 search space
META_DEFAULTS = dict(id="accession", family="primary_family", taxon="taxon_group", organism="organism_name|organism",
                     description="protein_name|description", self="is_self", taxid="taxid")


def read_fasta(path):
    seqs, name, buf = {}, None, []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def read_headers(path):
    out = {}
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                h = line[1:].rstrip("\n")
                out[h.split()[0]] = h
    return out


def _col(m, spec):
    for c in spec.split("|"):
        if c in m.columns:
            return c
    return None


def load_metadata(paths, cols, self_taxid, self_organism_regex):
    """One or more metadata tables (e.g. library_metadata.tsv.gz + self_set_metadata.tsv)."""
    if not paths:
        return None
    parts = []
    for path in paths:
        m = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        idc = _col(m, cols["id"])
        if idc is None:
            raise SystemExit(f"metadata {path}: id column '{cols['id']}' missing (columns: {list(m.columns)})")
        out = pd.DataFrame(index=m[idc].astype(str))
        for key, name, default in [("family", "primary_family", "UNASSIGNED"), ("taxon", "taxon_group", "NA"),
                                   ("organism", "organism", ""), ("description", "description", "")]:
            c = _col(m, cols[key])
            out[name] = m[c].values if c else default
        is_self = np.zeros(len(m), dtype=bool)
        c = _col(m, cols["self"])
        if c:
            is_self |= m[c].astype(str).str.lower().isin(["1", "true", "yes", "t", "y"]).values
        c = _col(m, cols["taxid"])
        if self_taxid and c:
            is_self |= (m[c].astype(str) == str(self_taxid)).values
        c = _col(m, cols["organism"])
        if self_organism_regex and c:
            is_self |= m[c].astype(str).str.contains(self_organism_regex, case=False, regex=True).values
        out["is_self_meta"] = is_self
        out["primary_family"] = out["primary_family"].replace("", "UNASSIGNED")
        parts.append(out)
    out = pd.concat(parts)
    if out.index.duplicated().any():
        dup = out.index[out.index.duplicated()][:5].tolist()
        raise SystemExit(f"metadata: duplicated ids across/within tables, e.g. {dup}")
    return out


def stream_contigs(path, chunksize, unsorted=False):
    """Yield (contig, DataFrame of its rows) from an MMseqs2 header TSV."""
    reader = pd.read_csv(path, sep="\t", chunksize=chunksize, dtype=LL.HIT_DTYPES, usecols=lambda c: c in LL.NEEDED,
                         keep_default_na=False, na_values=[])
    if unsorted:
        df = pd.concat(list(reader), ignore_index=True)
        for c, g in df.groupby("query", sort=False):
            yield c, g
        return
    seen = set()
    pending = None
    for chunk in reader:
        if pending is not None:
            chunk = pd.concat([pending, chunk], ignore_index=True)
            pending = None
        q = chunk["query"].to_numpy()
        if len(q) == 0:
            continue
        bnd = np.flatnonzero(np.r_[True, q[1:] != q[:-1]])
        last = bnd[-1]
        for k, s in enumerate(bnd[:-1]):
            c = q[s]
            if c in seen:
                raise SystemExit(f"{path}: contig {c} appears in non-contiguous blocks; rerun with --unsorted")
            seen.add(c)
            yield c, chunk.iloc[s:bnd[k + 1]]
        pending = chunk.iloc[last:]
    if pending is not None and len(pending):
        c = pending["query"].iloc[0]
        if c in seen:
            raise SystemExit(f"{path}: contig {c} appears in non-contiguous blocks; rerun with --unsorted")
        yield c, pending


FLAGS = ["low_complexity", "mito_contig", "self_only", "frame_shift_or_stop", "partial_at_contig_edge", "repeat_like"]
# columns of loci_lib.annotate_loci() (the legacy locus table), in output order; with LL.V2_LOCUS_COLS they form the
# header of a header-only <prefix>.loci.tsv when no locus is called (v2 output only; legacy output is unchanged)
LEGACY_LOCUS_COLS = [
    "locus_id", "contig", "start", "end", "strand", "length_nt", "contig_len", "n_segments", "n_exons_best_chain",
    "n_chains", "n_supporting_targets", "n_nonself_targets", "n_bridging_chains", "best_target", "best_target_source",
    "best_target_description", "best_target_organism", "best_chain_bits", "best_chain_evalue", "best_chain_tcov",
    "best_chain_pident", "best_pident", "best_tcov", "best_nonself_target", "best_nonself_bits", "family",
    "family_vote_frac", "family_basis", "best_target_family", "taxon_group_best", "family_distribution_topk",
    "family_distribution_all", "lc_fraction", "low_complexity", "mito_contig", "self_only", "frame_shift_or_stop",
    "partial_at_contig_edge", "segments", "best_chain_segments", "dist_prev_same_strand", "dist_next_same_strand",
    "n_loci_same_best_target", "repeat_like"]
SUMMARY_EMPTY_COLS = {
    "summary_family": ["family", "n_loci", "n_clean"] + [f"n_{f}" for f in FLAGS] + ["median_best_tcov",
                                                                                     "median_best_pident"],
    "summary_taxon": ["taxon_group_best", "n_loci", "n_clean"],
    "summary_family_taxon": ["family", "taxon_group_best", "n_loci"],
    "summary_family_cluster": ["family_cluster", "n_loci", "n_clean"]}


def region_summary(ann2: pd.DataFrame) -> pd.DataFrame:
    """loci counts per region (pilot slice / rest of genome / all): total, clean, each flag."""
    rows = []
    groups = [("all", ann2)]
    if "region" in ann2 and ann2["region"].astype(str).ne("").any():
        groups += [(g, ann2[ann2["region"] == g]) for g in ("pilot", "rest")]
    for g, d in groups:
        r = dict(region=g, n_loci=len(d), n_clean=int(d["clean"].sum()))
        for f in FLAGS:
            r[f"n_{f}"] = int(d[f].sum())
        rows.append(r)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", action="append", required=True,
                    help="hit TSV from 03_search; repeatable; prefix 'self=' marks a self/controls search")
    ap.add_argument("--metadata", action="append", default=[],
                    help="library_metadata.tsv[.gz] (one row per accession); repeatable, e.g. + self_set_metadata.tsv")
    ap.add_argument("--meta-cols", default="", help="override metadata column names, e.g. "
                    "'id=accession,family=primary_family,taxon=taxon_group,organism=organism_name,description=protein_name,self=is_self,taxid=taxid'"
                    " ('a|b' = first present)")
    ap.add_argument("--self-taxid", default="6204", help="library entries with this taxid are 'self' (T. solium)")
    ap.add_argument("--self-organism-regex", default=r"^Taenia solium\b")
    ap.add_argument("--genome", help="genome FASTA (enables low_complexity; contig headers for mito_contig)")
    ap.add_argument("--mito-contigs", help="file with mitochondrial contig ids (one per line)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--prefix", default="loci")
    ap.add_argument("--chunksize", type=int, default=500_000)
    ap.add_argument("--unsorted", action="store_true")
    ap.add_argument("--db-residues", action="append", default=[],
                    help="SRC=N residues of the database searched for hit source SRC (default main=268904741 [c50], "
                         "self=237604 [self set]); used only for the standardised E-value columns")
    ap.add_argument("--ref-db-residues", type=float, default=REF_DB_RESIDUES_DEFAULT,
                    help="reference database size for best_*_evalue_std (default: c50 = 268,904,741 residues)")
    ap.add_argument("--support-clusters", help="support_clusters.tsv.gz (build_support_clusters.py)")
    ap.add_argument("--pilot-contigs", help="contig ids of the 15-contig pilot slice (adds region column/summaries)")
    ap.add_argument("--output-columns", choices=["v2", "legacy"], default="v2",
                    help="legacy = exactly the columns of workflow/04_loci (no revision columns/files)")
    P = LL.Params()
    for f, v in vars(P).items():
        t = type(v) if v is not None else float
        if isinstance(v, bool):
            ap.add_argument("--" + f.replace("_", "-"), type=lambda s: s.lower() in ("1", "true", "yes"), default=v)
        else:
            ap.add_argument("--" + f.replace("_", "-"), type=t, default=v)
    a = ap.parse_args(argv)
    p = LL.Params(**{f: getattr(a, f) for f in vars(P)})
    if p.anchor_mode not in ("bits", "evalue"):
        raise SystemExit("--anchor-mode must be bits or evalue")
    db_res = dict(DB_RESIDUES_DEFAULT)
    for kv in a.db_residues:
        k, v = kv.split("=", 1)
        db_res[k] = float(v)
    v2 = a.output_columns == "v2"
    t0 = time.time()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    cols = dict(META_DEFAULTS)
    for kv in filter(None, a.meta_cols.split(",")):
        k, v = kv.split("=")
        cols[k] = v
    meta = load_metadata(a.metadata, cols, a.self_taxid, a.self_organism_regex)
    genome = read_fasta(a.genome) if a.genome else None
    headers = read_headers(a.genome) if a.genome else {}
    mito_ids = set(l.strip() for l in open(a.mito_contigs)) if a.mito_contigs else set()

    qc = Counter()
    chains_parts = []
    qheaders = {}
    for spec in a.hits:
        source, path = (spec.split("=", 1) if "=" in spec and not os.path.exists(spec) else ("main", spec))
        for contig, rows in stream_contigs(path, a.chunksize, a.unsorted):
            if contig not in qheaders and len(rows):
                qheaders[contig] = rows["qheader"].iloc[0] if "qheader" in rows else contig
            h = LL.normalise_hsps(rows, p, source)
            qc[f"{source}.hsps_total"] += len(h)
            qc[f"{source}.hsps_anchor"] += int(h["anchor"].sum())
            qc[f"{source}.hsps_member"] += int(h["member"].sum())
            qc[f"{source}.hsps_fail_evalue"] += int((h["evalue"] > p.evalue).sum())
            if v2:
                qc[f"{source}.hsps_fail_bits"] += int((h["bits"] < p.min_bits).sum())
            qc[f"{source}.hsps_fail_pident"] += int((h["pident"] < p.min_pident).sum())
            qc[f"{source}.hsps_fail_alnlen"] += int((h["alnlen"] < p.min_alnlen).sum())
            qc[f"{source}.contigs_with_hsps"] += 1
            ch = LL.build_chains(h, p)
            qc[f"{source}.chains"] += len(ch)
            qc[f"{source}.hsps_in_chains"] += int(ch["n_hsps"].sum()) if len(ch) else 0
            if len(ch):
                chains_parts.append(ch)
    chains = pd.concat(chains_parts, ignore_index=True) if chains_parts else pd.DataFrame(columns=LL.CHAIN_COLS)
    t_chain = time.time()
    loci, chains = LL.build_loci(chains, p)
    hdrs = dict(qheaders)
    hdrs.update(headers)
    for c in mito_ids:
        hdrs[c] = hdrs.get(c, c) + " mitochondrion(listed)"
    ann = LL.annotate_loci(loci, chains, meta, genome, hdrs, p) if len(loci) else pd.DataFrame()
    pilot = None
    if v2:
        chains["best_evalue_std"] = LL.standardise_evalues(chains, db_res, a.ref_db_residues)
        support = None
        if a.support_clusters:
            sc = pd.read_csv(a.support_clusters, sep="\t", usecols=["accession", "support_cluster"], dtype=str)
            support = sc.set_index("accession")["support_cluster"]
        pilot = set(l.strip() for l in open(a.pilot_contigs) if l.strip()) if a.pilot_contigs else None
        if len(ann):
            ann = LL.annotate_loci_v2(ann, loci, chains, meta, support, p, pilot)
        else:  # zero loci is a RESULT (e.g. a negative control): header-only table, same columns as a non-empty run
            ann = pd.DataFrame(columns=LEGACY_LOCUS_COLS + LL.V2_LOCUS_COLS)
    t_loci = time.time()

    # ---------------- outputs ----------------
    pre = out / a.prefix
    def write_tsv(df, path):
        tmp = str(path) + ".tmp"
        df.to_csv(tmp, sep="\t", index=False)
        os.replace(tmp, path)

    write_tsv(chains, f"{pre}.chains.tsv")
    write_tsv(ann, f"{pre}.loci.tsv")
    if len(ann):
        bed = ann[["contig", "start", "end", "locus_id", "best_chain_bits", "strand", "family"]].copy()
        bed["start"] = bed["start"] - 1
        bed["best_chain_bits"] = bed["best_chain_bits"].clip(upper=1000).round().astype(int)
        bed.to_csv(f"{pre}.loci.bed", sep="\t", index=False, header=False)
        with open(f"{pre}.loci.gff3", "w") as fh:
            fh.write("##gff-version 3\n")
            for r in ann.itertuples(index=False):
                attrs = (f"ID={r.locus_id};family={r.family};best_target={r.best_target};"
                         f"n_targets={r.n_supporting_targets};flags=" +
                         ",".join(f for f in ["low_complexity", "mito_contig", "self_only", "frame_shift_or_stop",
                                              "partial_at_contig_edge", "repeat_like"] if getattr(r, f)))
                fh.write(f"{r.contig}\tadhesome_loci\tprotein_match\t{r.start}\t{r.end}\t{r.best_chain_bits}\t"
                         f"{r.strand}\t.\t{attrs}\n")
                for k, (s, e) in enumerate(LL.parse_segments(r.segments), 1):
                    fh.write(f"{r.contig}\tadhesome_loci\tmatch_part\t{s}\t{e}\t.\t{r.strand}\t.\t"
                             f"ID={r.locus_id}.seg{k};Parent={r.locus_id}\n")
        # summaries
        flags = ["low_complexity", "mito_contig", "self_only", "frame_shift_or_stop", "partial_at_contig_edge",
                 "repeat_like"]
        clean = ~ann[["low_complexity", "mito_contig", "self_only", "repeat_like"]].any(axis=1)
        ann2 = ann.assign(clean=clean)
        fam = ann2.groupby("family").agg(n_loci=("locus_id", "size"), n_clean=("clean", "sum"),
                                          **{f"n_{f}": (f, "sum") for f in flags},
                                          median_best_tcov=("best_chain_tcov", "median"),
                                          median_best_pident=("best_chain_pident", "median")).reset_index()
        write_tsv(fam.sort_values("n_loci", ascending=False), f"{pre}.summary_family.tsv")
        tax = ann2.groupby("taxon_group_best").agg(n_loci=("locus_id", "size"), n_clean=("clean", "sum")).reset_index()
        write_tsv(tax.sort_values("n_loci", ascending=False), f"{pre}.summary_taxon.tsv")
        ft = ann2.groupby(["family", "taxon_group_best"]).size().rename("n_loci").reset_index()
        write_tsv(ft.sort_values("n_loci", ascending=False), f"{pre}.summary_family_taxon.tsv")
        if v2:
            region_summary(ann2).to_csv(f"{pre}.summary_region.tsv", sep="\t", index=False)
            fc = ann2.groupby("family_cluster").agg(n_loci=("locus_id", "size"), n_clean=("clean", "sum")).reset_index()
            write_tsv(fc.sort_values("n_loci", ascending=False), f"{pre}.summary_family_cluster.tsv")
    elif v2:  # zero loci: the same files, empty but schema-correct (bed without rows, gff3 with its version line)
        open(f"{pre}.loci.bed", "w").close()
        with open(f"{pre}.loci.gff3", "w") as fh:
            fh.write("##gff-version 3\n")
        for name, cols_ in SUMMARY_EMPTY_COLS.items():
            write_tsv(pd.DataFrame(columns=cols_), f"{pre}.{name}.tsv")
        region_summary(ann.assign(clean=pd.Series(dtype=bool))).to_csv(f"{pre}.summary_region.tsv", sep="\t",
                                                                        index=False)
    # QC
    qc["chains_total"] = len(chains)
    qc["loci_total"] = len(ann)
    if len(ann):
        for f in ["low_complexity", "mito_contig", "self_only", "frame_shift_or_stop", "partial_at_contig_edge",
                  "repeat_like"]:
            qc[f"loci_flag_{f}"] = int(ann[f].sum())
        qc["loci_clean(no low_complexity/mito/self_only/repeat_like)"] = int(clean.sum())
        qc["loci_with_bridging_chains"] = int((ann["n_bridging_chains"] > 0).sum())
        qc["chains_bridging"] = int(chains["bridging"].sum())
    qc["seconds_chaining"] = round(t_chain - t0, 1)
    qc["seconds_loci"] = round(t_loci - t_chain, 1)
    with open(f"{pre}.qc.tsv", "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in qc.items():
            fh.write(f"{k}\t{v}\n")
    with open(f"{pre}.params.json", "w") as fh:
        extra = {}
        if v2:
            if p.anchor_mode == "bits":
                rule = (f"anchor HSP: bits >= {p.min_bits:g} & identity >= {p.min_pident:g} % & alignment >= "
                        f"{p.min_alnlen} aa; member HSP: bits >= {p.member_min_bits:g}")
            else:
                rule = (f"anchor HSP: per-ORF E <= {p.evalue:g} & identity >= {p.min_pident:g} % & alignment >= "
                        f"{p.min_alnlen} aa; member HSP: per-ORF E <= {p.member_evalue:g}")
            extra = dict(anchor_mode=p.anchor_mode, anchor_rule=rule,
                         search_space_statement=(
                             "MMseqs2 E-values are per ORF (query = stop-to-stop ORF, >= 30 codons) and per database: "
                             "E = N_db * m_eff(ORF length, score) * 2^-bits (ALP finite-size correction). A bit score "
                             "of 63 corresponds to per-ORF E = 1.4e-10 against c50 for a 150-codon ORF (2e-12 / 2e-8 "
                             "for 50 / 1000 codons), 1.2e-13 against the self set, and ~4e-6 for a per-contig BLASTX "
                             "search (68-kb contig, 2024 library); see "
                             "results/loci_validation/thresholds_bitscore_derivation.md"),
                         db_residues=db_res, ref_db_residues=a.ref_db_residues,
                         evalue_columns=dict(best_chain_evalue="per-ORF E-value of the best chain's best HSP, in the "
                                             "search space of its own database (best_chain_evalue_db)",
                                             best_chain_evalue_std="the same rescaled to ref_db_residues: "
                                             "E * ref_db_residues / db_residues[source]"),
                         support_clusters=a.support_clusters, pilot_contigs=a.pilot_contigs,
                         output_columns=a.output_columns)
        json.dump(dict(params=vars(p), hits=a.hits, metadata=a.metadata, genome=a.genome,
                       meta_cols=cols, self_taxid=a.self_taxid, self_organism_regex=a.self_organism_regex, **extra),
                  fh, indent=1)
    print(f"[hsp_to_loci] {sum(v for k, v in qc.items() if k.endswith('.hsps_total'))} HSPs -> {len(chains)} chains "
          f"-> {len(ann)} loci in {time.time() - t0:.1f}s; outputs {pre}.*", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
