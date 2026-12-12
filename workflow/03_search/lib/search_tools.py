#!/usr/bin/env python3
"""Helpers for run_translated_search.sh (standard library only; no pandas needed).

Sub-commands
  chunk-stats    per-ORF prefilter/alignment statistics for one chunk (run BEFORE the chunk's
                 prefilter DB is deleted): n_pref, n_acc, rank of the lowest-ranked accepted hit.
  select         choose the ORFs to re-search uncapped (pass 2) from the pass-1 chunk stats.
  report         write <dataset>.saturation.tsv (dataset-level) + per-ORF table.
  compare        compare two hit TSVs (e.g. two-pass vs single uncapped run) as row multisets.

MMseqs2 DB format: <db>.index has 'key<TAB>offset<TAB>length' (length includes the trailing NUL);
data is <db> or split files <db>.0 .. <db>.N (virtually concatenated in numeric order).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import sys
from collections import Counter
from pathlib import Path


# ----------------------------------------------------------------------------------------------
class MMseqsDB:
    def __init__(self, prefix: str):
        self.prefix = prefix
        if os.path.exists(prefix):
            self.files = [prefix]
        else:
            parts = []
            i = 0
            while os.path.exists(f"{prefix}.{i}"):
                parts.append(f"{prefix}.{i}")
                i += 1
            if not parts:
                raise FileNotFoundError(f"no data file for MMseqs DB {prefix}")
            self.files = parts
        self.sizes = [os.path.getsize(f) for f in self.files]
        self.index = []
        with open(prefix + ".index") as fh:
            for line in fh:
                k, off, ln = line.split("\t")
                self.index.append((int(k), int(off), int(ln)))
        self._fhs = [open(f, "rb") for f in self.files]

    def read(self, off: int, ln: int) -> bytes:
        for fh, sz in zip(self._fhs, self.sizes):
            if off < sz:
                fh.seek(off)
                return fh.read(ln)
            off -= sz
        raise IndexError(off)

    def entries(self):
        """Yield (key, payload_bytes_without_trailing_NUL) in index order."""
        for k, off, ln in self.index:
            if ln <= 1:
                yield k, b""
            else:
                yield k, self.read(off, ln).rstrip(b"\0")

    def close(self):
        for fh in self._fhs:
            fh.close()


def first_col_keys(payload: bytes) -> list[bytes]:
    return [ln.split(b"\t", 1)[0] for ln in payload.split(b"\n") if ln]


# ----------------------------------------------------------------------------------------------
def cmd_chunk_stats(a):
    """Per ORF with >=1 accepted alignment: n_pref, n_acc, max_rank_acc, min_rank_acc, best_eval."""
    aln = MMseqsDB(a.aln)
    pref = MMseqsDB(a.pref)
    pref_idx = {k: (off, ln) for k, off, ln in pref.index}
    n_orfs = len(aln.index)
    n_hit = 0
    n_prefcap = 0
    out_rows = []
    for k, payload in aln.entries():
        if not payload:
            continue
        acc = first_col_keys(payload)
        n_hit += 1
        poff, pln = pref_idx[k]
        pp = pref.read(poff, pln).rstrip(b"\0") if pln > 1 else b""
        pkeys = first_col_keys(pp)
        rank = {t: i + 1 for i, t in enumerate(pkeys)}
        ranks = [rank.get(t, -1) for t in acc]
        missing = sum(1 for r in ranks if r < 0)
        if missing:
            raise SystemExit(f"ORF {k}: {missing} accepted targets not in prefilter list (unexpected)")
        best_e = payload.split(b"\n", 1)[0].split(b"\t")[3].decode()
        out_rows.append((k, len(pkeys), len(acc), max(ranks), min(ranks), best_e))
    # ORFs whose prefilter list is full (cap reached), counted over ALL ORFs of the chunk
    if a.max_seqs > 0:
        # count lines of every prefilter entry cheaply: number of '\n' in the entry
        for k, off, ln in pref.index:
            if ln > 1 and pref.read(off, ln).count(b"\n") >= a.max_seqs:
                n_prefcap += 1
    with open(a.out + ".tmp", "w") as fh:
        fh.write(f"#chunk_orfs\t{n_orfs}\n#chunk_orfs_with_hit\t{n_hit}\n#chunk_orfs_pref_full\t{n_prefcap}\n")
        fh.write("orf_key\tn_pref\tn_acc\tmax_rank_acc\tmin_rank_acc\tbest_evalue\n")
        for r in out_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(a.out + ".tmp", a.out)
    aln.close()
    pref.close()


def read_chunk_stats(paths):
    meta = Counter()
    rows = []
    for p in paths:
        with open(p) as fh:
            for line in fh:
                if line.startswith("#"):
                    k, v = line[1:].rstrip("\n").split("\t")
                    meta[k] += int(v)
                elif line.startswith("orf_key"):
                    continue
                else:
                    f = line.rstrip("\n").split("\t")
                    rows.append((int(f[0]), int(f[1]), int(f[2]), int(f[3]), int(f[4]), f[5]))
    return meta, rows


def is_saturated(n_pref, n_acc, max_rank, K, acc_frac, rank_frac, n_targets=None):
    """Saturation criterion (see README / validation):
    the prefilter list was full (n_pref >= K) AND accepted hits reach deep into it:
      n_acc >= acc_frac*K  OR  max_rank_acc > rank_frac*K.
    """
    if n_targets is not None and K >= n_targets:
        return False  # the cap is >= the database size: it cannot bind
    if n_pref < K:
        return False  # fewer candidates than the cap exist -> cap cannot have bound
    return n_acc >= acc_frac * K or max_rank > rank_frac * K


def cmd_select(a):
    paths = [l.strip() for l in open(a.stats_list) if l.strip()]
    meta, rows = read_chunk_stats(paths)
    sel = sorted(r[0] for r in rows if is_saturated(r[1], r[2], r[3], a.max_seqs, a.acc_frac, a.rank_frac))
    with open(a.out + ".tmp", "w") as fh:
        for k in sel:
            fh.write(f"{k}\n")
    os.replace(a.out + ".tmp", a.out)
    print(len(sel))


def count_acc(db_prefix):
    db = MMseqsDB(db_prefix)
    res = {}
    for k, payload in db.entries():
        if payload:
            res[k] = payload.count(b"\n") + (0 if payload.endswith(b"\n") else 1)
    db.close()
    return res


def cmd_report(a):
    paths = [l.strip() for l in open(a.stats_list) if l.strip()]
    meta, rows = read_chunk_stats(paths)
    sat = set(int(l) for l in open(a.saturated) if l.strip()) if a.saturated else set()
    final = count_acc(a.final_aln)
    pass2 = count_acc(a.pass2_aln) if a.pass2_aln and os.path.exists(a.pass2_aln + ".index") else {}
    p1 = {r[0]: r for r in rows}
    n_orfs = int(meta["chunk_orfs"])
    max_final = max(final.values()) if final else 0
    max_p1 = max((r[2] for r in rows), default=0)
    # ORFs NOT re-searched whose pass-1 list was full: report the deepest accepted rank among them
    unsat_full = [r for r in rows if r[0] not in sat and r[1] >= a.max_seqs and a.max_seqs < a.n_targets]
    deepest_unsat = max((r[3] for r in unsat_full), default=0)
    most_acc_unsat = max((r[2] for r in unsat_full), default=0)
    gained = sum(max(0, final.get(k, 0) - p1[k][2]) for k in sat if k in p1)
    missed = [r[0] for r in rows if r[0] not in sat and
              is_saturated(r[1], r[2], r[3], a.max_seqs, a.acc_frac, a.rank_frac, a.n_targets)]
    if missed:
        raise SystemExit(f"internal error: {len(missed)} saturated ORFs were not re-searched")
    uncapped = a.pass2_max_seqs >= a.n_targets
    stats = [
        ("dataset", a.dataset),
        ("n_target_sequences", a.n_targets),
        ("n_orfs_searched", n_orfs),
        ("n_orfs_with_hit", len(final)),
        ("n_alignments", sum(final.values())),
        ("pass1_max_seqs", a.max_seqs),
        ("pass1_n_orfs_prefilter_full", int(meta["chunk_orfs_pref_full"])),
        ("pass1_max_hits_per_orf", max_p1),
        ("saturation_rule", f"n_pref>=K and (n_acc>={a.acc_frac}*K or max_rank_acc>{a.rank_frac}*K)"),
        ("pass1_n_orfs_saturated", len(sat)),
        ("pass2_n_orfs_researched", len(sat)),
        ("pass2_max_seqs", a.pass2_max_seqs),
        ("pass2_uncapped", "yes" if uncapped else "NO"),
        ("pass2_alignments_gained", gained),
        ("max_hits_per_orf_final", max_final),
        ("n_orfs_full_prefilter_with_hits_not_researched", len(unsat_full)),
        ("max_hits_among_not_researched", most_acc_unsat),
        ("deepest_accepted_rank_among_not_researched", deepest_unsat),
    ]
    with open(a.out + ".tmp", "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in stats:
            fh.write(f"{k}\t{v}\n")
    os.replace(a.out + ".tmp", a.out)
    with gzip.open(a.orf_out + ".tmp", "wt") as fh:
        fh.write("orf_key\tpass1_n_pref\tpass1_n_acc\tpass1_max_rank_acc\tpass1_best_evalue\tresearched\tfinal_n_acc\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[5]}\t{int(r[0] in sat)}\t{final.get(r[0], 0)}\n")
    os.replace(a.orf_out + ".tmp", a.orf_out)


# ----------------------------------------------------------------------------------------------
def _open(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def cmd_compare(a):
    """Rows compared as multisets after dropping columns listed in --ignore (e.g. none).
    Floating columns are compared as printed by MMseqs (identical binary -> identical text)."""
    def load(p):
        with _open(p) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            keep = [i for i, h in enumerate(header) if h not in set(a.ignore)]
            c = Counter()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                c["\t".join(f[i] for i in keep)] += 1
        return header, c
    ha, ca = load(a.a)
    hb, cb = load(a.b)
    if ha != hb:
        print("HEADER MISMATCH", ha, hb)
        sys.exit(1)
    only_a = ca - cb
    only_b = cb - ca
    dup_a = sum(v - 1 for v in ca.values() if v > 1)
    dup_b = sum(v - 1 for v in cb.values() if v > 1)
    # duplicate (query,target,qstart,qend) keys
    print(f"rows_a={sum(ca.values())} rows_b={sum(cb.values())} only_a={sum(only_a.values())} "
          f"only_b={sum(only_b.values())} duplicate_rows_a={dup_a} duplicate_rows_b={dup_b}")
    for r in list(only_a)[:5]:
        print("ONLY_A", r[:200])
    for r in list(only_b)[:5]:
        print("ONLY_B", r[:200])
    sys.exit(0 if not only_a and not only_b and not dup_a and not dup_b else 1)


def cmd_rank_table(a):
    """For every accepted alignment of an (uncapped) chunk: orf, target, prefilter rank, n_pref, aln fields.
    Used by bench/saturation_reference.sh to simulate any pass-1 cap K exactly (top-K of the ranked list)."""
    aln = MMseqsDB(a.aln)
    pref = MMseqsDB(a.pref)
    pref_idx = {k: (off, ln) for k, off, ln in pref.index}
    with open(a.out + ".tmp", "w") as fh:
        fh.write("orf_key\ttarget_key\trank\tn_pref\tbits\tfident\tevalue\tqstart\tqend\ttstart\ttend\ttlen\n")
        for k, payload in aln.entries():
            if not payload:
                continue
            poff, pln = pref_idx[k]
            pkeys = first_col_keys(pref.read(poff, pln).rstrip(b"\0"))
            rank = {t: i + 1 for i, t in enumerate(pkeys)}
            for line in payload.split(b"\n"):
                if not line:
                    continue
                f = line.decode().split("\t")
                fh.write(f"{k}\t{f[0]}\t{rank[f[0].encode()]}\t{len(pkeys)}\t{f[1]}\t{f[2]}\t{f[3]}\t{f[4]}\t{f[5]}\t{f[7]}\t{f[8]}\t{f[9]}\n")
    os.replace(a.out + ".tmp", a.out)


def cmd_hash(a):
    h = hashlib.sha256()
    for p in a.files:
        with open(p, "rb") as fh:
            for blk in iter(lambda: fh.read(1 << 20), b""):
                h.update(blk)
    print(h.hexdigest())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("chunk-stats")
    p.add_argument("--aln", required=True)
    p.add_argument("--pref", required=True)
    p.add_argument("--max-seqs", type=int, required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_chunk_stats)
    p = sp.add_parser("select")
    p.add_argument("--stats-list", required=True)
    p.add_argument("--max-seqs", type=int, required=True)
    p.add_argument("--acc-frac", type=float, required=True)
    p.add_argument("--rank-frac", type=float, required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_select)
    p = sp.add_parser("report")
    p.add_argument("--dataset", required=True)
    p.add_argument("--stats-list", required=True)
    p.add_argument("--saturated", required=True)
    p.add_argument("--final-aln", required=True)
    p.add_argument("--pass2-aln", default="")
    p.add_argument("--max-seqs", type=int, required=True)
    p.add_argument("--pass2-max-seqs", type=int, required=True)
    p.add_argument("--acc-frac", type=float, required=True)
    p.add_argument("--rank-frac", type=float, required=True)
    p.add_argument("--n-targets", type=int, required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--orf-out", required=True)
    p.set_defaults(fn=cmd_report)
    p = sp.add_parser("compare")
    p.add_argument("a")
    p.add_argument("b")
    p.add_argument("--ignore", nargs="*", default=[])
    p.set_defaults(fn=cmd_compare)
    p = sp.add_parser("rank-table")
    p.add_argument("--aln", required=True)
    p.add_argument("--pref", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_rank_table)
    p = sp.add_parser("hash")
    p.add_argument("files", nargs="+")
    p.set_defaults(fn=cmd_hash)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
