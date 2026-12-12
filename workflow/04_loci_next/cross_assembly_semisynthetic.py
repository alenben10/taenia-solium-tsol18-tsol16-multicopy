#!/usr/bin/env python3
"""Semi-synthetic truth experiment for cross_assembly.py (R1-29).

Real WBPS contigs (pilot contigs + random contigs with loci, ~4-6 Mb) are taken as assembly A with their
real loci.  An "assembly B" is derived with known truth (one operation per target locus / contig):

  untouched            contig copied (30 % of B contigs reverse-complemented, all renamed)   -> present
  subst2               whole contig with 2 % random substitutions                              -> present
  delete               locus footprint removed, flanks intact                                  -> absent
  delete_edge          locus < 1 kb from an A contig end removed                               -> not_assessable
  delete_break         locus removed AND contig broken at the deletion (assembly gap)          -> not_assessable
  delete_break_flank   locus removed AND contig broken 800 bp inside the left flank            -> not_assessable
  nrun                 locus replaced by a run of N of equal length                            -> not_assessable
  drop_contig          whole contig dropped                                                    -> not_assessable
  break_in_locus       contig broken in the middle of the locus (sequence fully retained)      -> present (or NA)
  break_in_flank       contig broken 1 kb inside the left flank (locus intact)                 -> present
  tandem_dup           locus footprint duplicated in tandem                                    -> present / multi_copy
  relocate             locus footprint cut out and inserted in another contig                  -> present (nonsyntenic)

A loci are lifted to B coordinates (B locus table) for every locus that survives intact, so the
reciprocal mode is exercised.  Output: confusion matrix truth x called state.
"""
from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd

def _load(name, path):
    """import a module from its file without touching sys.path (keeps loci_lib resolution of other tests intact)"""
    import importlib.util
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


CA = _load("cross_assembly", Path(__file__).resolve().parent / "cross_assembly.py")

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
TRUTH = {"untouched": "present", "subst2": "present", "delete": "absent", "delete_edge": "not_assessable",
         "delete_break": "not_assessable", "delete_break_flank": "not_assessable", "nrun": "not_assessable",
         "drop_contig": "not_assessable", "break_in_locus": "present_or_not_assessable", "break_in_flank": "present",
         "tandem_dup": "present", "relocate": "present"}


def rc(s):
    return s.translate(COMP)[::-1]


def mutate(s, rate, rng):
    s = list(s)
    for i in range(len(s)):
        if s[i] in "ACGT" and rng.random() < rate:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def build(args):
    rng = random.Random(args.seed)
    G = CA.read_fasta(args.genome)
    L = pd.read_csv(args.loci, sep="\t")
    pilot = set(Path(args.pilot_contigs).read_text().split()) if args.pilot_contigs else set()
    per = L.groupby("contig").size()
    cand = sorted(c for c in per.index if 30000 <= len(G[c]) <= args.max_contig and per[c] >= 2)
    rng.shuffle(cand)
    chosen = [c for c in cand if c in pilot][:5]
    tot = sum(len(G[c]) for c in chosen)
    for c in cand:
        if tot >= args.mb * 1e6 or len(chosen) >= args.max_contigs:
            break
        if c not in chosen:
            chosen.append(c); tot += len(G[c])
    LA = L[L.contig.isin(chosen)].copy()
    GA = {c: G[c] for c in chosen}

    def isolated(r, pad):
        o = LA[(LA.contig == r.contig) & (LA.locus_id != r.locus_id) & (LA.start <= r.end + pad) & (LA.end >= r.start - pad)]
        return o.empty

    ops = ["delete"] * 12 + ["delete_break"] * 5 + ["delete_break_flank"] * 5 + ["nrun"] * 5 + ["break_in_locus"] * 4 + \
          ["break_in_flank"] * 4 + ["tandem_dup"] * 5 + ["relocate"] * 5 + ["delete_edge"] * 4
    op_of_contig, target = {}, {}
    contigs = chosen[:]
    rng.shuffle(contigs)
    free = list(contigs)
    # whole-contig ops first
    for c in free[:3]:
        op_of_contig[c] = ("drop_contig", None)
    for c in free[3:6]:
        op_of_contig[c] = ("subst2", None)
    free = free[6:]
    for op in ops:
        for c in list(free):
            sub = LA[LA.contig == c]
            clen = len(GA[c])
            if op == "delete_edge":
                ok = sub[((sub.start <= 900) | (clen - sub.end <= 900)) & (sub.length_nt <= 8000)]
            else:
                ok = sub[(sub.start > 6000) & (clen - sub.end > 6000) & (sub.length_nt <= 8000) & (sub.length_nt >= 150)]
            ok = [r for r in ok.itertuples(index=False) if isolated(r, 3000)]
            if ok:
                r = rng.choice(ok)
                op_of_contig[c] = (op, r.locus_id); target[r.locus_id] = op
                free.remove(c)
                break
    receivers = free[:5]  # untouched contigs that receive relocated loci
    # build B
    B, lift, binfo = {}, {}, []
    reloc_payload = []
    for c in chosen:
        op, lid = op_of_contig.get(c, ("untouched", None))
        s = GA[c]
        pieces = []  # list of (seq, a_offset_map) where map = list of (a_start, a_end, b_start)
        if op == "drop_contig":
            continue
        if op == "subst2":
            pieces = [(mutate(s, 0.02, rng), [(1, len(s), 1)])]
        elif op == "untouched":
            pieces = [(s, [(1, len(s), 1)])]
        else:
            r = LA.set_index("locus_id").loc[lid]
            st, en = int(r.start), int(r.end)
            if op in ("delete", "delete_edge"):
                pieces = [(s[:st - 1] + s[en:], [(1, st - 1, 1), (en + 1, len(s), st)])]
            elif op == "delete_break":
                pieces = [(s[:st - 1], [(1, st - 1, 1)]), (s[en:], [(en + 1, len(s), 1)])]
            elif op == "delete_break_flank":
                cut = st - 800
                pieces = [(s[:cut - 1], [(1, cut - 1, 1)]), (s[cut - 1:st - 1] + s[en:], [(cut, st - 1, 1), (en + 1, len(s), st - cut + 1)])]
            elif op == "nrun":
                pieces = [(s[:st - 1] + "N" * (en - st + 1) + s[en:], [(1, st - 1, 1), (en + 1, len(s), en + 1)])]
            elif op == "break_in_locus":
                m = (st + en) // 2
                pieces = [(s[:m], [(1, m, 1)]), (s[m:], [(m + 1, len(s), 1)])]
            elif op == "break_in_flank":
                cut = st - 1000
                pieces = [(s[:cut - 1], [(1, cut - 1, 1)]), (s[cut - 1:], [(cut, len(s), 1)])]
            elif op == "tandem_dup":
                pieces = [(s[:en] + s[st - 1:en] + s[en:], [(1, en, 1), (en + 1, len(s), en + 1 + (en - st + 1))])]
                binfo.append(dict(src=lid, kind="dup", b_contig_piece=(c, 0), a_start=st, a_end=en, b_start=en + 1))
            elif op == "relocate":
                pieces = [(s[:st - 1] + s[en:], [(1, st - 1, 1), (en + 1, len(s), st)])]
                reloc_payload.append((lid, s[st - 1:en], st, en))
        for k, (seq, mp) in enumerate(pieces):
            B[(c, k)] = [seq, mp]
    # insert relocated loci into receivers (midpoint between loci gaps)
    for (lid, seq, st, en), rcv in zip(reloc_payload, receivers):
        s, mp = B[(rcv, 0)]
        sub = LA[LA.contig == rcv].sort_values("start")
        bounds = [0] + [x for r in sub.itertuples() for x in (r.start, r.end)] + [len(s)]
        gaps = [(bounds[i], bounds[i + 1]) for i in range(0, len(bounds), 2) if bounds[i + 1] - bounds[i] > 8000]
        a, b = max(gaps, key=lambda g: g[1] - g[0]) if gaps else (0, len(s))
        pos = (a + b) // 2
        B[(rcv, 0)] = [s[:pos] + seq + s[pos:], [(1, pos, 1), (pos + 1, len(s), pos + 1 + len(seq))]]
        binfo.append(dict(src=lid, kind="reloc", b_contig_piece=(rcv, 0), a_start=st, a_end=en, b_start=pos + 1))
    # rename, random orientation
    names, flip = {}, {}
    for i, key in enumerate(sorted(B)):
        names[key] = f"B_ctg_{i:05d}"
        flip[key] = rng.random() < 0.3
    GB = {}
    for key, (seq, mp) in B.items():
        GB[names[key]] = rc(seq) if flip[key] else seq

    def to_b(key, x):
        n = len(B[key][0])
        return n - x + 1 if flip[key] else x

    # lift loci: a locus lifts if its whole footprint sits in one mapped block of one piece
    rows = []
    for r in LA.itertuples(index=False):
        for key, (seq, mp) in B.items():
            if key[0] != r.contig:
                continue
            for a0, a1, b0 in mp:
                if a0 <= r.start and r.end <= a1:
                    segs = CA.parse_segments(r.segments)
                    bs = [(to_b(key, b0 + x - a0), to_b(key, b0 + y - a0)) for x, y in segs]
                    bs = sorted((min(x, y), max(x, y)) for x, y in bs)
                    s1, e1 = to_b(key, b0 + r.start - a0), to_b(key, b0 + r.end - a0)
                    strand = r.strand if not flip[key] else ("-" if r.strand == "+" else "+")
                    if target.get(r.locus_id) == "nrun":
                        continue
                    rows.append(dict(locus_id="B_" + r.locus_id, contig=names[key], start=min(s1, e1), end=max(s1, e1),
                                     strand=strand, segments=",".join(f"{x}-{y}" for x, y in bs), src=r.locus_id))
    for bi in binfo:
        key = bi["b_contig_piece"]
        r = LA.set_index("locus_id").loc[bi["src"]]
        off = bi["b_start"] - bi["a_start"]
        segs = [(x + off, y + off) for x, y in CA.parse_segments(r.segments)]
        bs = sorted((min(to_b(key, x), to_b(key, y)), max(to_b(key, x), to_b(key, y))) for x, y in segs)
        strand = r.strand if not flip[key] else ("-" if r.strand == "+" else "+")
        rows.append(dict(locus_id=f"B_{bi['src']}_{bi['kind']}", contig=names[key], start=bs[0][0], end=bs[-1][1],
                         strand=strand, segments=",".join(f"{x}-{y}" for x, y in bs), src=bi["src"]))
    LB = pd.DataFrame(rows)
    # truth per A locus
    tr = []
    for r in LA.itertuples(index=False):
        c_op = op_of_contig.get(r.contig, ("untouched", None))[0]
        if r.locus_id in target:
            op = target[r.locus_id]
        elif c_op in ("drop_contig", "subst2"):
            op = c_op
        else:
            # non-target locus on a perturbed contig: untouched unless it overlaps the perturbed footprint
            lid = op_of_contig.get(r.contig, (None, None))[1]
            if lid is not None:
                t = LA.set_index("locus_id").loc[lid]
                if r.start <= t.end + 3000 and r.end >= t.start - 3000:
                    op = "excluded_near_target"
                else:
                    op = "untouched"
            else:
                op = "untouched"
        tr.append(dict(locus_id=r.locus_id, op=op, truth=TRUTH.get(op, "excluded")))
    return LA, GA, LB, GB, pd.DataFrame(tr)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci", required=True); ap.add_argument("--genome", required=True)
    ap.add_argument("--protein", help="locus_protein.faa of the loci (miniprot level)")
    ap.add_argument("--pilot-contigs"); ap.add_argument("--outdir", required=True)
    ap.add_argument("--confusion-out", required=True); ap.add_argument("--mb", type=float, default=12.0)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--max-contig", type=int, default=400000); ap.add_argument("--max-contigs", type=int, default=110)
    a = ap.parse_args(argv)
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    LA, GA, LB, GB, truth = build(a)
    CA.write_fasta(sorted(GA.items()), out / "A.fa"); CA.write_fasta(sorted(GB.items()), out / "B.fa")
    LA.to_csv(out / "A.loci.tsv", sep="\t", index=False); LB.to_csv(out / "B.loci_lifted.tsv", sep="\t", index=False)
    truth.to_csv(out / "truth.tsv", sep="\t", index=False)
    p = CA.Params()
    gaps_b = {c: CA.n_gaps(s) for c, s in GB.items()}
    corr = CA.correspond(LA, GA, str(out / "B.fa"), out, "A", "B", p, protein_a=a.protein, gaps_b=gaps_b)
    back = CA.best_placements_back(LB, GB, str(out / "A.fa"), out, "B", "A", p, "asm10")
    corr = CA.reciprocal_links(corr, LA, LB, back)
    for c in ("clean", "repeat_like", "low_complexity", "family"):
        corr[c] = corr.locus_id.map(LA.set_index("locus_id")[c])
    d = corr.merge(truth, on="locus_id")
    d.to_csv(out / "A__vs__B.locus_correspondence_with_truth.tsv", sep="\t", index=False)
    d = d[d.truth != "excluded"]
    cm = pd.crosstab([d.op, d.truth], d.state).reset_index()
    for s in CA.STATES:
        if s not in cm:
            cm[s] = 0
    cm["n"] = cm[list(CA.STATES)].sum(axis=1)

    def correct(row):
        t = row.truth
        if t == "present":
            return row.present + row.present_degraded
        if t == "present_or_not_assessable":
            return row.present + row.present_degraded + row.not_assessable
        return row[t]
    cm["n_correct"] = cm.apply(correct, axis=1)
    cm["accuracy"] = (cm.n_correct / cm.n).round(4)
    # extra checks
    extra = []
    td = d[d.op == "tandem_dup"]; extra.append(("tandem_dup_called_multi_copy", int((td.subtype == "multi_copy").sum()), len(td)))
    rl = d[d.op == "relocate"]; extra.append(("relocate_called_nonsyntenic", int((rl.synteny == "nonsyntenic").sum()), len(rl)))
    lifted = d[d.locus_id.isin(LB.src) & d.op.isin(["untouched", "subst2", "break_in_flank"])]
    extra.append(("lifted_untouched_called_reciprocal", int(lifted.reciprocal.sum()), len(lifted)))
    extra.append(("false_absent_total", int(((d.state == "absent") & (d.truth != "absent")).sum()), len(d)))
    tot = cm[["truth"]].copy()
    rows = []
    for t, g in cm.groupby("truth"):
        rows.append(dict(op="ALL", truth=t, **{s: int(g[s].sum()) for s in CA.STATES}, n=int(g.n.sum()),
                         n_correct=int(g.n_correct.sum()), accuracy=round(g.n_correct.sum() / g.n.sum(), 4)))
    for name, k, n in extra:
        rows.append(dict(op="CHECK", truth=name, n=n, n_correct=k, accuracy=round(k / max(1, n), 4)))
    cm = pd.concat([cm, pd.DataFrame(rows)], ignore_index=True)
    cm.to_csv(a.confusion_out, sep="\t", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(f"A: {len(GA)} contigs {sum(map(len, GA.values())) / 1e6:.2f} Mb, {len(LA)} loci; B: {len(GB)} contigs; "
              f"B loci lifted {len(LB)}")
        print(cm.to_string(index=False))
        print(pd.crosstab(d.op, d.reason).T.to_string())


if __name__ == "__main__":
    main()
