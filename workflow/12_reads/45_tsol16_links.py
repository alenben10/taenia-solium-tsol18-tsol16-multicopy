#!/usr/bin/env python
"""45: TSOL16 (L079, pathogen_TSM_contig_02541, 6,665 bp) - clip / junction scan and mate links (round 2, S1-20).

Statement tested: 'about four copies in a duplicated segment larger than the assembled contig, with at least
two distinct flanks; not a head-to-tail repeat of the contig'.
1. Clip clusters on contig_02541 in all 7 runs with exactly the discovery code of 40 (>= 15-nt clips, >= 4
   non-duplicate reads in a run, Illumina column consensus of the clipped sequence, blastn-short landing, SA
   tally, discordant / inter-contig pair clusters).  A head-to-tail repeat of the contig would show reads
   clipped at the contig end whose clipped part lands at the contig start (and vice versa) and everted pairs
   end -> start.  -> results/read_based/r2_tsol16_clip_clusters.tsv
2. Head-to-tail test counts per run: right clips at the end landing at the start (and left clips at the start
   landing at the end) from the cluster table; everted (RF) pairs with the '+' read within 1 kb of the end and
   the '-' mate within 1 kb of the start (FR libraries).
3. Mate links: primary non-duplicate paired reads on contig_02541 whose mate maps to another contig, per run and
   partner contig: number of templates, where on contig_02541 (within 1 kb of the start / end / interior),
   partner position range, orientation, median mate MAPQ, and the partner contig's depth ratio (module arrays,
   q0 / BUSCO baseline; q20 / unique baseline) in every library.  -> results/read_based/r2_tsol16_mate_links.tsv
Command (repo root): nice -n 10 python workflow/12_reads/45_tsol16_links.py
"""
from __future__ import annotations

import importlib.util
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

_s = importlib.util.spec_from_file_location("lc", Path(__file__).with_name("49_r2_locus_common.py"))
lc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(lc)
_c = importlib.util.spec_from_file_location("census", Path(__file__).with_name("40_tsol18_junction_census.py"))
census = importlib.util.module_from_spec(_c)
_c.loader.exec_module(census)

C16 = lc.C16
L16 = len(lc.seq(C16))
OUT_CL = lc.RES / "r2_tsol16_clip_clusters.tsv"
OUT_ML = lc.RES / "r2_tsol16_mate_links.tsv"
EDGE = 1000


def ht_tests(cl: pd.DataFrame):
    rows = []
    c = cl[cl.evidence_type == "clip_cluster"]
    end = c[(c.side == "R") & (c.pos_mode >= L16 - 5)]
    start = c[(c.side == "L") & (c.pos_mode <= 5)]
    ins = pd.read_csv(lc.WORK / "insert_stats.tsv", sep="\t").set_index("run")
    for run in lc.RUNS:
        r = dict(run=run, platform=lc.LIB[run]["platform"])
        for nm, sub, want in (("end_right_clips", end, ("L", 1)), ("start_left_clips", start, ("R", L16))):
            n = int(sub[f"n_{run}"].sum()) if len(sub) else 0
            lands = ";".join(f"{x.landing_contig}:{x.landing_pos:.0f}{x.landing_side}" if isinstance(x.landing_contig, str)
                             else "unplaced" for x in sub.itertuples())
            ht = any(isinstance(x.landing_contig, str) and x.landing_contig == C16 and x.landing_side == want[0]
                     and abs(x.landing_pos - want[1]) <= 50 for x in sub.itertuples())
            r[f"{nm}_n"] = n
            r[f"{nm}_landing"] = lands or "none"
            r[f"{nm}_lands_at_other_end_of_contig"] = "yes" if ht else "no"
        if lc.LIB[run]["kind"] == "PE":
            b = lc.bam(run)
            ev = set()
            for x in b.fetch(C16, max(0, L16 - EDGE), L16):
                if x.flag & (lc.SKIP | 0x400 | 0x800) or not x.is_paired or x.mate_is_unmapped:
                    continue
                if (not x.is_reverse) and x.mate_is_reverse and x.next_reference_name == C16 and x.next_reference_start < EDGE:
                    ev.add(x.query_name)
            r["everted_pairs_end_to_start"] = len(ev)
            r["insert_hi"] = ins.loc[run, "ins_hi"]
        rows.append(r)
    return pd.DataFrame(rows)


def mate_links():
    base = pd.read_csv(lc.BASELINES, sep="\t").set_index("sample_id")
    per = defaultdict(list)
    for run in lc.RUNS:
        if lc.LIB[run]["kind"] == "SE":
            continue
        for x in lc.bam(run).fetch(C16):
            if x.flag & (lc.SKIP | 0x400 | 0x800) or not x.is_paired or x.mate_is_unmapped:
                continue
            if x.next_reference_name == C16:
                continue
            p = x.reference_start + 1
            where = "start_1kb" if p <= EDGE else "end_1kb" if x.reference_end >= L16 - EDGE else "interior"
            per[(run, x.next_reference_name)].append(dict(where=where, mpos=x.next_reference_start + 1,
                                                          strand="-" if x.is_reverse else "+",
                                                          mstrand="-" if x.mate_is_reverse else "+",
                                                          mq=x.get_tag("MQ") if x.has_tag("MQ") else np.nan,
                                                          q=x.query_name))
    rows = []
    for (run, mc), v in per.items():
        n = len({y["q"] for y in v})
        if n < 3:
            continue
        w = Counter(y["where"] for y in v)
        rows.append(dict(run=run, platform=lc.LIB[run]["platform"], partner_contig=mc, n_templates=n,
                         n_from_start_1kb=w["start_1kb"], n_from_end_1kb=w["end_1kb"], n_from_interior=w["interior"],
                         partner_pos_min=min(y["mpos"] for y in v), partner_pos_max=max(y["mpos"] for y in v),
                         partner_len=len(lc.seq(mc)),
                         orientation=";".join(f"{k}x{c}" for k, c in Counter(y["strand"] + y["mstrand"] for y in v).most_common()),
                         median_mate_mapq=float(np.nanmedian([y["mq"] for y in v]))))
    ml = pd.DataFrame(rows).sort_values(["run", "n_templates"], ascending=[True, False])
    # depth ratio of every partner contig in every library
    partners = sorted(ml.partner_contig.unique()) + [C16]
    for c in partners:
        for run in lc.RUNS:
            d0 = lc.contig_depth(run, c, "q0").mean() / base.loc[run, "baseline_all"]
            d20 = lc.contig_depth(run, c, "q20").mean() / base.loc[run, "baseline_unique"]
            ml.loc[ml.partner_contig == c, f"depth_ratio_{run}"] = d0
            ml.loc[ml.partner_contig == c, f"depth_ratio_mapq20_{run}"] = d20
    self_row = {f"depth_ratio_{run}": lc.contig_depth(run, C16, "q0").mean() / base.loc[run, "baseline_all"] for run in lc.RUNS}
    self_row.update(run="ALL", partner_contig=C16 + " (TSOL16 contig itself)", partner_len=L16)
    ml = pd.concat([ml, pd.DataFrame([self_row])], ignore_index=True)
    return ml


def main():
    cl = census.discover(contig=C16, out_clusters=OUT_CL, tag="tsol16")
    ht = ht_tests(cl)
    ht["evidence_type"] = "head_to_tail_test"
    cl2 = pd.read_csv(OUT_CL, sep="\t")
    out = pd.concat([cl2, ht], ignore_index=True, sort=False)
    lc.write_tsv(out, OUT_CL)
    lc.write_tsv(mate_links(), OUT_ML)


if __name__ == "__main__":
    main()
