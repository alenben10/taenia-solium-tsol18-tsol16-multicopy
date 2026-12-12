#!/usr/bin/env python
"""14_validation_samtools_check.py - independent re-computation of depth with samtools (agent B).

For each run: the CDS union of TSOL18 (L050), TSOL16 (L079), the contig_00794 array window, the
TSOL18/TSOL16 contigs and 20 random single-copy BUSCO odb10 genes (fixed seed) - mean depth from
`samtools depth -a -s -Q 0 -G 0x704` (all alignments; -s = overlapping mates counted once; flags
excluded: unmapped, secondary, QC-fail, duplicate, as mosdepth -F 1796) and with -Q 20, compared with
the mosdepth-derived values of locus_depth_copy_number.tsv. Output: results/read_based/samtools_crosscheck.tsv
Agent B2 added: the 454 runs, region "pathogen_TSM_contig_01408:1-6000" (TSOL18 region as checked by the
lead), and a lead-style ratio = samtools mean depth / per-base MEDIAN depth over all BUSCO odb10 CDS exon
bases (duplicates excluded, no GC correction) next to the pipeline's GC-corrected ratio.
"""
import importlib.util
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location("dc", Path(__file__).with_name("19_depth_common.py"))
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)

L = pd.read_csv(dc.RES / "locus_depth_copy_number.tsv", sep="\t", low_memory=False)
runs = list(L.sample_id.unique())
ids = ["OAF|tsol_wbps:L050|CDS_union", "OAF|tsol_wbps:L079|CDS_union", "ARRAY|pathogen_TSM_contig_00794:1-36640",
       "CONTIG|pathogen_TSM_contig_01408", "CONTIG|pathogen_TSM_contig_02541", "OAF|tsol_wbps:L014|CDS_union",
       "OAF|tsol_wbps:L119|CDS_union", "OAF|tsol_wbps:L012|CDS_union", "OAF|tsol_wbps:L013|CDS_union"]
b = L[(L["class"] == "busco10_single") & (L.feature_type == "CDS_union")].drop_duplicates("target_id")
rng = np.random.default_rng(7)
ids += list(rng.choice(b.target_id.values, 20, replace=False))
T = L.drop_duplicates("target_id").set_index("target_id")
# extra region (not a target): TSOL18 region as checked by the lead
T.loc["REGION|pathogen_TSM_contig_01408:1-6000", ["contig", "blocks", "length"]] = ["pathogen_TSM_contig_01408", "0-6000", 6000]
ids.insert(0, "REGION|pathogen_TSM_contig_01408:1-6000")
TT = pd.read_csv(dc.RES / "targets.tsv", sep="\t", low_memory=False)
ex = TT[(TT["class"] == "busco10_single") & (TT.feature_type == "CDS_exon")]
fai = pd.read_csv(dc.TGT / "genome_offsets.tsv", sep="\t")
off = dict(zip(fai.contig, fai.offset))
expos = np.unique(np.concatenate([np.arange(off[c] + int(a), off[c] + int(e), dtype=np.int64) for c, a, e in zip(ex.contig, ex.start0, ex.end)]))
rows = []
for run in runs:
    bam = dc.BAMDIR / f"{run}.bam"
    base = L[L.sample_id == run].iloc[0]
    q0 = np.load(dc.DEPTH / run / "q0.depth.npy", mmap_mode="r")
    exon_median = float(np.median(np.asarray(q0[expos])))
    for t in ids:
        r = T.loc[t]
        rec = dict(sample_id=run, target_id=t, length=int(r.length))
        for q in (0, 20):
            d = []
            for a, e in dc.str_to_blocks(r.blocks):  # indexed region queries (-r), one per block
                out = subprocess.run(["nice", "-n", "10", str(dc.ENVBIN / "samtools"), "depth", "-a", "-s", "-Q", str(q),
                                      "-G", "0x704", "-r", f"{r.contig}:{a + 1}-{e}", str(bam)],
                                     capture_output=True, text=True, check=True).stdout
                d += [int(x.split("\t")[2]) for x in out.strip().split("\n") if x]
            rec[f"samtools_mean_q{q}"] = float(np.sum(d)) / int(r.length)
        rec.update(busco_exon_perbase_median=exon_median, ratio_lead_style=rec["samtools_mean_q0"] / exon_median if exon_median > 0 else np.nan)
        mm = L[(L.sample_id == run) & (L.target_id == t)]
        if len(mm):
            m = mm.iloc[0]
            rec.update(mosdepth_depth_all=m.depth_all, mosdepth_depth_unique=m.depth_unique,
                       baseline_all=m.baseline_all, ratio_samtools_all=rec["samtools_mean_q0"] / m.baseline_all,
                       norm_all_reported=m.norm_all, norm_all_gc_reported=m.norm_all_gc,
                       rel_diff_all=rec["samtools_mean_q0"] / m.depth_all - 1 if m.depth_all else np.nan)
        else:
            a, e = 0, 6000
            o = off["pathogen_TSM_contig_01408"]
            md = float(np.asarray(q0[o + a:o + e], dtype=np.int64).mean())
            rec.update(mosdepth_depth_all=md, baseline_all=base.baseline_all, ratio_samtools_all=rec["samtools_mean_q0"] / base.baseline_all,
                       norm_all_reported=md / base.baseline_all, rel_diff_all=rec["samtools_mean_q0"] / md - 1 if md else np.nan)
        rows.append(rec)
X = pd.DataFrame(rows)
X.to_csv(dc.RES / "samtools_crosscheck.tsv", sep="\t", index=False, float_format="%.4f")
print(X.groupby("sample_id").rel_diff_all.describe())
