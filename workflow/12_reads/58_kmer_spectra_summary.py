#!/usr/bin/env python
"""58_kmer_spectra_summary.py - whole-read 21-mer spectra, model-free k-mer genome size, GenomeScope2 fits and the
read-versus-assembly copy-number spectrum (round 2; S1-03 b/c, S1-07 i, S3-20). Reads the outputs of
58_kmer_spectra.sh (rewritten after the 17:53 restart; this summary was rewritten with it).

Definitions (fixed before any read spectrum existed; the first spectra were counted after this file was written):
  histogram     jellyfish 2.3.1 histo of canonical 21-mers counted after a Bloom pre-pass (k-mers seen once are not
                stored), so multiplicity 1 is incomplete and is ignored everywhere (h(1) := 0).
  error trough  c_err = first local minimum of the 3-point moving average of h at multiplicity >= 3 (sm(c) <= sm(c-1)
                and sm(c) < sm(c+1)); everything below c_err is treated as sequencing error.
  peak          lambda = multiplicity with the largest h(c) in (c_err, 1000] = single-copy (homozygous) 21-mer coverage
                (the mode). Because a GC-biased library spreads the single-copy peak, two other definitions are carried:
                lambda_mean1x = mean multiplicity of the k-mers in [0.5, 1.5) lambda, and lambda_busco25 = the 25-mer
                BUSCO single-copy baseline converted to 21-mers (below); G is given for each (added at the first
                spectrum, SRR524725, whose mode 20 was 0.81 of the BUSCO value; the mode-based G is the pre-set one).
                Cross-checks: (i) the depth baseline with duplicates (sample_baselines.tsv baseline_all_withdup) x
                (L - 20) / L, scaled to the bases streamed here; (ii) the 25-mer BUSCO baseline of 57 converted the same
                way. If lambda falls on a local maximum at ~half of another local maximum, that is reported (column
                peak_is_half_of_higher_peak).
  half peak     a local maximum of the smoothed h in [0.35, 0.65] x lambda above c_err (= a heterozygous peak);
                h(lambda/2) / h(lambda) is reported in every case.
  k-mer mass    M = sum_{c >= c_err} c h(c). Genome size G = M / lambda. Variants: G_all; G_excl_ctl = (M - mass of the
                distinct 21-mers of the mitogenomes [NC_004022.1 + 3 WBPS mito contigs], of the rDNA controls
                [rdna_units.tsv] and of PhiX174 [NC_001422.1], each counted only where r >= c_err) / lambda;
                G_excl_ctl_le100x = the same restricted to c <= 100 lambda (satellite / organelle tail cut).
  pig reads     host_fraction.tsv frac_all_pig (mapped-sample estimate): pig coverage = frac x bases / 2.5 Gb, so pig
                21-mers sit almost all below c_err; upper bound of their effect = frac x total 21-mer mass / lambda.
  mass fractions  of M_excl_ctl in [c_err, 1.5), [1.5, 2.5), [2.5, 3.5), >= 3.5 and >= 9.5 x lambda (1x, 2x, 3x,
                >= 4x, >= 10x); Mb-equivalents = fraction x G_excl_ctl.
  read vs assembly  every distinct canonical 21-mer of the WBPS19 assembly (11,237 sequences, NC_004022.1 not
                included) with its assembly count a and read count r (jellyfish query); classes of a: 1, 2, >= 3, and the
                control k-mers (mito / rDNA / PhiX) separately; classes of r: < c_err ('absent'), [c_err, 0.5 lambda),
                [0.5, 1.5), [1.5, 2.5), [2.5, 3.5), >= 3.5 lambda; and r >= 1.5 lambda (the assembly-free counterpart
                of the share of the assembly at >= 1.5x read depth, collapsed_summary.tsv).
  absent from the assembly  read k-mer mass (c >= c_err) not carried by any assembly k-mer: M - sum_{asm k-mers,
                r >= c_err} r, in Mb-equivalents (/ lambda), with PhiX removed; and the number of distinct read k-mers
                with r >= 0.5 lambda that are not in the assembly (~ Mb of distinct sequence). In libraries of
                another isolate (Peru) this includes every 21-mer that overlaps a sequence difference from the
                assembled (Mexican) genome, so it is an upper bound of unassembled sequence.
Inputs : data/reads/r2_kmer/{asm.k21.histo, asm.k21.stats, asm.k21.kmers.txt, asm.k21.acount.txt, ctl_<set>.kmers.txt,
         <RUN>.k21.{histo,stats,stream.tsv,rss.tsv}, <RUN>.asm_readcount.txt, <RUN>.ctl_<set>.readcount.txt,
         genomescope/<RUN>_p{1,2}/}, results/read_based/{sample_baselines,collapsed_summary,host_fraction,
         mapping_stats,r2_kmer_qc_tsol}.tsv, data/reads/fastp/<RUN>.fastp.json, data/reads/r2_kmer/tsol25/<RUN>.stream_stats.tsv
Outputs: results/read_based/r2_kmer_spectrum_histo.tsv (library, multiplicity, n_distinct; + the assembly),
         r2_kmer_spectrum_summary.tsv (one row per library), r2_genomescope_fits.tsv (library x ploidy),
         r2_read_vs_assembly_spectrum.tsv (library x assembly-copy class x read-multiplicity class);
         work: data/reads/r2_kmer/asm.k21.ctl_index.tsv (line numbers of control k-mers in the assembly dump),
         data/reads/r2_kmer/<RUN>.asm_vs_read.2d.tsv (KAT-style 2-D histogram: assembly count x read count)
Usage  : nice -n 10 python -I -B workflow/12_reads/58_kmer_spectra_summary.py      (1 thread; ~1-2 min per library)
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
K = REPO / "data/reads/r2_kmer"
RES = REPO / "results/read_based"
RUNS = ["SRR524725", "SRR646564", "SRR650708"]
LABEL = {"SRR524725": "Mexico (TsM) GA IIx PE 2x74, all fastp-trimmed reads",
         "SRR646564": "Peru genotype 1 HiSeq 2000 PE 2x104, FULL run streamed raw from the .sra (untrimmed)",
         "SRR650708": "Peru genotype 1 HiSeq 2000 mate-pair, 30 M-pair fastp-trimmed subsample (mate-pair junction "
                      "chimeras; low coverage)"}
FULL_SPOTS = {"SRR646564": 128919879}
CTL = ("mito", "rdna", "phix")
ASM_LABEL = "assembly WBPS19 (11,237 sequences; NC_004022.1 not included)"
PUBLISHED = ("published (quoted from the referee, S1-07; not checked against the papers): 270 Mb cytofluorometry, "
             "251 Mb from genomic clones (Aguilar-Diaz et al. 2006, Parasitol Int 55:S127), C-value 0.28 pg "
             "(Animal Genome Size Database; 0.28 pg x 978 Mb/pg = 274 Mb); assembly 122.4 Mb (Tsai et al. 2013)")


def log(*a):
    print("[58s]", *a, file=sys.stderr, flush=True)


def load_histo(path):
    h = pd.read_csv(path, sep=" ", header=None, names=["multiplicity", "n_distinct"])
    full = np.zeros(int(h.multiplicity.max()) + 2)
    full[h.multiplicity.to_numpy()] = h.n_distinct.to_numpy()
    return h, full


def trough_peak(full):
    f = full.copy()
    f[:2] = 0.0
    sm = np.convolve(f, np.ones(3) / 3, mode="same")
    cerr = None
    for x in range(3, min(len(sm) - 1, 1000)):
        if sm[x] <= sm[x - 1] and sm[x] < sm[x + 1]:
            cerr = x
            break
    if cerr is None:
        return f, sm, None, None, []
    hi = min(1001, len(f))
    lam = int(cerr + np.argmax(f[cerr:hi]))
    locmax = [x for x in range(cerr + 1, min(len(sm) - 1, 1000)) if sm[x] > sm[x - 1] and sm[x] >= sm[x + 1]
              and sm[x] > 0.02 * sm[lam]]
    return f, sm, cerr, lam, locmax


def ctl_index():
    """line numbers (0-based) of the control k-mers in asm.k21.kmers.txt (cached)"""
    out = K / "asm.k21.ctl_index.tsv"
    if out.exists() and out.stat().st_mtime > (K / "asm.k21.kmers.txt").stat().st_mtime:
        return pd.read_csv(out, sep="\t")
    rows = []
    for s in CTL:
        r = subprocess.run(["grep", "-n", "-x", "-F", "-f", str(K / f"ctl_{s}.kmers.txt"), str(K / "asm.k21.kmers.txt")],
                           capture_output=True, text=True)
        if r.returncode not in (0, 1):
            raise SystemExit(r.stderr)
        for ln in r.stdout.splitlines():
            rows.append((s, int(ln.split(":", 1)[0]) - 1))
    d = pd.DataFrame(rows, columns=["ctl_set", "line0"])
    d.to_csv(str(out) + ".tmp", sep="\t", index=False)
    Path(str(out) + ".tmp").rename(out)
    return d


def read_counts(path):
    return pd.read_csv(path, header=None, dtype=np.uint32, engine="c").iloc[:, 0].to_numpy()


def ctl_mass(run, cerr):
    out = {}
    for s in CTL:
        p = K / f"{run}.ctl_{s}.readcount.txt"
        r = read_counts(p) if p.exists() and p.stat().st_size else np.array([], dtype=np.uint32)
        r = r.astype(np.int64)
        out[s] = (float(r[r >= cerr].sum()), int(len(r)), int((r >= cerr).sum()))
    return out


def genomescope(run, p):
    o = K / "genomescope" / f"{run}_p{p}"
    rec = dict(library=run, ploidy=p, output_dir=str(o.relative_to(REPO)))
    es = o / "exit_status.txt"
    rec["exit_status"] = es.read_text().split()[-1] if es.exists() else "not run"
    sf = next(iter(sorted(o.glob("*summary.txt"))), None)
    so = o / "stdout.txt"
    out_txt = so.read_text() if so.exists() else ""
    if sf is None:
        rec.update(converged=False, status="no summary.txt: GenomeScope2 did not produce a fit",
                   message=out_txt.strip()[-300:].replace("\n", " | "))
        return rec
    txt = sf.read_text()
    failed = bool(re.search(r"failed to converge", txt + out_txt, re.I))
    rec["converged"] = not failed
    rec["status"] = "failed to converge" if failed else "model fitted"
    keys = {"Homozygous": "homozygous", "Heterozygous": "heterozygosity", "Genome Haploid Length": "haploid_length_bp",
            "Genome Repeat Length": "repeat_length_bp", "Genome Unique Length": "unique_length_bp",
            "Model Fit": "model_fit_pct", "Read Error Rate": "error_rate_pct"}
    for line in txt.splitlines():
        for k, lab in keys.items():
            if line.startswith(k):
                vals = re.findall(r"(-?[0-9][0-9,]*\.?[0-9]*(?:e[-+]?[0-9]+)?|NA|Inf|-Inf)\s*(?:bp|%)?", line[len(k):].split(")")[-1])
                vals = [v.replace(",", "") for v in vals]
                if len(vals) >= 2:
                    rec[f"{lab}_min"], rec[f"{lab}_max"] = vals[0], vals[1]
    mt = next(iter(sorted(o.glob("*model.txt"))), None)
    if mt is not None:
        t = mt.read_text()
        m = re.search(r"^kmercov\s+(\S+)\s+(\S+)", t, re.M)
        if m:
            rec["kmercov"], rec["kmercov_se"] = m.group(1), m.group(2)
        m = re.search(r"^d\s+(\S+)\s+(\S+)", t, re.M)
        if m:
            rec["d_repetitiveness"] = m.group(1)
        m = re.search(r"Residual standard error: (\S+) on (\S+) degrees", t)
        if m:
            rec["residual_se"], rec["residual_df"] = m.group(1), m.group(2)
        rec["model_txt_converged_note"] = "; ".join(x.strip() for x in t.splitlines() if re.search(r"converge|Number of iter", x, re.I))[:200]
    if rec.get("haploid_length_bp_max"):
        try:
            rec["haploid_length_Mb_min"] = float(rec["haploid_length_bp_min"]) / 1e6
            rec["haploid_length_Mb_max"] = float(rec["haploid_length_bp_max"]) / 1e6
            rec["repeat_fraction_min"] = float(rec["repeat_length_bp_min"]) / float(rec["haploid_length_bp_min"])
            rec["repeat_fraction_max"] = float(rec["repeat_length_bp_max"]) / float(rec["haploid_length_bp_max"])
        except (KeyError, ValueError, ZeroDivisionError):
            pass
    # GenomeScope writes absolute input/output paths into summary.txt: keep them repository-relative (S3-23)
    rec["summary_txt"] = txt.strip().replace(str(REPO) + "/", "").replace("\n", " | ")[-900:]
    rec["plots"] = ";".join(sorted(x.name for x in o.glob("*.png")))
    return rec


def read_vs_asm(run, cerr, lam, acount, ctl):
    r = read_counts(K / f"{run}.asm_readcount.txt").astype(np.int64)
    if len(r) != len(acount):
        raise SystemExit(f"{run}: {len(r)} read counts for {len(acount)} assembly k-mers")
    cls = np.where(acount == 1, 0, np.where(acount == 2, 1, 2)).astype(np.int8)
    for s in CTL:
        cls[ctl.line0[ctl.ctl_set == s].to_numpy()] = 3
    # 2-D histogram (KAT-style): assembly count (1..4, 5 = >= 5) x read count (0..max)
    a5 = np.clip(acount, 1, 5).astype(np.int64)
    rmax = int(r.max())
    h2 = np.bincount(a5 * (rmax + 1) + r, minlength=6 * (rmax + 1)).reshape(6, rmax + 1)
    rows2 = [(a, x, int(h2[a, x])) for a in range(1, 6) for x in np.flatnonzero(h2[a])]
    pd.DataFrame(rows2, columns=["asm_count_capped5", "read_count", "n_distinct"]).to_csv(
        K / f"{run}.asm_vs_read.2d.tsv", sep="\t", index=False)
    edges = [(f"absent (r < error trough {cerr})", 0, cerr), (f"below 0.5x (r in [{cerr}, 0.5 lambda))", cerr, 0.5 * lam),
             ("~1x (0.5-1.5 lambda)", 0.5 * lam, 1.5 * lam), ("~2x (1.5-2.5 lambda)", 1.5 * lam, 2.5 * lam),
             ("~3x (2.5-3.5 lambda)", 2.5 * lam, 3.5 * lam), (">= 4x (>= 3.5 lambda)", 3.5 * lam, np.inf),
             ("all >= 1.5x (>= 1.5 lambda)", 1.5 * lam, np.inf)]
    labs = {0: "1 (nuclear; control k-mers excluded)", 1: "2", 2: ">= 3", 3: "control k-mers (mito / rDNA / PhiX)"}
    rows = []
    for c, lab in labs.items():
        rr = r[cls == c]
        n = len(rr)
        for nm, lo, hi in edges:
            k = int(((rr >= lo) & (rr < hi)).sum())
            rows.append(dict(library=run, assembly_copy_class=lab, read_multiplicity_class=nm,
                             lower_read_count=lo if np.isfinite(lo) else "", upper_read_count=hi if np.isfinite(hi) else "inf",
                             n_distinct_kmers=k, n_class=n, fraction_of_class=k / n if n else np.nan,
                             Mb_distinct=k / 1e6, error_trough=cerr, peak_lambda=lam))
    m = r >= cerr
    mass_asm = float(r[m].sum())
    mass_asm_nonctl = float(r[m & (cls != 3)].sum())
    n_ge_half = int((r >= 0.5 * lam).sum())
    u = r[cls == 0]
    return rows, dict(asm_kmer_mass_ge_trough=mass_asm, asm_kmer_mass_ge_trough_nonctl=mass_asm_nonctl,
                      n_asm_kmers_ge_half_lambda=n_ge_half,
                      asm_unique_frac_absent=float((u < cerr).mean()), asm_unique_frac_ge1_5x=float((u >= 1.5 * lam).mean()),
                      asm_unique_frac_1x=float(((u >= 0.5 * lam) & (u < 1.5 * lam)).mean()))


def main():
    base = pd.read_csv(RES / "sample_baselines.tsv", sep="\t").set_index("sample_id")
    coll = pd.read_csv(RES / "collapsed_summary.tsv", sep="\t").set_index("sample_id")
    host = pd.read_csv(RES / "host_fraction.tsv", sep="\t").set_index("run")
    ms = pd.read_csv(RES / "mapping_stats.tsv", sep="\t").set_index("run")
    q25 = pd.read_csv(RES / "r2_kmer_qc_tsol.tsv", sep="\t").set_index("run")
    acount = read_counts(K / "asm.k21.acount.txt").astype(np.int64)
    ctl = ctl_index()
    log(f"assembly: {len(acount)} distinct 21-mers; control k-mers in the assembly: "
        + ", ".join(f"{s} {int((ctl.ctl_set == s).sum())}" for s in CTL))
    hist_rows, S, GS, RA = [], [], [], []
    ha, fa = load_histo(K / "asm.k21.histo")
    for x in ha.itertuples():
        hist_rows.append((ASM_LABEL, int(x.multiplicity), int(x.n_distinct), True))
    for run in RUNS:
        if not (K / "stages" / f"histo_{run}.done").exists():
            log(run, "histogram not finished; skipped")
            continue
        h, full = load_histo(K / f"{run}.k21.histo")
        for x in h.itertuples():
            hist_rows.append((run, int(x.multiplicity), int(x.n_distinct), int(x.multiplicity) >= 2))
        f, sm, cerr, lam, locmax = trough_peak(full)
        st = {ln.split(":")[0].strip(): int(ln.split(":")[1]) for ln in open(K / f"{run}.k21.stats") if ":" in ln}
        stream = pd.read_csv(K / f"{run}.k21.stream.tsv", sep="\t")
        rss = pd.read_csv(K / f"{run}.k21.rss.tsv", sep="\t")
        reads = int(stream.lines.iloc[0]) // 4
        if run in FULL_SPOTS:
            fj = json.load(open(REPO / f"data/reads/fastp/{run}.fastp.json"))
            L = float(fj["summary"]["before_filtering"]["read1_mean_length"])
            bases = reads * L
            sub_bases = float(ms.loc[run, "bases_after_fastp"])
            scale = bases / sub_bases
        else:
            s57 = pd.read_csv(K / "tsol25" / f"{run}.stream_stats.tsv", sep="\t").iloc[0]
            bases = float(s57.bases)
            L = bases / reads
            scale = 1.0
        rec = dict(library=run, description=LABEL[run], k=21, reads_streamed=reads,
                   spots_streamed_fastq_dump=stream.fastq_dump_spots_read.iloc[0], bases_streamed=bases, mean_read_length=L,
                   jellyfish_distinct_ge2_or_bloom_fp=st.get("Distinct"), jellyfish_total=st.get("Total"),
                   peak_rss_GB_bloom=float(rss.peak_rss_kB[rss.step == "bc"].iloc[0]) / 1e6,
                   peak_rss_GB_count=float(rss.peak_rss_kB[rss.step == "count"].iloc[0]) / 1e6,
                   error_trough=cerr, peak_lambda=lam)
        if cerr is None:
            rec["note"] = "no error trough found (smoothed histogram monotone up to multiplicity 1000): no model-free estimate"
            S.append(rec)
            continue
        c = np.arange(len(f))
        M = float((c[cerr:] * f[cerr:]).sum())
        cm = ctl_mass(run, cerr)
        Mctl = sum(v[0] for v in cm.values())
        Mx = M - Mctl
        hi = int(100 * lam)
        Mx100 = float((c[cerr:hi + 1] * f[cerr:hi + 1]).sum()) - Mctl
        lo_h, hi_h = int(np.floor(0.35 * lam)), int(np.ceil(0.65 * lam))
        half = [x for x in locmax if lo_h <= x <= hi_h]
        dbl = [x for x in locmax if abs(x - 2 * lam) <= 0.15 * lam and sm[x] > sm[lam]]
        dup_base = float(base.loc[run, "baseline_all_withdup"])
        exp_depth = dup_base * scale * (L - 20) / L
        # 25-mer BUSCO baseline (57; trimmed reads, for SRR646564 the 30 M-pair subsample) -> base coverage -> 21-mer
        # coverage of the reads streamed here
        b25 = float(q25.loc[run, "baseline_kmer_count"])
        Lsub = float(q25.loc[run, "bases_streamed"]) / float(q25.loc[run, "reads_streamed"])
        exp_25 = b25 * Lsub / (Lsub - 24) * (bases / float(q25.loc[run, "bases_streamed"])) * (L - 20) / L
        frac_pig = float(host.loc[run, "frac_all_pig"]) if run in host.index else np.nan
        tot_mass = bases - 20 * reads
        # single-copy coverage defined three ways (the genome size scales with 1 / lambda): mode (lambda); mean
        # multiplicity of the k-mers within [0.5, 1.5) lambda; the 25-mer BUSCO single-copy baseline converted to 21-mers
        lo1, hi1 = int(np.ceil(0.5 * lam)), int(np.ceil(1.5 * lam))
        lam_mean = float((c[lo1:hi1] * f[lo1:hi1]).sum() / f[lo1:hi1].sum())
        for tag, lv in (("mode", lam), ("mean1x", lam_mean), ("busco25", exp_25)):
            rec[f"genome_size_excl_ctl_Mb_lambda_{tag}"] = Mx / lv / 1e6
            rec[f"genome_size_excl_ctl_le100x_Mb_lambda_{tag}"] = Mx100 / lv / 1e6
        rec.update(lambda_mean_1x_peak=lam_mean,
                   expected_lambda_from_depth_baseline_withdup=exp_depth, expected_lambda_from_25mer_baseline=exp_25,
                   lambda_over_expected_depth=lam / exp_depth, local_maxima_above_trough=",".join(map(str, locmax[:12])),
                   peak_is_half_of_higher_peak=bool(dbl),
                   half_coverage_peak_present=bool(half), half_peak_position=",".join(map(str, half)),
                   h_half_over_h_peak=float(sm[int(round(lam / 2))] / sm[lam]),
                   kmer_mass_ge_trough=M, frac_total_kmer_mass_below_trough=1 - M / tot_mass,
                   genome_size_all_Mb=M / lam / 1e6,
                   **{f"{s}_distinct_kmers": cm[s][1] for s in CTL},
                   **{f"{s}_mass_Mb_equiv": cm[s][0] / lam / 1e6 for s in CTL},
                   genome_size_excl_mito_rdna_phix_Mb=Mx / lam / 1e6,
                   genome_size_excl_ctl_le100x_Mb=Mx100 / lam / 1e6,
                   frac_all_pig_reads=frac_pig, pig_coverage_x=frac_pig * bases / 2.5e9,
                   pig_upper_bound_Mb_equiv=frac_pig * tot_mass / lam / 1e6)
        for lab, a, b in (("1x", None, 1.5), ("2x", 1.5, 2.5), ("3x", 2.5, 3.5), ("ge4x", 3.5, None), ("ge10x", 9.5, None)):
            lo = cerr if a is None else int(np.ceil(a * lam))
            hi_ = len(f) if b is None else int(np.ceil(b * lam))
            mass = float((c[lo:hi_] * f[lo:hi_]).sum())
            rec[f"mass_frac_{lab}"] = mass / M
            rec[f"Mb_equiv_{lab}"] = mass / lam / 1e6
        rec["mass_frac_note"] = ("fractions of the mass >= the error trough INCLUDING the control k-mers (mito / rDNA / "
                                 "PhiX sit in >= 4x); Mb_equiv_* = mass / lambda")
        if (K / "stages" / f"query_{run}.done").exists():
            rows, ra = read_vs_asm(run, cerr, lam, acount, ctl)
            RA += rows
            hhalf = int(np.ceil(0.5 * lam))
            n_read_ge_half = float(f[hhalf:].sum())
            rec.update(asm_unique_kmers_frac_absent=ra["asm_unique_frac_absent"],
                       asm_unique_kmers_frac_1x=ra["asm_unique_frac_1x"],
                       asm_unique_kmers_frac_ge1_5x=ra["asm_unique_frac_ge1_5x"],
                       mass_absent_from_assembly_Mb_equiv=(M - ra["asm_kmer_mass_ge_trough"] - cm["phix"][0]) / lam / 1e6,
                       mass_absent_from_assembly_frac=(M - ra["asm_kmer_mass_ge_trough"] - cm["phix"][0]) / M,
                       distinct_read_kmers_ge_half_lambda=n_read_ge_half,
                       distinct_absent_from_assembly_ge_half_lambda_Mb=(n_read_ge_half - ra["n_asm_kmers_ge_half_lambda"]) / 1e6)
        x = coll.loc[run] if run in coll.index else None
        if x is not None:
            rec["depth_implied_nuclear_Mb_gc"] = float(x["read_implied_nuclear_Mb_gc"])
            rec["depth_frac_assembly_ge1_5"] = float(x["frac_assembly_ge1.5"])
        rec["published_and_assembly"] = PUBLISHED
        for p in (1, 2):
            g = genomescope(run, p)
            GS.append(g)
            rec[f"genomescope_p{p}"] = (f"{g.get('status')}; model fit {g.get('model_fit_pct_min', 'NA')}-"
                                        f"{g.get('model_fit_pct_max', 'NA')} %; haploid length "
                                        f"{g.get('haploid_length_Mb_min', float('nan')):.1f}-{g.get('haploid_length_Mb_max', float('nan')):.1f} Mb; "
                                        f"kmercov {g.get('kmercov', 'NA')}")
        S.append(rec)
        log(run, f"trough {cerr}, peak {lam} (expected {exp_depth:.1f} depth / {exp_25:.1f} 25-mer), "
                 f"G {M / lam / 1e6:.1f} Mb, excl ctl {Mx / lam / 1e6:.1f} Mb")
    H = pd.DataFrame(hist_rows, columns=["library", "multiplicity", "n_distinct", "bin_complete"])
    H.to_csv(RES / "r2_kmer_spectrum_histo.tsv", sep="\t", index=False)
    if S:
        pd.DataFrame(S).to_csv(RES / "r2_kmer_spectrum_summary.tsv", sep="\t", index=False, float_format="%.5g")
    if GS:
        pd.DataFrame(GS).to_csv(RES / "r2_genomescope_fits.tsv", sep="\t", index=False, float_format="%.5g")
    if RA:
        pd.DataFrame(RA).to_csv(RES / "r2_read_vs_assembly_spectrum.tsv", sep="\t", index=False, float_format="%.5g")
    log("written")


if __name__ == "__main__":
    main()
