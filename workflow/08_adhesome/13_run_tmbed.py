#!/usr/bin/env python
"""TMbed 1.0.2 (ProtT5-XL-U50 half-precision encoder) signal-peptide + TM-segment prediction for the
permissive adhesome proteins of each gene set (list from data/interpro/adhesome_work/<tag>.gene_families.tsv),
plus any extra ids given with --all (whole proteome).

GPU policy (shared machine): before every batch the script reads nvidia-smi; it only launches when GPU
utilisation < GPU_MAX (default 70 %) and > 6 GB VRAM is free, otherwise it waits (polling 60 s).
Long proteins: sequences > 1500 aa are cut into 1200-aa windows with 1000-aa step; each residue takes the
label from the window in which it is farthest from a window edge; a signal peptide is only accepted from
the first window. Results are cached per protein (data/topology/tmbed/<tag>.tmbed.tsv) so the script is
resumable and only predicts missing proteins.
Run in env adhesome-tmbed:  python 13_run_tmbed.py [--tags tsol_wbps ...] [--all]
"""
import argparse, os, subprocess, sys, time
from pathlib import Path

R = Path(__file__).resolve().parents[2]
OUT = R / "data/topology/tmbed"; OUT.mkdir(parents=True, exist_ok=True)
W = R / "data/interpro/adhesome_work"
MAXL, WIN, STEP = 1500, 1200, 1000
GPU_MAX = int(os.environ.get("GPU_MAX", 70))

def read_fa(p):
    name, seq = None, []
    for line in open(p):
        if line.startswith(">"):
            if name: yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else: seq.append(line.strip())
    if name: yield name, "".join(seq)

def gpu_ok():
    try:
        o = subprocess.run(["nvidia-smi", "--query-gpu=utilization.gpu,memory.used,memory.total",
                            "--format=csv,noheader,nounits"], capture_output=True, text=True).stdout
        u, m, t = [float(x) for x in o.strip().split(",")]
        return u < GPU_MAX and (t - m) > 6000, u
    except Exception:
        return False, -1

def windows(L):
    if L <= MAXL: return [(0, L)]
    w, s = [], 0
    while True:
        e = min(s + WIN, L); w.append((s, e))
        if e == L: break
        s += STEP
    return w

ap = argparse.ArgumentParser()
ap.add_argument("--tags", nargs="*", default="tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split())
ap.add_argument("--all", action="store_true", help="whole proteome instead of adhesome subset")
ap.add_argument("--batch", type=int, default=400, help="proteins per tmbed call")
a = ap.parse_args()

# identical sequences already predicted in any species are re-used (no re-prediction)
seqlab = {}
for c in OUT.glob("*.tmbed.tsv"):
    t = c.name.split(".")[0]
    sq = {n: s for n, s in read_fa(R / f"data/proteomes/{t}.longest_isoform.faa")}
    for line in open(c):
        f = line.rstrip("\n").split("\t")
        if f[0] != "seq_id" and f[0] in sq: seqlab[sq[f[0]]] = f[2]

for tag in a.tags:
    cache = OUT / f"{tag}.tmbed.tsv"
    done = set()
    if cache.exists():
        done = {l.split("\t")[0] for l in open(cache) if not l.startswith("seq_id")}
    else:
        cache.write_text("seq_id\tlength\tlabels\n")
    want = None
    if not a.all:
        gf = W / f"{tag}.gene_families.tsv"
        want = {l.split("\t")[1] for l in open(gf) if not l.startswith("species_tag")}
    seqs = [(n, s) for n, s in read_fa(R / f"data/proteomes/{tag}.longest_isoform.faa")
            if (want is None or n.split("|")[1] in want) and n not in done]
    reuse = [(n, s) for n, s in seqs if s in seqlab]
    with open(cache, "a") as fh:
        for n, s in reuse: fh.write(f"{n}\t{len(s)}\t{seqlab[s]}\n")
    seqs = [(n, s) for n, s in seqs if s not in seqlab]
    print(f"{tag}: {len(seqs)} proteins to predict ({len(done)} cached, {len(reuse)} identical re-used)", file=sys.stderr, flush=True)
    for i in range(0, len(seqs), a.batch):
        chunk = seqs[i:i + a.batch]
        while True:
            ok, u = gpu_ok()
            if ok: break
            print(f"  GPU busy ({u}%), waiting", file=sys.stderr, flush=True); time.sleep(60)
        fa = OUT / f"{tag}.batch.faa"; pred = OUT / f"{tag}.batch.pred"
        with open(fa, "w") as fh:
            for n, s in chunk:
                for k, (st, en) in enumerate(windows(len(s))):
                    fh.write(f">{n}@@{k}@@{st}\n{s[st:en]}\n")
        t0 = time.time()
        subprocess.run(["tmbed", "predict", "-f", str(fa), "-p", str(pred), "--out-format", "0",
                        "--use-gpu", "--no-cpu-fallback", "--batch-size", "4000",
                        "-m", str(R / "data/topology/prott5")], check=True,
                       stdout=subprocess.DEVNULL, stderr=open(OUT / f"{tag}.tmbed.log", "a"))
        lab = {}
        lines = open(pred).read().split("\n")
        for j in range(0, len(lines) - 2, 3):
            if lines[j].startswith(">"):
                lab[lines[j][1:].split()[0]] = lines[j + 2].strip()
        with open(cache, "a") as fh:
            for n, s in chunk:
                L = len(s); ws = windows(L); out = ["."] * L
                for k, (st, en) in enumerate(ws):
                    l = lab[f"{n}@@{k}@@{st}"]
                    lo = st if k == 0 else st + (WIN - STEP) // 2
                    hi = en if k == len(ws) - 1 else en - (WIN - STEP) // 2
                    for p in range(lo, hi):
                        c = l[p - st]
                        if c == "S" and k > 0: c = "."
                        out[p] = c
                fh.write(f"{n}\t{L}\t{''.join(out)}\n"); seqlab[s] = "".join(out)
        print(f"  {tag} batch {i//a.batch}: {len(chunk)} proteins {time.time()-t0:.0f}s", file=sys.stderr, flush=True)
    for f in (OUT / f"{tag}.batch.faa", OUT / f"{tag}.batch.pred"):
        f.unlink(missing_ok=True)
