"""ESMFold v1 (transformers EsmForProteinFolding) predictions for results/structure/structure_set.tsv.

Modes
  --device cuda   ONE GPU burst (refuses to run if a GPU burst log already exists: no GPU resume).
                  Checks nvidia-smi free memory >= 14 GB first (-> data/structure/gpu_before.txt), caps this process
                  at 12 GB (set_per_process_memory_fraction(12/32.6)), ESM-2 trunk in fp16, batch size 1,
                  times the first 5 (shortest) sequences, stops submitting new sequences after 18 min wall clock,
                  writes nvidia-smi after (gpu_after.txt) and results/structure/gpu_burst.tsv.
  --device cpu    fallback for whatever is missing (<= 4 threads, --cpu-budget-h hours, priority order).
  --warmup-cpu    load test on CPU: 1 sequence -> data/structure/warmup/ (not used in any comparison).
Existing models are skipped unless --force. Recycles: library default (num_recycles=None -> config.max_recycles=4).
pLDDT: transformers returns 0-1; converted to 0-100 in the PDB B-factor column and in the sidecar JSON.
Outputs: data/structure/models/<model_id>.pdb + <model_id>.json (per-residue pLDDT, pTM, seconds, device, time).
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import subprocess
import sys
import time
from pathlib import Path

for k in ("HF_TOKEN", "HUGGING_FACE_HUB_TOKEN"):
    os.environ.pop(k, None)
os.environ["HF_HUB_DISABLE_IMPLICIT_TOKEN"] = "1"; os.environ["HF_HUB_DISABLE_TELEMETRY"] = "1"
os.environ["HF_HUB_OFFLINE"] = "1"   # weights are already local (01_fetch_esmfold.py); no network here

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DAT, MODELS, RES  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--device", choices=["cuda", "cpu"], default="cuda")
ap.add_argument("--threads", type=int, default=1)
ap.add_argument("--force", action="store_true")
ap.add_argument("--warmup-cpu", action="store_true")
ap.add_argument("--gpu-submit-minutes", type=float, default=18.0)
ap.add_argument("--cpu-budget-h", type=float, default=3.0)
ap.add_argument("--limit", type=int, default=0, help="only the first N rows (testing)")
args = ap.parse_args()

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402
from transformers import EsmForProteinFolding  # noqa: E402

threads = 1 if args.device == "cuda" else min(4, max(1, args.threads))
torch.set_num_threads(threads)
MODELS.mkdir(parents=True, exist_ok=True)
LOGD = DAT / "logs"; LOGD.mkdir(parents=True, exist_ok=True)
BURST = RES / "gpu_burst.tsv"
W = pd.read_csv(DAT / "esmfold_weights.tsv", sep="\t").iloc[0]
SNAP = W.local_snapshot
S = pd.read_csv(RES / "structure_set.tsv", sep="\t").sort_values(["priority", "seg_len", "model_id"])
if args.limit:
    S = S.iloc[:args.limit]
logf = open(LOGD / f"04_predict_{'warmup' if args.warmup_cpu else args.device}.log", "a")


def say(*a):
    msg = f"[{dt.datetime.now().isoformat(timespec='seconds')}] " + " ".join(str(x) for x in a)
    print(msg, flush=True); logf.write(msg + "\n"); logf.flush()


def nvsmi(path):
    out = subprocess.run(["nvidia-smi"], capture_output=True, text=True).stdout
    q = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total,memory.used,memory.free,utilization.gpu",
                        "--format=csv,noheader,nounits"], capture_output=True, text=True).stdout.strip()
    Path(path).write_text(f"# {dt.datetime.now().isoformat(timespec='seconds')}\n{out}\n# query: {q}\n")
    name, tot, used, free, util = [x.strip() for x in q.splitlines()[0].split(",")]
    return name, float(tot), float(used), float(free), util


def load_model():
    t0 = time.time()
    m = EsmForProteinFolding.from_pretrained(SNAP, low_cpu_mem_usage=True, local_files_only=True)
    m.esm = m.esm.half()   # ESM-2 3B language-model trunk in fp16 (as instructed); folding trunk stays fp32
    m.eval()
    say(f"model loaded on CPU in {time.time()-t0:.0f} s from {W.repo_id}@{W.revision}")
    return m


def predict(model, seq, device):
    t0 = time.time()
    with torch.inference_mode():
        out = model.infer([seq])   # num_recycles=None -> config.max_recycles (4)
    if device == "cuda":
        torch.cuda.synchronize()
    sec = time.time() - t0
    out = {k: v for k, v in out.items() if isinstance(v, torch.Tensor)}
    plddt01 = out["plddt"][0, :, 1].float().cpu().numpy()          # CA atom pLDDT, 0-1 in this library
    if plddt01.max() > 1.0 + 1e-6:
        raise RuntimeError("pLDDT already > 1: scale assumption broken")
    out["plddt"] = out["plddt"].float() * 100.0                     # -> 0-100 B-factors
    pdb = EsmForProteinFolding.output_to_pdb(out)[0]
    return pdb, plddt01 * 100.0, float(out["ptm"].float().item()), sec


def write_model(row, pdb, plddt, ptm, sec, device, outdir=MODELS):
    (outdir / f"{row.model_id}.pdb").write_text(pdb)
    meta = dict(model_id=row.model_id, seg_len=int(row.seg_len), sequence=row.sequence, plddt=[round(float(x), 2) for x in plddt],
                ptm=ptm, seconds=round(sec, 3), device=device, created=dt.datetime.now().isoformat(timespec="seconds"),
                repo_id=W.repo_id, revision=W.revision, num_recycles="default(config.max_recycles=4)",
                esm_dtype="float16", trunk_dtype="float32")
    (outdir / f"{row.model_id}.json").write_text(json.dumps(meta))


todo = [r for r in S.itertuples() if args.force or not (MODELS / f"{r.model_id}.pdb").exists()]
say(f"mode={'warmup-cpu' if args.warmup_cpu else args.device} threads={threads} set={len(S)} todo={len(todo)}")

# ------------------------------------------------------------------ CPU warm-up load test
if args.warmup_cpu:
    wd = DAT / "warmup"; wd.mkdir(exist_ok=True)
    model = load_model()
    r = S.sort_values("seg_len").iloc[0]
    pdb, pl, ptm, sec = predict(model, r.sequence, "cpu")
    write_model(r, pdb, pl, ptm, sec, "cpu", outdir=wd)
    say(f"warm-up {r.model_id} L={r.seg_len}: {sec:.1f} s, mean pLDDT {pl.mean():.1f}, pTM {ptm:.3f}")
    sys.exit(0)

if not todo:
    say("nothing to do"); sys.exit(0)

# ------------------------------------------------------------------ GPU burst (once)
if args.device == "cuda":
    if BURST.exists():
        sys.exit(f"{BURST} exists: the single GPU burst has already been used; GPU resume is not allowed. "
                 "Use --device cpu for the remainder.")
    name, tot, used, free, util = nvsmi(DAT / "gpu_before.txt")
    say(f"GPU before: {name} total {tot:.0f} MiB used {used:.0f} free {free:.0f} util {util}%")
    if free < 14 * 1024:
        sys.exit(f"free GPU memory {free:.0f} MiB < 14 GB: no burst; use --device cpu")
    model = load_model()          # CPU load happens before the GPU is touched
    burst_rows = []
    t_start = time.time(); iso_start = dt.datetime.now().isoformat(timespec="seconds")
    status = "completed"
    try:
        torch.cuda.set_per_process_memory_fraction(12 / 32.6, 0)
        torch.cuda.reset_peak_memory_stats(0)
        model = model.cuda()
        say(f"model on GPU after {time.time()-t_start:.1f} s; allocated {torch.cuda.memory_allocated(0)/2**30:.2f} GiB")
        # timing phase: the 5 shortest sequences of the to-do list (real predictions, kept)
        timing = sorted(todo, key=lambda r: r.seg_len)[:5]
        rest = [r for r in todo if r.model_id not in {t.model_id for t in timing}]
        tsecs = []
        for r in timing:
            pdb, pl, ptm, sec = predict(model, r.sequence, "cuda")
            write_model(r, pdb, pl, ptm, sec, "cuda"); tsecs.append(sec)
            burst_rows.append((r.model_id, r.seg_len, sec, "timing"))
        peak = torch.cuda.max_memory_allocated(0) / 2**30
        say(f"timing: {len(timing)} seqs (L={[t.seg_len for t in timing]}) mean {np.mean(tsecs):.2f} s/seq "
            f"(first incl. warm-up {tsecs[0]:.2f} s); peak allocated {peak:.2f} GiB; "
            f"projected remaining {np.mean(tsecs[1:]) * len(rest) / 60:.1f} min for {len(rest)} seqs")
        for r in rest:
            if time.time() - t_start > args.gpu_submit_minutes * 60:
                status = f"stopped at {args.gpu_submit_minutes} min submit limit"; say(status); break
            try:
                pdb, pl, ptm, sec = predict(model, r.sequence, "cuda")
            except torch.cuda.OutOfMemoryError:
                torch.cuda.empty_cache(); say(f"OOM {r.model_id} L={r.seg_len}: skipped (left for CPU)"); continue
            write_model(r, pdb, pl, ptm, sec, "cuda")
            burst_rows.append((r.model_id, r.seg_len, sec, "main"))
    except Exception as e:  # noqa: BLE001
        status = f"aborted: {type(e).__name__}: {e}"; say(status)
    t_end = time.time(); iso_end = dt.datetime.now().isoformat(timespec="seconds")
    peak = torch.cuda.max_memory_allocated(0) / 2**30 if torch.cuda.is_initialized() else float("nan")
    peak_res = torch.cuda.max_memory_reserved(0) / 2**30 if torch.cuda.is_initialized() else float("nan")
    del model
    torch.cuda.empty_cache()
    name, tot, used, free, util = nvsmi(DAT / "gpu_after.txt")
    rows = pd.DataFrame(burst_rows, columns=["model_id", "seg_len", "seconds", "phase"])
    summary = dict(start=iso_start, end=iso_end, wall_seconds=round(t_end - t_start, 1), n_predicted=len(rows),
                   n_todo=len(todo), gpu_seconds_in_inference=round(rows.seconds.sum(), 1),
                   peak_allocated_GiB=round(peak, 3), peak_reserved_GiB=round(peak_res, 3),
                   memory_fraction_cap=round(12 / 32.6, 4), status=status, gpu=name)
    with open(BURST, "w") as fo:
        for k, v in summary.items():
            fo.write(f"# {k}\t{v}\n")
        rows.to_csv(fo, sep="\t", index=False)
    say("burst summary " + json.dumps(summary))
    sys.exit(0)

# ------------------------------------------------------------------ CPU fallback
model = load_model()
t0 = time.time()
for r in todo:
    if time.time() - t0 > args.cpu_budget_h * 3600:
        say(f"CPU budget {args.cpu_budget_h} h reached; {r.model_id} and later not predicted"); break
    pdb, pl, ptm, sec = predict(model, r.sequence, "cpu")
    write_model(r, pdb, pl, ptm, sec, "cpu")
    say(f"cpu {r.model_id} L={r.seg_len} {sec:.1f} s pLDDT {pl.mean():.1f}")
