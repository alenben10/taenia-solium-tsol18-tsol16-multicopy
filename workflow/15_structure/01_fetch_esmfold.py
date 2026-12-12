"""Download ESMFold v1 weights from the Hugging Face Hub WITHOUT any token; record repo id, revision, sha256.

Tries facebook/esmfold_v1 first, then biohub/esmfold_v1. Output: data/structure/esmfold_weights.tsv
"""
import hashlib, os, sys, time
from pathlib import Path
for k in ("HF_TOKEN", "HUGGING_FACE_HUB_TOKEN"):
    os.environ.pop(k, None)
os.environ["HF_HUB_DISABLE_IMPLICIT_TOKEN"] = "1"; os.environ["HF_HUB_DISABLE_TELEMETRY"] = "1"
R = Path(__file__).resolve().parents[2]
os.environ.setdefault("HF_HOME", str(R / "data/structure/hf_cache"))
from huggingface_hub import HfApi, snapshot_download  # noqa: E402

out = R / "data/structure/esmfold_weights.tsv"
api = HfApi(token=False)
for repo in ("facebook/esmfold_v1", "biohub/esmfold_v1"):
    try:
        info = api.model_info(repo, token=False, files_metadata=True)
    except Exception as e:  # noqa: BLE001
        print(f"{repo}: not resolvable ({type(e).__name__}: {e})", file=sys.stderr); continue
    rev = info.sha
    files = [(s.rfilename, s.size) for s in info.siblings]
    print(repo, rev, files, file=sys.stderr)
    t0 = time.time()
    path = snapshot_download(repo, revision=rev, token=False,
                             allow_patterns=["*.json", "*.txt", "*.safetensors", "*.bin", "*.model"])
    # prefer safetensors over bin if both exist
    wfiles = sorted(Path(path).glob("*.safetensors")) or sorted(Path(path).glob("*.bin"))
    rows = []
    for wf in wfiles:
        h = hashlib.sha256()
        with open(wf, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 24), b""):
                h.update(chunk)
        rows.append((repo, rev, wf.name, wf.stat().st_size, h.hexdigest(), str(path)))
    with open(out, "w") as fo:
        fo.write("repo_id\trevision\tweight_file\tbytes\tsha256\tlocal_snapshot\n")
        for r in rows:
            fo.write("\t".join(map(str, r)) + "\n")
    print(f"downloaded {repo}@{rev} in {time.time()-t0:.0f} s -> {out}", file=sys.stderr)
    sys.exit(0)
sys.exit("no ESMFold repository resolvable")
