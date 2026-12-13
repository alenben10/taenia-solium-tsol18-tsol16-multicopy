#!/usr/bin/env python
"""Step 00 of module 11: static inputs of the output tree (review points S3-01 / S3-02).

    python workflow/11_integration/00_static_inputs.py                       # verify + materialise (every run)
    python workflow/11_integration/00_static_inputs.py --seed-cache diamond  # override mode: + seed declared caches
    python workflow/11_integration/00_static_inputs.py --write-cache-sums    # maintenance: re-declare cache checksums

1. Verifies every file of the frozen, tracked round-0 baseline (config/frozen/round0_baseline/, SHA256SUMS) and fails
   on any mismatch.
2. Materialises the frozen files that belong to the output tree (MATERIALISE: results/integrated/superseded_round0/*,
   results/integrated/work/adhesion_families.tsv.before_integrin_merge): copied if absent; if present they must be
   byte-identical (nothing is rewritten, so a normal run leaves them untouched), otherwise the step fails.
3. Only with --seed-cache CLASS (only in override mode, ADHESOME_INTEGRATED_OUT): copies the declared tool caches of
   class CLASS from the cache source (ADHESOME_INTEGRATED_CACHE, default results/integrated/work/ of the repository)
   into the override tree, after checking each file's sha256 against cache_inputs.sha256 (tracked, in this directory);
   a mismatch or a missing file stops the run. Classes: `diamond` = the two DIAMOND whole-proteome tables of step 01
   (work/crosswalk/{gb2wb,wb2gb}.tsv; step 01 never re-validates them, hence the declared checksum); `mapping` = the
   minimap2 alignments of step 01 (work/crosswalk/gb_cds_vs_wbps.sam) and of join_loci.py (work/assembly_map/*.sam +
   *.query_sha256; join_loci.py itself re-maps if the query rows changed). The seeded files and their sha256 are
   listed in work/cache_seed.log (not in the manifest: tool caches and *.log are excluded).
"""
import argparse
import hashlib
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import outroot  # noqa: E402
from intlib import FROZEN, OUT, REPO, WORK, frozen, frozen_sums  # noqa: E402

HERE = Path(__file__).resolve().parent
# frozen file (relative to config/frozen/round0_baseline/) -> location in the output tree (relative to results/integrated/)
MATERIALISE = {
    "superseded_round0/README.md": "superseded_round0/README.md",
    "superseded_round0/candidate_tier_counts.tsv": "superseded_round0/candidate_tier_counts.tsv",
    "superseded_round0/candidate_tier_sensitivity.tsv": "superseded_round0/candidate_tier_sensitivity.tsv",
    "superseded_round0/candidate_tiers.tsv": "superseded_round0/candidate_tiers.tsv",
    "superseded_round0/tsol_adhesome_master.round0.tsv": "superseded_round0/tsol_adhesome_master.round0.tsv",
    "adhesion_families.tsv.before_integrin_merge": "work/adhesion_families.tsv.before_integrin_merge",
}
CACHE_SUMS = HERE / "cache_inputs.sha256"
CACHE_CLASSES = {   # class -> paths relative to results/integrated/work/
    "diamond": ["crosswalk/gb2wb.tsv", "crosswalk/wb2gb.tsv"],
    "mapping": ["crosswalk/gb_cds_vs_wbps.sam"] + [f"assembly_map/{ds}.{ext}" for ds in ("tsol_hua", "tsol_mex", "tsol_pun")
                                                  for ext in ("sam", "sam.query_sha256")],
}
ENV_CACHE = "ADHESOME_INTEGRATED_CACHE"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def materialise(out=OUT, root=None):
    """verify every frozen file, then copy the output-tree ones into `out` (no rewrite of identical files)."""
    for name in sorted(frozen_sums(root)):
        frozen(name, root)
    done = []
    for src_name, dst_rel in MATERIALISE.items():
        src, dst = frozen(src_name, root), Path(out) / dst_rel
        if dst.exists():
            if sha256(dst) != sha256(src):
                raise SystemExit(f"{dst} differs from its frozen source {src}: the output tree holds a modified copy "
                                 "of a frozen input (restore it, or remove it and re-run this step)")
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        tmp = dst.with_name(dst.name + ".tmp")
        shutil.copyfile(src, tmp)
        tmp.replace(dst)
        done.append(dst_rel)
    return done


def read_cache_sums(path=CACHE_SUMS):
    sums = {}
    for ln in Path(path).read_text().splitlines():
        if ln.strip() and not ln.startswith("#"):
            h, name = ln.split(None, 1)
            sums[name.strip()] = h.lower()
    return sums


def cache_source():
    v = os.environ.get(ENV_CACHE, "").strip()
    return Path(v).expanduser().resolve() if v else REPO / "results" / "integrated" / "work"


def seed(classes, src=None, dst=WORK, sums_path=CACHE_SUMS):
    src = Path(src) if src else cache_source()
    sums = read_cache_sums(sums_path)
    log = []
    for c in classes:
        for rel in CACHE_CLASSES[c]:
            key = f"results/integrated/work/{rel}"
            s, d = src / rel, Path(dst) / rel
            if key not in sums:
                raise SystemExit(f"{key}: not declared in {sums_path}")
            if not s.is_file():
                raise SystemExit(f"declared cache input missing: {s} (set {ENV_CACHE} or run without --seed-cache {c})")
            h = sha256(s)
            if h != sums[key]:
                raise SystemExit(f"cache input {s} has sha256 {h}, {sums_path.name} declares {sums[key]}: the cache "
                                 "changed; check it, then re-declare with --write-cache-sums")
            d.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(s, d)
            log.append(f"{c}\t{key}\t{h}")
    if log:
        Path(dst).mkdir(parents=True, exist_ok=True)
        (Path(dst) / "cache_seed.log").write_text("class\tlogical_path\tsha256\n" + "\n".join(log) + "\n")
    return log


def write_cache_sums(src=None, path=CACHE_SUMS):
    src = Path(src) if src else cache_source()
    lines = ["# sha256 of the tool caches a clean (override-mode) run may seed instead of recomputing them",
             "# (00_static_inputs.py --seed-cache diamond|mapping); re-declare with --write-cache-sums"]
    for c, rels in CACHE_CLASSES.items():
        for rel in rels:
            lines.append(f"{sha256(src / rel)}  results/integrated/work/{rel}")
    Path(path).write_text("\n".join(lines) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seed-cache", action="append", default=[], choices=sorted(CACHE_CLASSES),
                    help="override mode only: seed the declared cache class from the cache source")
    ap.add_argument("--write-cache-sums", action="store_true", help="maintenance: re-declare cache_inputs.sha256")
    a = ap.parse_args(argv)
    if a.write_cache_sums:
        write_cache_sums()
        print(f"wrote {CACHE_SUMS}", file=sys.stderr)
        return 0
    done = materialise()
    print(f"00_static_inputs: frozen inputs verified ({FROZEN.relative_to(REPO)}/SHA256SUMS); "
          f"materialised {len(done)} file(s){': ' + ', '.join(done) if done else ''}", file=sys.stderr)
    if a.seed_cache:
        if not outroot.active():
            raise SystemExit("--seed-cache is only for an override run (ADHESOME_INTEGRATED_OUT / run_all.sh --outdir); "
                             "a normal run uses the caches in place")
        for ln in seed(a.seed_cache):
            print("  seeded " + ln.replace("\t", "  "), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
