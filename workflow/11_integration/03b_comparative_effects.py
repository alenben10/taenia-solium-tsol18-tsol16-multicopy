#!/usr/bin/env python
"""Cross-species replacements for the withdrawn statistics, computed on the canonical per-gene table by CALLING the
scope/stats team's code (workflow/08_adhesome/51_comparative_effects.py; nothing is re-implemented here).

    python workflow/08_adhesome/51_comparative_effects.py --genes-table results/integrated/work/all_species_adhesome_canonical.tsv \
        --membership current \
        --main-prefix integrated_canonical.

51 writes into results/adhesome/ (its output directory is fixed); the prefixed files are MOVED to
results/integrated/work/m08_51_canonical/ so that module 08's own reported files are not touched by this step, and
comparative_effects.tsv is copied to results/integrated/comparative_effects_canonical.tsv.

Also written: results/integrated/work/m08_51_canonical/compare_with_module08_primary.tsv -- for every row of
comparative_effects / call_stability, whether module 08's reported file (computed on the round-0-built canonical table
with the round-1 membership patched in by comparative_lib.apply_membership) gives the same values as this run on the
rebuilt table. If anything differs, module 08's membership-dependent light steps must be re-run (README).
"""
import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import ADH, AF, OUT, REPO, WORK, relpath, shadow_root, write_tsv  # noqa: E402
import outroot  # noqa: E402

PREFIX = "integrated_canonical."
NAMES = ["membership_changes.tsv", "family_counts_by_species_v2.tsv", "family_counts_v2_regression.tsv",
         "comparative_effects.tsv", "call_stability.tsv", "call_stability_conditions.tsv",
         "tree_count_reconstruction.tsv", "comparative_effects.run.json"]
DEST = WORK / "m08_51_canonical"
M08_51 = "workflow/08_adhesome/51_comparative_effects.py"
CANON_REL = "results/integrated/work/all_species_adhesome_canonical.tsv"
# Output-root override (S3-01): 51 derives its root from its own file and reads <root>/results/integrated/
# family_counts_by_species_canonical.tsv (its regression table) besides the canonical table; in override mode it runs
# from a byte copy of workflow/08_adhesome/*.py in a shadow root (intlib.shadow_root) whose results/integrated/ links
# THIS run's two tables, with an ABSOLUTE --main-prefix inside DEST (pathlib then drops results/adhesome/), so nothing
# is written into module 08's directory; inputs are passed as repository-relative paths, as in a normal run, so the run
# json records the same paths.
SHADOW_READS = (CANON_REL, "results/integrated/family_counts_by_species_canonical.tsv")


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def main():
    DEST.mkdir(parents=True, exist_ok=True)
    canon = WORK / "all_species_adhesome_canonical.tsv"
    override = outroot.active()
    root = shadow_root("m08_51", ["workflow/08_adhesome"], SHADOW_READS) if override else REPO
    prefix = str(DEST / PREFIX) if override else PREFIX
    cmd = ["nice", "-n", "10", sys.executable, "-B", str(root / M08_51),
           "--genes-table", CANON_REL if override else relpath(canon),
           "--membership", "current", "--main-prefix", prefix]
    if override:      # the default tree path would be recorded as an absolute shadow path
        cmd += ["--tree", "results/orthology/species_tree_inferred.nwk"]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONHASHSEED="0")
    print("+", " ".join(cmd), file=sys.stderr)
    subprocess.run(cmd, check=True, cwd=root, env=env)
    for n in NAMES:
        src = Path(f"{prefix}{n}") if override else ADH / f"{PREFIX}{n}"
        if not src.exists():
            raise SystemExit(f"51_comparative_effects.py did not write {src}")
        shutil.move(str(src), str(DEST / n))
    if override:
        shutil.rmtree(root)
    shutil.copyfile(DEST / "comparative_effects.tsv", OUT / "comparative_effects_canonical.tsv")
    chg = pd.read_csv(DEST / "membership_changes.tsv", sep="\t")
    real = chg[~chg.change.isin(["OAF_oncA_mixed (in both tables)", "oncA_like_member_missing_from_per_gene_table"])]
    if len(real):
        raise SystemExit(f"the canonical table does not follow the final membership: {len(real)} changes "
                         f"({real.change.value_counts().to_dict()})")
    # ---- does module 08's reported version differ from the run on the rebuilt table?
    rows = []
    for n, key in (("comparative_effects.tsv", ["family_id", "definition"]), ("call_stability.tsv", ["family_id", "definition"])):
        new = pd.read_csv(DEST / n, sep="\t", dtype=str).fillna("")
        old_p = ADH / n
        old = pd.read_csv(old_p, sep="\t", dtype=str).fillna("") if old_p.exists() else new.iloc[0:0]
        cols = [c for c in new.columns if c in old.columns and c not in key]
        m = new.merge(old, on=key, how="outer", suffixes=("", "__m08"), indicator=True)
        for rd in m.to_dict("records"):
            diff = [c for c in cols if str(rd.get(c, "")) != str(rd.get(f"{c}__m08", ""))]
            rows.append(dict(file=n, family_id=rd["family_id"], definition=rd["definition"],
                             in_both=rd["_merge"] == "both", n_columns_differing=len(diff),
                             columns_differing=";".join(diff[:30])))
    C = pd.DataFrame(rows).sort_values(["file", "family_id", "definition"])
    write_tsv(C, DEST / "compare_with_module08_primary.tsv")
    print(f"comparative_effects / call_stability rows differing from module 08's reported files: "
          f"{int((C.n_columns_differing > 0).sum())} of {len(C)}", file=sys.stderr)
    print(f"canonical table md5 {md5(canon)}", file=sys.stderr)


if __name__ == "__main__":
    main()
