"""Profile every column of the results/loci_next tables (read-only) -> TSV used to write SCHEMA.md."""
import glob, sys
from pathlib import Path
import pandas as pd
REPO = Path(__file__).resolve().parents[2]  # workflow/04_loci_next/schema -> repo (was parents[3]: wrong)
files = sorted(glob.glob(str(REPO / "results/loci_next/**/*.tsv"), recursive=True))
rows = []
for f in files:
    T = pd.read_csv(f, sep="\t", low_memory=False, keep_default_na=False, na_values=[""])
    for c in T.columns:
        s = T[c]
        nn = s.dropna()
        u = nn.astype(str).unique()
        kind = "bool" if set(map(str.lower, u)) <= {"true", "false"} and len(u) else \
               ("int" if pd.api.types.is_integer_dtype(nn) or (len(nn) and pd.to_numeric(nn, errors="coerce").notna().all() and (pd.to_numeric(nn, errors='coerce') % 1 == 0).all()) else
                ("float" if len(nn) and pd.to_numeric(nn, errors="coerce").notna().all() else "str"))
        vals = ";".join(sorted(u)[:15]) if len(u) <= 15 else (";".join(list(u[:4])) + f";... ({len(u)} distinct)")
        rng = ""
        if kind in ("int", "float") and len(nn):
            x = pd.to_numeric(nn); rng = f"{x.min()}..{x.max()}"
        rows.append(dict(file=str(Path(f).relative_to(REPO)), column=c, kind=kind, n=len(s), n_empty=int(s.isna().sum()),
                         n_distinct=len(u), range=rng, values=vals[:300]))
pd.DataFrame(rows).to_csv(sys.argv[1], sep="\t", index=False)
