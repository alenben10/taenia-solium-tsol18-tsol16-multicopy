#!/usr/bin/env python3
"""compleasm summaries + seqkit assembly stats -> results/assembly_qc/completeness.tsv (tidy, one row per genome x lineage)."""
import re, subprocess, sys
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
QC = REPO / "data/assembly_qc"
GEN = {
    "tsol_wbps": ("WBPS19 PRJNA170813 (TsM, Tsai et al. 2013)", "data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz"),
    "tsol_mex": ("GCA_001870725.1 Mexico (FCS-cleaned)", "data/genomes/tsol_mex.GCA_001870725.1.fcs_clean.fna.gz"),
    "tsol_hua": ("GCA_002082475.1 Huancayo (FCS-cleaned)", "data/genomes/tsol_hua.GCA_002082475.1.fcs_clean.fna.gz"),
    "tsol_pun": ("GCA_002221735.1 Puno/Huancayo (FCS-cleaned)", "data/genomes/tsol_pun.GCA_002221735.1.fcs_clean.fna.gz"),
}

def seqkit_stats():
    st = QC / "seqkit_stats.tsv"
    if not st.exists():
        files = [str(REPO / p) for _, p in GEN.values()]
        with open(st, "w") as fh:
            subprocess.run(["seqkit", "stats", "-a", "-T", "-j", "4", *files], stdout=fh, check=True)
    d = pd.read_csv(st, sep="\t")
    d["path"] = d["file"].map(lambda f: str(Path(f).resolve().relative_to(REPO)) if Path(f).is_absolute() else f)
    return d.set_index("path")

def parse_summary(p):
    txt = p.read_text()
    out = {}
    for k, name in (("S", "complete_single"), ("D", "complete_duplicated"), ("F", "fragmented"), ("I", "incomplete"), ("M", "missing"), ("N", "n_markers")):
        m = re.search(rf"^{k}:([\d.]+)%?,\s*(\d+)", txt, re.M) if k != "N" else re.search(r"^N:(\d+)", txt, re.M)
        if k == "N":
            out[name] = int(m.group(1)) if m else None
        elif m:
            out[f"{name}_pct"], out[f"{name}_n"] = float(m.group(1)), int(m.group(2))
    return out

def main():
    st = seqkit_stats()
    rows = []
    for tag, (desc, path) in GEN.items():
        s = st.loc[path]
        base = dict(genome=tag, assembly=desc, n_sequences=int(s.num_seqs), total_bp=int(s.sum_len), n50=int(s.N50),
                    gc_pct=float(s["GC(%)"]), n_bases_N=int(s.sum_n) if "sum_n" in s else None, max_len=int(s.max_len))
        for lin_dir in sorted(QC.glob(f"{tag}.metazoa_odb*")):
            if not lin_dir.is_dir() or not (lin_dir / ".done").exists():
                continue
            summ = next(lin_dir.rglob("summary.txt"), None)
            if summ is None:
                continue
            lin = lin_dir.name.split(".", 1)[1]
            head = summ.read_text()
            if f"lineage: {lin}" not in head:
                sys.exit(f"{summ}: lineage in summary does not match {lin}")
            m = re.search(r"Creation date: ([\d-]+)", head)
            r = dict(base, lineage=lin, lineage_creation_date=m.group(1) if m else None, tool="compleasm 0.2.10 (miniprot 0.18)")
            r.update(parse_summary(summ))
            r["complete_pct"] = round(r.get("complete_single_pct", 0) + r.get("complete_duplicated_pct", 0), 2)
            r["wall_seconds"] = int((lin_dir / "wall_seconds").read_text()) if (lin_dir / "wall_seconds").exists() else None
            rows.append(r)
        if not any(r["genome"] == tag for r in rows):
            rows.append(dict(base, lineage="(pending)"))
    out = REPO / "results/assembly_qc/completeness.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    print(pd.DataFrame(rows).to_string())

if __name__ == "__main__":
    main()
