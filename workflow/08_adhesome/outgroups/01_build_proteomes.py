#!/usr/bin/env python3
"""Build one-protein-per-gene proteomes for the outgroup layer.

    python -I workflow/08_adhesome/outgroups/01_build_proteomes.py

Reuses workflow/01_data/build_proteomes.py BY IMPORT (function `build`, unchanged rules: gene <- transcript
<- protein links from the GFF3 for WBPS sets; UniProt canonical FASTA + gene2acc for UniProt reference
proteomes; longest protein without internal stop per gene, ties -> smallest protein id; headers
`tag|gene|protein`). The only change is the output directory (module global OUT is redirected), so
data/proteomes/ and manifests/data_proteome_summary.tsv are NOT touched.

ONE ADDITIONAL FILTER (difference to the core 15 sets, stated in the README): proteins whose most frequent
residue makes up > 50 % of the sequence (LC_MAX_FRACTION) are removed from the outgroup gene sets as
annotation artefacts (translated simple repeats, e.g. poly-Asp 'proteins' of up to 97 kaa). Reason: the
F. hepatica PRJEB58756 gene set contains 879 such models (5.2 % of genes, 21.8 % of all residues); they make
unthresholded hmmsearch (compleasm) ~50x slower and are not genes in any meaningful sense. The rule is applied
to all five outgroups (it removes 0-3 proteins elsewhere); the core 15 sets were NOT rebuilt (they contain
0-3 such proteins each, see data/outgroups/lowcomplexity_screen_all_sets.tsv). Removed proteins are listed in
<tag>.flagged.tsv (action gene_excluded_low_complexity) and get selected = 0 in <tag>.gene_map.tsv; the
unfiltered set is kept as <tag>.longest_isoform.unfiltered.faa.

Outputs
  data/outgroups/<tag>.longest_isoform.faa | .gene_map.tsv | .flagged.tsv   for mgig lgig ctel gsal
  data/outgroups/candidates/fasciola_hepatica.<BioProject>/fhep.*            both WBPS19 F. hepatica candidates
  data/outgroups/build_summary.tsv                                            build() statistics per set
  data/outgroups/candidates/fhep_candidate_gff_stats.tsv                      annotated-sequence N50 etc.
  data/outgroups/lowcomplexity_screen_all_sets.tsv                            the >50 % single-residue screen, 20 sets
The F. hepatica BioProject is chosen afterwards (03_finalize.py) once compleasm has run on both candidates.
"""
from __future__ import annotations

import csv
import importlib.util
import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
OG = REPO / "data" / "outgroups"
RAW = OG / "raw"

# tag, kind, protein fasta, gff3 / gene2acc, label
SETS = [
    ("mgig", "uniprot", RAW / "uniprot/UP000005408_29159.fasta.gz", RAW / "uniprot/UP000005408_29159.gene2acc.gz",
     "UniProt reference proteome UP000005408 (Magallana gigas) release 2026_04"),
    ("lgig", "uniprot", RAW / "uniprot/UP000030746_225164.fasta.gz", RAW / "uniprot/UP000030746_225164.gene2acc.gz",
     "UniProt reference proteome UP000030746 (Lottia gigantea) release 2026_04"),
    ("ctel", "uniprot", RAW / "uniprot/UP000014760_283909.fasta.gz", RAW / "uniprot/UP000014760_283909.gene2acc.gz",
     "UniProt reference proteome UP000014760 (Capitella teleta) release 2026_04"),
    ("gsal", "gff3",
     RAW / "wbps/gyrodactylus_salaris.PRJNA244375/gyrodactylus_salaris.PRJNA244375.WBPS19.protein.fa.gz",
     RAW / "wbps/gyrodactylus_salaris.PRJNA244375/gyrodactylus_salaris.PRJNA244375.WBPS19.annotations.gff3.gz",
     "WBPS19 gyrodactylus_salaris PRJNA244375"),
]
FHEP_CANDIDATES = ["PRJEB58756", "PRJNA179522"]
LC_MAX_FRACTION = 0.5
CORE15 = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()


def read_fasta(path: Path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def top_residue(seq: str) -> tuple[str, float]:
    from collections import Counter
    aa, n = Counter(seq).most_common(1)[0]
    return aa, n / len(seq)


def lowcomplexity_filter(outdir: Path, tag: str) -> int:
    """Remove proteins whose most frequent residue exceeds LC_MAX_FRACTION; idempotent (works from the
    unfiltered copy). Returns the number removed."""
    faa = outdir / f"{tag}.longest_isoform.faa"
    unf = outdir / f"{tag}.longest_isoform.unfiltered.faa"
    faa.replace(unf)          # build() has just (re)written faa: keep it as the unfiltered copy
    removed = {}
    with open(faa.with_name(faa.name + ".tmp"), "w") as out:
        for name, seq in read_fasta(unf):
            aa, f = top_residue(seq)
            if f > LC_MAX_FRACTION:
                removed[name.split("|")[2]] = (name.split("|")[1], len(seq), aa, f)
                continue
            out.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
    faa.with_name(faa.name + ".tmp").replace(faa)
    gm = outdir / f"{tag}.gene_map.tsv"
    rows = list(csv.DictReader(open(gm), delimiter="\t"))
    for r in rows:
        if r["protein_id"] in removed and r["selected"] == "1":
            r["selected"] = "0"
            r["flags"] = ";".join(filter(None, [r["flags"], "low_complexity_excluded"]))
    with open(gm, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(outdir / f"{tag}.flagged.tsv", "a") as fh:
        for pid, (gid, L, aa, f) in sorted(removed.items()):
            fh.write(f"{tag}\t{gid}\t\t{pid}\t{L}\tlow_complexity:top_residue={aa}:{f:.3f}\t"
                     f"gene_excluded_low_complexity\n")
    return len(removed)


def screen_all_sets() -> None:
    """Report the screen for every gene set (core sets: report only, not filtered)."""
    rows = []
    sets = [(t, REPO / "data/proteomes" / f"{t}.longest_isoform.faa") for t in CORE15] + \
        [(t, OG / f"{t}.longest_isoform.unfiltered.faa") for t in ("mgig", "lgig", "ctel", "gsal")] + \
        [(f"fhep__{bp}", OG / "candidates" / f"fasciola_hepatica.{bp}" / "fhep.longest_isoform.unfiltered.faa")
         for bp in FHEP_CANDIDATES]
    for tag, p in sets:
        n = nlc = res = lcres = 0
        for _, seq in read_fasta(p):
            n += 1
            res += len(seq)
            if top_residue(seq)[1] > LC_MAX_FRACTION:
                nlc += 1
                lcres += len(seq)
        rows.append(dict(gene_set=tag, n_proteins=n, n_top_residue_gt50pct=nlc,
                         pct_proteins=round(100 * nlc / n, 2), pct_residues=round(100 * lcres / res, 2),
                         filtered="no (core set, reported only)" if tag in CORE15 else "yes"))
    with open(OG / "lowcomplexity_screen_all_sets.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    bp = load("build_proteomes01", REPO / "workflow/01_data/build_proteomes.py")
    cb = load("choose_bioprojects01", REPO / "workflow/01_data/choose_bioprojects.py")
    summaries = []
    for tag, kind, faa, gff, label in SETS:
        bp.OUT = OG
        s = bp.build(tag, kind, faa, gff, label)
        nlc = lowcomplexity_filter(OG, tag)
        s.update(n_low_complexity_removed=nlc, n_genes_final=s["n_longest_isoform"] - nlc)
        summaries.append(dict(location=f"data/outgroups/{tag}", **s))
        print("\t".join(f"{k}={v}" for k, v in s.items()), flush=True)
    stats = []
    for proj in FHEP_CANDIDATES:
        d = RAW / f"wbps/fasciola_hepatica.{proj}"
        out = OG / "candidates" / f"fasciola_hepatica.{proj}"
        out.mkdir(parents=True, exist_ok=True)
        bp.OUT = out
        s = bp.build("fhep", "gff3", d / f"fasciola_hepatica.{proj}.WBPS19.protein.fa.gz",
                     d / f"fasciola_hepatica.{proj}.WBPS19.annotations.gff3.gz", f"WBPS19 fasciola_hepatica {proj}")
        nlc = lowcomplexity_filter(out, "fhep")
        s.update(n_low_complexity_removed=nlc, n_genes_final=s["n_longest_isoform"] - nlc)
        summaries.append(dict(location=str(out.relative_to(REPO)) + "/fhep", **s))
        st = cb.stats(d / f"fasciola_hepatica.{proj}.WBPS19.annotations.gff3.gz")
        stats.append(dict(species="fasciola_hepatica", bioproject=proj, **st))
        print(proj, st, flush=True)
    cols = list(summaries[0].keys())
    with open(OG / "build_summary.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(summaries)
    screen_all_sets()
    with open(OG / "candidates" / "fhep_candidate_gff_stats.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(stats[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(stats)
    return 0


if __name__ == "__main__":
    sys.exit(main())
