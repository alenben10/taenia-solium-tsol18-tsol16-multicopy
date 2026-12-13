"""Toy repository for the rule tests of 30_assign_families.py and 40_topology_classify.py (S3-22).

`build(root)` writes a minimal repository under `root` (a pytest tmp_path): byte copies of the two module-08 scripts
and of the frozen-membership loader, a toy family config, a toy FROZEN membership (config/frozen, with VERSION and
SHA256SUMS as the loader expects) and cached "tool output" (Pfam / sub-GA / InterProScan / antigen homology / DeepSig
/ PredGPI / TMbed / UniProt) for hand-designed T. solium proteins, one rule or precedence case each (PROTEINS).
Every one of the 15 gene sets gets one filler gene (the scripts expect >= 1 adhesion gene per set).
`run(root)` runs 30 then 40 (python -B, the scripts' own code, nothing re-implemented) and returns the per-gene table.
Nothing outside `root` is written.
"""
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
T = "tsol_wbps"
L = 310                                    # length of every toy protein
FILL = "STNG"                              # polar filler: no Kyte-Doolittle TM anywhere

FAMILIES = [  # precedence, family_id, tier, pfam, interpro
    (1, "taeniid_onco_antigen", "core_adhesion", "", ""),
    (2, "cadherin", "core_adhesion", "PF00028", ""),
    (20, "igsf", "core_adhesion", "PF07679", ""),
    (25, "fn3", "core_adhesion", "PF00041", "IPR003961"),
    (30, "egf", "adhesion_associated", "PF00008", ""),
    (99, "legacy_x", "legacy_not_adhesion", "PF99999", ""),
]
PF = {"fn3": ("PF00041", "fn3"), "igsf": ("PF07679", "I-set"), "cadherin": ("PF00028", "Cadherin"),
      "egf": ("PF00008", "EGF"), "kinase": ("PF07714", "PK_Tyr_Ser-Thr"), "ser_kinase": ("PF00069", "Pkinase"),
      "legacy": ("PF99999", "Legacy_dom")}

# gene: met (N-terminal Met), deepsig SP end (0 = none), tmbed label spec (SP end, [TM (start, end, 'H'/'h')]) or None,
# predgpi score, pfam [(key, start, end)], subga [(key, start, end)], ipr [(ipr, start, end)], homology (level, from, to),
# hydrophobic stretches in the sequence (start, end) for the uniform Kyte-Doolittle topology
PROTEINS = {
    "TsT_SEC":       dict(sp=20, tmbed=(20, []), pfam=[("fn3", 50, 140), ("egf", 160, 200)]),
    "TsT_GPI":       dict(sp=20, tmbed=(20, [(285, 305, "H")]), gpi=0.95, pfam=[("fn3", 50, 140)], hyd=[(285, 305)]),
    "TsT_GPILOW":    dict(sp=20, tmbed=(20, [(285, 305, "H")]), gpi=0.50, pfam=[("fn3", 50, 140)], hyd=[(285, 305)]),
    "TsT_GPINOSP":   dict(sp=0, tmbed=(0, [(285, 305, "H")]), gpi=0.95, pfam=[("fn3", 50, 140)], hyd=[(285, 305)]),
    "TsT_SPNTM":     dict(sp=30, tmbed=(0, [(12, 32, "H")]), pfam=[("fn3", 50, 140)]),
    "TsT_NOMET":     dict(met=False, tmbed=(0, []), pfam=[("igsf", 50, 140)]),
    "TsT_NOMETTM":   dict(met=False, tmbed=(0, [(200, 220, "h")]), pfam=[("igsf", 50, 140)], hyd=[(200, 220)]),
    "TsT_RECENZ":    dict(sp=20, tmbed=(20, [(150, 170, "H")]), pfam=[("igsf", 50, 140), ("kinase", 200, 290)],
                          hyd=[(150, 170)]),
    "TsT_INTRA":     dict(tmbed=(0, []), pfam=[("igsf", 50, 140), ("ser_kinase", 160, 290)]),
    "TsT_CADTM":     dict(sp=20, tmbed=(20, [(250, 270, "H")]), pfam=[("cadherin", 40, 140)], hyd=[(250, 270)]),
    "TsT_IGTM_NTERM": dict(tmbed=(0, [(40, 60, "H")]), pfam=[("igsf", 100, 190)], hyd=[(40, 60)]),
    "TsT_OAF":       dict(sp=20, tmbed=(20, []), hom=("antigen_hom_strong", 30, 150)),
    "TsT_OAFNOHOM":  dict(sp=20, tmbed=None),
    "TsT_MIXED":     dict(sp=20, tmbed=(20, []), pfam=[("fn3", 50, 140)], hom=("antigen_hom_weak", 40, 120)),
    "TsT_OAFCAT":    dict(sp=20, tmbed=(20, [(160, 180, "H")]), pfam=[("ser_kinase", 200, 290)], hyd=[(160, 180)]),
    "TsT_ONCAONLY":  dict(sp=20, tmbed=(20, []), pfam=[("fn3", 50, 140)], hom=("antigen_hom_weak", 40, 120)),
    "TsT_ONCANODOM": dict(sp=20, tmbed=(20, [])),
    "TsT_OLDHOM":    dict(sp=20, tmbed=(20, []), hom=("antigen_hom_strong", 30, 150)),
    "TsT_OLDHOMFN3": dict(sp=20, tmbed=(20, []), pfam=[("fn3", 50, 140)], hom=("antigen_hom_strong", 30, 150)),
    "TsT_SUBGA":     dict(tmbed=(0, []), subga=[("egf", 60, 100)]),
    "TsT_IPR":       dict(sp=20, tmbed=(20, []), ipr=[("IPR003961", 60, 150)]),
    "TsT_LEGACY":    dict(sp=20, tmbed=(20, []), pfam=[("legacy", 60, 150)]),
}
# frozen membership of T. solium (count classes as in config/frozen/family_membership.tsv)
FROZEN = {"TsT_OAF": "OAF_only", "TsT_OAFNOHOM": "OAF_only", "TsT_MIXED": "OAF_oncA_mixed", "TsT_OAFCAT": "OAF_only",
          "TsT_ONCAONLY": "oncA_like_only", "TsT_ONCANODOM": "oncA_like_only", "TsT_SPNTM": "family_associated_noFnIII"}
FAMILY_CLASS = {"OAF_only": "OAF_member", "OAF_oncA_mixed": "OAF_oncA_mixed", "oncA_like_only": "oncA_like",
                "family_associated_noFnIII": "family_associated_noFnIII"}


def _w(p, text):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)


def _tsv(p, cols, rows):
    _w(p, "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows))


def sequence(spec):
    s = list((FILL * L)[:L])
    s[0] = "M" if spec.get("met", True) else "S"
    for a, b in spec.get("hyd", []):
        for i in range(a - 1, b):
            s[i] = "L"
    return "".join(s)


def sid(tag, g):
    return f"{tag}|{g}|{g}"


def tmbed_label(spec):
    sp_end, tms = spec
    lab = ["S" if i < sp_end else "." for i in range(L)]
    for a, b, o in tms:
        for i in range(a - 1, b):
            lab[i] = o
    return "".join(lab)


def build(root):
    root = Path(root).resolve()
    for rel in ("workflow/08_adhesome/30_assign_families.py", "workflow/08_adhesome/40_topology_classify.py",
                "workflow/lib/family_membership.py"):
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO / rel, root / rel)
    _tsv(root / "workflow/08_adhesome/family_definition_supplement.tsv",
         ["family_id", "add_pfam_accessions", "add_interpro_accessions", "reason"], [])
    _tsv(root / "config/adhesion_families.tsv", ["precedence", "family_id", "family_label", "tier", "b_route",
                                                  "pfam_accessions", "interpro_accessions"],
         [dict(precedence=p, family_id=f, family_label=f, tier=t, b_route="yes", pfam_accessions=pf,
               interpro_accessions=ip) for p, f, t, pf, ip in FAMILIES])
    genes = {t: {} for t in TAGS}
    genes[T].update(PROTEINS)
    for t in TAGS:                                     # one filler fn3 gene per gene set
        genes[t][f"F_{t}"] = dict(tmbed=(0, []), pfam=[("fn3", 50, 140)])
    pcols = ["species_tag", "seq_id", "gene_id", "protein_length", "pfam_acc", "pfam_name", "env_from", "env_to"]
    scols = pcols + ["passes_ga", "overlaps_ga_domain_same_clan"]
    for t in TAGS:
        G = genes[t]
        _w(root / f"data/proteomes/{t}.longest_isoform.faa",
           "".join(f">{sid(t, g)}\n{sequence(s)}\n" for g, s in G.items()))
        _tsv(root / f"data/proteomes/{t}.gene_map.tsv", ["species_tag", "gene_id", "transcript_id", "protein_id",
                                                          "protein_length", "selected"],
             [dict(species_tag=t, gene_id=g, transcript_id=g, protein_id=g, protein_length=L, selected=1) for g in G])
        _tsv(root / f"results/domains/{t}.pfam.tsv", pcols,
             [dict(species_tag=t, seq_id=sid(t, g), gene_id=g, protein_length=L, pfam_acc=PF[k][0], pfam_name=PF[k][1],
                   env_from=a, env_to=b) for g, s in G.items() for k, a, b in s.get("pfam", [])])
        _tsv(root / f"results/domains/{t}.pfam.subGA_adhesion.tsv", scols,
             [dict(species_tag=t, seq_id=sid(t, g), gene_id=g, protein_length=L, pfam_acc=PF[k][0], pfam_name=PF[k][1],
                   env_from=a, env_to=b, passes_ga=0, overlaps_ga_domain_same_clan="")
              for g, s in G.items() for k, a, b in s.get("subga", [])])
        ips = [[sid(t, g), "md5", str(L), "SMART", "SM00060", "FN3", str(a), str(b), "1e-10", "T", "date", ipr, "FN3",
                "-", "-"] for g, s in G.items() for ipr, a, b in s.get("ipr", [])]
        ips.append([sid(t, f"F_{t}"), "md5", str(L), "Pfam", "PF00041", "fn3", "50", "140", "1e-10", "T", "date",
                    "IPR003961", "FN3", "-", "-"])        # a Pfam row: ignored by 30 (Pfam comes from results/domains)
        p = root / f"data/interpro/{t}.ips.tsv.gz"
        p.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(p, "wt") as fh:
            fh.write("".join("\t".join(r) + "\n" for r in ips))
        _w(root / f"data/topology/deepsig/{t}.deepsig.gff3", "##gff-version 3\n" + "".join(
            f"{sid(t, g)}\tDeepSig\tSignal peptide\t1\t{s['sp']}\t0.99\t.\t.\t.\n" for g, s in G.items() if s.get("sp")))
        _w(root / f"data/topology/predgpi_out/{t}.predgpi.gff3", "".join(
            f"{sid(t, g)}\tPredGPI\tGPI-anchor\t{L - 25}\t{L - 25}\t{s['gpi']}\t.\t.\t.\n"
            for g, s in G.items() if s.get("gpi")))
        if t not in ("hsap", "sscr", "mlig"):
            _tsv(root / f"data/topology/tmbed/{t}.tmbed.tsv", ["seq_id", "length", "labels"],
                 [dict(seq_id=sid(t, g), length=L, labels=tmbed_label(s["tmbed"])) for g, s in G.items()
                  if s.get("tmbed") is not None])
    hom = [dict(species_tag=T, seq_id=sid(T, g), gene_id=g, best_control="Q00000", control_label="toy antigen",
                full_evalue=1e-30, full_bits=100.0, dom_evalue=1e-20,
                control_cov=(0.8 if s["hom"][0] == "antigen_hom_strong" else 0.2), ali_from=s["hom"][1], ali_to=s["hom"][2],
                onco_hom_member=int(s["hom"][0] == "antigen_hom_strong"))
           for g, s in PROTEINS.items() if s.get("hom")]
    _tsv(root / "results/adhesome/onco_antigen_homology.tsv", list(hom[0]), hom)
    up = ["Entry", "Protein names", "Gene Names (ORF)", "Signal peptide", "Transmembrane", "Subcellular location [CC]",
          "Sequence"]
    _tsv(root / "data/topology/uniprot/UP001732900.tsv", up,
         [{"Entry": "A0TOY1", "Gene Names (ORF)": "TSMEX_TOY1", "Signal peptide": "SIGNAL 1..20"}])
    for f in ("hsap.UP000005640.tsv", "sscr.UP000008227.tsv"):
        _tsv(root / f"data/topology/uniprot/{f}", ["Entry", "Signal peptide", "Transmembrane", "Subcellular location [CC]"], [])
    _tsv(root / "data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv", ["tsol_gb_gene", "tsol_gb_protein", "tsol_wbps_gene",
                                                                    "len_gb", "len_wbps", "status"],
         [dict(tsol_gb_gene="TSMEX_TOY1", tsol_gb_protein="X", tsol_wbps_gene="TsT_SEC", len_gb=L, len_wbps=L,
               status="identical")])
    write_freeze(root / "config/frozen")
    return root


def write_freeze(d):
    """toy freeze in the layout of config/frozen (only what workflow/lib/family_membership.py reads)."""
    rows = [dict(tag=T, gene_id=g, family_class=FAMILY_CLASS[c], count_class=c,
                 in_OAF=c in ("OAF_only", "OAF_oncA_mixed"), in_oncA_like=c in ("oncA_like_only", "OAF_oncA_mixed"),
                 in_union=c != "family_associated_noFnIII", freeze_id="toyfreeze") for g, c in sorted(FROZEN.items())]
    _tsv(d / "family_membership.tsv", list(rows[0]), rows)
    _tsv(d / "family_loci_membership.tsv", ["tag", "locus", "count_class", "in_OAF", "in_oncA_like", "in_union",
                                            "freeze_id"], [])
    sha = {n: hashlib.sha256((d / n).read_bytes()).hexdigest() for n in ("family_membership.tsv",
                                                                         "family_loci_membership.tsv")}
    _w(d / "SHA256SUMS", "".join(f"{h}  {n}\n" for n, h in sha.items()))
    _w(d / "VERSION", json.dumps(dict(freeze_id="toyfreeze", created="2026-12-12T00:00:00", sets_sha256="toy",
                                      tables={n: dict(sha256=h) for n, h in sha.items()})))


def run(root):
    root = Path(root).resolve()
    for s in ("30_assign_families.py", "40_topology_classify.py"):
        env = {k: v for k, v in os.environ.items() if k not in ("FAMILY_MEMBERSHIP_TEST_DIR", "PYTHONPATH")}
        env.update(PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1")
        p = subprocess.run([sys.executable, "-B", str(root / "workflow/08_adhesome" / s)], cwd=root,
                           capture_output=True, text=True, env=env)
        if p.returncode:
            raise RuntimeError(f"{s} failed:\n{p.stderr[-3000:]}")
    W = root / "data/interpro/adhesome_work"
    return (pd.read_csv(W / "all_species_adhesome_genes.tsv", sep="\t", dtype=str, keep_default_na=False),
            {t: pd.read_csv(W / f"{t}.domains.tsv", sep="\t", dtype=str, keep_default_na=False) for t in (T,)},
            json.load(open(W / "assign_summary.json")))
