"""Polarity rule of 52_outgroup_polarity.py on synthetic rates (BUSCO-adjusted per 10k)."""
import subprocess
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from adhesome08_testutils import W, load_script  # noqa: E402

P = load_script("52_outgroup_polarity.py")
NEOD = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "gsal", "fhep"]


def rates(loph, free, neod, vert):
    r = {t: loph for t in P.LOPH}
    r.update({t: free for t in P.FREE}); r.update({t: neod for t in NEOD}); r.update({t: vert for t in P.VERT})
    return r


def test_loss_on_neodermatan_stem():
    r = rates(loph=20, free=22, neod=2, vert=40)
    v1, d = P.polarity(r); v2, _ = P.polarity(r, ["smed"])
    assert v1 == v2 == "loss_on_neodermatan_stem"
    assert P.combine(v1, v2) == "loss_on_neodermatan_stem"


def test_gain_in_freeliving_or_vertebrates():
    r = rates(loph=2, free=22, neod=2.5, vert=40)
    assert P.polarity(r)[0] == "gain_in_freeliving_or_vertebrates"


def test_ambiguous_intermediate_outgroup():
    r = rates(loph=7, free=22, neod=2, vert=40)    # log-midway between parasites and free-living
    assert P.polarity(r)[0] == "ambiguous"


def test_variants_must_agree():
    r = rates(loph=20, free=22, neod=2, vert=40)
    r["mlig_c95"] = 400                             # with M. lignano the free-living mean is far from the outgroups
    v1, _ = P.polarity(r); v2, _ = P.polarity(r, ["smed"])
    assert v2 == "loss_on_neodermatan_stem" and v1 != v2
    assert P.combine(v1, v2) == "ambiguous"


def test_not_testable_without_outgroups():
    r = {t: 1.0 for t in NEOD + P.FREE}
    assert P.polarity(r)[0] == "not_testable_pfam_only"


def test_fails_cleanly_when_inputs_missing(tmp_path):
    p = subprocess.run([sys.executable, str(W / "52_outgroup_polarity.py"), "--counts", str(tmp_path / "none.tsv"),
                        "--completeness", str(tmp_path / "none2.tsv"), "--tree", str(tmp_path / "none.nwk")],
                       capture_output=True, text=True)
    assert p.returncode == 2 and "missing input" in p.stderr


def test_end_to_end_synthetic(tmp_path):
    """52 on a synthetic 20-taxon layout (agent A's documented columns) + the generic tree CLI of 51."""
    import pandas as pd
    tags = ["hsap", "sscr", "mgig", "lgig", "ctel", "mlig", "smed", "gsal", "sman", "fhep", "mcor", "hmic",
            "htae", "tsol_wbps", "tmul", "tsag", "tasi", "emul", "egra"]
    nwk = ("((hsap,sscr)V,((mgig,lgig)Mol,(ctel,(mlig,(smed,(gsal,((sman,fhep)Tr,(mcor,(hmic,((htae,(tsol_wbps,"
           "(tmul,(tsag,tasi)))),(emul,egra))))))Neodermata))))Pr)root;")
    (tmp_path / "t.nwk").write_text(nwk)
    rows = []
    for f, val in (("lectin_ctype", {"loph": 40, "free": 45, "neod": 5, "vert": 90}), ("selectin", None)):
        for t in tags:
            grp = "loph" if t in P.LOPH else "free" if t in P.FREE else "vert" if t in P.VERT else "neod"
            n = 0 if val is None else val[grp]
            rows.append(dict(family_id=f, family_label=f, row_type="config_family", species_tag=t, clade=grp,
                             definition="pfam_ga", count_mode="multilabel", n_genes=n, proteome_genes=10000,
                             per_10k_genes=n, busco_C=80.0, per_10k_complete_adj=n / 0.8,
                             pfam_accessions_used="" if val is None else "PF00059"))
    pd.DataFrame(rows).to_csv(tmp_path / "c.tsv", sep="\t", index=False)
    pd.DataFrame(dict(species_tag=tags, busco_C=[80.0] * len(tags), set="x")).to_csv(tmp_path / "comp.tsv", sep="\t", index=False)
    p = subprocess.run([sys.executable, str(W / "52_outgroup_polarity.py"), "--counts", str(tmp_path / "c.tsv"),
                        "--completeness", str(tmp_path / "comp.tsv"), "--tree", str(tmp_path / "t.nwk"),
                        "--out-dir", str(tmp_path), "--alt-tree", str(tmp_path / "none.nwk"),
                        "--mlig-cluster-map", str(tmp_path / "none.tsv")], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    o = pd.read_csv(tmp_path / "outgroup_polarity.tsv", sep="\t").set_index("family_id")
    assert o.loc["lectin_ctype", "polarity"] == "loss_on_neodermatan_stem"
    # parent of Neodermata (smed+Neodermata) may be 40..45 in a most-parsimonious reconstruction; the chosen one
    # follows the outgroup value 40 -> 5 - 40 = -35
    assert o.loc["lectin_ctype", "main_wagner_Neodermata"].startswith("-35 (MPR")
    assert o.loc["lectin_ctype", "neodermata_low_vs_freeliving"].startswith("12/12")
    assert o.loc["selectin", "polarity"] == "not_testable_pfam_only"
    q = subprocess.run([sys.executable, str(W / "51_comparative_effects.py"), "tree", "--tree", str(tmp_path / "t.nwk"),
                        "--counts", str(tmp_path / "c.tsv"), "--out", str(tmp_path / "rec.tsv")], capture_output=True, text=True)
    assert q.returncode == 0, q.stderr
    r = pd.read_csv(tmp_path / "rec.tsv", sep="\t")
    assert set(r.node) >= {"Neodermata", "Pr", "root"}
