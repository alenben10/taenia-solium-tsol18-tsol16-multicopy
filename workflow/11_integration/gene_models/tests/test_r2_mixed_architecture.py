"""Triage S1-14 (gene models that combine an OAF unit with oncA-like units): tests on the r2_mixed_architecture_* outputs
of e15 and on the frozen bundle of r2a_06 (no network; the BAM recount runs only where pysam and the BAM are available).
Run: python -m pytest -q -p no:cacheprovider workflow/11_integration/gene_models/tests"""
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

OUT = G.OUT
CLASSES = {"verified_single_transcript", "contradicted_fused_models", "partly_supported", "untested_no_expression",
           "untested_no_transcript_data"}
needs_out = pytest.mark.skipif(not (OUT / "r2_mixed_architecture_evidence.tsv").exists(), reason="run run_all.sh first")


def t(name):
    return pd.read_csv(OUT / name, sep="\t", low_memory=False)


def b(name):
    return pd.read_csv(L.BUNDLE / name, sep="\t", low_memory=False)


@needs_out
def test_24_rows_and_vocabulary():
    E = t("r2_mixed_architecture_evidence.tsv")
    M = pd.read_csv(G.AF / "oaf_oncA_mixed_architecture.tsv", sep="\t", dtype=str)
    assert len(E) == 24 == len(M)
    assert set(E.model_key) == {f"{r.tag}|{r.gene_id}" for r in M.itertuples()}
    assert set(E.mixed_class) <= CLASSES
    assert E.reason.notna().all()
    # gene sets without transcript data are untested_no_transcript_data, and only they
    assert set(E[E.tag.isin(["tsag", "tasi"])].mixed_class) == {"untested_no_transcript_data"}
    assert "untested_no_transcript_data" not in set(E[~E.tag.isin(["tsag", "tasi"])].mixed_class)
    assert E.translation_matches_proteome.astype(str).eq("True").all()


@needs_out
def test_summary_counts_equal_table():
    E = t("r2_mixed_architecture_evidence.tsv")
    S = t("r2_mixed_architecture_summary.tsv")
    ov = S[S.table_part == "overall"].iloc[0]
    assert int(ov.n_models) == 24
    for c in CLASSES:
        assert int(ov[f"n_{c}"]) == int((E.mixed_class == c).sum()), c
    for r in S[S.table_part == "per_species"].itertuples():
        sub = E[E.species == r.group]
        assert int(r.n_models) == len(sub)
        for c in CLASSES:
            assert int(getattr(r, f"n_{c}")) == int((sub.mixed_class == c).sum())
    for r in S[S.table_part == "per_gene_set"].itertuples():
        assert int(r.n_models) == int((E.tag == r.group).sum())
    # wording follows the rule: 'linked by architecture' only with verified models in >= 2 species
    ver_species = set(E[E.mixed_class == "verified_single_transcript"].species)
    w = S[(S.table_part == "wording") & (S.group == "allowed wording")].statement.iloc[0]
    assert ("is allowed as a finding" in w) == (len(ver_species) >= 2)
    assert "fusion gene" not in " ".join(S.statement.fillna("").str.lower())
    K = t("r2_key_numbers.tsv").set_index("name").value.astype(str)
    for c in CLASSES:
        assert int(K[f"mixed_n_{c}"]) == int((E.mixed_class == c).sum())


@needs_out
def test_bridge_exists_for_every_model():
    E = t("r2_mixed_architecture_evidence.tsv")
    assert (E.n_bridge_introns >= 1).all()
    assert (E.last_OAF_exon < E.first_oncA_exon).all()
    X = b("mixed_models_exons.tsv")
    for k, g in X.groupby("model_key"):
        ex = g[g.feature == "exon"].set_index("index")
        iO, iA = int(g.last_OAF_exon.iloc[0]), int(g.first_oncA_exon.iloc[0])
        assert "OAF#" in ex.loc[iO].units_on_feature and "oncA_like#" in ex.loc[iA].units_on_feature, k
        assert int(g.is_bridge_intron.astype(str).eq("True").sum()) == iA - iO, k
    # tsol_gb models describe the same three loci as the tsol_wbps models (same lifted exons)
    for gb, wb in (("TSMEX_000953", "TsM_001105300"), ("TSMEX_010089", "TsM_000495600"), ("TSMEX_011006", "TsM_000855200")):
        a = X[(X.model_key == f"tsol_gb|{gb}")][["feature", "index", "contig", "start", "end"]].reset_index(drop=True)
        c = X[(X.model_key == f"tsol_wbps|{wb}")][["feature", "index", "contig", "start", "end"]].reset_index(drop=True)
        assert a.equals(c), gb


@needs_out
def test_spot_recount_one_intron_from_bundle():
    """tmul Tm4G010478 bridge intron LG4:17801358-17801536: the per-library counts of the introns table equal the bundle,
    the best library in the evidence row is the bundle maximum; T. solium recount equals the expression team's table.
    If pysam and the BAM are available, the bundle count is recounted from the BAM (22_junctions.py convention)."""
    I = b("mixed_intron_counts.tsv")
    T = t("r2_mixed_architecture_introns.tsv")
    key, s, e = "tmul|Tm4G010478", 17801358, 17801536
    bi = I[(I.model_key == key) & (I.row_type == "model_intron") & (I.intron_start == s) & (I.intron_end == e)]
    ti = T[(T.model_key == key) & (T.intron_start == s) & (T.intron_end == e)]
    assert len(bi) == 7 and dict(zip(bi.library, bi.fragments_unique)) == dict(zip(ti.library, ti.fragments_unique))
    best = bi.sort_values(["fragments_unique", "library"], ascending=[False, True]).iloc[0]
    E = t("r2_mixed_architecture_evidence.tsv").set_index("model_key")
    assert f"best {int(best.fragments_unique)} unique in {best.library}" in E.loc[key, "bridge_intron_evidence"]
    ts = I[(I.bam_set == "tsol") & (I.row_type == "model_intron") & (I.library != "EST_or_cDNA")]
    assert len(ts) == 26 * 35 and (ts.fragments_unique == ts.jgw_fragments_unique).all()   # 26 model introns x 35 libraries


def test_spot_recount_from_bam():
    """the bundle count of the best library of the Tm4G010478 bridge intron, recounted from its BAM with pysam
    (skipped where pysam or the BAM is missing, e.g. in env adhesome)."""
    pysam = pytest.importorskip("pysam")
    I = b("mixed_intron_counts.tsv")
    key, s, e = "tmul|Tm4G010478", 17801358, 17801536
    bi = I[(I.model_key == key) & (I.row_type == "model_intron") & (I.intron_start == s) & (I.intron_end == e)]
    best = bi.sort_values(["fragments_unique", "library"], ascending=[False, True]).iloc[0]
    Lb = b("mixed_libraries.tsv").set_index("library")
    bam = G.ROOT / Lb.loc[best.library, "bam"]
    if not bam.exists():
        pytest.skip("BAM not on this machine")
    names = {}
    with pysam.AlignmentFile(str(bam)) as fh:
        for r in fh.fetch("LG4", s - 2, e + 1):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or "N" not in r.cigarstring:
                continue
            pos, blocks, cur, js = r.reference_start, [], 0, []
            for op, n in r.cigartuples:
                if op in (0, 7, 8):
                    cur += n; pos += n
                elif op == 2:
                    pos += n
                elif op == 3:
                    blocks.append(cur); cur = 0; js.append((pos + 1, pos + n)); pos += n
            blocks.append(cur)
            for i, (a, z) in enumerate(js):
                if (a, z) == (s, e) and blocks[i] >= 8 and blocks[i + 1] >= 8:
                    q = r.query_name[:-2] if r.query_name.endswith(("/1", "/2")) else r.query_name
                    names[q] = names.get(q, True) and r.get_tag("NH") == 1
    assert sum(names.values()) == int(best.fragments_unique)


@needs_out
def test_definitions_and_clades():
    D = t("r2_mixed_architecture_definitions.tsv")
    assert {"bridge", "direct tie", "C1 bridge silent", "class verified_single_transcript"} <= set(D.term)
    E = t("r2_mixed_architecture_evidence.tsv")
    C = t("r2_mixed_architecture_clades.tsv")
    assert set(C.model_key) == set(E[E.mixed_class == "verified_single_transcript"].model_key)
    S = t("r2_mixed_architecture_summary.tsv")
    up = S[S.table_part == "uniprot"].statement.iloc[0]
    assert "A0ACN2YQD6" in up and "TSMEX_010089" in up
