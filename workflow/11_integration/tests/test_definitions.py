"""R3-31: every count/rate carries its definition; a T. solium value quoted next to a cross-species range comes from
the same definition as the range; withdrawn statistics do not come back."""
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import outroot  # noqa: E402
OUT = outroot.integrated_dir()       # results/integrated, or the --outdir / ADHESOME_INTEGRATED_OUT tree of this run
K = pd.read_csv(OUT / "key_numbers.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("name")


def test_xspecies_rate_same_definition_as_range():
    ranges = [k for k in K.index if k.startswith("adhesome_rate_range_taeniidae__")]
    assert {r.split("__")[1] for r in ranges} == {"strict_uniform_xspecies", "permissive_xspecies"}
    genes = int(K.value["genes_tsol_wbps"])
    for r in ranges:
        tag = r.split("__")[1]
        n, rate = f"adhesome_xspecies_n_tsol__{tag}", f"adhesome_xspecies_rate_tsol__{tag}"
        ds = {K.definition_set[x] for x in (r, n, rate, f"adhesome_rate_range_otherflat__{tag}")}
        assert len(ds) == 1, (r, ds)
        lo, hi = map(float, K.value[r].split("-"))
        v = float(K.value[rate])
        assert lo <= v <= hi, (rate, v, K.value[r])
        assert v == round(1e4 * int(K.value[n]) / genes, 1)


def test_tsol_topology_keys_not_mixed_with_uniform():
    assert K.definition_set["adhesome_strict"] == "tsol_topology"
    assert K.definition_set["adhesome_strict_per10k"] == "tsol_topology"
    assert K.definition_set["adhesome_strict_uniform"] == "uniform_xspecies"
    assert K.definition_set["adhesome_permissive_per10k"] == "permissive_all"
    for k in K.index:
        if re.search(r"__(strict|permissive)$", k) and K.source_file[k].endswith("comparative_stats_canonical.tsv"):
            raise AssertionError(f"{k}: cross-species key without the definition in its name")
    for k in K.index:
        if K.source_file[k].endswith("comparative_stats_canonical.tsv") and "strict" in k:
            assert k.endswith("__strict_uniform_xspecies"), k


def test_no_withdrawn_statistics():
    bad = re.compile(r"(_z_|z_tsol|bh_q|mwu|cliff|outlier|enrich_lineage__)", re.I)
    assert not [k for k in K.index if bad.search(k)]
    assert not [k for k, v in K.value.items() if re.search(r"\bp = |\bq = |\bz = ", v)]
    for f in ("comparative_stats_canonical.tsv", "comparative_effects_canonical.tsv",
              "adhesion_enrichment_prespecified_canonical.tsv", "family_counts_by_species_canonical.tsv"):
        cols = pd.read_csv(OUT / f, sep="\t", nrows=0).columns
        assert not [c for c in cols if re.search(r"(pvalue|p_value|fisher_p|_p_|mwu|cliff|z_tsol|bh_q|^p$|^q$|outlier)", c)], f
