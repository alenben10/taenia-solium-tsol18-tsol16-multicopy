#!/usr/bin/env python3
"""Derived table of Fig 8 (stage_taeniids): TPM summed per type of OAF gene model, per stage library of the three
comparator taeniids (T. multiceps, E. multilocularis, E. granulosus).

Rows (classes of the frozen membership, genus rule of CONTRIBUTING 6.5): the rule-based named types 18K, 16K, 45W,
Tso31 (Taenia) and EG95 (Echinococcus); 'divergent, nearest type' pooled (a divergent model whose nearest type applies
to its genus); 'OAF, unnamed' pooled (the other OAF-only models); 'mixed' (OAF and oncA-like units in one model). A type
outside its genus is 'not applicable'; a class with no gene model in a species is 'no gene model'.
Cell = sum of mean TPM over the gene models of the class in that stage (one library per stage, except the two
non-activated oncosphere libraries of E. multilocularis, whose mean is summed): independent of how the copies of a
type are split into gene models (S-028). The excluded E. multilocularis run is kept as a row with state 'excluded run'.
Asserted: gene models per family class in the TPM matrix = xsp_family_calls.n_in_tpm_matrix; frozen members per class =
xsp_family_calls.n_members = the frozen membership (family_membership).
Egg-containing libraries: the comparator libraries the module-13 definitions name as containing eggs (T. multiceps
gravid segments and whole adult; E. granulosus adult); the definitions row is read and asserted to name them.
Output: figures/derived/fig8_type_sums.tsv (registered as fig8_type_sums).
Run: cd workflow/18_figures && nice -n 10 python -B derive/fig8_type_sums.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
import stage_draw as SD  # noqa: E402

OUT = figio.REPO / "figures" / "derived" / "fig8_type_sums.tsv"
COMP = ["tmul", "emul", "egra"]
ROWS = ["18k", "16k", "45w", "tso31", "eg95", "divergent", "oaf", "mixed"]
EGG_LIBS = {("tmul", "adult_gravid_proglottids"): "gravid proglottids", ("tmul", "adult_whole"): "whole adult",
            ("egra", "adult"): "egra adult"}
SET_TO_CLASS = {"OAF": "OAF_member", "OAF_oncA_mixed": "OAF_oncA_mixed"}


def row_of(strip: str) -> str:
    if strip.startswith("divergent_"):
        return "divergent"
    return strip


def main():
    fs.use()
    xs = figio.load("xsp_family_stage")
    calls = figio.load("xsp_family_calls")
    mem = figio.load("family_membership", dtype=str, keep_default_na=False)
    defs = figio.load("xsp_definitions")
    qc = figio.load("xsp_rnaseq_qc")

    text = " ".join(defs.definition.astype(str))
    for k, words in EGG_LIBS.items():
        if words not in text:
            raise AssertionError(f"module-13 definitions do not name {words!r} as an egg-containing library")
    m = mem[mem.tag.isin(COMP) & mem.in_OAF.str.lower().eq("true")].copy()
    m["strip_class"] = [SD.strip_label(a, b, c, t) for a, b, c, t in
                        zip(m.family_class, m.named_type_call, m.nearest_named_type, m.tag)]
    m["row_class"] = m.strip_class.map(row_of)
    x = xs[xs.species_tag.isin(COMP) & xs.member_set.isin(SET_TO_CLASS)].copy()
    x = x.merge(m[["tag", "gene_id", "family_class", "strip_class", "row_class"]], left_on=["species_tag", "gene_id"],
                right_on=["tag", "gene_id"], how="left")
    if x.family_class.isna().any():
        raise AssertionError(f"stage-table genes outside the frozen OAF membership: {x[x.family_class.isna()].gene_id.unique()[:5]}")
    if (x.member_set.map(SET_TO_CLASS) != x.family_class).any():
        raise AssertionError("stage-table class differs from the frozen membership")
    # counts against the module-13 call table and the frozen membership
    for (tag, cls), sub in x.drop_duplicates(["species_tag", "gene_id"]).groupby(["species_tag", "family_class"]):
        r = calls[(calls.species_tag == tag) & (calls.grouping == "family_class") & (calls.group == cls)]
        if len(r) != 1 or int(r.n_in_tpm_matrix.iloc[0]) != len(sub):
            raise AssertionError(f"{tag} {cls}: {len(sub)} models in the stage table, call table {r.n_in_tpm_matrix.tolist()}")
        n_frozen = int(((m.tag == tag) & (m.family_class == cls)).sum())
        if int(r.n_members.iloc[0]) != n_frozen:
            raise AssertionError(f"{tag} {cls}: call table {int(r.n_members.iloc[0])} members, frozen {n_frozen}")
    rows = []
    for tag in COMP:
        ok = SD.genus_types(tag)
        st = [s.value for s in fs.semantics.stages(tag)]
        d = x[x.species_tag == tag]
        mt = m[m.tag == tag]
        for s in st:
            ds = d[d.stage == s]
            if ds.empty:
                raise AssertionError(f"{tag}: no stage-table rows for {s}")
            n_lib = int(ds.n.iloc[0])
            flag = str(ds.stage_flag.fillna("").iloc[0])
            excluded = n_lib == 0 or "excluded_run" in flag
            runs = qc[(qc.species_tag == tag) & (qc.stage == s)]
            for rc in ROWS:
                applicable = rc in ok if rc in SD.NAMED_ORDER else True
                sub = ds[ds.row_class == rc]
                n_frozen = int((mt.row_class == rc).sum())
                if not applicable:
                    state = "not applicable"
                elif n_frozen == 0:
                    state = "no gene model"
                elif excluded:
                    state = "excluded run"
                else:
                    state = "value"
                v = float(sub.mean_tpm.sum()) if state == "value" else np.nan
                contrib = sorted(set(sub.strip_class)) if state == "value" else []
                rows.append(dict(species_tag=tag, stage=s, stage_label=fs.semantics.stage_label(s, tag),
                                 n_libraries=n_lib, runs=";".join(runs.run.astype(str)), stage_flag=flag,
                                 low_mapping="low_mapping" in flag, excluded_run=excluded,
                                 contains_eggs=(tag, s) in EGG_LIBS, row_class=rc,
                                 row_label=fs.names.FAMILY[rc].label if rc in fs.names.FAMILY
                                 else fs.names.divergent_label("18k").replace(" 18K", ""),
                                 n_models_in_tpm_matrix=int(sub.gene_id.nunique()), n_models_frozen=n_frozen,
                                 n_models_split_or_disrupted=int(sub[sub.model_unreliable == "yes"].gene_id.nunique()),
                                 contributing_classes=";".join(contrib), state=state, summed_tpm=v,
                                 log10_summed_tpm_plus_1=np.log10(v + 1) if state == "value" else np.nan))
    out = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, sep="\t", index=False)
    print(f"wrote {figio.rel(OUT)}: {len(out)} rows")


if __name__ == "__main__":
    main()
