"""ts_host_panel - Host-interface comparator panel.

Inputs (registry names):
  host_panel_counts  family_id, tier, species_tag, definition (signature / signature_secreted_or_membrane),
                     n_genes, proteome_genes, per_10k_genes, row_type, note
  host_panel_calls   family_id, definition, candidate_call, n_pass_of_conditions (calls under the census rules);
                     restriction / presence columns and gain-loss counts are not read
Rows: panel family x gene set (canonical species order; gene sets with zero gene models are kept). The TSV holds all
gene sets; the Markdown/DOCX hold the taeniid gene sets. Calls are family-level and are given in a footnote.
Descriptive.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NS, figio, fx  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_host_panel"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["family", "group", "species", "gene_set", "n_sig", "k_sig", "n_sec", "k_sec"]
LABELS = {"family": "Panel family", "group": "Panel group", "species": "Species", "gene_set": "Gene set",
          "n_sig": "Gene models with the family signature (n)", "k_sig": "Per 10,000 genes",
          "n_sec": "Of these, predicted secreted or membrane (n)", "k_sec": "Per 10,000 genes (predicted secreted or "
                                                                             "membrane)"}
NAMES = {"tetraspanin": "tetraspanins", "gp50": "GP50", "taeniidae_antigen_8kDa": "8-kDa antigens of taeniids",
         "kunitz": "Kunitz-type protease inhibitors", "papain_c1": "papain-like cysteine proteases (C1)",
         "trypsin_s1": "trypsin-like serine proteases (S1)", "fasciclin": "fasciclins", "glypican": "glypicans",
         "syndecan": "syndecans", "cd36": "CD36 family", "innexin": "innexins",
         "neurexin_iv_caspr": "neurexin IV / Caspr", "enolase": "enolase", "annexin": "annexins",
         "protein_14_3_3": "14-3-3 proteins",
         "oncosphere_antigen_family_OAF": "FnIII-like oncosphere-antigen family (OAF)",
         "oncA_like_FnIII_group": "oncA-like FnIII group"}
GROUPS = {"host_interface": "host-interface families", "adhesion_candidate_not_in_config":
          "adhesion-related families outside the census", "junction_context": "junction proteins (context)",
          "moonlighting_context": "cytoplasmic proteins reported at parasite surfaces (context)",
          "reference": "families of this study (reference)"}
CALL = {"expanded": "higher per 10,000 genes in taeniid gene sets", "depleted":
        "lower per 10,000 genes in taeniid gene sets"}
TAENIID = {"taenia", "taeniidae_other"}


def main():
    cnt = figio.load("host_panel_counts")
    calls = figio.load("host_panel_calls", usecols=["family_id", "definition", "candidate_call",
                                                    "n_pass_of_conditions"])
    fams = list(dict.fromkeys(cnt["family_id"]))
    unknown = [f for f in fams if f not in NAMES]
    if unknown:
        raise ValueError(f"panel families without a display name: {unknown}")
    tags = sorted(cnt["species_tag"].unique(), key=B.species_key)
    rows, disp_idx = [], []
    for fam in fams:
        f = cnt[cnt["family_id"] == fam]
        for tag in tags:
            g = f[f["species_tag"] == tag]
            cell = {}
            for dfn, key in (("signature", "sig"), ("signature_secreted_or_membrane", "sec")):
                x = g[g["definition"] == dfn]
                if len(x) and x.iloc[0].n_genes == x.iloc[0].n_genes:      # not NaN
                    cell[f"n_{key}"] = B.zero_nd(x.iloc[0].n_genes)
                    cell[f"k_{key}"] = fx(x.iloc[0].per_10k_genes, 1)
                else:
                    cell[f"n_{key}"], cell[f"k_{key}"] = NS, NS
            if B.sem.species_entry(tag).group in TAENIID:
                disp_idx.append(len(rows))
            rows.append(dict(family=NAMES[fam], group=GROUPS[f.iloc[0].tier], species=B.species_name(tag),
                             gene_set=B.gene_set_label(tag), **cell))
    df = B.frame(rows, COLS)
    disp = df.iloc[disp_idx].reset_index(drop=True)

    call_txt = []
    for fam in fams:
        c = calls[(calls["family_id"] == fam) & (calls["definition"] == "signature")]
        if not len(c):
            call_txt.append(f"{NAMES[fam]}: not counted")
            continue
        c = c.iloc[0]
        k, n = str(c.n_pass_of_conditions).split("/")
        if str(c.candidate_call) in CALL:
            call_txt.append(f"{NAMES[fam]}: {CALL[str(c.candidate_call)]} under {int(k)}/{int(n)} conditions")
        else:
            call_txt.append(f"{NAMES[fam]}: no difference called" + (f" under any of {int(n)} conditions"
                                                                     if int(n) else ""))
    foot = (
        "Gene models with the family signature (Pfam / InterPro domains or the family rule of this study for OAF and "
        "the oncA-like group), and of these the gene models with a predicted signal peptide or TM segment. Per 10,000 "
        "genes: per 10,000 annotated gene models of the gene set. Counts are of annotated gene models, not copies.",
        "Calls under the same rules as the adhesion-domain census ({ref:ts_census}), family signature, number of "
        "robustness conditions that give the call: " + "; ".join(call_txt) + ". Descriptive; no inference.",
        "This rendering lists the taeniid gene sets (Taenia and other Taeniidae); every gene set is in the TSV file. "
        "TM, transmembrane.",
    )
    B.write(TID, df, display=disp, display_note="Full table (every gene set) in the TSV file.",
            title="Host-interface comparator panel", footnotes=foot, column_labels=LABELS,
            species_columns=("species",), number_formats={"k_sig": B.fx_format, "k_sec": B.fx_format})


if __name__ == "__main__":
    figio.main_guard(main, TID)
