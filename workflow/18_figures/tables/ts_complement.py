"""ts_complement - Family complement per gene set; assembled loci, not copy numbers, per genome.

Full counts behind Fig 2C. Rows: all 28 species of consistency_rules section 1 in canonical order (species without a
searched gene set or genome are listed with the reason); within a species the gene sets first (T. solium: WBPS19 gene
set, GenBank annotation), then the genomes (T. solium: the four assemblies by accession).
Inputs: family_counts_by_species (module-11 counts per gene set; stale until module 11 re-runs on the freeze, counts
checked here against the freeze record), extra_species_counts (T. crassiceps, H. diminuta, H. nana gene sets and the
genome-only searches), named_type_counts (rule-based named types of OAF gene models and loci), family_loci_membership
(assembled loci of the freeze, by model status), freeze_version (consistency check), key_numbers_r2_conservation
(D. caninum contaminant contigs). The duplication status of every assembly is 'untested' (no data column exists).
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

T_EXTRA_GENESET = "gene set added after the membership of the main gene sets; counted by the same rule"
T_EXTRA_GENOME = "genome searched after the membership of the main gene sets; counted by the same rule"
KEY = "ts_complement"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Family complement per gene set; assembled loci, not copy numbers, per genome"
TYPES = [("18K", "18k"), ("16K", "16k"), ("45W", "45w"), ("Tso31", "tso31"), ("EG95", "eg95"), ("oncB", "oncb"),
         ("OAF_divergent", "oaf")]
STATUS = [("complete", "complete model"), ("complete_alignment", "complete alignment"),
          ("incomplete_alignment", "incomplete alignment"), ("partial_contig_edge", "partial at contig edge"),
          ("disrupted", "disrupted"), ("ORF_fragment", "ORF fragment only")]


def _types(r, kind: str) -> str:
    parts = []
    for col, key in TYPES:
        v = r.get(f"{kind}_{col}")
        if not A.missing(v) and float(v) > 0:
            parts.append(f"{sem.FAMILY[key].label} {A.num(v)}")
    return "; ".join(parts) if parts else A.ND


def main():
    fc = figio.load("family_counts_by_species")
    ex = figio.load("extra_species_counts")
    nt = figio.load("named_type_counts").set_index("assembly_tag")
    loci = figio.load("family_loci_membership")
    cons = figio.load("key_numbers_r2_conservation", dtype=str).set_index("name")["value"]
    gcount, lcount, fid = A.freeze_counts()

    rows = []

    def gene_row(tag, r, ntypes):
        oaf = A.zero_nd(r["OAF_unit_bearing"]) if "OAF_unit_bearing" in r else A.zero_nd(r["OAF_total"])
        return dict(_k=(sem.species_entry(tag).order, 0, A.row_key(tag)), species=A.species_name(tag), set=A.subrow_label(tag),
                    searched=A.integer(r["genes_or_loci_searched"]), oaf_only=A.zero_nd(r["OAF_only"]),
                    mixed=A.zero_nd(r["OAF_oncA_mixed"]), onca=A.zero_nd(r["oncA_like_only"]), oaf=oaf,
                    small=A.zero_nd(r["OAF_canonical_small_antigen"]),
                    per10k=A.fx(r["OAF_unit_bearing_per_10k_genes"], 2), types=ntypes,
                    loci_oaf=NA, status=NA, loci_onca=NA, dup=NA, note=NA)

    # gene sets of the freeze (module-11 table) and checks against VERSION
    gs = fc[fc.row_kind == "gene_set"]
    for _, r in gs.iterrows():
        tag = r.tag
        c = gcount.get(tag)
        if c is not None:
            for col, k in (("OAF_only", "OAF_only"), ("OAF_oncA_mixed", "OAF_oncA_mixed"),
                           ("oncA_like_only", "oncA_like_only"), ("OAF_unit_bearing", "OAF"),
                           ("union_members", "union")):
                A.check(int(r[col]) == int(c[k]), f"{tag} {col}: module-11 table {r[col]} vs freeze {c[k]}")
        ntypes = _types(nt.loc[tag], "genes") if tag in nt.index and int(r.OAF_unit_bearing) > 0 else (
            NS if int(r.OAF_unit_bearing) > 0 else NA)
        if tag in nt.index and int(r.OAF_unit_bearing) > 0:
            s = sum(float(nt.loc[tag, f"genes_{c}"]) for c, _ in TYPES)
            A.check(int(s) == int(r.OAF_unit_bearing), f"{tag}: named-type sums {s} vs OAF {r.OAF_unit_bearing}")
        rows.append(gene_row(tag, r, ntypes))
    # gene sets outside the freeze (round-1 extra species)
    xs = fc[(fc.row_kind == "extra_species_r1") & fc.level.str.startswith("proteome")]
    for _, r in xs.iterrows():
        row = gene_row(r.tag, r, NS if int(r.OAF_unit_bearing) > 0 else NA)
        row["note"] = T_EXTRA_GENESET
        rows.append(row)

    # genomes of the freeze: assembled loci by model status
    for tag, c in lcount.items():
        lt = loci[(loci.tag == tag) & loci.in_OAF.astype(str).eq("True")]
        A.check(len(lt) == int(c["OAF"]), f"{tag}: OAF loci {len(lt)} vs VERSION {c['OAF']}")
        n_onca = int(loci[(loci.tag == tag) & loci.in_oncA_like.astype(str).eq("True")].shape[0])
        st = [f"{w} {A.num(int((lt.completeness == k).sum()))}" for k, w in STATUS if (lt.completeness == k).any()]
        nself = int(lt.completeness.isna().sum())
        if nself:
            st.append(f"self-mapped gene model {A.num(nself)}")
        with_model = int(lt.member_genes.notna().sum())
        st.append(f"with an annotated gene model {A.num(with_model)}")
        ntypes = _types(nt.loc[tag], "loci") if tag in nt.index and len(lt) else (NA if not len(lt) else NS)
        rows.append(dict(_k=(sem.species_entry(tag).order, 1, A.row_key(tag)),
                         species=A.species_name(tag),
                         set=A.assembly_label(tag) if tag in sem.ASSEMBLY else "genome assembly",
                         searched=NA, oaf_only=NA, mixed=NA, onca=NA, oaf=NA, small=NA, per10k=NA, types=ntypes,
                         loci_oaf=A.zero_nd(len(lt)), status="; ".join(st) if len(lt) else NA,
                         loci_onca=A.zero_nd(n_onca), dup="not examined", note=NA))

    # genome-only searches outside the freeze
    gx = ex[ex.level == "genome"]
    dcan_note = (f"after removal of {A.num(float(cons['dcan_contaminant_contigs_n']))} contigs "
                 f"({A.num(float(cons['dcan_contaminant_contigs_bp']) / 1e6, 1)} Mb) of T. multiceps sequence")
    for _, r in gx.iterrows():
        if r.tag == "dcan" and r.assembly_or_annotation != "primary_excluding_contaminant_contigs":
            continue
        tag = r.tag
        sp = sem.species_entry(tag)
        hide = "no totals shown" in sp.note
        if hide:
            loci_oaf = "detected" if int(r.OAF_total) > 0 else A.ND
            loci_onca = "detected" if int(r.oncA_like_total) > 0 else A.ND
            status, note = NA, "genome search only; totals not shown (they serve no claim)"
        else:
            loci_oaf, loci_onca = A.zero_nd(r.OAF_total), A.zero_nd(r.oncA_like_total)
            n_c, n_o = r.OAF_complete_alignment_loci, r.OAF_orf_only_loci
            status = NA if int(r.OAF_total) == 0 else (
                f"complete alignment {A.num(n_c)}; ORF fragment only {A.num(n_o)}; other "
                f"{A.num(int(r.OAF_total) - int(n_c) - int(n_o))}")
            note = T_EXTRA_GENOME
            if tag == "dcan":
                note = dcan_note
        rows.append(dict(_k=(sem.species_entry(tag).order, 1, A.row_key(tag)), species=A.species_name(tag), set="genome assembly",
                         searched=NA, oaf_only=NA, mixed=NA, onca=NA, oaf=NA, small=NA, per10k=NA, types=NS
                         if (not hide and int(r.OAF_total) > 0) else NA,
                         loci_oaf=loci_oaf, status=status, loci_onca=loci_onca, dup="not examined", note=note))

    # species without a searched gene set or genome
    present = {sem.species_entry(r["species"]).key for r in rows}
    for k in sem.SPECIES_ORDER:
        if k in present:
            continue
        sp = sem.SPECIES[k]
        why = ("held-out specificity only ({ref:ts_boundary})" if sp.heldout else
               "published sequences only" if "published" in sp.note else "no gene set or genome searched")
        rows.append(dict(_k=(sp.order, 0, (sp.order, 0, k)), species=sp.full, set=NA, searched=NA, oaf_only=NS, mixed=NS,
                         onca=NS, oaf=NS, small=NS, per10k=NS, types=NS, loci_oaf=NS, status=NS, loci_onca=NS,
                         dup=NA, note=why))
    mc = figio.load("mcorti_candidates")
    n_mc = mc.gene_id.nunique()
    for r in rows:
        if r["species"] == sem.SPECIES["mcor"].full and r["set"] == "gene set":
            r["note"] = (f"{A.num(n_mc)} gene models with sub-threshold OAF-like units: undecided by sequence and "
                         "by predicted structure ({ref:ts_structure})")
    rows.sort(key=lambda d: d["_k"])
    cols = ["species", "set", "searched", "oaf_only", "mixed", "onca", "oaf", "small", "per10k", "types", "loci_oaf",
            "status", "loci_onca", "dup", "note"]
    df = A.frame(rows, cols)
    labels = {"species": "Species", "set": "Gene set or genome", "searched": "Genes searched (n)",
              "oaf_only": "OAF-only gene models (n)", "mixed": "Mixed gene models (n)",
              "onca": "oncA-like-only gene models (n)", "oaf": "OAF gene models, OAF-only + mixed (n)",
              "small": "Canonical small antigens (n)", "per10k": "OAF gene models per 10,000 genes",
              "types": "Named types (rule-based; gene models or loci)", "loci_oaf": "Assembled OAF loci (n)",
              "status": "Assembled OAF loci by model status (n)", "loci_onca": "Assembled oncA-like loci (n)",
              "dup": "Duplication status of the assembly", "note": "Note"}
    foot = (
        f"Counts of annotated gene models: every gene model in one class (OAF-only, mixed, "
        "oncA-like only); 'OAF gene models' = OAF-only + mixed; oncA-like-unit-bearing gene models = oncA-like only "
        "+ mixed; the two are never added. Canonical small antigens: OAF gene models of the single-unit secreted "
        "architecture.",
        "Assembled loci are loci in an assembly, not copy numbers: collapsed copies appear as one locus ({ref:t_copy_number}, "
        "{ref:ts_locus_copy_number}). Duplication of an assembly was not examined ('not examined'). Differences between species are not "
        "compared: counts depend on assembly and annotation.",
        "'0 (not detected)': searched, no gene model or locus called. OAF, FnIII-like oncosphere-antigen family; ORF, "
        "open reading frame.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, species_columns=("species",),
            number_formats=A.numeric_formats(df))


if __name__ == "__main__":
    figio.main_guard(main, TID)
