"""t_named_members - Named members of the family in Taenia solium.

One descriptive row per named member, no ranking (A-103, S-032, S-006, S-035): the rows of family_member_table with
a corrected name, or with a published name in the curated published-results columns (Tsol15, the 3' part of the
TSO45-1-type locus), and the L060 model that the Tsol15 locus pair is compared with (S-032). Order: named types
(18K, 16K, 45W, Tso31), divergent members after their nearest type, then Tsol15.
Three grids with the name repeated as row key (one fact per cell):
  A  gene model and predictions: gene model and locus, named type, selected model, evidence class, protein length,
     fragment flag, predicted topology (one rule: no topology call for a model without a stop codon or a fragment);
  B  evidence from reads and RNA: egg class on the SELECTED model (the stage figure's scale and source,
     egg_splice_selected_models_classes) with its coding- and UTR-intron counts per library, and the class of the
     WBPS19 annotation on the genome-wide scale,
     copies by read depth and by k-mers, coding differences between copies, the published variant base on reads
     (counting rule of the read team: base quality >= 20, duplicates excluded; S-008);
  C  published results and conservation: published name, references of immunisation and localisation results (the
     quoted results are in the gene-model table), identity of the T. saginata and T. asiatica counterparts.
Inputs: family_member_table, kmer_copy_number_loci_tsol, variant_counts_summary, conservation_columns.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib as T  # noqa: E402

KEY = "t_named_members"
TID = T.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Named members of the family in Taenia solium"
EXTRA_UNITS = ("TsM_000334200",)     # compared with the Tsol15 pair in {ref:gene_models} (S-032)
GAIIX = next(a for a in A.FIVE if sem.LIBRARY[a].note.startswith("GC-linked"))
SOURCE = {"curated": "curated", "WBPS": "WBPS19", "round2_fragment": "fragment model",
          "round2_completed_from_other_assembly": "completed from another assembly",
          "round2_joined": "joined across contigs", "read_corrected_automatic": "corrected from spliced reads",
          "hybrid_automatic": "hybrid of curated and WBPS19", "locus_model": "locus model"}


def _name(r) -> str:
    n = str(r.corrected_name)
    if n in ("unnamed", "nan"):
        pub = str(r.published_name)
        if pub not in ("nan", ""):
            n = re.sub(r"\s*\(.*$", "", pub)
            part = re.search(r"\((\d)' part", pub)
            if part:
                n += f", {part.group(1)}' part"
        else:
            n = "unnamed"
    n = re.sub(r"\s*\((?:probable pseudogene|contig edge)\)", "", n)
    n = re.sub(r"^TSO45-1A/2A/3A/5A-type locus.*$", "TSO45-1A type, 5' part", n)
    n = re.sub(r"^3' part of the collapsed TSO45-1-type locus.*$", "TSO45-1 type, 3' part", n)
    n = re.sub(r"^TSO45-4-type two-FnIII product.*$", "TSO45-4 type", n)
    n = re.sub(r"^TSO45-type locus L\d+.*$", "TSO45 type", n)
    n = n.replace("TSO45-like (contig_01377)", "TSO45 type")
    n = re.sub(r"\s*\((L\d+)(?:, contig edge)?\)", "", n)
    n = re.sub(r" locus (L\d+)", "", n)
    n = n.replace(" locus (collapsed)", "").replace(" (Tso31a-d transcripts)", "")
    return A.translate(n)


def _topology(r) -> str:
    """one rule for every model (S-032): no call for a fragment or a model without a stop codon"""
    fails = str(r.integrity_fail_reasons)
    if str(r.protein_prediction_status) != "complete_protein" or "no_stop_codon" in fails:
        return "not called: incomplete model"
    sp, gpi, tm = str(r.sp_call), str(r.gpi_call_predgpi), str(r.n_tm)
    out = ["predicted signal peptide" if sp == "yes" else "no signal peptide predicted"]
    if gpi == "yes":
        out.append("C-terminal hydrophobic segment, predicted GPI-anchor signal")
    if tm not in ("0", "nan", ""):
        out.append(f"{tm} predicted transmembrane segments")
    if sp == "yes" and gpi != "yes" and tm in ("0", "nan", ""):
        out = ["predicted secreted"]
    return "; ".join(out)


def _coding_differences(cc) -> int:
    """distinct non-synonymous differences between copies (paralogous sequence variant candidates)"""
    psv = set(re.findall(r"([A-Z]\d+[A-Z])\(PSV_candidate\)", str(cc)))
    return len({p for p in psv if p[0] != p[-1]})


def _refs(s) -> str:
    """'Flisser et al. 2004, Infect Immun 72:...; Assana et al. 2010, ...' -> 'Flisser et al. 2004; Assana et al. 2010'"""
    if str(s) in ("nan", ""):
        return None
    cites = re.findall(r"([A-Z][a-z][A-Za-z\-]+(?: & [A-Z][a-z][A-Za-z\-]+| et al\.)? (?:19|20)\d{2})", str(s))
    return "; ".join(dict.fromkeys(cites)) if cites else None


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    mt = figio.load("family_member_table")
    kml = figio.load("kmer_copy_number_loci_tsol")
    vc = figio.load("variant_counts_summary")
    cons = figio.load("conservation_columns")
    cons_by = {str(r.tsol_genome_model_row): r for r in cons.itertuples()}
    esm = {str(r.unit_id): r for r in figio.load("egg_splice_selected_models_classes").itertuples()}
    named = mt[(mt.corrected_name.notna() & (mt.corrected_name != "unnamed")) | mt.published_name.notna() |
               mt.gene_id.isin(EXTRA_UNITS)]
    lib_ok = vc[(vc.row_type == "library") & vc.library.isin(A.FIVE)]
    rows_a, rows_b, rows_c = [], [], []
    for r in named.itertuples():
        loci = [x for x in str(r.module10_loci).split(";") if x]
        locus_ids = [l.split(":")[-1] for l in loci]
        nm = _name(r)
        gene = r.gene_id if not A.missing(r.gene_id) else None
        typ = r.nearest_named_type if r.named_type == "divergent_unnamed" else r.named_type
        try:
            order = sem.family_of(typ).order
        except (KeyError, ValueError):
            order = 99
        key = (1 if nm.startswith("Tsol15") else 0, order, r.named_type == "divergent_unnamed", nm, str(gene))
        label = T.Mark(nm, "unnamed") if nm == "unnamed" else nm
        gm = gene if gene else "no WBPS19 gene model"       # locus identifiers: key column only (TSV / XLSX)
        locus_key = ", ".join(locus_ids)
        if str(r.named_type).startswith("not_applicable"):
            ntype = "no FnIII unit"
            if "TSO45" in str(r.published_name):
                key = (0, sem.family_of("45W_d1").order, True, nm, str(gene))
        else:
            ntype = A.named_type_cell(r.named_type, r.nearest_named_type)
        src = SOURCE.get(str(r.model_selected_source), str(r.model_selected_source))
        mm = re.search(r"completed_from_(tsol_[a-z]+)_", str(r.model_selected))
        if mm:
            src = f"completed from {sem.ASSEMBLY[mm.group(1)].label}"
        mm = re.search(r":(5|3)prime_fragment", str(r.model_selected))
        if mm:
            src = f"{mm.group(1)}' fragment"
        evid = A.R2_EVIDENCE.get(str(r.r2_evidence_class), str(r.r2_evidence_class))
        flag = A.FRAGMENT_FLAG.get(str(r.fragment_flag), str(r.fragment_flag))
        flag = NA if flag == "none" else flag
        topo = _topology(r)
        aa = int(r.protein_length) if not A.missing(r.protein_length) else NS
        if str(r.protein_prediction_status) != "complete_protein" and aa is not NS:
            aa = T.Mark(aa, "fragment_aa")
        rows_a.append(dict(_k=key, locus=locus_key, name=label, gm=gm, ntype=ntype, model=src, evid=evid, aa=aa, flag=flag,
                           topo=topo))
        # B reads and RNA
        # HANDOVER: splice counts on the selected models -> module-06 table r2_egg_splice_selected_models_classes
        # (the source of the stage figure, fig7_stage_tsol.data_a) until the integration lead's canonical keys exist
        sel = esm.get(str(r.unit_id))
        if sel is None:
            raise AssertionError(f"{r.unit_id}: not in the selected-model egg table of the stage figure")
        egg_sel_cls = A.EGG_EVIDENCE.get(str(sel.egg_rna_evidence_selected_model), str(sel.egg_rna_evidence_selected_model))
        coding = f"{A.num(int(sel.egg_spliced_coding_unique_rep1))}/{A.num(int(sel.egg_spliced_coding_unique_rep2))}"
        utr = (f"{A.num(int(sel.egg_spliced_utr_unique_rep1))}/{A.num(int(sel.egg_spliced_utr_unique_rep2))}"
               if int(sel.n_utr_introns) > 0 else NA)
        egg_wbps = (NS if str(r.egg_rna_evidence_gene).startswith("not_measured") else
                    A.EGG_EVIDENCE.get(str(r.egg_rna_evidence_gene), str(r.egg_rna_evidence_gene)))
        dep = r.depth_ratio_median_5lib
        dep_cell = A.Fx(dep, 2) if not A.missing(dep) else NS
        if "deletion" in str(r.structural_difference):
            dep_cell = T.Mark(dep_cell, "deleted")
        kv = kml[(kml.target_id == f"LOCUS|{loci[0]}|CDS") & (kml.run_usable.astype(str) == "True")]
        k_cell = (f"{A.num(kv.estimate.min(), 2)}{A.EN}{A.num(kv.estimate.max(), 2)}" if len(kv) >= 2 else NS)
        ncod = _coding_differences(r.coding_changes_PSV)
        # published variant base on reads: coding, non-synonymous published sites of the locus seen in a library
        # HANDOVER: canonical variant counts (base quality >= 20, duplicates excluded) read from
        # r2_variant_counts_summary.tsv as team_reads_locus.md names it; a canonical key is expected
        sites = lib_ok[(lib_ok.locus.isin(loci)) & lib_ok.aa_change.notna() &
                       lib_ok.aa_change.astype(str).str.match(r"^[A-Z]\d+[A-Z]$") &
                       (lib_ok.aa_change.astype(str).str[0] != lib_ok.aa_change.astype(str).str[-1])]
        pub = NA
        if len(sites):
            fr = sites.assign(f=sites.n_alt / sites.total_ref_alt)
            seen = fr.groupby("aa_change").f.max()
            n_seen, n_all = int((seen > 0).sum()), int(len(seen))
            named_sites = sites.site_class.isin(["a_H69Y", "b_TSOL16B"])
            if named_sites.any():
                s_ = fr[named_sites]
                pub = (f"{'/'.join(sorted(s_.aa_change.unique()))}: {A.num(100 * s_.f.min(), 0)}{A.EN}"
                       f"{A.num(100 * s_.f.max(), 0)}%")
                pub = T.Mark(pub, "pub_named")
            else:
                pub = f"{n_seen}/{n_all} sites seen"
                # sites at which one library differs (published base on fewer than one read in ten there, more in
                # every other library): the TSO45-3A/5A-type case of the read team (S-035)
                if n_seen:
                    piv = fr.pivot_table(index="aa_change", columns="library", values="f")
                    tot = fr.pivot_table(index="aa_change", columns="library", values="total_ref_alt")
                    # one library with the base on fewer than one read in ten (at least 20 reads there), every
                    # other library on one read in ten or more
                    low = [s for s in piv.index if (piv.loc[s] < 0.1).sum() == 1 and (piv.loc[s] >= 0.1).sum() == 4
                           and float(tot.loc[s][piv.loc[s] < 0.1].iloc[0]) >= 20]
                    if low:
                        nk = f"differs{len(_DIFFERS)}"
                        pub = T.Mark(pub, nk)
                        _DIFFERS.append((nk, low, fr))
        rows_b.append(dict(_k=key, locus=locus_key, name=label, egg=egg_sel_cls, coding=coding, utr=utr,
                           eggw=egg_wbps, depth=dep_cell,
                           kmer=k_cell, ncod=ncod, pub=pub))
        # C published results and conservation
        c = cons_by.get(str(gene)) or cons_by.get(str(loci[0]))
        def ident(sp):
            if c is None:
                return NS
            v = getattr(c, f"{sp}_full_identity_model_vs_model")
            if A.missing(v):
                return T.Mark(NS, "no_identity") if "no_clear" not in str(getattr(c, f"{sp}_orthology_call")) else \
                    "no clear counterpart"
            return A.Fx(v, 1)
        rows_c.append(dict(_k=key, locus=locus_key, name=label,
                           pubname=(re.sub(r"\s*\(.*$", "", str(r.published_name)) if not A.missing(r.published_name)
                                    else NA),
                           imm=_refs(r.published_immunisation_reference) or (
                               "none published" if str(r.published_immunisation_result).startswith("none published")
                               else NA),
                           loc=_refs(r.published_localisation_reference) or NA,
                           tsag=ident("tsag"), tasi=ident("tasi")))
    for rows in (rows_a, rows_b, rows_c):
        rows.sort(key=lambda d: d["_k"])
    df_a = A.frame(rows_a, ["locus", "name", "gm", "ntype", "model", "evid", "aa", "flag", "topo"])
    df_b = A.frame(rows_b, ["locus", "name", "egg", "coding", "utr", "eggw", "depth", "kmer", "ncod", "pub"])
    df_c = A.frame(rows_c, ["locus", "name", "pubname", "imm", "loc", "tsag", "tasi"])
    parts = []
    for df, kw in (
            (df_a, dict(title="A. Gene model and predictions",
                        column_labels={"locus": "Locus (key)", "name": "Name", "gm": "Gene model", "ntype": "Named type",
                                       "model": "Selected model", "evid": "Evidence class", "aa": "Protein (aa)",
                                       "flag": "Fragment flag", "topo": "Predicted topology"})),
            (df_b, dict(title="B. Evidence from reads and RNA",
                        column_labels={"locus": "Locus (key)", "name": "Name",
                                       "egg": "Egg RNA evidence class, selected model",
                                       "coding": "Spliced egg fragments, coding introns (library 1/2)",
                                       "utr": "Spliced egg fragments, UTR introns (library 1/2)",
                                       "eggw": "Egg RNA evidence class, WBPS19 annotation (genome-wide scale)",
                                       "depth": "Copies by read depth", "kmer": "Copies by k-mers",
                                       "ncod": "Coding differences between copies (n)",
                                       "pub": "Published variant base on reads"})),
            (df_c, dict(title="C. Published results and conservation",
                        column_labels={"locus": "Locus (key)", "name": "Name", "pubname": "Published name",
                                       "imm": "Immunisation trial, reference", "loc": "Localisation, reference",
                                       "tsag": "Identity to the T. saginata counterpart (%)",
                                       "tasi": "Identity to the T. asiatica counterpart (%)"}))):
        d, s = A.finalize(df)
        parts.append(T.Part(df=d, cell_states=s, number_formats=A.numeric_formats(d), gene_columns=("name",),
                            hidden_columns=("locus",), **kw))
    diff_notes = []
    for nk, low, fr in _DIFFERS:
        sub = fr[fr.aa_change.isin(low)]
        parts_txt, other_f = [], []
        for lib in [x for x in A.FIVE if x in set(sub[sub.f < 0.1].library)]:
            sites = [x for x in low if float(sub[(sub.aa_change == x) & (sub.library == lib)].f.iloc[0]) < 0.1]
            g = sub[(sub.library == lib) & sub.aa_change.isin(sites)].sort_values("aa_change")
            other_f += list(sub[sub.aa_change.isin(sites) & (sub.library != lib)].f)
            parts_txt.append(f"at {', '.join(g.aa_change)} on "
                             f"{', '.join(f'{int(x)}/{int(n)}' for x, n in zip(g.n_alt, g.total_ref_alt))} fragments "
                             f"of {A.library_label(lib)}")
        diff_notes.append(T.Note(
            "The published base is " + "; ".join(parts_txt) + f", against {A.num(100 * min(other_f), 0)}{A.EN}"
            f"{A.num(100 * max(other_f), 0)}% in the other interpretable libraries at the same sites: copy content "
            "differs between the libraries at this locus.", key=nk))
    notes = [
        T.Note("Descriptive; no ranking. Named type: rule-based type of the best OAF unit ('divergent, nearest type "
               "X' for units without a named type). All family gene models are in {ref:ts_gene_models}."),
        T.Note("Unnamed model shown because the locus pair of Tsol15 is compared with it ({ref:gene_models}).",
               key="unnamed"),
        T.Note("Length of the fragment translation; not a protein prediction.", key="fragment_aa"),
        T.Note("Every topology term is a prediction; a model without a stop codon or a fragment gets no call.",
               header="topo", part="A"),
        T.Note("Class on the selected model, the scale of {ref:stage_tsol.A}: unique spliced fragments in the two "
               "stool-derived egg libraries (mostly genomic DNA) on the coding introns and the UTR introns of the "
               "selected model; a gene without spliced reads is not shown to be silent.", header="egg", part="B"),
        T.Note("Class of the WBPS19 annotated introns on the genome-wide calibrated scale of {ref:ts_egg_evidence}; it "
               "differs from the selected-model class where the selected model or its UTR introns differ from the "
               "annotation.", header="eggw", part="B"),
        T.Note("Introns in the untranslated regions of the selected model, observed in the RNA-seq reads.",
               header="utr", part="B"),
        T.Note("Median of the five interpretable libraries, copies per haploid genome (the locus of TSOL18: 4–5 "
               "complete units by the joint estimate, {ref:t_copy_number}).", header="depth", part="B"),
        T.Note("Range of the two Peruvian genotype 1 libraries (median count of assembly-unique 25-mers over the "
               "single-copy baseline); the GA IIx library is not used for locus k-mers.", header="kmer", part="B"),
        T.Note("Deleted in Peruvian genotype 1 (homozygous deletion, read depth and k-mers); the median includes "
               "the Mexican libraries.", key="deleted"),
        T.Note("Reads with the published variant base, range over the five interpretable libraries (three "
               "genotypes and the Mexican pool); base quality at least 20, duplicates excluded; counts per library "
               "and material in {ref:ts_variant_reads}. Within the genotypes where they are seen these are "
               "paralogous sequence variants.", key="pub_named"),
        T.Note("Coding published sites of the locus with the published base on at least one read in a library, of "
               "the sites counted.", header="pub", part="B"),
        T.Note("Identity of the selected T. solium model to the counterpart model; not computed for fragments.",
               key="no_identity"),
        T.Note("Reference of the published result; the quoted results, verified against the papers, are in "
               "{ref:ts_gene_models}.", header=("imm", "loc"), part="C"),
    ]
    notes += diff_notes
    T.write_table(TID, parts=parts, title=TITLE, notes=tuple(notes),
                  abbreviations="GA IIx, Illumina Genome Analyzer IIx; GPI, glycosylphosphatidylinositol; OAF, "
                                "FnIII-like oncosphere-antigen family; UTR, untranslated region")


_DIFFERS: list = []


if __name__ == "__main__":
    figio.main_guard(main, TID)
