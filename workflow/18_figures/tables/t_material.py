"""t_material - Taenia solium material: assemblies, genomic libraries and RNA-seq libraries.

Three grids with their own columns (A-099, S-030, S-013):
  A  assemblies (consistency_rules section 2 order): genotype, accessions, size, sequences, N50, BUSCO, the reads
     each was built from, non-independence;
  B  genomic libraries, one spanner row per genotype (fixed library order; the Zambian genomic run last): run,
     material as the source states it, BioSample and BioProject, instrument and reads, bases, single-copy depth with
     its bootstrap interval, host reads, what the library is used for; the genotype-assignment note (S-030) and the
     note on the Zambian genomic run (S-013) are lettered notes;
  C  RNA-seq libraries by stage group, one spanner row per study (stage order of section 5), and the EST libraries.

Inputs (registry): public_data_accessions (the generated S3-25 accession table), reads_provenance, sample_baselines,
collapsed_summary, rnaseq_samples, assembly_completeness_tsol, published_variant_read_support (which libraries carry read
counts at variant sites: a column <run>_q0_depth with reads; the source of Fig 1C and Table S13, incl. the two Zambian
egg libraries), tsol18_locus_variants (asserted to name the same genomic libraries). Membership-independent.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib as T  # noqa: E402
import textlib  # noqa: E402

KEY = "t_material"
TID = T.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Taenia solium material: assemblies, genomic libraries and RNA-seq libraries"


def _compress(runs: list[str]) -> str:
    """'SRR1, SRR2, SRR3, SRR7' -> 'SRR1–SRR3, SRR7' (consecutive run numbers joined by an en dash)"""
    keyed = sorted(runs, key=lambda r: (re.sub(r"\d+$", "", r), int(re.search(r"(\d+)$", r).group(1))))
    out, start, prev = [], None, None
    for r in keyed:
        n = int(re.search(r"(\d+)$", r).group(1))
        if prev is not None and n == int(re.search(r"(\d+)$", prev).group(1)) + 1:
            prev = r
            continue
        if start is not None:
            out.append(start if start == prev else f"{start}{A.EN}{prev}")
        start = prev = r
    out.append(start if start == prev else f"{start}{A.EN}{prev}")
    return ", ".join(out)


def _host_pct(text: str):
    m = re.search(r"fraction of all read(?: pair)?s: pig ([\d.]+), human ([\d.]+)", str(text))
    return None if not m else 100 * (float(m.group(1)) + float(m.group(2)))


def _read_lengths(text: str, layout: str) -> str:
    means = [float(x) for x in re.findall(r"mean=([\d.]+)", str(text))]
    if not means:
        raise ValueError(f"no read length in {text!r}")
    if layout == "PAIRED" and len(means) == 2:
        a, b = (round(x) for x in means)
        return f"paired, 2 × {a} nt" if a == b else f"paired, {a} + {b} nt"
    return f"single, mean {A.num(means[0])} nt"


def _insert(nominal, measured) -> str:
    parts = []
    if str(nominal).strip().isdigit():
        parts.append(f"nominal insert {A.num(float(nominal))} bp")
    m = re.match(r"median (\d+)", str(measured))
    if m:
        parts.append(f"measured insert median {A.num(float(m.group(1)))} bp")
    return "; ".join(parts)


# material as the source states it: each statement must be backed by the quoted source text (checked here)
_MATERIAL_RULES = [
    ("cysticerci from a single infected pig", "cysticerci from one infected pig (BioSample); the number of cysts "
                                              "pooled is not stated"),
    ("Individual cysticerci (cysts) were recovered from a single, naturally infected pig",
     "publication: cysticerci from one naturally infected pig, DNA of the cysts pooled; the BioSample describes a "
     "tapeworm from a human host (conflicting records)"),
    ("Whole genomic DNA was isolated from T. solium proglottids", "proglottids of a tapeworm expelled after "
                                                                   "treatment of a carrier (publication); one or "
                                                                   "several proglottids not stated"),
]
_MATERIAL_454_PERU = ("454 sequencing was done only on the Puno proglottid",
                      "publication: one tapeworm segment (gravid proglottid) for the 454 data; SRA title and "
                      "BioSample give conflicting origins")


def _material(run: str, prov) -> str:
    text = " ".join(str(prov[c]) for c in ("material_per_publication", "isolate_as_labelled", "conflicts"))
    if sem.LIBRARY[run].genotype == "peru_2":
        key, words = _MATERIAL_454_PERU
        if key not in text:
            raise ValueError(f"{run}: expected source statement {key!r} not found")
        return words
    for key, words in _MATERIAL_RULES:
        if key in text:
            return words
    raise ValueError(f"{run}: no material rule matches the source text")


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    acc = figio.load("public_data_accessions", dtype=str, keep_default_na=False)
    prov = figio.load("reads_provenance").set_index("run")
    base = figio.load("sample_baselines").set_index("sample_id")
    coll = figio.load("collapsed_summary").set_index("sample_id")
    rna = figio.load("rnaseq_samples")
    comp = figio.load("assembly_completeness_tsol")
    var = figio.load("tsol18_locus_variants")
    pvs = figio.load("published_variant_read_support", low_memory=False)
    zam = figio.load("zambia_library_characterisation")
    tsol = acc[acc.organism == "Taenia solium"]

    # ------------------------------------------------------------------ A assemblies
    odb = comp[comp.lineage == "metazoa_odb10"].set_index("genome")
    mex_runs = [a for a in A.GENOMIC if sem.LIBRARY[a].genotype.startswith("mex")]
    cited = sorted({m for r in mex_runs for m in re.findall(r"cite (PRJNA\d+)", str(prov.loc[r, "conflicts"]))})
    rows_a = []
    for tag in sem.ASSEMBLY_ORDER:
        a = sem.ASSEMBLY[tag]
        note = [s.strip() for s in a.note.split(";")]
        c = odb.loc[tag]
        if tag == "tsol_wbps":
            arow = tsol[(tsol.data_type == "genome_assembly") & (tsol.database == "WormBase ParaSite")].iloc[0]
            accs = f"BioProject {arow.accession}" + (f"; publication: {', '.join(cited)}" if cited else "")
            accs = T.Mark(accs, "bioproject") if cited else accs
            genotype = note[1]
            indep = note[0]
        else:
            arow = tsol[(tsol.data_type == "genome_assembly") & (tsol.accession == a.label)].iloc[0]
            bp, bs = arow.secondary_accession.split(";")[:2]
            accs = f"BioProject {bp}; BioSample {bs}"
            genotype = note[0] if tag != "tsol_mex" else "Mexican reference genotype"
            indep = (f"not independent of {sem.ASSEMBLY[sem.ASSEMBLY_ORDER[2]].label}"
                     if "not independent of the third" in a.note else NA)
        key = "WBPS19" if tag == "tsol_wbps" else a.label
        from_runs = [r for r in A.GENOMIC if key in str(prov.loc[r, "assembly_linked"])]
        rows_a.append(dict(assembly=a.label, genotype=genotype, accessions=accs,
                           size=A.Fx(c.total_bp / 1e6, 1), nseq=int(c.n_sequences), n50=A.Fx(c.n50 / 1e3, 1),
                           busco=A.Fx(c.complete_pct, 1), reads=", ".join(from_runs) if from_runs else NS,
                           note=indep))
    df_a = A.frame(rows_a, ["assembly", "genotype", "accessions", "size", "nseq", "n50", "busco", "reads", "note"])

    # ------------------------------------------------------------------ B genomic libraries
    var_libs = {a for a in A.LIBRARIES if f"{a}_q0_depth" in pvs.columns
                and (pd.to_numeric(pvs[f"{a}_q0_depth"], errors="coerce") > 0).any()}
    A.check(set(var["library"].astype(str)) == {a for a in A.GENOMIC if a in var_libs},
            f"read counts at variant sites: tsol18_locus_variants {sorted(set(var['library'].astype(str)))} vs "
            f"published_variant_read_support {sorted(var_libs)}")
    # HANDOVER: the 29-fold TSOL18 unit excess of the Zambian genomic run read from
    # r2_zambia_library_characterisation.tsv (summary row); a canonical key is expected
    zrow = zam[(zam.library == "SRR14668031") & (zam.row_type == "summary") &
               (zam.region_id == "TSOL18 unit body (non-genic) depth / BUSCO CDS depth")]
    if len(zrow) != 1:
        raise ValueError("Zambian genomic run: TSOL18 unit-body ratio not found")
    zam_x = float(zrow.iloc[0].summary_value)
    rows_b = []
    for run in A.GENOMIC:
        lib = sem.LIBRARY[run]
        p = prov.loc[run]
        b = base.loc[run]
        seq = f"{p.instrument}; {_read_lengths(p.read_lengths_measured, p.library_layout)}"
        ins = _insert(p.insert_size_nominal, p.insert_size_measured)
        usable = b.usable_for_depth
        A.check(str(usable) in ("True", "False") and (str(usable) == "True") == lib.usable_for_depth
                or str(usable) not in ("True", "False") and not lib.usable_for_depth,
                f"{run}: usable_for_depth in sample_baselines ({usable}) differs from consistency_rules")
        uses = []
        if str(usable) == "True":
            uses.append("read depth" + (" (GC-linked excess at the TSOL18 locus)" if lib.note.startswith("GC-linked")
                                        else ""))
        if run in var_libs:
            uses.append("read counts at variant sites")
        linked = re.findall(r"GCA_\d+\.\d", str(p.assembly_linked))
        built = [x for x in sem.ASSEMBLY_ORDER if sem.ASSEMBLY[x].label in linked]
        if "WBPS19" in str(p.assembly_linked):
            built = ["tsol_wbps"] + [x for x in built if x != "tsol_wbps"]
        if built:
            uses.append("assemblies " + ", ".join(sem.ASSEMBLY[x].label for x in built))
        why_not = ""
        if str(usable) == "False":
            why_not = "single-copy depth too low for depth"
        elif str(usable) not in ("True", "False"):
            why_not = str(usable).replace("ratios reported; ", "")
        run_cell = T.Mark(run, "zambia") if lib.genotype == "zambia" else run
        rows_b.append(dict(genotype=lib.genotype_label, library=lib.label.split(", ", 1)[1] if ", " in lib.label
                           else lib.label, run=run_cell, material=_material(run, p),
                           sample=f"BioSample {p.biosample}; BioProject {p.bioproject}",
                           reads=seq + (f"; {ins}" if ins else ""), bases=A.Fx(p.bases / 1e9, 1),
                           depth=f"{A.num(b.baseline_all, 2)}\n({A.num(b.baseline_all_boot_lo, 2)}{A.EN}"
                                 f"{A.num(b.baseline_all_boot_hi, 2)})",
                           host=A.fx(_host_pct(p.host_dna_measured), 2),
                           used="; ".join(uses) + (f"; not used for depth: {why_not}" if why_not else "")))
    df_b = A.frame(rows_b, ["genotype", "library", "run", "material", "sample", "reads", "bases", "depth", "host",
                            "used"])

    # ------------------------------------------------------------------ C RNA-seq and EST libraries
    inc = rna[rna.included == "yes"]
    rows_c = []
    for sg in sem.stages("tsol"):
        g = inc[inc.stage_group == sg.value]
        if g.empty:
            raise ValueError(f"no included RNA-seq run for stage group {sg.value}")
        runs = sorted(g.run)
        papers = "; ".join(sorted({textlib.study_name(x) for x in g.paper}))   # the one study form (registry)
        accs = (f"BioProject {', '.join(sorted(set(g.bioproject)))}; GEO {', '.join(sorted(set(g.geo_series)))}; "
                f"runs {_compress(runs)}")
        rl = g.read_length.astype(float)
        rls = A.num(rl.min()) if round(rl.min()) == round(rl.max()) else f"{A.num(rl.min())}{A.EN}{A.num(rl.max())}"
        seq = (f"{'; '.join(sorted(set(g.instrument)))}; paired, mean {rls} nt; "
               f"{'; '.join(sorted(set(g.library_prep))).replace(' depletion', ' removal')}")
        host = "; ".join(sorted({re.sub(r"\bnon-?cultured\b", "not cultured", str(x)) for x in g.stage_tissue})) + \
            "; host: " + "; ".join(
            sorted({re.sub(r";\s*cultured in vitro.*$", "", str(h)).strip() for h in g.host_source}))
        name = sg.label
        egg_libs = [a for a in A.LIBRARIES if sem.LIBRARY[a].kind == "rna" and a in set(g.run)]
        if egg_libs:
            name = T.Mark(name, "egg")
        notes = []
        if (g.pairing_unit.notna() & (g.pairing_unit_verified.astype(str) == "no")).any():
            notes.append("scolex and bladder-wall libraries come from the same three cysts; the pairing is not "
                         "stated in the records")
        if g["flags"].astype(str).str.contains("pools RNA of 4 cysts").any():
            notes.append("each library pools four cysts")
        if egg_libs:
            notes.append("read counts at variant sites: " + ", ".join(A.library_label(a) for a in egg_libs))
        rows_c.append(dict(study=papers, stage=name, n=len(g), material=host, accessions=accs, reads=seq,
                           note="; ".join(notes) if notes else NA))
    est = tsol[tsol.data_type == "est_library"]
    n_est = est.n_records.astype(int).sum()
    stages = est.used_for.str.extract(r"support\): (\w+)")[0].value_counts()
    rows_c.append(dict(study="Expressed sequence tags (dbEST)", stage="dbEST libraries", n=len(est),
                       material="stage as labelled in dbEST: " + "; ".join(f"{k} {v} libraries" for k, v in stages.items()),
                       accessions=f"BioSamples {', '.join(sorted(est.accession))}",
                       reads=f"Sanger; {A.num(n_est)} sequences", note=NA))
    df_c = A.frame(rows_c, ["study", "stage", "n", "material", "accessions", "reads", "note"])

    n_sc = int(base.n_busco10_single.iloc[0])
    dates = tsol[tsol.data_type.isin(["genomic_run", "genome_assembly"]) & (tsol.retrieval_date != "")].retrieval_date
    d0, d1 = dates.str[:10].min(), dates.str[:10].max()
    parts = []
    for df, kw in (
            (df_a, dict(title="A. Assemblies",
                        column_labels={"assembly": "Assembly", "genotype": "Genotype", "accessions": "Accessions",
                                       "size": "Size (Mb)", "nseq": "Sequences (n)", "n50": "N50 (kb)",
                                       "busco": "BUSCO complete (%)", "reads": "Built from the runs",
                                       "note": "Independence"})),
            (df_b, dict(title="B. Genomic libraries", group_column="genotype",
                        column_labels={"genotype": "Genotype", "library": "Library", "run": "Run",
                                       "material": "Material as the source states it",
                                       "sample": "BioSample; BioProject", "reads": "Instrument; reads; insert",
                                       "bases": "Bases (Gb)", "depth": "Single-copy depth (reads per base)",
                                       "host": "Host reads (%)", "used": "Used for"})),
            (df_c, dict(title="C. RNA-seq and EST libraries", group_column="study",
                        column_labels={"study": "Study", "stage": "Stage group", "n": "Libraries (n)",
                                       "material": "Material and host", "accessions": "Accessions",
                                       "reads": "Instrument; reads; library preparation", "note": "Note"}))):
        d, s = A.finalize(df)
        parts.append(T.Part(df=d, cell_states=s, number_formats=A.numeric_formats(d), **kw))
    notes = (
        T.Note("Genotype labels follow the reads, not the records: libraries of one genotype carry the same "
               "homozygous bases at sites where the Mexican and Peruvian Illumina libraries are homozygous for "
               "different bases, and the 454 GS20 library carries both bases at such sites (a pool) "
               "({ref:ts_genotypes}); the three Mexican libraries share one BioSample. 'Mexican' and 'Peruvian' name "
               "genotypes by the accession; the provenance of the Peruvian material cannot be verified.",
               header="genotype", part="A"),
        T.Note("Mean read depth over the coding sequence of "
               f"{A.num(n_sc)} single-copy genes (BUSCO metazoa odb10 set); second line: 95% bootstrap interval "
               "over genes. The five libraries used for read depth are the 'five interpretable libraries'; Mexican "
               "genotype A, GA IIx and the two Peruvian genotype 1 HiSeq libraries are the 'three Illumina "
               "libraries'.", header="depth", part="B"),
        T.Note("Share of all reads (or read pairs) assigned to pig or human, from a sample of the reads not mapped "
               "to the T. solium assembly.", header="host", part="B"),
        T.Note(f"The TSOL18 unit of this run is at {A.num(zam_x)} times its single-copy depth, which is not "
               "explained; its count at the Y69 site shows only that Y69 is not at the fraction seen in the three "
               "genotypes with usable depth.", key="zambia"),
        T.Note("Stool-derived eggs; the libraries contain the oncosphere and mostly genomic DNA. No oncosphere or "
               "adult RNA-seq of T. solium exists in the public archives; the genotype of the RNA-seq material was "
               "not determined.", key="egg"),
    )
    if cited:
        notes += (T.Note("BioProject cited by the genome publication; it holds no runs.", key="bioproject"),)
    gen = (f"SRA, ENA, GenBank and WormBase ParaSite records retrieved between {d0} and {d1}.",)
    T.write_table(TID, parts=parts, title=TITLE, footnotes=gen, notes=notes,
                  abbreviations="GA IIx, Illumina Genome Analyzer IIx; EST, expressed sequence tag; GEO, Gene "
                                "Expression Omnibus; N50, length such that sequences of at least this length hold "
                                "half of the assembly; BUSCO, benchmarking universal single-copy orthologues")


if __name__ == "__main__":
    figio.main_guard(main, TID)
