"""The ONE name registry of the paper: every class name that figures, legends and tables print.

Pure data plus `check()`; imports nothing but the standard library, so `textlib`, `tablelib` and the legend builder
can use it without matplotlib (`import figstyle.names` works when matplotlib is not installed: figstyle/__init__.py
then loads only the pure-data modules). `figstyle.semantics` builds its registries (colours, markers) from the
names defined here; nothing else spells a class name.

Forms per class (STYLE_AMENDMENTS.md section 13):
    label     display name of consistency_rules (direct labels, row labels, tables)
    short     short form for axes and narrow columns
    long      long form for keys and the first use in a caption
    key       the key (legend) entry: ONE entry per colour ("45W/Tso31 type", "EG95/oncB type"); classes that share a
              colour are told apart by direct labels, never by two identical swatches

    names.family("onca").long     -> 'oncA-like FnIII group'
    names.key_label("tso31")      -> '45W/Tso31 type'
    names.check("45W or Tso31 type")  -> ['names: "45W or Tso31 type" ... write "45W/Tso31 type"']
"""
from __future__ import annotations

import re
from dataclasses import dataclass

# ============================================================================================ species groups
GROUPS: dict[str, str] = {
    "taenia": "Taenia", "taeniidae_other": "other Taeniidae", "cestode_other": "other cestodes",
    "trematode": "trematodes and monogeneans", "freeliving": "free-living flatworms", "outgroup": "outgroups",
    "host": "hosts",
}

# ================================================================================================== species
# key, full name, group, pipeline tags, flags (consistency_rules section 1, in that order)
SPECIES_ROWS: list[tuple[str, str, str, tuple, dict]] = [
    ("tsol", "Taenia solium", "taenia", ("tsol_wbps", "tsol_gb", "tsol_mex", "tsol_hua", "tsol_pun", "tsol"),
     dict(focal=True)),
    ("tsag", "Taenia saginata", "taenia", ("tsag",), {}),
    ("tasi", "Taenia asiatica", "taenia", ("tasi",), {}),
    ("tmul", "Taenia multiceps", "taenia", ("tmul",), dict(note="reference for array positions")),
    ("tovi", "Taenia ovis", "taenia", ("tovi",), dict(note="published sequences only")),
    ("thyd", "Taenia hydatigena", "taenia", ("thyd",), dict(note="genome search only; no totals shown")),
    ("tpis", "Taenia pisiformis", "taenia", ("tpis",), dict(note="genome search only")),
    ("tcra", "Taenia crassiceps", "taenia", ("tcra",), {}),
    ("htae", "Hydatigera taeniaeformis", "taeniidae_other", ("htae",), {}),
    ("emul", "Echinococcus multilocularis", "taeniidae_other", ("emul",), {}),
    ("egra", "Echinococcus granulosus", "taeniidae_other", ("egra",), {}),
    ("hmic", "Hymenolepis microstoma", "cestode_other", ("hmic",), {}),
    ("hdim", "Hymenolepis diminuta", "cestode_other", ("hdim", "hdim_wbps"), {}),
    ("hnan", "Hymenolepis nana", "cestode_other", ("hnan",), {}),
    ("dcan", "Dipylidium caninum", "cestode_other", ("dcan",),
     dict(note="always with the mark 'after removal of 659 contigs of T. multiceps sequence'")),
    ("mexp", "Moniezia expansa", "cestode_other", ("mexp",), {}),
    ("mcor", "Mesocestoides corti", "cestode_other", ("mcor",), dict(note="carries the third state 'undecided'")),
    ("ssol", "Schistocephalus solidus", "cestode_other", ("ssol",), {}),
    ("sman", "Schistosoma mansoni", "trematode", ("sman",), {}),
    ("fhep", "Fasciola hepatica", "trematode", ("fhep",), dict(heldout=True)),
    ("gsal", "Gyrodactylus salaris", "trematode", ("gsal",), dict(heldout=True, note="monogenean")),
    ("smed", "Schmidtea mediterranea", "freeliving", ("smed",), {}),
    ("mlig", "Macrostomum lignano", "freeliving", ("mlig",), {}),
    ("ctel", "Capitella teleta", "outgroup", ("ctel",), dict(heldout=True)),
    ("lgig", "Lottia gigantea", "outgroup", ("lgig",), dict(heldout=True)),
    ("mgig", "Magallana gigas", "outgroup", ("mgig",), dict(heldout=True)),
    ("hsap", "Homo sapiens", "host", ("hsap",), dict(note="methodological control only")),
    ("sscr", "Sus scrofa", "host", ("sscr",), dict(note="methodological control only")),
]
FOCAL = "tsol"


def species_short(full: str) -> str:
    """lead's ruling L1: only Taenia and Echinococcus are abbreviated ('T. solium'); every other genus in full"""
    genus, rest = full.split(" ", 1)
    return f"{genus[0]}. {rest}" if genus in ("Taenia", "Echinococcus") else full


SPECIES_FULL = {k: full for k, full, *_ in SPECIES_ROWS}
SPECIES_SHORT = {k: species_short(full) for k, full in SPECIES_FULL.items()}
_SPECIES_ALIAS: dict[str, str] = {}
for _k, _full, _g, _tags, _f in SPECIES_ROWS:
    for _t in (_k, *_tags, _full.lower(), species_short(_full).lower()):
        _SPECIES_ALIAS[_t] = _k


def species_key(tag_or_name: str) -> str:
    """registry key of a pipeline tag or a full / short species name; KeyError otherwise"""
    k = _SPECIES_ALIAS.get(str(tag_or_name)) or _SPECIES_ALIAS.get(str(tag_or_name).strip().lower())
    if k is None:
        raise KeyError(f"unknown species {tag_or_name!r}")
    return k


# =========================================================================================== family types


@dataclass(frozen=True)
class Name:
    key: str
    label: str      # display name (consistency_rules section 3)
    short: str      # axes, narrow columns
    long: str       # keys, first use in a caption
    key_label: str  # the one key entry of the class's colour


_PAIR_45W = "45W/Tso31 type"
_PAIR_EG95 = "EG95/oncB type"
FAMILY: dict[str, Name] = {n.key: n for n in (
    Name("18k", "18K type", "18K", "18K type (TSOL18, To18, Tm18, TSA-18)", "18K type"),
    Name("16k", "16K type", "16K", "16K type (TSOL16, To16, Tm16, TSA16)", "16K type"),
    Name("45w", "45W type", "45W", "45W type (TSOL45 / TSO45, To45W, TSA-9)", _PAIR_45W),
    Name("tso31", "Tso31 type", "Tso31", "Tso31 type", _PAIR_45W),
    Name("eg95", "EG95 type", "EG95", "EG95 type (EG95, EM95)", _PAIR_EG95),
    Name("oncb", "oncB type", "oncB", "oncB type", _PAIR_EG95),
    Name("oaf", "OAF, unnamed", "OAF", "OAF unit or gene model without a named type", "OAF, unnamed"),
    Name("mixed", "mixed", "mixed", "OAF and oncA-like units in one gene model", "mixed"),
    Name("onca", "oncA-like", "oncA-like", "oncA-like FnIII group", "oncA-like FnIII group"),
    Name("generic", "generic FnIII", "generic FnIII", "generic FnIII unit", "generic FnIII"),
    Name("unassigned", "unassigned", "unassigned", "unit below the floor or within the margin", "unassigned"),
    Name("undecided", "undecided", "undecided", "undecided by sequence and by predicted structure", "undecided"),
)}
FAMILY_ORDER = list(FAMILY)
GROUP_NAMES = {"oaf": "FnIII-like oncosphere-antigen family (OAF)", "onca": "oncA-like FnIII group"}


def family(key: str) -> Name:
    return FAMILY[key]


def key_label(key: str) -> str:
    """the key entry of a family class (pairs that share a colour have one entry)"""
    if key.startswith("divergent_"):
        return divergent_label(key.split("_", 1)[1])
    return FAMILY[key].key_label


def divergent_label(type_key: str) -> str:
    return f"divergent, nearest type {FAMILY[type_key].short}"


# ==================================================================================== libraries, genotypes
GENOTYPES: dict[str, str] = {
    "mex_ref": "Mexican reference genotype", "mex_a": "Mexican genotype A", "mex_pool": "Mexican pool",
    "peru_1": "Peruvian genotype 1", "peru_2": "Peruvian genotype 2", "zambia": "Zambian material",
}
# accession -> (display label, genotype key, platform label)
LIBRARIES: dict[str, tuple[str, str, str]] = {
    "SRR522869": ("Mexican reference genotype, 454 Titanium", "mex_ref", "454 Titanium"),
    "SRR524725": ("Mexican genotype A, GA IIx", "mex_a", "GA IIx"),
    "SRR522868": ("Mexican pool, 454 GS20", "mex_pool", "454 GS20"),
    "SRR646564": ("Peruvian genotype 1, HiSeq paired-end", "peru_1", "HiSeq paired-end"),
    "SRR650708": ("Peruvian genotype 1, HiSeq mate-pair", "peru_1", "HiSeq mate-pair"),
    "SRR644531": ("Peruvian genotype 2, 454", "peru_2", "454"),
    "SRR14668031": ("Zambian genomic run", "zambia", "genomic run"),
    "SRR14668032": ("Zambian egg library 1", "zambia", "egg library 1"),
    "SRR14668033": ("Zambian egg library 2", "zambia", "egg library 2"),
}
LIBRARY_SETS = {"five": "five interpretable libraries", "three": "three Illumina libraries"}
ASSEMBLIES: dict[str, str] = {"tsol_wbps": "WBPS19 (PRJNA170813)", "tsol_mex": "GCA_001870725.1",
                              "tsol_hua": "GCA_002082475.1", "tsol_pun": "GCA_002221735.1"}

# ================================================================================================== stages
STAGE_LEVELS = {"egg": "egg", "oncosphere": "oncosphere", "metacestode": "metacestode", "adult": "adult"}
# file value, display label (word-exact, consistency_rules section 5), stage level, note
TSOL_STAGES: list[tuple[str, str, str, str]] = [
    ("egg", "egg, stool-derived", "egg", "contains the oncosphere; mostly genomic DNA"),
    ("cyst_noncultured", "cysticercus, not cultured", "metacestode", ""),
    ("cyst_activated_6h_nonevaginated", "cysticercus, 6 h in culture, not evaginated", "metacestode", ""),
    ("cyst_evaginated_24-48h", "cysticercus, evaginated, 24–48 h", "metacestode", ""),
    ("cyst_evaginated_120h", "cysticercus, evaginated, 120 h", "metacestode", ""),
    ("vesicular_cyst_bladderwall", "vesicular cyst, bladder wall", "metacestode", ""),
    ("scolex", "scolex", "metacestode", ""),
    ("racemose_cyst_bladderwall", "racemose cyst, bladder wall", "metacestode", ""),
    ("cyst_noncultured_china", "cysticercus, not cultured, second study", "metacestode", "labelled by its study"),
]
COMPARATOR_STAGES: dict[str, list[tuple[str, str, str]]] = {
    "tmul": [("oncosphere", "hatched oncospheres", "oncosphere"), ("protoscolex", "protoscolex", "metacestode"),
             ("cyst_wall", "cyst wall", "metacestode"), ("adult_scolex_neck", "adult, scolex and neck", "adult"),
             ("adult_immature_mature_proglottids", "adult, immature and mature segments", "adult"),
             ("adult_gravid_proglottids", "adult, gravid segments (contains eggs)", "adult"),
             ("adult_whole", "whole adult (contains eggs)", "adult")],
    "emul": [("oncosphere_nonactivated", "non-activated oncospheres", "oncosphere"),
             ("oncosphere_activated", "activated oncospheres", "oncosphere"),
             ("metacestode_cultured", "metacestode, cultured", "metacestode"),
             ("metacestode_4wk_in_vivo", "metacestode, 4 weeks in vivo (excluded run)", "metacestode")],
    "egra": [("oncosphere_activated", "activated oncospheres", "oncosphere"), ("adult", "adult", "adult")],
    # not in consistency_rules section 5 (logged in figures/DEVIATIONS.md)
    "hmic": [("oncosphere_in_egg", "oncospheres in eggs", "oncosphere"), ("cysticercoid", "cysticercoid", "metacestode"),
             ("adult", "adult", "adult")],
}

# ============================================================================================ other classes
EGG_EVIDENCE = {"spliced_replicated_strong": "spliced, both libraries, strong",
                "spliced_replicated": "spliced, both libraries", "spliced_one_library": "spliced, one library",
                "no_spliced_read_multiexon": "no spliced read",
                "not_assessable_single_exon": "single exon, not assessable"}
MODEL_EVIDENCE = {"RNA_supported": "RNA-supported", "RNA_partially_supported": "RNA-supported in part",
                  "contradicted_by_RNA": "contradicted by RNA", "homology_only": "homology only",
                  "not_assessable_single_exon": "single exon, not assessable"}
JUNCTION = {"head_to_tail": "head-to-tail", "unit_to_flank": "unit-to-flank", "inverted": "inverted flank-unit",
            "other_contig": "to another contig", "unassembled": "to unassembled sequence"}
READ_TYPE = {"reference_type": "reference-type base", "variant": "published-variant base"}
METHOD = {"depth": "read depth", "kmer": "k-mers"}
STAGE_CALL = {"onc_enriched": "oncosphere-enriched", "onc_expressed": "expressed in oncospheres, not enriched",
              "other_stage": "maximal in another stage", "not_expressed": "not expressed"}
CELL = {"zero": "0 = measured zero", "not_detected": "not detected", "not_assessed": "not assessed",
        "not_applicable": "not applicable"}
MODEL_STYLE = {"supported": "model supported by spliced reads", "rival": "rival model"}

# ============================================================================== adhesion-domain families (A-096)
# ONE display name per family (figures S18, S20 and Table S19); the configuration label stays in the data tables
ADHESION_FAMILIES: dict[str, str] = {
    "taeniid_onco_antigen": "OAF", "oncA_like_FnIII_group": "oncA-like FnIII group",
    "protocadherin": "protocadherins", "cadherin": "cadherins", "integrin": "integrins", "selectin": "selectins",
    "adhesion_gpcr": "adhesion GPCRs", "icam": "ICAM N-terminal domain proteins", "claudin": "claudins",
    "laminin": "laminins", "fibronectin_matrix": "fibronectin type I proteins", "aggrecan_link": "link-module proteins",
    "galectin": "galectins", "lectin_ctype": "C-type lectin-like proteins",
    "prok_invasin_intimin": "prokaryotic invasin/intimin family",
    "prok_adhesin": "bacterial fimbrial, TAA, MSCRAMM, FadA domains", "collagen": "collagens",
    "alpha_catulin": "alpha-catulin", "catenin": "catenins", "vinculin_talin": "vinculin and talin",
    "tsp1": "TSP1-repeat proteins", "cub": "CUB-domain proteins", "ldla": "LDL-receptor class A proteins",
    "vwa": "VWA-domain proteins", "igsf": "Ig-superfamily proteins", "fn3": "FnIII-domain proteins",
    "fn3_excl_onco_antigen": "FnIII-domain proteins without OAF units", "egf": "EGF-like domain proteins",
    "cam_named": "CAM proteins (by name)", "lectin_other": "other lectins (by name)",
    "dystrophin": "dystrophin and spectrin repeats", "vimentin": "vimentin", "ph_domain": "PH-domain proteins",
}


def adhesion_family(family_id: str) -> str:
    """the one display name of an adhesion-domain family; KeyError for an unregistered id"""
    if family_id not in ADHESION_FAMILIES:
        raise KeyError(f"adhesion family {family_id!r} has no display name in figstyle.names.ADHESION_FAMILIES")
    return ADHESION_FAMILIES[family_id]


# =================================================================================================== studies
STUDIES_TSV = __import__("pathlib").Path(__file__).resolve().parent / "data" / "studies.tsv"


def studies() -> dict[str, str]:
    """{study code: display form} of figstyle/data/studies.tsv ('Sadlowski2021_egg' -> 'Sadlowski et al. 2021')"""
    import csv as _csv
    if not STUDIES_TSV.exists():
        return {}
    with open(STUDIES_TSV, newline="") as fh:
        rows = _csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        return {r["study_code"].strip(): r["display"].strip() for r in rows if r.get("study_code")}


def study(key: str) -> str:
    """the one display form of an RNA-seq study, by code or by a prefix of it ('Sadlowski2021' -> 'Sadlowski et al.
    2021'); the same table as textlib.study_name (tables, legends). KeyError for an unregistered study"""
    st = studies()
    k = str(key).strip()
    if k in st:
        return st[k]
    hits = {v for c, v in st.items() if c.startswith(k) or k.startswith(c)}
    if len(hits) == 1:
        return hits.pop()
    raise KeyError(f"study {key!r} is not in figstyle/data/studies.tsv" if not hits else
                   f"study {key!r} is ambiguous: {sorted(hits)}")


def _study_variants() -> list[tuple[re.Pattern, str]]:
    """'Author YEAR' (or 'Author (YEAR)', 'Author, YEAR') where the registry writes 'Author et al. YEAR'"""
    out = []
    for disp in set(studies().values()):
        m = re.match(r"^(.+?) et al\. (\d{4})$", disp)
        if m:
            out.append((re.compile(rf"\b{re.escape(m.group(1))}(?! et al\.)[,]?\s*\(?{m.group(2)}\b"), disp))
    return out


# ======================================================================== reference lines, axes, fractions
# ONE name per reference line (art editor section 5; consistency_rules section 4 "collapse threshold at 1.5")
REFERENCE_LINES: dict[str, str] = {
    "single_copy": "single-copy depth", "collapse": "collapse threshold", "one_in_five": "1 in 5",
    "one_in_four": "1 in 4", "chosen_k": "chosen k", "rule_floor": "rule floor",
    "single_copy_range": "range of single-copy controls",
}
# the two fixed axis wordings for copy number (consistency_rules section 6; A-013)
COPY_AXES: dict[str, str] = {"copies": "Copies per haploid genome", "depth": "Depth relative to single-copy depth"}
# WP-4 (2026-12-13, additive): the per-locus RATIO of read-based to assembled copies is not a copy number per genome;
# science review S-004 asks for exactly this axis title (s_xsp_copy_number B). Registered, so the copy-axis lint
# accepts it; it never replaces one of the two copy-number wordings.
COPY_AXES["ratio"] = "Read copies per assembled copy"
NO_MARKER_RULE = "no marker: fewer than 20 reads"


def frac(k: int, n: int) -> str:
    """read fraction as text: 'k/n' without spaces, thousands comma (A-012)"""
    return f"{int(k):,}/{int(n):,}"


# ============================================================================================ the check
# (regex, registry form) pairs: spellings that name a registered class in a non-registry way
_VARIANTS: list[tuple[str, str]] = [
    # teal and plum pairs (A-007)
    (r"\b45W(?: d[12])? (?:or|and|\+) Tso31(?: d[12])? types?(?:\(s\))?|\b45W d2 and Tso31\b", _PAIR_45W),
    (r"\bEG95 (?:or|and|\+) oncB types?(?:\(s\))?", _PAIR_EG95),
    # oncA-like group (long form for keys, short form on axes; nothing in between)
    (r"\boncA-like (?:FnIII )?(?:units? )?family\b|\boncA-like FnIII(?! group)\b|\boncA like\b", "oncA-like FnIII group"),
    # copy-number axis wordings (A-013)
    (r"(?i)\bcopies relative to single-copy depth\b|\bdepth relative to single copy\b(?!-)",
     "Copies per haploid genome / Depth relative to single-copy depth"),
    # reference-line labels (one name per line)
    (r"\b1 copy in [45]\b", "1 in 4 / 1 in 5"),
    (r"\bchosen K\b", "chosen k"),
    (r"(?i)\bfrozen (?:rule|margin|floor)\b", "rule used in this study / rule floor"),
    # stage vocabulary (A-086)
    (r"(?i)\bnon-?cultured cysts?\b|\bcyst(?:icercus)?,? non-?cultured\b", "cysticercus, not cultured"),
    # published antigen names with an underscore (A-009)
    (r"\b(?:EG95|EM95|TSOL18|TSOL16|Tso31)_\d+\b", "the published name with a hyphen (EG95-1)"),
    # library names
    (r"\bGA-?II ?x\b(?<!GA IIx)|\bGAIIx\b|\bHiseq\b|\bHISEQ\b", "GA IIx / HiSeq"),
    # adhesion-domain families: the long configuration forms and the old short forms (A-096)
    (r"\bThrombospondin type-1 repeat(?: \(TSR\))? proteins\b|\bTSP1 repeat\b(?!-)", "TSP1-repeat proteins"),
    (r"\bImmunoglobulin-superfamily domain proteins\b|\bIg superfamily\b", "Ig-superfamily proteins"),
    (r"\bLDL-receptor class A repeat proteins\b|\bLDL receptor class A\b", "LDL-receptor class A proteins"),
    (r"\bvon Willebrand factor type A domain proteins\b|\bVWA domain\b(?! proteins)", "VWA-domain proteins"),
    (r"\bCUB domain\b(?!-)", "CUB-domain proteins"),
    (r"\bFibronectin type III domain proteins\b|\bFnIII domain\b(?![- ]proteins)", "FnIII-domain proteins"),
    (r"\bfibronectin type I\b(?! proteins)", "fibronectin type I proteins"),
    (r"\bTaeniid oncosphere antigens\b", "OAF"),
]
_VARIANTS_RX = [(re.compile(p), form) for p, form in _VARIANTS]
_FULL_ABBREVIABLE = re.compile(r"\b(?:Taenia|Echinococcus)\s+(?:solium|saginata|asiatica|multiceps|ovis|hydatigena|"
                               r"pisiformis|crassiceps|multilocularis|granulosus)\b")


def _plain(text: str) -> str:
    """mathtext -> the words a reader sees"""
    def repl(m):
        s = m.group(1)
        s = re.sub(r"\\text\{(.*?)\}", r"\1", s)
        s = re.sub(r"\\math[a-z]+\{", "{", s)
        s = s.replace(r"\,", " ").replace(r"\ ", " ").replace(r"\_", "_").replace(r"\%", "%")
        s = s.replace("{", "").replace("}", "")
        return re.sub(r"\\[A-Za-z]+", "", s)
    return re.sub(r"\$(.*?)\$", repl, str(text))


def check(text: str, *, context: str = "figure") -> list[str]:
    """Spellings of registered classes that are not the registry form (figures, legends, tables).

    context 'figure': also the full binomial of a Taenia / Echinococcus species (figures use the short form,
    T. solium bold italic). Returns human-readable findings 'names: "<hit>" in "<text>": write "<form>"'."""
    if not text or not str(text).strip():
        return []
    plain = _plain(text)
    out = []
    for rx, form in _VARIANTS_RX:
        m = rx.search(plain)
        if m:
            out.append(f'names: "{m.group(0)}" in "{plain}": write "{form}" (figstyle.names)')
    for rx, disp in _study_variants():
        m = rx.search(plain)
        if m:
            out.append(f'names: "{m.group(0)}" in "{plain}": write "{disp}" (figstyle.names.study)')
    if context == "figure":
        m = _FULL_ABBREVIABLE.search(plain)
        if m:
            out.append(f'names: "{m.group(0)}" in "{plain}": figures write the short form '
                       f'("{species_short(m.group(0).replace(chr(10), " "))}")')
    return out


__all__ = ["GROUPS", "SPECIES_ROWS", "SPECIES_FULL", "SPECIES_SHORT", "FAMILY", "FAMILY_ORDER", "GENOTYPES",
           "LIBRARIES", "ASSEMBLIES", "TSOL_STAGES", "COMPARATOR_STAGES", "EGG_EVIDENCE", "MODEL_EVIDENCE",
           "JUNCTION", "READ_TYPE", "METHOD", "STAGE_CALL", "CELL", "ADHESION_FAMILIES", "REFERENCE_LINES",
           "COPY_AXES", "check", "family", "key_label", "divergent_label", "species_key", "species_short", "frac",
           "adhesion_family"]
