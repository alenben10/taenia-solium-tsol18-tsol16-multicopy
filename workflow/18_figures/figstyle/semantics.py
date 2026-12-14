"""Registries: species, groups, family types, libraries, genotypes, assemblies, stages, evidence and other classes.

Orders and display names follow figures/plan/consistency_rules.md (CONTRIBUTING.md section 4, ruling 1); looks follow
STYLE_GUIDE.md section 4. No figure script spells a class name, a label, a colour or a marker: it asks this module.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field, replace
from matplotlib.patches import Patch

from . import names as NM
from . import palette as P

_HAS_HATCHCOLOR = hasattr(Patch, "set_hatchcolor")

INK, N700, N500, N300, N200, N100, WHITE = P.INK, P.N700, P.N500, P.N300, P.N200, P.N100, P.WHITE

# =========================================================================================== species groups


@dataclass(frozen=True)
class Group:
    key: str
    label: str            # fixed wording of consistency_rules section 1
    colour: str           # neutral ramp
    edge: str = N700
    edge_lw: float = 0.35
    italic: bool = False  # "Taenia" is a genus name


# seven distinct neutral steps in registry order (STYLE_AMENDMENTS 14): every group has its own swatch and key entry
_GROUP_COLOURS = {"taenia": INK, "taeniidae_other": N700, "cestode_other": N500, "trematode": N300,
                  "freeliving": N200, "outgroup": N100, "host": WHITE}
GROUP: dict[str, Group] = {k: Group(k, lab, _GROUP_COLOURS[k], italic=(k == "taenia"))
                           for k, lab in NM.GROUPS.items()}
GROUP_ORDER = list(GROUP)
# group words used in the data files -> registry key (consistency_rules section 1: "map them, do not print them").
# "Taeniidae" is split into Taenia / other Taeniidae by the species, see group_of().
DATA_GROUP_WORDS = {
    "taeniidae": None, "other cestode": "cestode_other", "other cestodes": "cestode_other", "cestode": "cestode_other",
    "trematode": "trematode", "monogenean": "trematode", "free-living": "freeliving", "freeliving": "freeliving",
    "lophotrochozoan outgroup": "outgroup", "outgroup": "outgroup", "host": "host", "mammalian host": "host",
}

# ================================================================================================= species


@dataclass(frozen=True)
class Species:
    key: str
    full: str
    short: str
    group: str
    order: int
    tags: tuple = ()
    focal: bool = False
    heldout: bool = False         # gene set used only for held-out specificity
    note: str = ""

    @property
    def tag(self) -> str:         # module_spec name
        return self.tags[0] if self.tags else self.key


def _abbr(full: str) -> str:
    return NM.species_short(full)


_SP = NM.SPECIES_ROWS          # the name registry (figstyle.names) is the one source of species names
SPECIES: dict[str, Species] = {}
for _i, (_k, _full, _g, _tags, _kw) in enumerate(_SP, start=1):
    SPECIES[_k] = Species(_k, _full, _abbr(_full), _g, _i, _tags, **_kw)
SPECIES_ORDER: list[str] = list(SPECIES)
FOCAL = "tsol"
ALIASES: dict[str, str] = {}
for _s in SPECIES.values():
    for _t in (_s.key, *_s.tags):
        ALIASES[_t] = _s.key
    ALIASES[_s.full.lower()] = _s.key
    ALIASES[_s.short.lower()] = _s.key
# the "12 other species" of consistency_rules section 1 (rows 12-19, 22, 23, 27, 28)
OTHER_TWELVE = [k for k in SPECIES_ORDER if SPECIES[k].order in (12, 13, 14, 15, 16, 17, 18, 19, 22, 23, 27, 28)]
HELDOUT = [k for k in SPECIES_ORDER if SPECIES[k].heldout]

# sub-rows of T. solium (consistency_rules section 1 note and section 2)
TSOL_SUBROWS = {
    "tsol_wbps": "WBPS19 gene set",
    "tsol_gb": "GenBank annotation",
    "tsol_mex": "GCA_001870725.1",
    "tsol_hua": "GCA_002082475.1",
    "tsol_pun": "GCA_002221735.1",
}


def species_entry(tag_or_name: str) -> Species:
    """Species of a pipeline tag (tsol_wbps, tmul ...), a full or a short name; KeyError otherwise."""
    k = ALIASES.get(tag_or_name) or ALIASES.get(str(tag_or_name).strip().lower())
    if k is None:
        raise KeyError(f"unknown species {tag_or_name!r}")
    return SPECIES[k]


def group_of(word_or_tag: str, tag: str | None = None) -> Group:
    """Group of a species tag, or of a data-file group word ("trematode", "lophotrochozoan outgroup" ...).
    'Taeniidae' needs the species tag to choose between Taenia and other Taeniidae."""
    try:
        return GROUP[species_entry(word_or_tag).group]
    except KeyError:
        pass
    w = str(word_or_tag).strip().lower()
    if w in GROUP:
        return GROUP[w]
    if w not in DATA_GROUP_WORDS:
        raise KeyError(f"unknown species group {word_or_tag!r}")
    k = DATA_GROUP_WORDS[w]
    if k is None:
        if tag is None:
            raise KeyError("'Taeniidae' is split into 'Taenia' and 'other Taeniidae': pass tag=")
        return GROUP[species_entry(tag).group]
    return GROUP[k]


# ============================================================================================ assemblies


@dataclass(frozen=True)
class Assembly:
    key: str
    label: str
    order: int
    note: str


_ASSEMBLY_NOTES = {"tsol_wbps": "reference assembly and gene set; Mexican reference genotype",
                   "tsol_mex": "same Mexican genotype as the reference", "tsol_hua": "Peruvian material; by accession only",
                   "tsol_pun": "Peruvian material; by accession only; not independent of the third"}
ASSEMBLY: dict[str, Assembly] = {k: Assembly(k, lab, i, _ASSEMBLY_NOTES[k])
                                 for i, (k, lab) in enumerate(NM.ASSEMBLIES.items(), start=1)}
ASSEMBLY_ORDER = list(ASSEMBLY)

# ======================================================================================= family types


@dataclass(frozen=True)
class FamilyClass:
    key: str
    label: str                  # display name (consistency_rules section 3)
    short: str
    colour: str                 # fill
    order: int
    edge: str | None = None     # outline (only for white or near-white fills)
    edge_lw: float = 0.0
    hatch: str | None = None
    marker: str = "o"
    filled: bool = True         # point drawn filled (white 0.5-pt edge) or open (white face, coloured edge)
    colour2: str | None = None  # second half of a split swatch (mixed)
    needs_direct_label: bool = False
    long: str = ""
    palette_key: str | None = None
    divergent_of: str | None = None
    key_label: str = ""         # the ONE key entry of this colour (figstyle.names): "45W/Tso31 type"

    def patch_kw(self) -> dict:
        """keyword arguments for a Rectangle/Polygon of this class (cells, swatches, gene boxes)"""
        kw = dict(facecolor=self.colour, edgecolor=self.edge or "none", linewidth=self.edge_lw if self.edge else 0)
        if self.hatch:
            kw["hatch"] = self.hatch
            if _HAS_HATCHCOLOR:
                kw["hatchcolor"] = N700
        return kw

    def marker_kw(self, size: float | None = None) -> dict:
        """keyword arguments for Line2D/plot() of a point of this class"""
        from ._state import MS, MS_OPEN, shape_size
        if self.colour2:          # split marker: left half colour, right half colour2
            return dict(marker=self.marker, markersize=shape_size(self.marker, size or MS), fillstyle="left",
                        markerfacecolor=self.colour, markerfacecoloralt=self.colour2, markeredgecolor=WHITE,
                        markeredgewidth=0.5, linestyle="none")
        if not self.filled:
            return dict(marker=self.marker, markersize=shape_size(self.marker, size or MS_OPEN, False),
                        markerfacecolor=WHITE, markeredgecolor=self.edge or INK, markeredgewidth=0.75,
                        linestyle="none")
        if self.edge:             # light fills: thin dark edge instead of the white one
            return dict(marker=self.marker, markersize=shape_size(self.marker, size or MS),
                        markerfacecolor=self.colour, markeredgecolor=self.edge,
                        markeredgewidth=max(self.edge_lw, 0.35), linestyle="none")
        return dict(marker=self.marker, markersize=shape_size(self.marker, size or MS), markerfacecolor=self.colour,
                    markeredgecolor=WHITE, markeredgewidth=0.5, linestyle="none")


_FAM_LOOK = {   # colour, palette key and marks per class; the words come from figstyle.names
    "18k": dict(colour=P.ORANGE, palette_key="fam.18k"),
    "16k": dict(colour=P.BRICK, palette_key="fam.16k"),
    "45w": dict(colour=P.TEAL, palette_key="fam.45w"),
    "tso31": dict(colour=P.TEAL, needs_direct_label=True, palette_key="fam.45w"),
    "eg95": dict(colour=P.PLUM, palette_key="fam.eg95"),
    "oncb": dict(colour=P.PLUM, needs_direct_label=True, palette_key="fam.eg95"),
    "oaf": dict(colour=P.BLUE, palette_key="fam.oaf"),
    "mixed": dict(colour=P.BLUE, colour2=P.LAVENDER),
    "onca": dict(colour=P.LAVENDER, palette_key="fam.onca"),
    "generic": dict(colour=N300, edge=N700, edge_lw=0.35, palette_key="fam.generic"),
    "unassigned": dict(colour=N200, edge=N700, edge_lw=0.35),
    "undecided": dict(colour=WHITE, edge=INK, edge_lw=0.75, hatch="//////", marker="D", filled=False,
                      palette_key="fam.undecided"),
}
FAMILY: dict[str, FamilyClass] = {
    k: FamilyClass(k, NM.FAMILY[k].label, NM.FAMILY[k].short, order=i, long=NM.FAMILY[k].long,
                   key_label=NM.FAMILY[k].key_label, **_FAM_LOOK[k])
    for i, k in enumerate(NM.FAMILY_ORDER, start=1)}
FAMILY_ORDER = list(FAMILY)
DIVERGENT_TINT = 0.45


def divergent(type_key: str) -> FamilyClass:
    """'divergent, nearest type X': the tint of the type colour, outlined in the type colour; never merged with X."""
    base = family_of(type_key) if type_key not in FAMILY else FAMILY[type_key]
    if base.key not in ("18k", "16k", "45w", "tso31", "eg95", "oncb"):
        raise KeyError(f"divergent() needs a named type, not {base.label!r}")
    c = P.tint(base.colour, DIVERGENT_TINT)
    lab = NM.divergent_label(base.key)
    return replace(base, key=f"divergent_{base.key}", label=lab, key_label=lab,
                   colour=c, edge=base.colour, edge_lw=0.5, needs_direct_label=base.needs_direct_label,
                   palette_key=None, divergent_of=base.key, long=lab)


# --- labels of the result tables -> class (built from config/frozen/family_membership.tsv, results/antigen_family/*.tsv,
#     results/xspecies_expression/*.tsv and results/integrated/gene_models/*.tsv; see tests/test_figstyle.py)
_LABELS = {
    "18k": ["18k", "oaf18", "18k_type", "type18", "tsol18", "to18", "tm18", "tsa-18", "tsa18", "tpo18", "hp6-tsol"],
    "16k": ["16k", "oaf16", "16k_type", "type16", "tsol16", "tsol16a", "tsol16b", "to16", "tm16", "tsa16"],
    "45w": ["45w", "45w_d1", "45w_d2", "oaf45w", "45w_type", "45w_tso31", "45w/tso31", "45w/tso31_type",
            "45w_tso31_d1", "45w_tso31_d2", "tsol45", "tsol45-1a", "tso45", "to45w", "tsa-9", "45w_d2+tso31"],
    "tso31": ["tso31", "tso31_d1", "tso31_d2", "oaf31", "tso31_type", "tso31a", "tso31b", "tso31c", "tso31d"],
    "eg95": ["eg95", "oaf95", "eg95_type", "eg95_type_r0", "eg95_vaccine_genes", "eg95_sensu_stricto", "em95",
             "eg95+oncb"],
    "oncb": ["oncb", "oafhtb", "oncb_type"],
    "oaf": ["oaf", "oaf_member", "oaf_only", "oaf_all", "all_oaf_core", "oaf_core", "oaf_other", "other_oaf_types",
            "oaf_divergent", "divergent", "divergent_unnamed", "unnamed", "oaf_types", "oaf_unnamed", "oaf,_unnamed",
            "oaf_canonical_small_antigen", "oaf_with_generic_or_mixed", "oaf_named", "named", "named_type",
            "tsol_only_partial_r0", "tsol_only_partial"],
    "mixed": ["mixed", "oaf_onca_mixed", "oaf+onca_like", "oaf+onca", "oaf_plus_onca"],
    "onca": ["onca", "onca_like", "onca-like", "onca_like_only", "onca_m", "onca_n", "onca_c", "onca_n+c",
             "onca_n+onca_c", "oafhta", "oafhta(onca_like)", "oafhta+onca_like", "onca_like_group", "onca-like_group"],
    "generic": ["generic", "generic_fniii", "generic_fn1", "generic_ttn", "generic_fniii_human",
                "generic_fniii_pfamga", "profile_hit_closer_to_generic", "noncestode_generic_fniii_units"],
    "unassigned": ["unassigned", "fniii_ambiguous", "family_associated_nofniii", "nofniii"],
    "undecided": ["undecided", "mcor_fam", "undecided_by_sequence", "mcor_candidates", "mcu_candidates"],
}
_LABELS["oaf"] += ["oaf_divergent_unnamed", "oaf_core_family", "oaf_seed_unit", "oaf_fn3", "oaf_fn3_all_units",
                   "all_types", "oaf_family"]
_LABELS["generic"] += ["profile_hit,_closer_to_generic_fniii", "generic_cestode_fn3", "generic_noncestode_fn3",
                       "generic_fniii_only"]
_LABELS["mixed"] += ["oaf_onca_joint"]
_LABELS["onca"] += ["onca_only", "onca-like_group"]
_LABEL_MAP = {lab: k for k, labs in _LABELS.items() for lab in labs}
# composite labels: classes that share one colour resolve to the first; OAF-family parts of different types are the
# family as a whole ("fam.oaf ... also the pooled family", STYLE_GUIDE 4.3); OAF-family + oncA-like parts are "mixed"
_COMPOSITE = {frozenset({"45w", "tso31"}): "45w", frozenset({"eg95", "oncb"}): "eg95"}
_OAF_FAMILY = frozenset({"18k", "16k", "45w", "tso31", "eg95", "oncb", "oaf"})
_NULL = {"", "none", "na", "nan", "null", "all", "anchor", "-"}
_PREFIX = re.compile(r"^(?:oaf_named_|r0clade:|named_|subfamily_bestseed:|subfamily_core:|oaf_units_|group_)",
                     re.I)
# architecture strings of the membership tables: OAF_only, oncA_only_plus_unassigned, OAF_plus_oncA_plus_generic_FnIII
_ARCH_TOKENS = {"oaf": "oaf", "onca": "onca", "generic_fniii": "generic", "unassigned": "unassigned",
                "nofniii": "unassigned"}
_ARCH = re.compile(r"^(oaf|onca|generic_fniii|unassigned|nofniii)(?:_only)?((?:_plus_(?:oaf|onca|generic_fniii|"
                   r"unassigned))*)$")


def _norm_label(s: str) -> str:
    s = str(s).strip()
    prev = None
    while prev != s:
        prev = s
        s = _PREFIX.sub("", s)
    s = re.sub(r"[:=]\d+$", "", s)                    # "45W:3" (tip counts), "EG95=2"
    s = s.lower().replace(" ", "_")
    return s


_NULL_RE = re.compile(r"^(?:none(?:_?\(.*)?|no_oaf_locus|not_applicable.*|not_measured.*)$")


def is_null_label(label) -> bool:
    """True for the null markers of the result tables ('', 'NA', 'none', 'none (no hmic member; ...)',
    'no_OAF_locus', 'not_applicable_no_OAF_unit'): no class to draw; family_of() raises KeyError for them."""
    s = _norm_label(label)
    return s in _NULL or bool(_NULL_RE.match(s))


def _combine(keys: set, raw: str) -> FamilyClass:
    if len(keys) == 1:
        return FAMILY[next(iter(keys))]
    k = _COMPOSITE.get(frozenset(keys))
    if k:
        return FAMILY[k]
    if keys <= _OAF_FAMILY:
        return FAMILY["oaf"]
    if keys <= _OAF_FAMILY | {"onca", "mixed"} and keys & {"onca", "mixed"}:
        return FAMILY["mixed"]
    raise KeyError(f"composite label {raw!r} joins classes {sorted(keys)} that have no common class; plot its parts")


def family_of(type_label: str) -> FamilyClass:
    """FamilyClass of any type/class label of the result tables.

    Resolves the labels of config/frozen/family_membership.tsv (family_class, count_class, named_type_call,
    nearest_named_type, second_named_type, unit_classes elements, architecture), results/antigen_family/*.tsv
    (OAF18, OAF45W, OAF95, OAFhtA, OAFhtB, 45W_d1, Tso31_d2, generic_FN1, oncA_N+C, OAF_divergent, r0clade:..., old
    round-0 classes), results/xspecies_expression/*.tsv and results/read_based/family_dosage.tsv.
    Null markers ('none', 'NA', '') and unknown labels raise KeyError. A composite label (parts joined by + , ; /)
    resolves when its parts share one class, to 45W / EG95 type for 45W+Tso31 / EG95+oncB, to 'OAF, unnamed' (the
    family as a whole) when all parts are OAF types, and to 'mixed' for OAF + oncA-like; otherwise KeyError.
    A list-valued cell (unit_classes 'OAF;generic_FnIII') is a list: resolve its elements one by one."""
    if isinstance(type_label, FamilyClass):
        return type_label
    raw = str(type_label)
    s = _norm_label(raw)
    if s in FAMILY:
        return FAMILY[s]
    m = re.match(r"^(?:divergent_|divergent,_nearest_type_)(18k|16k|45w|tso31|eg95|oncb)$", s)
    if m:                                             # 'divergent_18k' / 'divergent, nearest type 18K'
        return divergent(m.group(1))
    if s in _LABEL_MAP:
        return FAMILY[_LABEL_MAP[s]]
    if is_null_label(raw):
        raise KeyError(f"{raw!r} is not a family class label (null marker)")
    m = _ARCH.match(s)
    if m:
        toks = [m.group(1)] + [t for t in m.group(2).split("_plus_") if t]
        keys = {_ARCH_TOKENS[t] for t in toks}
        if keys & {"oaf", "onca"}:
            keys -= {"generic", "unassigned"}
        elif keys == {"generic", "unassigned"}:
            keys = {"generic"}
        return _combine(keys, raw)
    s2 = re.sub(r"_?\([^()]*\)$", "", s)               # trailing note: 'oncA-like (separate group)'
    if s2 != s and s2:
        return family_of(s2)
    parts = [p for p in re.split(r"[+,;/]", s) if p.strip("_")]
    if len(parts) > 1:
        keys = set()
        for p in parts:
            try:
                keys.add(family_of(p.strip("_")).key)
            except KeyError:
                raise KeyError(f"unknown family label {raw!r} (part {p!r})") from None
        return _combine(keys, raw)
    raise KeyError(f"unknown family label {raw!r}")


def nearest(type_label: str) -> FamilyClass:
    """class for a 'nearest_named_type' value: the divergent tint of that type"""
    return divergent(family_of(type_label).key)


# ================================================================================ libraries and genotypes


@dataclass(frozen=True)
class Genotype:
    key: str
    label: str
    colour: str
    order: int


_GENOTYPE_COLOURS = {"mex_ref": INK, "mex_a": P.OLIVE, "mex_pool": INK, "peru_1": P.PLUM, "peru_2": N500,
                     "zambia": N500}
GENOTYPE_REG: dict[str, Genotype] = {k: Genotype(k, lab, _GENOTYPE_COLOURS[k], i)
                                     for i, (k, lab) in enumerate(NM.GENOTYPES.items(), start=1)}
GENOTYPE: dict[str, str] = {k: g.colour for k, g in GENOTYPE_REG.items()}
GENOTYPE_ORDER = list(GENOTYPE_REG)


@dataclass(frozen=True)
class Library:
    accession: str
    order: int
    label: str                 # display label of consistency_rules section 2
    genotype: str
    genotype_label: str
    platform_label: str
    marker: str
    filled: bool
    usable_for_depth: bool
    in_three_illumina: bool
    in_five_interpretable: bool
    kind: str = "genomic"      # genomic | rna
    note: str = ""

    @property
    def colour(self) -> str:
        return GENOTYPE[self.genotype]


# accession -> marker, filled, usable for depth, in three Illumina, in five interpretable, kind, note (lead's ruling
# L3: identity = shape + colour); the words come from figstyle.names.LIBRARIES
_LIB_LOOK = {
    "SRR522869": ("^", True, True, False, True, "genomic", ""),
    "SRR524725": ("D", True, True, True, True, "genomic", "GC-linked excess at the TSOL18 locus"),
    "SRR522868": ("v", True, True, False, True, "genomic", ""),
    "SRR646564": ("o", True, True, True, True, "genomic", ""),
    "SRR650708": ("s", True, True, True, True, "genomic", ""),
    "SRR644531": ("^", False, False, False, False, "genomic", "read counts at variant sites only; never a depth value"),
    "SRR14668031": ("o", False, False, False, False, "genomic", ""),
    "SRR14668032": ("s", False, False, False, False, "rna", "RNA-seq library, mostly genomic DNA"),
    "SRR14668033": ("s", False, False, False, False, "rna", "RNA-seq library, mostly genomic DNA"),
}
LIBRARY: dict[str, Library] = {}
for _i, (_acc, (_lab, _gt, _plat)) in enumerate(NM.LIBRARIES.items(), start=1):
    _m, _f, _d, _t3, _t5, _kind, _note = _LIB_LOOK[_acc]
    LIBRARY[_acc] = Library(_acc, _i, _lab, _gt, NM.GENOTYPES[_gt], _plat, _m, _f, _d, _t3, _t5, kind=_kind,
                            note=_note)
LIBRARY_ORDER = list(LIBRARY)
FIVE_INTERPRETABLE = [a for a in LIBRARY_ORDER if LIBRARY[a].in_five_interpretable]
THREE_ILLUMINA = [a for a in LIBRARY_ORDER if LIBRARY[a].in_three_illumina]
DEPTH_LIBRARIES = [a for a in LIBRARY_ORDER if LIBRARY[a].usable_for_depth]


def library_style(accession: str, *, size: float | None = None, filled: bool | None = None) -> dict:
    """marker, mfc, mec, mew, color for plot()/Line2D: filled = genotype colour with white 0.5-pt edge;
    open = white face, 0.75-pt edge in the genotype colour. A library is identified by SHAPE + COLOUR (lead's
    ruling 2026-12-12, deviation from STYLE_GUIDE 4.4: GA IIx and Peruvian paired-end were the same mark in
    greyscale); fill is free for the method (read depth filled, k-mers open) or for zero reads: `filled`
    overrides the registry default (filled for the five interpretable libraries, open for the other four).
    `size` is the NOMINAL size (a circle's); the shape factor for equal ink is applied here (A-001)."""
    from ._state import MS, MS_OPEN, shape_size
    lib = LIBRARY[accession]
    c = lib.colour
    if lib.filled if filled is None else filled:
        return dict(marker=lib.marker, markersize=shape_size(lib.marker, size or MS), markerfacecolor=c,
                    markeredgecolor=WHITE, markeredgewidth=0.5, color=c, linestyle="none")
    return dict(marker=lib.marker, markersize=shape_size(lib.marker, size or MS_OPEN, False), markerfacecolor=WHITE,
                markeredgecolor=c, markeredgewidth=0.75, color=c, linestyle="none")


def library_label(accession: str, *, two_lines: bool = False) -> str:
    lib = LIBRARY[accession]
    if lib.genotype == "zambia":
        return f"{lib.genotype_label}\n{lib.platform_label}" if two_lines else lib.label
    return f"{lib.genotype_label}\n{lib.platform_label}" if two_lines else lib.label


# ====================================================================================================== stages


@dataclass(frozen=True)
class StageLevel:
    key: str
    label: str
    colour: str
    marker: str


STAGE_LEVELS: dict[str, StageLevel] = {s.key: s for s in (
    StageLevel("egg", "egg", INK, "o"),
    StageLevel("oncosphere", "oncosphere", N700, "^"),
    StageLevel("metacestode", "metacestode", N500, "s"),
    StageLevel("adult", "adult", N300, "D"),
)}
STAGE: dict[str, tuple[str, str, str]] = {k: (s.label, s.colour, s.marker) for k, s in STAGE_LEVELS.items()}


@dataclass(frozen=True)
class StageGroup:
    value: str        # file value
    label: str        # display label (consistency_rules section 5, word-exact)
    level: str        # STAGE ramp level
    species: str
    order: int
    note: str = ""


TSOL_STAGES: list[StageGroup] = [StageGroup(v, lab, lev, "tsol", i, note=note)
                                 for i, (v, lab, lev, note) in enumerate(NM.TSOL_STAGES, start=1)]
_TSOL_STAGE_ALIASES = {"egg_fulldepth": "egg"}

COMPARATOR_STAGES: dict[str, list[StageGroup]] = {
    sp: [StageGroup(v, lab, lev, sp, i) for i, (v, lab, lev) in enumerate(rows, start=1)]
    for sp, rows in NM.COMPARATOR_STAGES.items()}


def stages(species: str = "tsol") -> list[StageGroup]:
    k = species_entry(species).key
    if k == "tsol":
        return list(TSOL_STAGES)
    if k not in COMPARATOR_STAGES:
        raise KeyError(f"no stage vocabulary for {species!r}")
    return list(COMPARATOR_STAGES[k])


def stage_group(value: str, species: str = "tsol") -> StageGroup:
    v = str(value).replace(" (control)", "").strip()
    v = _TSOL_STAGE_ALIASES.get(v, v) if species_entry(species).key == "tsol" else v
    for s in stages(species):
        if s.value == v:
            return s
    raise KeyError(f"unknown stage {value!r} for {species!r}")


def stage_label(value: str, species: str = "tsol") -> str:
    return stage_group(value, species).label


def stage_of(sample_label: str, species: str | None = None) -> str:
    """STAGE ramp level (egg, oncosphere, metacestode, adult) of any stage value of the expression tables"""
    v = str(sample_label).replace(" (control)", "").strip()
    if v in STAGE_LEVELS:
        return v
    cands = [species] if species else ["tsol", *COMPARATOR_STAGES]
    for sp in cands:
        try:
            return stage_group(v, sp).level
        except KeyError:
            continue
    raise KeyError(f"unknown stage value {sample_label!r}")


# ============================================================================= evidence and other classes


@dataclass(frozen=True)
class Level:
    key: str
    label: str
    colour: str
    order: int
    edge: str | None = None
    edge_lw: float = 0.0
    hatch: str | None = None
    hatch_colour: str | None = None
    marker: str = "s"
    filled: bool = True
    linestyle: object = "-"
    note: str = ""

    def patch_kw(self) -> dict:
        kw = dict(facecolor=self.colour, edgecolor=self.edge or "none", linewidth=self.edge_lw if self.edge else 0)
        if self.hatch:
            kw["hatch"] = self.hatch
            if _HAS_HATCHCOLOR:
                kw["hatchcolor"] = self.hatch_colour or N700
        return kw

    def marker_kw(self, size: float | None = None) -> dict:
        from ._state import MS, MS_OPEN, shape_size
        if not self.filled:
            return dict(marker=self.marker, markersize=shape_size(self.marker, size or MS_OPEN, False),
                        markerfacecolor=WHITE, markeredgecolor=self.edge or self.colour,
                        markeredgewidth=max(self.edge_lw, 0.75), linestyle="none")
        if self.edge:
            return dict(marker=self.marker, markersize=shape_size(self.marker, size or MS),
                        markerfacecolor=self.colour, markeredgecolor=self.edge,
                        markeredgewidth=max(self.edge_lw, 0.35), linestyle="none")
        return dict(marker=self.marker, markersize=shape_size(self.marker, size or MS), markerfacecolor=self.colour,
                    markeredgecolor=WHITE, markeredgewidth=0.5, linestyle="none")

    def line_kw(self) -> dict:
        from ._state import LW_CTX
        return dict(color=self.colour, linewidth=LW_CTX, linestyle=self.linestyle)


EV4, EV3, EV2, EV1 = P.EVIDENCE_RAMP
EVIDENCE: list[tuple[str, str]] = [("strongest class", EV4), ("second class", EV3), ("third class", EV2),
                                   ("weakest positive class", EV1)]
NO_SUPPORT = Level("no_support", "no support", N200, 90)
NOT_ASSESSABLE = Level("not_assessable", "not assessable", WHITE, 91, edge=N500, edge_lw=0.35, hatch="//////",
                       hatch_colour=N500, filled=False)


def evidence_style(rank: int | None) -> dict:
    """rank 4..1 -> ramp colour (4 strongest); 0 -> N200 'no support'; None -> white + n500 hatch 'not assessable'"""
    if rank is None:
        return NOT_ASSESSABLE.patch_kw()
    if rank == 0:
        return NO_SUPPORT.patch_kw()
    if rank not in (1, 2, 3, 4):
        raise ValueError("evidence rank must be 4, 3, 2, 1, 0 or None")
    return dict(facecolor=P.EVIDENCE_RAMP[4 - rank], edgecolor="none", linewidth=0)


# egg RNA evidence class (consistency_rules section 4, variable 9); file values of family_member_table.tsv
EGG_EVIDENCE: dict[str, Level] = {lv.key: lv for lv in (
    Level("spliced_replicated_strong", "spliced, both libraries, strong", EV4, 1),
    Level("spliced_replicated", "spliced, both libraries", EV3, 2),
    Level("spliced_one_library", "spliced, one library", EV2, 3),
    Level("no_spliced_read_multiexon", "no spliced read", N200, 4),
    Level("not_assessable_single_exon", "single exon, not assessable", WHITE, 5, edge=N500, edge_lw=0.35,
          hatch="//////", hatch_colour=N500, filled=False),
)}
# a sixth file value that is not a class of the scale: no WBPS gene, so nothing was measured
EGG_NOT_MEASURED = Level("not_measured_no_WBPS_gene", "not measured (no WBPS19 gene)", WHITE, 6, edge=N300,
                         edge_lw=0.35, filled=False)

# gene-model evidence class (variable 8). "contradicted by RNA" stands out without a status colour: white fill,
# 0.75-pt ink edge and an ink cross hatch (as a point: open square with a 1-pt ink edge).
MODEL_EVIDENCE: dict[str, Level] = {lv.key: lv for lv in (
    Level("RNA_supported", "RNA-supported", EV4, 1),
    Level("RNA_partially_supported", "RNA-supported in part", EV2, 2),
    Level("contradicted_by_RNA", "contradicted by RNA", WHITE, 3, edge=INK, edge_lw=0.75, hatch="xxxx",
          hatch_colour=INK, filled=False, note="stands out by outline and cross hatch, not by hue"),
    Level("homology_only", "homology only", N200, 4),
    Level("not_assessable_single_exon", "single exon, not assessable", WHITE, 5, edge=N500, edge_lw=0.35,
          hatch="//////", hatch_colour=N500, filled=False),
)}

# junction class (variable 7): ink and greys, line style and end marker; no hue
JUNCTION: dict[str, Level] = {lv.key: lv for lv in (
    Level("head_to_tail", "head-to-tail", INK, 1, linestyle="-", marker="o"),
    Level("unit_to_flank", "unit-to-flank", N500, 2, linestyle="-", marker="s"),
    Level("inverted", "inverted flank-unit", INK, 3, linestyle=(0, (4, 2)), marker="^"),
    Level("other_contig", "to another contig", N500, 4, linestyle=(0, (1, 1.5)), marker="D", filled=False),
    Level("unassembled", "to unassembled sequence", INK, 5, linestyle=(0, (3, 1.5, 1, 1.5)), marker="v",
          filled=False),
)}
JUNCTION_ALIASES = {"direct": "head_to_tail", "head-to-tail": "head_to_tail", "inverted flank-unit": "inverted",
                    "unit-to-flank": "unit_to_flank", "to another contig": "other_contig",
                    "inverted_flank_unit": "inverted", "to unassembled sequence": "unassembled",
                    "unassembled_sequence": "unassembled"}

# read type at a variant site (variable 6): filled ink versus open; never genotype colours
READ_TYPE: dict[str, Level] = {lv.key: lv for lv in (
    Level("reference_type", "reference-type base", N300, 1, marker="o", edge=N700, edge_lw=0.35),
    Level("variant", "published-variant base", INK, 2, marker="o"),
)}

# method (variable 5): read depth filled, k-mers open
METHOD: dict[str, Level] = {lv.key: lv for lv in (
    Level("depth", "read depth", INK, 1, marker="o"),
    Level("kmer", "k-mers", INK, 2, marker="o", filled=False, edge=INK, edge_lw=0.75),
)}

# stage call (variable 11): marker shape and fill, not colour
STAGE_CALL: dict[str, Level] = {lv.key: lv for lv in (
    Level("onc_enriched", "oncosphere-enriched", INK, 1, marker="^"),
    Level("onc_expressed", "expressed in oncospheres, not enriched", INK, 2, marker="^", filled=False, edge=INK,
          edge_lw=0.75),
    Level("other_stage", "maximal in another stage", INK, 3, marker="o", filled=False, edge=INK, edge_lw=0.75),
    Level("not_expressed", "not expressed", N300, 4, marker="o", edge=N700, edge_lw=0.35),
)}

# heat-map states: zero, not detected and not assessed are three different marks (CONTRIBUTING 4.4)
CELL_STATES: dict[str, Level] = {lv.key: lv for lv in (
    Level("zero", "0 = measured zero", P.SEQ_ANCHORS[0], 1),
    Level("not_detected", "not detected", WHITE, 2, edge=N300, edge_lw=0.35, marker="o", filled=False),
    Level("not_assessed", "not assessed", WHITE, 3, edge=N500, edge_lw=0.35, hatch="//////", hatch_colour=N500,
          filled=False),
    # the type does not apply to the genus (lead's ruling L5) or the quantity does not exist for the row: white cell,
    # no edge, a short n500 rule in the middle -- distinct from 0, not detected and not assessed
    Level("not_applicable", "not applicable", WHITE, 4, edge=N500, edge_lw=0.5, filled=False),
)}


# file values of results/integrated/gene_models/r2_model_evidence_classes.tsv (round 2) -> the five display levels
MODEL_EVIDENCE_ALIASES = {"RNA_supported_complete": "RNA_supported", "RNA_supported_partial": "RNA_partially_supported",
                          "contradicted": "contradicted_by_RNA",
                          "single_exon_not_assessable": "not_assessable_single_exon"}
# a round-2 value outside the five-level scale: drawn as its own neutral mark, named in words
MODEL_FRAGMENT = Level("fragment_of_gene_split_across_contigs", "probable fragment of the same gene", WHITE, 6,
                       edge=N500, edge_lw=0.5, filled=False)


def level(scale: str, key: str) -> Level:
    """Level of one of the class scales (EGG_EVIDENCE, MODEL_EVIDENCE, JUNCTION, READ_TYPE, METHOD, STAGE_CALL, CELL)
    by its file value; KeyError for unknown values"""
    reg = SCALES[scale]
    if scale == "JUNCTION":
        key = JUNCTION_ALIASES.get(key, key)
    if scale == "EGG_EVIDENCE" and key == EGG_NOT_MEASURED.key:
        return EGG_NOT_MEASURED
    if scale == "MODEL_EVIDENCE":
        if key == MODEL_FRAGMENT.key:
            return MODEL_FRAGMENT
        key = MODEL_EVIDENCE_ALIASES.get(key, key)
    if key not in reg:
        raise KeyError(f"{key!r} is not a level of {scale} ({', '.join(reg)})")
    return reg[key]


SCALES = {"EGG_EVIDENCE": EGG_EVIDENCE, "MODEL_EVIDENCE": MODEL_EVIDENCE, "JUNCTION": JUNCTION,
          "READ_TYPE": READ_TYPE, "METHOD": METHOD, "STAGE_CALL": STAGE_CALL, "CELL": CELL_STATES}

# the words of every class scale come from the name registry (figstyle.names): one spelling for figures, legends and
# tables; the looks above stay here
for _reg, _words in ((EGG_EVIDENCE, NM.EGG_EVIDENCE), (MODEL_EVIDENCE, NM.MODEL_EVIDENCE), (JUNCTION, NM.JUNCTION),
                     (READ_TYPE, NM.READ_TYPE), (METHOD, NM.METHOD), (STAGE_CALL, NM.STAGE_CALL),
                     (CELL_STATES, NM.CELL)):
    if set(_reg) != set(_words):
        raise RuntimeError(f"semantics and names disagree on the levels {sorted(set(_reg) ^ set(_words))}")
    for _k in list(_reg):
        _reg[_k] = replace(_reg[_k], label=_words[_k])


def all_registry_colours() -> set[str]:
    """every colour any registry hands out (test 2)"""
    out = set()
    for g in GROUP.values():
        out |= {g.colour, g.edge}
    for f in FAMILY.values():
        out |= {f.colour} | ({f.edge} if f.edge else set()) | ({f.colour2} if f.colour2 else set())
    for k in ("18k", "16k", "45w", "tso31", "eg95", "oncb"):
        d = divergent(k)
        out |= {d.colour, d.edge}
    out |= set(GENOTYPE.values())
    out |= {s.colour for s in STAGE_LEVELS.values()}
    for reg in SCALES.values():
        for lv in reg.values():
            out |= {lv.colour} | ({lv.edge} if lv.edge else set()) | ({lv.hatch_colour} if lv.hatch_colour else set())
    out |= {c for _, c in EVIDENCE} | {NO_SUPPORT.colour, NOT_ASSESSABLE.colour, EGG_NOT_MEASURED.colour,
                                       EGG_NOT_MEASURED.edge, MODEL_FRAGMENT.colour, MODEL_FRAGMENT.edge}
    return {P.to_hex(c) for c in out}
