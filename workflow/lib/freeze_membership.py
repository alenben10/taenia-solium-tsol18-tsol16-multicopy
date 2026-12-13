#!/usr/bin/env python3
"""Cut / check the frozen OAF / oncA-like family membership (review point S3-04; the ONLY writer of config/frozen/).

What it does
    Reads the module-10 round-1 member tables (results/antigen_family/) and writes, atomically, into config/frozen/:
      family_membership.tsv        one row per (tag, gene_id), every proteome tag, every family class, with the
                                   counting rule encoded in explicit columns: count_class (exactly one per gene),
                                   in_OAF, in_oncA_like, in_union; all descriptive module-10 columns; freeze_id.
      family_loci_membership.tsv   one row per genome locus of every assembly tag (locus_membership_r1.tsv +
                                   locus_membership_r1_supplement.tsv) with class, round-1 status (round-0 list kept /
                                   removed as not OAF / round-1 addition / self-map supplement), model coordinates
                                   and the member genes the module-10 tables map onto the locus.
      VERSION                      JSON: freeze id, creation time, previous id, rule name + rule-document sha256,
                                   sha256 / rows / mtime of every source file, per-tag counts of every class,
                                   sha256 of the SET-DEFINING columns only (sets_sha256), named baseline versions.
      SHA256SUMS                   over the two frozen tables (`sha256sum -c` compatible).
      README.md                    what it is, the counting rule in plain words, how to cut a new freeze.
    Previous freezes are copied to config/frozen/history/<id>/ before a new one is written.
    config/frozen/round0_baseline/ belongs to another agent and is never touched.

Counting rule (module 11, intlib.COUNTING_RULE; one gene = one class)
    family_class OAF_member -> OAF_only; OAF_oncA_mixed -> OAF_oncA_mixed; oncA_like -> oncA_like_only;
    family_associated_noFnIII -> family_associated_noFnIII (not a member).
    in_OAF = OAF_only | mixed; in_oncA_like = oncA_like_only | mixed; in_union = in_OAF | in_oncA_like.
    The mixed genes are in BOTH unit-bearing sets and are counted ONCE in the union; never add OAF + oncA-like.

Usage (from the repository root; python with -B)
    python -B workflow/lib/freeze_membership.py --check                 # sources unchanged + frozen files intact
    python -B workflow/lib/freeze_membership.py --check --frozen-only   # frozen files intact only
    python -B workflow/lib/freeze_membership.py --new-freeze freeze2 [--annotation FILE ...] [--locus-annotation FILE ...]
                                                [--require-same-sets]
    python -B workflow/lib/freeze_membership.py --reproduce --out-dir DIR   # re-cut the current id into DIR
                                                                            # (byte-identical to config/frozen)
Annotation columns (second freeze; e.g. WP2-C fragment flag, S2-03)
    --annotation FILE (repeatable): TSV with columns tag, gene_id + NEW columns (names not already in the table, nor in
    an earlier annotation file). Rows must be frozen genes; genes without a row get NA (so one file may cover one tag
    or a few genes only). The columns are appended after the module-10 columns, in the order of the files, and listed in
    VERSION.annotation_columns (files + sha256 in VERSION.annotation_files); they never enter count_class / in_* and
    therefore never change the sets (VERSION.sets_sha256 is computed from tag, gene_id, family_class, count_class,
    in_OAF, in_oncA_like, in_union only).
    --locus-annotation FILE (repeatable): the same for the locus table, keyed on tag, locus (VERSION.locus_annotation_*);
    loci without a row get NA; the locus set columns (count_class / in_*) are never touched.
    --require-same-sets refuses to write unless sets_sha256 equals that of the previous freeze.
    --reproduce of an annotated freeze re-reads the annotation files recorded in VERSION and refuses if their sha256
    changed.

Exit status: 0 ok; 1 check failed / validation failed / refused.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import io
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
SRC_DIR_REL = "results/antigen_family"
FROZEN_REL = "config/frozen"
RULE_DOC_REL = "workflow/10_antigen_family/docs/r1_membership.md"
RULE_NAME = ("module-10 round-1 unit-level membership rule (floor 32 bits, margin 10; workflow/10_antigen_family/"
             "docs/r1_membership.md) + module-11 counting rule (one gene = one class: OAF_only / OAF_oncA_mixed / "
             "oncA_like_only)")
ROUND0_REL = "data/antigen_family/round0_snapshot/results_antigen_family"
ROUND0_FILES = ("proteome_family_members.tsv", "proteome_oncA_like.tsv")

GENE_TABLE = "family_membership.tsv"
LOCUS_TABLE = "family_loci_membership.tsv"
FROZEN_TABLES = (GENE_TABLE, LOCUS_TABLE)

# every module-10 file the freeze reads (relative to SRC_DIR_REL)
SOURCES = ("family_union_genes.tsv", "proteome_family_members.tsv", "proteome_oncA_like.tsv",
           "oaf_oncA_mixed_architecture.tsv", "family_counts_by_species_r1.tsv", "locus_membership_r1.tsv",
           "locus_membership_r1_supplement.tsv", "family_loci.tsv", "family_loci_r1_additions.tsv",
           "family_loci_r1_not_OAF.tsv", "members_without_locus.tsv")
MEMBER_SOURCES = ("family_union_genes.tsv", "proteome_family_members.tsv", "proteome_oncA_like.tsv")

COUNT_CLASS = {"OAF_member": "OAF_only", "OAF_oncA_mixed": "OAF_oncA_mixed", "oncA_like": "oncA_like_only",
               "family_associated_noFnIII": "family_associated_noFnIII"}
COUNT_CLASS_ORDER = ["OAF_only", "OAF_oncA_mixed", "oncA_like_only", "family_associated_noFnIII"]
OAF_CC = ("OAF_only", "OAF_oncA_mixed")
ONCA_CC = ("oncA_like_only", "OAF_oncA_mixed")
SET_COLUMNS = ["tag", "gene_id", "family_class", "count_class", "in_OAF", "in_oncA_like", "in_union"]
LOCUS_SET_COLUMNS = ["tag", "locus", "count_class", "in_OAF", "in_oncA_like", "in_union", "family_class", "r1_status"]
# proteome / assembly order of module 10 (28_locus_tables_r1.py); unknown tags sort after these, alphabetically
TAG_ORDER = ["tsol_wbps", "tsol_gb", "tsol_mex", "tsol_hua", "tsol_pun", "tsag", "tasi", "tmul", "htae", "emul",
             "egra", "hmic", "mcor", "ssol", "sman", "smed", "mlig", "hsap", "sscr"]
# assembly tag -> proteome tag of the annotation built on that assembly (28_locus_tables_r1.PROT_TAG)
ASSEMBLY_PROTEOME = {"tsol_wbps": "tsol_wbps", "tsol_mex": "tsol_gb", "tsag": "tsag", "tasi": "tasi",
                     "tmul": "tmul", "htae": "htae", "emul": "emul", "egra": "egra", "hmic": "hmic", "mcor": "mcor"}
# counts-file column -> frozen-table quantity
COUNT_CHECKS = {"final_OAF_member": "OAF_only", "final_OAF_oncA_mixed": "OAF_oncA_mixed",
                "final_oncA_like": "oncA_like_only", "final_family_associated_noFnIII": "family_associated_noFnIII",
                "final_OAF_sensu_stricto_incl_mixed": "OAF", "final_oncA_like_incl_mixed": "oncA_like",
                "final_union_OAF_oncA": "union", "OAF_genes_total": "OAF", "oncA_like_genes_total": "oncA_like",
                "OAF_oncA_mixed": "OAF_oncA_mixed", "family_associated_noFnIII": "family_associated_noFnIII"}


class FreezeError(RuntimeError):
    pass


# ---------------------------------------------------------------------------------------------------- helpers
def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_str(path) -> pd.DataFrame:
    """verbatim strings (no NA conversion, no float re-formatting) -> byte-stable output"""
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_filter=False)


def to_tsv_bytes(df: pd.DataFrame) -> bytes:
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", index=False, lineterminator="\n")
    return buf.getvalue().encode("utf-8")


def tag_key(tags: pd.Series) -> pd.Series:
    pos = {t: i for i, t in enumerate(TAG_ORDER)}
    return tags.map(lambda t: (pos.get(t, len(TAG_ORDER)), t))


def b(x) -> str:
    return "True" if bool(x) else "False"


def file_record(path: Path) -> dict:
    st = path.stat()
    with open(path, "rb") as fh:
        rows = sum(1 for _ in fh) - 1
    return dict(path=str(path.relative_to(REPO)) if str(path).startswith(str(REPO)) else str(path),
                sha256=sha256(path), rows=rows, bytes=st.st_size,
                mtime=_dt.datetime.fromtimestamp(st.st_mtime).astimezone().isoformat(timespec="seconds"))


def sets_sha256(gene_table: pd.DataFrame) -> str:
    s = gene_table[SET_COLUMNS].sort_values(["tag", "gene_id"]).reset_index(drop=True)
    return hashlib.sha256(to_tsv_bytes(s)).hexdigest()


# ---------------------------------------------------------------------------------------------------- build
def build_gene_table(src: Path, freeze_id: str, problems: list) -> pd.DataFrame:
    u = read_str(src / "family_union_genes.tsv")
    m = read_str(src / "proteome_family_members.tsv")
    o = read_str(src / "proteome_oncA_like.tsv")
    mx = read_str(src / "oaf_oncA_mixed_architecture.tsv")

    key = ["tag", "gene_id"]
    for name, d in (("family_union_genes.tsv", u), ("proteome_family_members.tsv", m), ("proteome_oncA_like.tsv", o)):
        dup = d[d.duplicated(key, keep=False)]
        if len(dup):
            problems.append(f"{name}: genes listed twice: {dup[key].values.tolist()[:10]}")
    bad = sorted(set(u.family_class) - set(COUNT_CLASS))
    if bad:
        problems.append(f"family_union_genes.tsv: unknown family_class {bad}")

    # the two member tables must be exactly the OAF / oncA-like slices of the union table, cell by cell
    uk = set(zip(u.tag, u.gene_id))
    exp_m = set(zip(*u[u.family_class.isin(["OAF_member", "OAF_oncA_mixed"])][key].values.T)) if len(u) else set()
    exp_o = set(zip(*u[u.family_class.isin(["oncA_like", "OAF_oncA_mixed"])][key].values.T)) if len(u) else set()
    for name, d, exp in (("proteome_family_members.tsv", m, exp_m), ("proteome_oncA_like.tsv", o, exp_o)):
        got = set(zip(d.tag, d.gene_id))
        if got != exp:
            problems.append(f"{name} vs family_union_genes.tsv: only in {name}: {sorted(got - exp)[:10]}; "
                            f"only in union: {sorted(exp - got)[:10]}")
        if not got <= uk:
            problems.append(f"{name}: genes absent from family_union_genes.tsv: {sorted(got - uk)[:10]}")
        cols = [c for c in d.columns if c not in key]
        miss = [c for c in cols if c not in u.columns]
        if miss:
            problems.append(f"{name}: columns absent from family_union_genes.tsv: {miss}")
            continue
        j = d.merge(u, on=key, how="inner", suffixes=("", "__u"))
        diff = {c: int((j[c] != j[c + "__u"]).sum()) for c in cols if (j[c] != j[c + "__u"]).any()}
        if diff:
            problems.append(f"{name} disagrees with family_union_genes.tsv in cells: {diff}")
    in_m, in_o = set(zip(m.tag, m.gene_id)), set(zip(o.tag, o.gene_id))
    mixed_u = set(zip(*u[u.family_class == "OAF_oncA_mixed"][key].values.T)) if len(u) else set()
    if mixed_u != (in_m & in_o):
        problems.append(f"mixed genes must be in BOTH member tables: union mixed {len(mixed_u)}, "
                        f"in both tables {len(in_m & in_o)}; differing {sorted(mixed_u ^ (in_m & in_o))[:10]}")
    mixed_arch = set(zip(mx.tag, mx.gene_id))
    if mixed_arch != mixed_u:
        problems.append(f"oaf_oncA_mixed_architecture.tsv lists {len(mixed_arch)} genes, union has {len(mixed_u)} "
                        f"mixed; differing {sorted(mixed_arch ^ mixed_u)[:10]}")

    g = u.copy()
    g["count_class"] = g.family_class.map(COUNT_CLASS).fillna("UNKNOWN")
    g["in_OAF"] = g.count_class.isin(OAF_CC).map(b)
    g["in_oncA_like"] = g.count_class.isin(ONCA_CC).map(b)
    g["in_union"] = g.count_class.isin(OAF_CC + ONCA_CC).map(b)
    g["freeze_id"] = freeze_id
    desc = [c for c in u.columns if c not in ("tag", "gene_id", "family_class")]
    g = g[SET_COLUMNS + desc + ["freeze_id"]]
    order = {c: i for i, c in enumerate(COUNT_CLASS_ORDER)}
    g = (g.assign(_t=tag_key(g.tag), _c=g.count_class.map(lambda c: order.get(c, 99)))
          .sort_values(["_t", "_c", "gene_id"]).drop(columns=["_t", "_c"]).reset_index(drop=True))
    per_gene = g.groupby(key).count_class.nunique()
    if (per_gene != 1).any() or g.duplicated(key).any() or (g.count_class == "UNKNOWN").any():
        problems.append("a gene does not have exactly one count_class")
    return g


def build_locus_table(src: Path, freeze_id: str, problems: list) -> pd.DataFrame:
    L = read_str(src / "locus_membership_r1.tsv")
    S = read_str(src / "locus_membership_r1_supplement.tsv")
    F = read_str(src / "family_loci.tsv")
    A = read_str(src / "family_loci_r1_additions.tsv")
    N = read_str(src / "family_loci_r1_not_OAF.tsv")
    M = read_str(src / "members_without_locus.tsv")

    for name, d in (("locus_membership_r1.tsv", L), ("locus_membership_r1_supplement.tsv", S),
                    ("family_loci.tsv", F), ("family_loci_r1_additions.tsv", A)):
        if d.locus.duplicated().any():
            problems.append(f"{name}: duplicated locus ids {d[d.locus.duplicated()].locus.tolist()[:10]}")
    if set(L.locus) & set(S.locus):
        problems.append("locus ids shared by locus_membership_r1.tsv and the supplement")
    for name, d in (("family_loci.tsv", F), ("family_loci_r1_additions.tsv", A), ("family_loci_r1_not_OAF.tsv", N)):
        miss = sorted(set(d.locus) - set(L.locus))
        if miss:
            problems.append(f"{name}: loci absent from locus_membership_r1.tsv: {miss[:10]}")
    cls = dict(zip(L.locus, L.family_class))
    f_bad = F[F.family_class_r1 != F.locus.map(cls)]
    if len(f_bad):
        problems.append(f"family_loci.tsv family_class_r1 disagrees with locus_membership_r1.tsv: {f_bad.locus.tolist()[:10]}")
    a_bad = A[A.family_class != A.locus.map(cls)]
    if len(a_bad):
        problems.append(f"family_loci_r1_additions.tsv family_class disagrees: {a_bad.locus.tolist()[:10]}")
    if set(A.locus) & set(F.locus):
        problems.append("family_loci_r1_additions.tsv lists loci that are rows of family_loci.tsv")
    if not set(N.locus) <= set(F.locus):
        problems.append("family_loci_r1_not_OAF.tsv lists loci that are not rows of family_loci.tsv")
    f_kept = set(F[F.in_final_OAF_set == "True"].locus)
    if f_kept & set(N.locus) or (set(F.locus) - f_kept) != set(N.locus):
        problems.append("family_loci.tsv in_final_OAF_set == False must be exactly family_loci_r1_not_OAF.tsv")

    # gene -> locus: own-annotation self-map of the member genes (members_without_locus.tsv, column overlapping_loci)
    own = M[M.apply(lambda r: ASSEMBLY_PROTEOME.get(r.assembly) == r.proteome_tag, axis=1)]
    loc_genes: dict = {}
    for r in own.itertuples():
        for lc in [x for x in r.overlapping_loci.split(";") if x and x != "NA"]:
            loc_genes.setdefault(lc, set()).add(r.gene_id)
    for r in S.itertuples():
        for gid in [x for x in r.members.split(";") if x and x != "NA"]:
            loc_genes.setdefault(r.locus, set()).add(gid)

    base_cols = ["locus", "tag", "source", "contig", "start", "end", "strand", "family_class", "architecture",
                 "canonical_small_antigen", "unit_order", "n_units", "n_OAF_units", "n_oncA_like_units", "length",
                 "integrity_flags", "nearest_named_type", "named_type_call"]
    LL = L.reindex(columns=base_cols + ["contig_edge"]).copy()
    SS = S.reindex(columns=base_cols).copy()
    SS["contig_edge"] = ""
    T = pd.concat([LL, SS], ignore_index=True).fillna("")
    for c in ("start", "end", "length", "n_units", "n_OAF_units", "n_oncA_like_units"):   # 4421586.0 -> 4421586
        T[c] = T[c].map(lambda v: v[:-2] if isinstance(v, str) and v.endswith(".0") else v)
    T["count_class"] = T.family_class.map(lambda c: COUNT_CLASS.get(c, "not_member" if c in ("none", "") else c))
    T["in_OAF"] = T.count_class.isin(OAF_CC).map(b)
    T["in_oncA_like"] = T.count_class.isin(ONCA_CC).map(b)
    T["in_union"] = T.count_class.isin(OAF_CC + ONCA_CC).map(b)

    fset, aset, nset, sset = set(F.locus), set(A.locus), set(N.locus), set(S.locus)

    def status(lc, in_oaf):
        if lc in nset:
            return "round0_listed_not_OAF_r1"
        if lc in fset:
            return "round0_listed_OAF_r1"
        if lc in aset:
            return "r1_addition"
        if lc in sset:
            return "r1_supplement_selfmap" if in_oaf else "r1_supplement_selfmap_nonOAF"
        return "not_listed"
    T["round0_listed"] = T.locus.isin(fset).map(b)
    T["r1_status"] = [status(lc, io == "True") for lc, io in zip(T.locus, T.in_OAF)]
    stray = T[(T.in_OAF == "True") & (T.r1_status == "not_listed")]
    if len(stray):
        problems.append(f"OAF loci in neither family_loci.tsv nor the additions/supplement: {stray.locus.tolist()[:10]}")

    # model coordinates (the locus model the expression / read modules use)
    mod = {}
    for r in F.itertuples():
        mod[r.locus] = ("family_loci.tsv", r.start, r.end, r.exons, r.completeness, r.subfamily, r.existing_model,
                        r.contig_len)
    for r in A.itertuples():
        mod[r.locus] = ("family_loci_r1_additions.tsv", r.start, r.end, r.exons, r.completeness, r.round0_class, "",
                        r.contig_len)
    for r in S.itertuples():
        mod[r.locus] = ("locus_membership_r1_supplement.tsv", r.start, r.end, r.exons, "", "", "", "")
    empty = ("", "", "", "", "", "", "", "")
    cols = ["model_source", "model_start", "model_end", "model_exons", "completeness", "round0_subfamily_or_class",
            "existing_model_round0", "contig_len"]
    for i, c in enumerate(cols):
        T[c] = [mod.get(lc, empty)[i] for lc in T.locus]
    for c in ("model_start", "model_end"):
        T[c] = T[c].map(lambda v: v[:-2] if isinstance(v, str) and v.endswith(".0") else v)
    T["member_genes"] = [";".join(sorted(loc_genes.get(lc, ()))) for lc in T.locus]
    T["freeze_id"] = freeze_id
    out_cols = (["tag", "locus", "source", "contig", "start", "end", "strand", "count_class", "in_OAF",
                 "in_oncA_like", "in_union", "family_class", "round0_listed", "r1_status", "member_genes",
                 "existing_model_round0", "model_source", "model_start", "model_end", "model_exons", "completeness",
                 "round0_subfamily_or_class", "contig_len", "contig_edge", "architecture", "canonical_small_antigen",
                 "unit_order", "n_units", "n_OAF_units", "n_oncA_like_units", "length", "integrity_flags",
                 "nearest_named_type", "named_type_call", "freeze_id"])
    T = T[out_cols]
    T = (T.assign(_t=tag_key(T.tag), _s=T.locus.str.split(":").str[1].fillna(""))
          .sort_values(["_t", "_s", "locus"]).drop(columns=["_t", "_s"]).reset_index(drop=True))
    return T


def gene_counts(g: pd.DataFrame, tags) -> dict:
    out = {}
    for t in tags:
        s = g[g.tag == t]
        c = s.count_class.value_counts().to_dict()
        out[t] = dict(OAF_only=int(c.get("OAF_only", 0)), OAF_oncA_mixed=int(c.get("OAF_oncA_mixed", 0)),
                      oncA_like_only=int(c.get("oncA_like_only", 0)),
                      family_associated_noFnIII=int(c.get("family_associated_noFnIII", 0)),
                      OAF=int((s.in_OAF == "True").sum()), oncA_like=int((s.in_oncA_like == "True").sum()),
                      union=int((s.in_union == "True").sum()), rows=int(len(s)))
    return out


def locus_counts(T: pd.DataFrame) -> dict:
    out = {}
    for t in sorted(set(T.tag), key=lambda x: (TAG_ORDER.index(x) if x in TAG_ORDER else 99, x)):
        s = T[T.tag == t]
        out[t] = dict(loci=int(len(s)), OAF=int((s.in_OAF == "True").sum()),
                      oncA_like=int((s.in_oncA_like == "True").sum()), union=int((s.in_union == "True").sum()),
                      round0_listed=int((s.round0_listed == "True").sum()),
                      **{k: int(v) for k, v in sorted(s.r1_status.value_counts().items())})
    return out


def validate_counts(g: pd.DataFrame, src: Path, problems: list) -> list:
    cnt = read_str(src / "family_counts_by_species_r1.tsv")
    tags = list(cnt.tag)
    extra = sorted(set(g.tag) - set(tags))
    if extra:
        problems.append(f"tags in the member tables but not in family_counts_by_species_r1.tsv: {extra}")
    gc = gene_counts(g, tags)
    for r in cnt.itertuples():
        for col, q in COUNT_CHECKS.items():
            if col not in cnt.columns:
                continue
            v = getattr(r, col)
            exp = int(float(v)) if v not in ("", "NA") else 0
            if gc[r.tag][q] != exp:
                problems.append(f"count mismatch {r.tag} {col}: family_counts_by_species_r1.tsv {exp}, "
                                f"freeze {gc[r.tag][q]}")
    return tags


def apply_annotation(g: pd.DataFrame, path: Path, problems: list, key=("tag", "gene_id"),
                     set_columns=None) -> tuple:
    """append the NEW columns of an annotation TSV (keyed on `key`) to a frozen table; the set-defining columns
    (gene table: SET_COLUMNS; locus table: LOCUS_SET_COLUMNS) and the row order must not change"""
    key = list(key)
    set_columns = set_columns or SET_COLUMNS
    a = read_str(path)
    if not set(key) <= set(a.columns):
        problems.append(f"annotation {path}: needs columns {', '.join(key)}")
        return g, []
    new = [c for c in a.columns if c not in key]
    clash = [c for c in new if c in g.columns]
    if clash:
        problems.append(f"annotation {path}: columns already in the table: {clash}")
        return g, []
    if a.duplicated(key).any():
        problems.append(f"annotation {path}: duplicated keys")
    unknown = set(zip(*[a[k] for k in key])) - set(zip(*[g[k] for k in key]))
    if unknown:
        problems.append(f"annotation {path}: keys not in the frozen table: {sorted(unknown)[:10]}")
    g = g.copy()                                    # never modify the caller's frame
    before = hashlib.sha256(to_tsv_bytes(g[[c for c in set_columns if c in g.columns]])).hexdigest()
    fid = g.pop("freeze_id")
    order = g[key].copy()
    g = g.merge(a, on=key, how="left").fillna({c: "NA" for c in new})
    if not g[key].equals(order):
        problems.append(f"annotation {path}: row order changed")
    g["freeze_id"] = fid.values
    if hashlib.sha256(to_tsv_bytes(g[[c for c in set_columns if c in g.columns]])).hexdigest() != before:
        problems.append("annotation changed the set-defining columns")
    return g, new


# ---------------------------------------------------------------------------------------------------- README
README = """# Frozen family membership (`config/frozen/`)

Freeze id: **{fid}** (created {created}; previous freeze: {prev}). Written by `workflow/lib/freeze_membership.py`
only; read through `workflow/lib/family_membership.py` only. Review point S3-04.

## What it is
One frozen copy of the module-10 round-1 membership of the FnIII-like oncosphere-antigen family (OAF) and the
oncA-like FnIII group, for every proteome tag and every genome assembly tag:

| file | content |
|---|---|
| `family_membership.tsv` | one row per (tag, gene_id); module-10 columns of `family_union_genes.tsv` + `count_class`, `in_OAF`, `in_oncA_like`, `in_union`, `freeze_id` |
| `family_loci_membership.tsv` | one row per genome locus (all assembly tags): class, `in_*`, round-1 status (`round0_listed_OAF_r1`, `round0_listed_not_OAF_r1`, `r1_addition`, `r1_supplement_selfmap`, `not_listed`), locus-model coordinates, member genes mapped onto the locus |
| `VERSION` | JSON: freeze id, time, rule, sha256 / rows / mtime of every source, per-tag counts, `sets_sha256` |
| `SHA256SUMS` | sha256 of the two tables (`sha256sum -c SHA256SUMS`) |
| `history/<id>/` | earlier freezes |

`round0_baseline/` is NOT part of this freeze (owned by the module-11 integration work).

## Counting rule (plain words)
Every gene is counted once, in exactly one `count_class`:
* `OAF_only`: at least one OAF unit, no oncA-like unit;
* `OAF_oncA_mixed`: units of both kinds (e.g. OAF-gen-oncA-oncA);
* `oncA_like_only`: oncA-like units, no OAF unit;
* `family_associated_noFnIII`: no FnIII unit; listed, never a member.

"OAF genes" (`in_OAF`) = OAF_only + mixed; "oncA-like unit-bearing genes" (`in_oncA_like`) = oncA_like_only + mixed.
A mixed gene is therefore in both sets; the two numbers overlap by the mixed genes and are never added.
The union (`in_union`) = OAF_only + mixed + oncA_like_only, each gene once. T. solium WBPS: 42 OAF, 18
oncA-like unit-bearing, 3 mixed, union 57.
{annotation}
## Use
Python: `sys.path.insert(0, str(REPO / "workflow" / "lib")); import family_membership as fm`, then
`fm.gene_sets("tsol_wbps")["OAF"]`, `fm.counts("tsol_wbps")`, `fm.loci("tsol_wbps")`, `fm.freeze_id()`,
`fm.oaf_members_frame()` / `fm.onca_like_frame()` (legacy column layout); the pre-revision membership as a named
baseline: `fm.gene_sets("tsol_wbps", version="round0")`. No script opens the module-10 member tables directly.
R (no R script needs membership at freeze 1):
`m <- read.delim("config/frozen/family_membership.tsv", colClasses = "character", na.strings = "NA");
oaf <- m$gene_id[m$tag == "tsol_wbps" & m$in_OAF == "True"]` (verify first with
`python -B workflow/lib/freeze_membership.py --check --frozen-only`).

## How to cut a new freeze (WP2-D final-integration lead only)
1. Module 10 has finished writing `results/antigen_family/` (`--check` reports which sources changed).
2. `python -B workflow/lib/freeze_membership.py --new-freeze freezeN [--annotation FILE] [--require-same-sets]`
   (validation is built in; it refuses to overwrite an existing id unless `--force`).
3. `python -B -m pytest -q -p no:cacheprovider tests/v2/test_family_membership.py`, then regenerate the modules that
   read membership (06, 08, 09, 12, 13, 14, 15, 11).
Nobody else writes into this directory; after freeze 2 any change of membership cannot enter the paper.
"""


def annotation_readme(ann_files, loc_files) -> str:
    """README section listing the annotation columns of this freeze (empty when there are none)"""
    if not ann_files and not loc_files:
        return ""
    out = ["", "## Annotation columns (descriptive; never part of the sets)",
           "Appended after the module-10 columns from the files below (sha256 in `VERSION`); a gene / locus without a row",
           "has `NA`. They never enter `count_class` / `in_*` and therefore never change a set or a count (`sets_sha256`).",
           "A mixed gene (`count_class` OAF_oncA_mixed) is still counted once: in `in_OAF` and in `in_oncA_like`, once in",
           "the union; `mixed_architecture_verification_r2` (S1-14) only says whether its gene model was verified as",
           "one transcript.", ""]
    for kind, files in (("gene table (`family_membership.tsv`)", ann_files), ("locus table (`family_loci_membership.tsv`)", loc_files)):
        for f in files:
            out.append(f"* {kind}, `{f['path']}`: " + ", ".join(f"`{c}`" for c in f["columns"]))
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------------------------------- write
def atomic_write(path: Path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix="." + path.name + ".", dir=path.parent)
    with os.fdopen(fd, "wb") as fh:
        fh.write(data)
    os.chmod(tmp, 0o644)
    os.replace(tmp, path)


def _as_list(x):
    if not x:
        return []
    return [x] if isinstance(x, (str, Path)) else list(x)


def _ann_record(p: Path) -> dict:
    p = Path(p)
    rp = str(p.resolve().relative_to(REPO)) if str(p.resolve()).startswith(str(REPO)) else str(p)
    return dict(path=rp, sha256=sha256(p))


def cut(freeze_id: str, out_dir: Path, created: str, previous, annotation, require_same_sets: bool,
        prev_sets_sha=None, src: Path = None, locus_annotation=None) -> dict:
    src = src or (REPO / SRC_DIR_REL)
    before = {f: file_record(src / f) for f in SOURCES}
    problems: list = []
    g = build_gene_table(src, freeze_id, problems)
    tags = validate_counts(g, src, problems)
    ann_cols, ann_files, loc_cols, loc_files = [], [], [], []
    for f in _as_list(annotation):
        g, cols = apply_annotation(g, Path(f), problems)
        ann_cols += cols
        ann_files.append(dict(_ann_record(f), columns=cols))
    T = build_locus_table(src, freeze_id, problems)
    for f in _as_list(locus_annotation):
        T, cols = apply_annotation(T, Path(f), problems, key=("tag", "locus"), set_columns=LOCUS_SET_COLUMNS)
        loc_cols += cols
        loc_files.append(dict(_ann_record(f), columns=cols))
    after = {f: file_record(src / f) for f in SOURCES}
    changed = [f for f in SOURCES if before[f]["sha256"] != after[f]["sha256"] or before[f]["mtime"] != after[f]["mtime"]]
    if changed:
        problems.append(f"source files changed WHILE the freeze was read (another team is writing): {changed}")
    s_sha = sets_sha256(g)
    if require_same_sets and prev_sets_sha and s_sha != prev_sets_sha:
        problems.append(f"--require-same-sets: sets_sha256 {s_sha} differs from the previous freeze {prev_sets_sha}")
    if problems:
        raise FreezeError("validation failed:\n  " + "\n  ".join(problems))

    tables = {GENE_TABLE: to_tsv_bytes(g), LOCUS_TABLE: to_tsv_bytes(T)}
    sums = "".join(f"{hashlib.sha256(tables[n]).hexdigest()}  {n}\n" for n in FROZEN_TABLES).encode()
    r0 = {f: file_record(REPO / ROUND0_REL / f) for f in ROUND0_FILES if (REPO / ROUND0_REL / f).exists()}
    version = dict(
        freeze_id=freeze_id, created=created, previous_freeze_id=previous,
        writer="workflow/lib/freeze_membership.py", reader="workflow/lib/family_membership.py",
        rule=RULE_NAME, rule_document=RULE_DOC_REL, rule_document_sha256=sha256(REPO / RULE_DOC_REL),
        counting_rule="count_class: OAF_member->OAF_only, OAF_oncA_mixed->OAF_oncA_mixed, oncA_like->oncA_like_only, "
                      "family_associated_noFnIII->family_associated_noFnIII; in_OAF=OAF_only|mixed; "
                      "in_oncA_like=oncA_like_only|mixed; in_union=in_OAF|in_oncA_like",
        source_dir=SRC_DIR_REL,
        sources={f: dict(sha256=after[f]["sha256"], rows=after[f]["rows"], bytes=after[f]["bytes"],
                         mtime=after[f]["mtime"]) for f in SOURCES},
        tables={n: dict(sha256=hashlib.sha256(tables[n]).hexdigest(),
                        rows=tables[n].count(b"\n") - 1) for n in FROZEN_TABLES},
        set_columns=SET_COLUMNS, annotation_columns=ann_cols, sets_sha256=s_sha,
        **({"annotation_files": ann_files} if ann_files else {}),
        **({"locus_annotation_columns": loc_cols, "locus_annotation_files": loc_files} if loc_files else {}),
        gene_counts_by_tag=gene_counts(g, tags), locus_counts_by_tag=locus_counts(T),
        named_versions=dict(current=dict(dir=FROZEN_REL, freeze_id=freeze_id),
                            round0=dict(dir=ROUND0_REL, description="pre-revision (round-0) membership; named "
                                        "BASELINE for sensitivity runs only (modules 08/09/14)",
                                        files={f: dict(sha256=v["sha256"], rows=v["rows"]) for f, v in r0.items()})),
    )
    vbytes = (json.dumps(version, indent=1, sort_keys=True) + "\n").encode()
    prev_txt = previous or "none"
    readme = README.format(fid=freeze_id, created=created, prev=prev_txt,
                           annotation=annotation_readme(ann_files, loc_files)).encode()
    out_dir.mkdir(parents=True, exist_ok=True)
    for n in FROZEN_TABLES:
        atomic_write(out_dir / n, tables[n])
    atomic_write(out_dir / "README.md", readme)
    atomic_write(out_dir / "SHA256SUMS", sums)
    atomic_write(out_dir / "VERSION", vbytes)        # last: a freeze is complete when VERSION names it
    return version


# ---------------------------------------------------------------------------------------------------- check
def read_version(d: Path) -> dict:
    p = d / "VERSION"
    if not p.exists():
        raise FreezeError(f"{p} missing (no freeze cut yet)")
    return json.loads(p.read_text())


def check_frozen(d: Path) -> list:
    msgs = []
    sums = d / "SHA256SUMS"
    if not sums.exists():
        return [f"{sums} missing"]
    for line in sums.read_text().splitlines():
        if not line.strip():
            continue
        h, n = line.split(None, 1)
        n = n.strip().lstrip("*")
        p = d / n
        if not p.exists():
            msgs.append(f"frozen file missing: {n}")
        elif sha256(p) != h:
            msgs.append(f"frozen file modified: {n} (sha256 {sha256(p)} != SHA256SUMS {h})")
    v = read_version(d)
    for n, rec in v.get("tables", {}).items():
        if (d / n).exists() and sha256(d / n) != rec["sha256"]:
            msgs.append(f"frozen file {n} differs from VERSION record")
    return msgs


def check_sources(d: Path, src: Path = None) -> list:
    src = src or (REPO / SRC_DIR_REL)
    v = read_version(d)
    msgs = []
    for f, rec in v["sources"].items():
        p = src / f
        if not p.exists():
            msgs.append(f"source missing: {SRC_DIR_REL}/{f}")
        elif sha256(p) != rec["sha256"]:
            msgs.append(f"source changed since {v['freeze_id']}: {SRC_DIR_REL}/{f} (recorded mtime {rec['mtime']})")
    if sha256(REPO / RULE_DOC_REL) != v["rule_document_sha256"]:
        msgs.append(f"rule document changed since {v['freeze_id']}: {RULE_DOC_REL}")
    for f, rec in v.get("named_versions", {}).get("round0", {}).get("files", {}).items():
        p = REPO / ROUND0_REL / f
        if not p.exists() or sha256(p) != rec["sha256"]:
            msgs.append(f"round-0 baseline file changed or missing: {ROUND0_REL}/{f}")
    return msgs


# ---------------------------------------------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true", help="sources unchanged since the freeze + frozen files intact")
    mode.add_argument("--new-freeze", metavar="ID", help="cut a new freeze with this id (e.g. freeze2)")
    mode.add_argument("--reproduce", action="store_true",
                      help="re-cut the CURRENT freeze (same id and time) into --out-dir, for a byte-identity check")
    ap.add_argument("--frozen-only", action="store_true", help="with --check: only verify the frozen files")
    ap.add_argument("--force", action="store_true", help="with --new-freeze: allow re-using an existing id")
    ap.add_argument("--annotation", action="append", default=[],
                    help="TSV (tag, gene_id, new columns) appended without changing the sets (repeatable)")
    ap.add_argument("--locus-annotation", action="append", default=[],
                    help="TSV (tag, locus, new columns) appended to the locus table without changing it (repeatable)")
    ap.add_argument("--require-same-sets", action="store_true", help="refuse if the gene sets differ from the previous freeze")
    ap.add_argument("--out-dir", help="output directory (default config/frozen; tests and --reproduce)")
    ap.add_argument("--frozen-dir", help="frozen directory to check / to take the current freeze from (default config/frozen)")
    ap.add_argument("--source-dir", help=argparse.SUPPRESS)   # tests only
    a = ap.parse_args(argv)
    frozen = Path(a.frozen_dir) if a.frozen_dir else REPO / FROZEN_REL
    src = Path(a.source_dir) if a.source_dir else None
    try:
        if a.check:
            msgs = check_frozen(frozen) + ([] if a.frozen_only else check_sources(frozen, src))
            v = read_version(frozen)
            if msgs:
                print(f"FAIL ({v.get('freeze_id')}):\n  " + "\n  ".join(msgs), file=sys.stderr)
                return 1
            print(f"OK {v['freeze_id']} ({v['created']}): frozen tables match SHA256SUMS"
                  + ("" if a.frozen_only else "; module-10 sources and rule document unchanged"))
            return 0
        if a.reproduce:
            if not a.out_dir:
                raise FreezeError("--reproduce needs --out-dir")
            v = read_version(frozen)
            ann, lann = [], []
            for kind, lst in (("annotation_files", ann), ("locus_annotation_files", lann)):
                for rec in v.get(kind, []):
                    p = REPO / rec["path"] if not Path(rec["path"]).is_absolute() else Path(rec["path"])
                    if not p.exists() or sha256(p) != rec["sha256"]:
                        raise FreezeError(f"--reproduce: annotation file {rec['path']} missing or changed since "
                                          f"{v['freeze_id']} (sha256 recorded in VERSION)")
                    lst.append(p)
            if v.get("annotation_columns") and not ann:
                raise FreezeError("--reproduce of an annotated freeze needs the annotation file; use --new-freeze "
                                  "--annotation into --out-dir instead")
            cut(v["freeze_id"], Path(a.out_dir), v["created"], v.get("previous_freeze_id"), ann, False, src=src,
                locus_annotation=lann)
            print(f"reproduced {v['freeze_id']} into {a.out_dir}")
            return 0
        # --new-freeze
        out = Path(a.out_dir) if a.out_dir else frozen
        prev, prev_sets = None, None
        if (out / "VERSION").exists():
            pv = read_version(out)
            prev, prev_sets = pv["freeze_id"], pv.get("sets_sha256")
        hist = out / "history"
        if (a.new_freeze == prev or (hist / a.new_freeze).exists()) and not a.force:
            raise FreezeError(f"freeze id {a.new_freeze} exists already (use a new id, or --force)")
        if prev and prev != a.new_freeze:
            if check_frozen(out):
                raise FreezeError(f"current freeze {prev} is not intact; refusing to archive it: {check_frozen(out)}")
            (hist / prev).mkdir(parents=True, exist_ok=True)
            for n in FROZEN_TABLES + ("VERSION", "SHA256SUMS", "README.md"):
                if (out / n).exists():
                    shutil.copy2(out / n, hist / prev / n)
        created = _dt.datetime.now().astimezone().isoformat(timespec="seconds")
        v = cut(a.new_freeze, out, created, prev if prev != a.new_freeze else (read_version(out).get("previous_freeze_id")),
                a.annotation, a.require_same_sets, prev_sets, src=src, locus_annotation=a.locus_annotation)
        print(f"freeze {v['freeze_id']} written to {out} (previous: {v['previous_freeze_id']}); sets_sha256 {v['sets_sha256']}")
        for t, c in v["gene_counts_by_tag"].items():
            if c["rows"]:
                print(f"  {t:10s} OAF {c['OAF']:4d}  oncA-like {c['oncA_like']:4d}  mixed {c['OAF_oncA_mixed']:3d}  "
                      f"union {c['union']:4d}  noFnIII {c['family_associated_noFnIII']}")
        return 0
    except FreezeError as e:
        print(f"freeze_membership: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
