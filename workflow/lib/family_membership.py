"""Loader of the frozen OAF / oncA-like family membership (review point S3-04). The ONLY way module code reads
family membership; written by workflow/lib/freeze_membership.py into config/frozen/ (see config/frozen/README.md).

    import sys; sys.path.insert(0, str(REPO / "workflow" / "lib")); import family_membership as fm
    fm.gene_sets("tsol_wbps")            # dict of sets of gene_id: OAF, oncA_like, mixed, OAF_only, oncA_like_only,
                                         #   union, family_associated_noFnIII
    fm.counts("tsol_wbps")               # dict of counts (same keys) ; fm.counts() -> DataFrame, one row per tag
    fm.load(tag=None)                    # the frozen gene table (DataFrame; in_* columns are bool)
    fm.loci(tag=None)                    # the frozen locus table (round-1 locus list; supplement self-map loci opt-in)
    fm.freeze_id() ; fm.provenance()     # freeze id ; dict for provenance records (freeze id, sha256 of the tables)
    fm.oaf_members_frame() / fm.onca_like_frame()   # rows/columns of the legacy proteome_family_members.tsv /
                                                    # proteome_oncA_like.tsv (drop-in for a pd.read_csv of those)
Named versions (never arbitrary paths): "current" (the freeze; default) and "round0" (pre-revision membership,
data/antigen_family/round0_snapshot/results_antigen_family/; a named BASELINE for sensitivity runs of modules
08/09/14 only). Round 0 has no unit-level classes: OAF = rows of its proteome_family_members.tsv, oncA_like = rows of
its proteome_oncA_like.tsv (no gene is in both, so mixed is empty).

Integrity: on first use the frozen tables are checked against config/frozen/SHA256SUMS (and the round-0 files against
the sha256 recorded in VERSION); any mismatch raises FrozenMembershipError. Test-only override: environment variable
FAMILY_MEMBERSHIP_TEST_DIR = another frozen directory (unit tests only; a warning is printed).
"""
from __future__ import annotations

import hashlib
import io
import json
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
FROZEN_DIR = REPO / "config" / "frozen"
TEST_ENV = "FAMILY_MEMBERSHIP_TEST_DIR"
GENE_TABLE = "family_membership.tsv"
LOCUS_TABLE = "family_loci_membership.tsv"
VERSIONS = ("current", "round0")
ROUND0_REL = "data/antigen_family/round0_snapshot/results_antigen_family"
SET_NAMES = ("OAF", "oncA_like", "mixed", "OAF_only", "oncA_like_only", "union", "family_associated_noFnIII")
BOOL_COLS = ("in_OAF", "in_oncA_like", "in_union")
# column layout of the legacy module-10 member tables (proteome_family_members.tsv == proteome_oncA_like.tsv layout)
LEGACY_COLUMNS = ["protein", "tag", "gene_id", "length", "family_class", "family_class_incl_same_species",
                  "call_depends_on_same_species_exclusion", "architecture", "canonical_small_antigen", "unit_order",
                  "n_units", "n_OAF_units", "n_oncA_like_units", "n_generic_units", "n_unassigned_units",
                  "unit_classes", "units", "unit_coverages", "best_OAF_unit_margin", "best_oncA_like_unit_margin",
                  "full_hmm_best", "full_hmm_seq_bits", "full_hmm_hit", "signal_peptide_deepsig", "integrity_flags",
                  "old_class", "old_best_subfamily_hmm", "old_core_minus_background_bits", "old_confidence",
                  "nearest_named_type", "nearest_named_type_bits", "second_named_type", "second_named_type_bits",
                  "named_type_call"]

_verified: dict = {}
_cache: dict = {}


class FrozenMembershipError(RuntimeError):
    pass


def _sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def frozen_dir() -> Path:
    d = os.environ.get(TEST_ENV)
    if d:
        if d not in _cache.setdefault("_warned", set()):
            print(f"family_membership: TEST override {TEST_ENV}={d}", file=sys.stderr)
            _cache["_warned"].add(d)
        return Path(d)
    return FROZEN_DIR


def _version_record(d: Path) -> dict:
    p = d / "VERSION"
    if not p.exists():
        raise FrozenMembershipError(f"{p} missing: no membership freeze (run workflow/lib/freeze_membership.py)")
    return json.loads(p.read_text())


def _verify(d: Path) -> dict:
    key = str(d.resolve())
    if key in _verified:
        return _verified[key]
    sums = d / "SHA256SUMS"
    if not sums.exists():
        raise FrozenMembershipError(f"{sums} missing")
    bad = []
    for line in sums.read_text().splitlines():
        if not line.strip():
            continue
        h, n = line.split(None, 1)
        p = d / n.strip().lstrip("*")
        if not p.exists():
            bad.append(f"{p.name}: missing")
        elif _sha256(p) != h:
            bad.append(f"{p.name}: sha256 differs from SHA256SUMS")
    if bad:
        raise FrozenMembershipError(f"frozen membership in {d} fails its checksums: {bad}")
    v = _version_record(d)
    _verified[key] = v
    return v


def _check_version(version):
    if version not in VERSIONS:
        raise ValueError(f"unknown membership version {version!r}; named versions: {VERSIONS}")


def freeze_id(version: str = "current") -> str:
    _check_version(version)
    v = _verify(frozen_dir())
    return v["freeze_id"] if version == "current" else "round0"


def provenance(version: str = "current") -> dict:
    """for provenance records: version, freeze id, path and sha256 of the table(s) read"""
    _check_version(version)
    d = frozen_dir()
    v = _verify(d)
    if version == "current":
        return dict(version="current", freeze_id=v["freeze_id"], created=v["created"],
                    path=_rel(d / GENE_TABLE), sha256=v["tables"][GENE_TABLE]["sha256"],
                    loci_sha256=v["tables"][LOCUS_TABLE]["sha256"], sets_sha256=v["sets_sha256"])
    r0 = v["named_versions"]["round0"]
    return dict(version="round0", freeze_id="round0", baseline_of=v["freeze_id"], path=r0["dir"],
                sha256={f: rec["sha256"] for f, rec in r0["files"].items()})


def _rel(p: Path) -> str:
    try:
        return str(Path(p).resolve().relative_to(REPO))
    except ValueError:
        return str(p)


def _read_frozen(name: str) -> pd.DataFrame:
    d = frozen_dir()
    _verify(d)
    k = (str(d), name)
    if k not in _cache:
        df = pd.read_csv(d / name, sep="\t", dtype={"gene_id": str, "protein": str, "tag": str, "locus": str,
                                                    "member_genes": str, "existing_model_round0": str})
        for c in BOOL_COLS + ("round0_listed",):
            if c in df.columns:
                df[c] = df[c].astype(str).eq("True")
        _cache[k] = df
    return _cache[k].copy()


def _round0() -> pd.DataFrame:
    d = frozen_dir()
    v = _verify(d)
    k = (str(d), "round0")
    if k not in _cache:
        r0 = v["named_versions"]["round0"]
        base = REPO / r0["dir"]
        frames = []
        for f, cls in (("proteome_family_members.tsv", "OAF_member"), ("proteome_oncA_like.tsv", "oncA_like")):
            p = base / f
            rec = r0["files"].get(f)
            if not p.exists() or rec is None or _sha256(p) != rec["sha256"]:
                raise FrozenMembershipError(f"round-0 baseline file {p} missing or changed (sha256 recorded in VERSION)")
            x = pd.read_csv(p, sep="\t", dtype={"gene_id": str, "protein": str})
            x["family_class"] = cls
            frames.append(x)
        both = set(zip(frames[0].tag, frames[0].gene_id)) & set(zip(frames[1].tag, frames[1].gene_id))
        if both:
            raise FrozenMembershipError(f"round-0 tables share genes {sorted(both)[:5]}; the round-0 view assumes none")
        df = pd.concat(frames, ignore_index=True)
        df["count_class"] = df.family_class.map({"OAF_member": "OAF_only", "oncA_like": "oncA_like_only"})
        df["in_OAF"] = df.count_class.eq("OAF_only")
        df["in_oncA_like"] = df.count_class.eq("oncA_like_only")
        df["in_union"] = True
        df["freeze_id"] = "round0"
        _cache[k] = df
    return _cache[k].copy()


def load(tag=None, version: str = "current") -> pd.DataFrame:
    """gene table: one row per (tag, gene_id); tag = None (all), a tag, or an iterable of tags"""
    _check_version(version)
    df = _read_frozen(GENE_TABLE) if version == "current" else _round0()
    if tag is not None:
        tags = [tag] if isinstance(tag, str) else list(tag)
        df = df[df.tag.isin(tags)]
    return df.reset_index(drop=True)


def gene_sets(tag, version: str = "current") -> dict:
    """dict of sets of gene_id for ONE tag (gene ids are unique within a tag only)"""
    if not isinstance(tag, str):
        raise TypeError("gene_sets() takes one tag; use pairs(...) for several tags")
    d = load(tag, version)
    cc = d.groupby("count_class").gene_id.apply(set).to_dict()
    return dict(OAF=set(d.gene_id[d.in_OAF]), oncA_like=set(d.gene_id[d.in_oncA_like]),
                mixed=set(cc.get("OAF_oncA_mixed", ())), OAF_only=set(cc.get("OAF_only", ())),
                oncA_like_only=set(cc.get("oncA_like_only", ())), union=set(d.gene_id[d.in_union]),
                family_associated_noFnIII=set(cc.get("family_associated_noFnIII", ())))


def pairs(set_name: str, tags=None, version: str = "current") -> set:
    """set of (tag, gene_id) of one named set over several tags (all tags if None)"""
    if set_name not in SET_NAMES:
        raise ValueError(f"unknown set {set_name!r}; one of {SET_NAMES}")
    d = load(tags, version)
    m = {"OAF": d.in_OAF, "oncA_like": d.in_oncA_like, "union": d.in_union,
         "mixed": d.count_class.eq("OAF_oncA_mixed"), "OAF_only": d.count_class.eq("OAF_only"),
         "oncA_like_only": d.count_class.eq("oncA_like_only"),
         "family_associated_noFnIII": d.count_class.eq("family_associated_noFnIII")}[set_name]
    return set(zip(d.tag[m], d.gene_id[m]))


def counts(tag=None, version: str = "current"):
    """counts of every named set: dict for one tag, DataFrame (one row per tag present) otherwise"""
    if isinstance(tag, str):
        return {k: len(v) for k, v in gene_sets(tag, version).items()}
    d = load(tag, version)
    rows = [dict(tag=t, **{k: len(v) for k, v in gene_sets(t, version).items()}) for t in d.tag.drop_duplicates()]
    return pd.DataFrame(rows, columns=["tag", *SET_NAMES])


def loci(tag=None, include_supplement: bool = False) -> pd.DataFrame:
    """frozen round-1 locus table (current version only). Without include_supplement the self-map supplement loci
    (r1_status r1_supplement_selfmap*) are left out, so tsol_wbps gives the 88 round-1 OAF loci (in_OAF)."""
    df = _read_frozen(LOCUS_TABLE)
    if not include_supplement:
        df = df[~df.r1_status.str.startswith("r1_supplement_selfmap")]
    if tag is not None:
        tags = [tag] if isinstance(tag, str) else list(tag)
        df = df[df.tag.isin(tags)]
    return df.reset_index(drop=True)


def _legacy(mask_col: str, tag, version, read_csv_kwargs) -> pd.DataFrame:
    if version == "round0":
        f = "proteome_family_members.tsv" if mask_col == "in_OAF" else "proteome_oncA_like.tsv"
        _round0()   # verifies the sha256
        df = pd.read_csv(REPO / _verify(frozen_dir())["named_versions"]["round0"]["dir"] / f, sep="\t",
                         **read_csv_kwargs)
        if tag is not None:
            tags = [tag] if isinstance(tag, str) else list(tag)
            df = df[df.tag.isin(tags)].reset_index(drop=True)
        return df
    d = frozen_dir()
    _verify(d)
    raw = pd.read_csv(d / GENE_TABLE, sep="\t", dtype=str, keep_default_na=False, na_filter=False)
    raw = raw[raw[mask_col] == "True"]
    if tag is not None:
        tags = [tag] if isinstance(tag, str) else list(tag)
        raw = raw[raw.tag.isin(tags)]
    raw = raw.sort_values("protein", kind="mergesort")      # row order of the legacy files (sorted by protein)
    buf = io.StringIO()
    raw[LEGACY_COLUMNS].to_csv(buf, sep="\t", index=False)
    buf.seek(0)
    return pd.read_csv(buf, sep="\t", **read_csv_kwargs)     # same dtype inference as pd.read_csv(legacy file)


def oaf_members_frame(tag=None, version: str = "current", **read_csv_kwargs) -> pd.DataFrame:
    """rows of the OAF genes (OAF_only + mixed) in the column layout of proteome_family_members.tsv"""
    _check_version(version)
    return _legacy("in_OAF", tag, version, read_csv_kwargs)


def onca_like_frame(tag=None, version: str = "current", **read_csv_kwargs) -> pd.DataFrame:
    """rows of the oncA-like unit-bearing genes (oncA_like_only + mixed) in the layout of proteome_oncA_like.tsv"""
    _check_version(version)
    return _legacy("in_oncA_like", tag, version, read_csv_kwargs)


def _reset_cache():
    """tests only"""
    _verified.clear()
    _cache.clear()
