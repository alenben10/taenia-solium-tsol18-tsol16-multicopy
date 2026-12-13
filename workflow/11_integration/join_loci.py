#!/usr/bin/env python
"""Join genome-wide locus calls (FIXED round-2 rule, workflow/04_loci_next) to the integrated master table.

    python workflow/11_integration/join_loci.py                 # place rows (minimap2) + join all four assemblies
    python workflow/11_integration/join_loci.py --skip-mapping  # reuse cached placements when they are still valid
    python workflow/11_integration/join_loci.py --allow-pending # interim run: assemblies without a table are
                                                                # `pending_phase_B` (run_all.sh --loci-allow-pending)

Locus tables: ONLY results/loci_next/<ds>/<ds>.loci_final.tsv (rule bits63_43_supportv1_domainfamily_r2, written by
workflow/04_loci_next/export_fixed_rule.py; contract results/loci_next/SCHEMA.md). data/loci/<ds>/ (production E-value
rule) is never read and no class is recomputed. The script FAILS (no fallback) when a table lacks a required column,
carries an old-rule column (family, adhesome_set*, family_domain_status, domain_family, ...), has a locus_rule_id other
than LOCUS_RULE_ID (= workflow/04_loci_next/fixed_rule.json), or when data/loci_next/<ds>/RULE.json is missing or says
code_matches_fixed_rule false. A missing table is an error unless --allow-pending is given (tsol_wbps: always an error);
with --allow-pending every master cell and summary cell of a missing assembly reads PENDING = `pending_phase_B` (never an
empty cell, never a value of another rule). Applied by the integration lead on 2026-12-13 from
results/loci_next/join_loci_r2.patch (base sha256 853e15b1...), then: PENDING marker, oncA-like naming (below).

Family of a locus: `family_locus` (+ `family_locus_basis`) = the family CONFIRMED by a domain on the locus itself (Pfam
GA or the module-10 unit rule), `family_unconfirmed` otherwise. The old score-vote label (library_vote_*) is never
read. The adhesion-domain locus set is `domain_confirmed_set` (= high_confidence AND domain_confirmed). No per-family
locus counts are written to any summary (paper policy); the family appears only in per-row columns. The locus family
value `oncA_like_fn3` is written to the master under the gene-level name `oncA-like FnIII group` (FAMILY_NAME), and a
locus of that group agrees with a gene that carries an oncA-like unit (oncA_like_unit_bearing == 1), because oncA-like
genes have no family of their own in `families` (team_locus_layer.md section 7); the per-locus side tables keep the raw
`family_locus` value and add `family_locus_name`.

Placement of rows
  tsol_wbps : WBPS19 CDS blocks of the gene (GFF3), or the module-10 locus span for rows without a gene model.
  tsol_mex / tsol_hua / tsol_pun : the same WBPS19 sequence is aligned with minimap2 -x splice:hq to the FCS-cleaned
      assembly (cds_maps_to__<ds>, cds_map_identity__<ds>); queries are named by row key (gene id or locus id) and the
      cache is reused only if the query FASTA is unchanged (sha256).
A locus is assigned to a row when its exon segments overlap the row's blocks on the same strand by >= MIN_OV bp; the
best locus is the one with the highest chained bit score.

Cross-assembly presence of the row's WBPS locus: four states (present / present_degraded / absent / not_assessable)
of results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv (fixed-rule loci, mode reciprocal_wga_r2; its
locus ids and coordinates must equal the WBPS table), written as `<state> [reciprocal_wga_r2]`, never a boolean.

Outputs: locus columns of results/integrated/tsol_adhesome_master.tsv (in place);
results/integrated/loci_join_summary.tsv; results/integrated/wbps_domain_confirmed_set_loci.tsv (domain_confirmed_set
loci of WBPS; every per-locus verdict comes from the fixed-rule table itself -- the round-1 side tables carry
production-rule locus ids and are NOT joined); results/integrated/wbps_novel_loci.tsv (of these, without gene model).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (OUT, REPO, WBPS_GENOME, WORK, interval_index, overlaps, read_fasta, read_input,  # noqa: E402
                    relpath, wbps_cds_blocks, write_tsv)

DATASETS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
LOCI_ALWAYS = ("tsol_wbps", "tsol_mex")   # never held pending by --pending (they are not phase-B assemblies)
GENOMES = {"tsol_mex": REPO / "data/genomes/tsol_mex.GCA_001870725.1.fcs_clean.fna.gz",
           "tsol_hua": REPO / "data/genomes/tsol_hua.GCA_002082475.1.fcs_clean.fna.gz",
           "tsol_pun": REPO / "data/genomes/tsol_pun.GCA_002221735.1.fcs_clean.fna.gz"}
MIN_OV = 30
FLAG_COLS = ["low_complexity", "mito_contig", "self_only", "repeat_like", "frame_shift_or_stop", "partial_at_contig_edge"]
CLEAN_FLAGS = ["low_complexity", "mito_contig", "self_only", "repeat_like"]
LOCUS_RULE_ID = "bits63_43_supportv1_domainfamily_r2"      # must equal workflow/04_loci_next/fixed_rule.json
FIXED_RULE_JSON = REPO / "workflow/04_loci_next/fixed_rule.json"
LOCI_NEXT = REPO / "results/loci_next"                       # <ds>/<ds>.loci_final.tsv (fixed rule)
RULE_ROOT = REPO / "data/loci_next"                          # <ds>/RULE.json
PRESENCE_MATRIX = LOCI_NEXT / "crossasm/tsol_wbps.locus_presence_matrix.tsv"
REQUIRED = ["locus_id", "contig", "start", "end", "strand", "segments", "best_chain_bits", "best_chain_evalue",
            "best_chain_evalue_std", "best_chain_tcov", "best_tcov", "n_nonself_targets", "annotation_status",
            "gene_ids", "pfam_architecture", "high_confidence", "hc_rule", "hc_fail_reasons", "locus_rule_id",
            "family_locus", "family_locus_basis", "families_on_locus", "fn3_unit_class", "domain_confirmed",
            "domain_confirmed_set", "high_confidence_v0", "high_confidence_v2", "domain_confirmed_set_v0",
            "domain_confirmed_set_v2", "te_domain", "te_class", "copy_number_80", "orf_intact_over_domain",
            "novel_locus_filter", "te_filter_reasons"] + FLAG_COLS
# signature of an old-rule table (production E-value rule / round-1 validate_loci): never accepted
FORBIDDEN = ("family", "family_vote_frac", "best_target_family", "family_cluster", "family_confirmed",
             "family_domain_status", "domain_family", "adhesome_set")
MAP = WORK / "assembly_map"
CROSSASM_MODE = "reciprocal_wga_r2"
STATES = ("present", "present_degraded", "not_assessable", "absent")
NA_ANN = "not_applicable_no_annotation"
PENDING = "pending_phase_B"            # interim state of an assembly whose fixed-rule table / presence column is missing
# gene-level names of locus family values where they differ (module 11 joins / prints the gene-level name)
FAMILY_NAME = {"oncA_like_fn3": "oncA-like FnIII group"}
BOOL_COLS = ["high_confidence", "domain_confirmed", "domain_confirmed_set", "high_confidence_v0", "high_confidence_v2",
             "domain_confirmed_set_v0", "domain_confirmed_set_v2", "te_domain"]
# per-assembly master columns written here (all set to PENDING for an assembly without a table)
LOCUS_FIELDS = ["locus_ids", "locus_best", "locus_family", "locus_family_basis", "locus_annotation_status",
                "locus_n_nonself_targets", "locus_best_tcov", "locus_best_evalue", "locus_high_confidence",
                "locus_in_domain_confirmed_set", "locus_flags", "locus_overlap"]
# round-1 master columns replaced by this version (dropped from the master before the join)
OBSOLETE_PREFIXES = ("locus_domain_family__", "locus_family_domain_status__", "locus_in_adhesome_set__",
                     "locus_presence_seqplacement__")
SENS_TAGS = {"fixed: bits63/43 + v1": "bits_v1", "bits63/43 + v0": "bits_v0", "bits63/43 + v2": "bits_v2",
             "production: E-value anchors (per-ORF E<=1e-10) + v0": "evalue_v0", "E-value anchors + v2": "evalue_v2"}


class LocusContractError(RuntimeError):
    """a locus input violates the fixed-rule contract (results/loci_next/SCHEMA.md); never silently skipped"""


# ----------------------------------------------------------------------------- helpers
def parse_segments(s):
    """'s-e,s-e' (workflow/04_loci format) -> sorted [(s, e)]"""
    if not isinstance(s, str) or not s:
        return []
    return sorted(tuple(int(x) for x in seg.split("-")) for seg in s.split(",") if seg)


def overlap_bp(A, B):
    tot = 0
    for a0, a1 in A:
        for b0, b1 in B:
            s, e = max(a0, b0), min(a1, b1)
            if e >= s:
                tot += e - s + 1
    return tot


def as_bool(x):
    return str(x).strip().lower() in ("true", "1", "yes")


def locus_file(root: Path, ds: str):
    """Only the fixed-rule table counts; anything else means the dataset is not finished."""
    root = Path(root)
    if root.resolve() == (REPO / "data/loci").resolve() or (REPO / "data/loci").resolve() in root.resolve().parents:
        raise LocusContractError(f"{root}: data/loci holds the production E-value rule; use results/loci_next")
    p = root / ds / f"{ds}.loci_final.tsv"
    return p if p.exists() else None


def fixed_rule(path=FIXED_RULE_JSON) -> dict:
    """workflow/04_loci_next/fixed_rule.json when readable (its rule id must equal LOCUS_RULE_ID), else {}."""
    try:
        fr = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        print(f"[join_loci] WARNING: {path} not readable: rule id checked against the constant only", file=sys.stderr)
        return {}
    if fr.get("locus_rule_id") != LOCUS_RULE_ID:
        raise LocusContractError(f"{path}: locus_rule_id {fr.get('locus_rule_id')!r} != {LOCUS_RULE_ID!r} expected by "
                                 "join_loci.py (rule changed: update and re-review this script)")
    return fr


def rule_text(fr: dict) -> str:
    """locus_rule of the summary: rule id + one-line description (values from fixed_rule.json when readable)."""
    a, m, h = fr.get("anchor", {}), fr.get("member", {}), fr.get("high_confidence", {})
    return (f"{LOCUS_RULE_ID}: anchors >= {a.get('min_bits', 63)} bits (id >= {a.get('min_pident', 30)} %, "
            f">= {a.get('min_alnlen_aa', 50)} aa), members >= {m.get('min_bits', 43)} bits; high_confidence = "
            f"validate_loci {h.get('support_rule', 'v1')}; family = domain found on the locus (Pfam GA or module-10 "
            "unit rule); domain_confirmed_set = high_confidence AND domain_confirmed (results/loci_next)")


def check_rule_json(ds: str, rule_root: Path = RULE_ROOT) -> Path:
    """data/loci_next/<ds>/RULE.json must exist, name the fixed rule and say code_matches_fixed_rule true."""
    p = Path(rule_root) / ds / "RULE.json"
    try:
        r = json.loads(p.read_text())
    except (OSError, ValueError) as e:
        raise LocusContractError(f"{ds}: {p} missing or unreadable ({e})") from None
    if r.get("locus_rule_id") != LOCUS_RULE_ID:
        raise LocusContractError(f"{p}: locus_rule_id {r.get('locus_rule_id')!r} != {LOCUS_RULE_ID!r}")
    if r.get("code_matches_fixed_rule") is not True:
        raise LocusContractError(f"{p}: code_matches_fixed_rule is {r.get('code_matches_fixed_rule')!r} "
                                 f"(mismatches: {r.get('code_mismatches')})")
    return p


def load_loci(path: Path, support_rule: str = "v1") -> pd.DataFrame:
    head = list(pd.read_csv(path, sep="\t", nrows=0).columns)
    old = [c for c in head if c in FORBIDDEN or c.startswith("adhesome_set")]
    if old:
        raise LocusContractError(f"{path}: old-rule column(s) {old}: not a fixed-rule table (results/loci_next)")
    miss = [c for c in REQUIRED if c not in head]
    if miss:
        raise LocusContractError(f"{path}: missing fixed-rule column(s) {miss} (results/loci_next/SCHEMA.md)")
    # the old score-vote label is never read (library_vote_* / library_best_target_family stay on disk)
    use = [c for c in head if not c.startswith("library_")]
    L = pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""], low_memory=False, usecols=use)
    rid = set(L.locus_rule_id.astype(str))
    if rid != {LOCUS_RULE_ID}:
        raise LocusContractError(f"{path}: locus_rule_id {sorted(rid)} != {{{LOCUS_RULE_ID!r}}}")
    if not L.hc_rule.astype(str).str.startswith(f"{support_rule};").all():
        raise LocusContractError(f"{path}: hc_rule is not support rule {support_rule}: {sorted(set(L.hc_rule))[:3]}")
    for c in FLAG_COLS + BOOL_COLS:
        L[c] = L[c].map(as_bool)
    L["clean"] = ~L[CLEAN_FLAGS].any(axis=1)
    L["segs"] = L.segments.map(parse_segments)
    return L


def index_loci(L):
    idx = defaultdict(list)
    for r in L.itertuples(index=False):
        idx[(r.contig, r.strand)].append(r)
    return idx


def assign(blocks, idx):
    """blocks: [(contig, start, end, strand)] -> list of (locus_row, overlap_bp), best first."""
    by = defaultdict(list)
    for c, s, e, st in blocks:
        by[(c, st)].append((s, e))
    hits = []
    for key, iv in by.items():
        lo, hi = min(a for a, _ in iv), max(b for _, b in iv)
        for r in idx.get(key, []):
            if r.end < lo or r.start > hi:
                continue
            ov = overlap_bp(sorted(iv), r.segs or [(r.start, r.end)])
            if ov >= MIN_OV:
                hits.append((r, ov))
    hits.sort(key=lambda x: (-float(x[0].best_chain_bits), x[0].locus_id))
    return hits


def locus_fields(ds, hits):
    if not hits:
        d = {f"{f}__{ds}": "" for f in LOCUS_FIELDS}
        d[f"locus_overlap__{ds}"] = "no"
        return d
    b = hits[0][0]
    flags = [c for c in FLAG_COLS if getattr(b, c)]
    return {f"locus_ids__{ds}": ";".join(h[0].locus_id for h in hits), f"locus_best__{ds}": b.locus_id,
            f"locus_family__{ds}": FAMILY_NAME.get(b.family_locus, b.family_locus),
            f"locus_family_basis__{ds}": b.family_locus_basis,
            f"locus_annotation_status__{ds}": b.annotation_status,
            f"locus_n_nonself_targets__{ds}": int(b.n_nonself_targets), f"locus_best_tcov__{ds}": b.best_chain_tcov,
            f"locus_best_evalue__{ds}": b.best_chain_evalue, f"locus_high_confidence__{ds}": bool(b.high_confidence),
            f"locus_in_domain_confirmed_set__{ds}": "yes" if any(h[0].domain_confirmed_set for h in hits) else "no",
            f"locus_flags__{ds}": ";".join(flags), f"locus_overlap__{ds}": "yes"}


def family_agrees(locus_family, r) -> bool:
    """the locus family (gene-level name) is one of the gene's families; the oncA-like FnIII group agrees with a gene
    that carries an oncA-like unit (such genes have no family of their own in `families`)"""
    lf = str(locus_family)
    if lf == FAMILY_NAME["oncA_like_fn3"]:
        return str(r.get("oncA_like_unit_bearing", "")) in ("1", "1.0", "True")
    return lf in str(r.families).split(";")


def presence_label(state):
    """Four-state cross-assembly call (reciprocal_wga_r2) -> master value (never a boolean)."""
    s = str(state).strip()
    if s not in STATES:
        return ""
    return f"{s} [{CROSSASM_MODE}]"


def check_presence(P: pd.DataFrame, wbps: pd.DataFrame, path="locus presence matrix") -> pd.DataFrame:
    """locus presence matrix of the WBPS fixed-rule loci; fails unless rule, mode, ids and coordinates match."""
    others = [c[len("state__"):] for c in P.columns if c.startswith("state__")]
    need = ["locus_id", "contig", "start", "end", "strand", "locus_rule_id", "crossasm_mode"] + \
        [f"{p}__{b}" for b in others for p in ("state", "reason", "reciprocal", "wga")]
    miss = [c for c in need if c not in P.columns]
    if miss or not others:
        raise LocusContractError(f"{path}: missing column(s) {miss or 'state__<B>'}")
    if set(P.locus_rule_id.astype(str)) != {LOCUS_RULE_ID}:
        raise LocusContractError(f"{path}: locus_rule_id {sorted(set(P.locus_rule_id.astype(str)))} != {LOCUS_RULE_ID}")
    if set(P.crossasm_mode.astype(str)) != {CROSSASM_MODE}:
        raise LocusContractError(f"{path}: crossasm_mode {sorted(set(P.crossasm_mode.astype(str)))} != {CROSSASM_MODE}")
    bad = {b: sorted(set(P[f"state__{b}"].dropna().astype(str)) - set(STATES)) for b in others}
    if any(bad.values()):
        raise LocusContractError(f"{path}: unknown state(s) {bad}")
    def key(T):
        return list(zip(T.locus_id.astype(str), T.contig.astype(str), T.start.astype(int), T.end.astype(int),
                        T.strand.astype(str)))
    a, p = key(wbps), key(P)
    if set(a) != set(p) or len(p) != len(set(p)):
        raise LocusContractError(f"{path}: locus ids/coordinates differ from the WBPS fixed-rule table "
                                 f"({len(set(p) - set(a))} not in the table, {len(set(a) - set(p))} missing)")
    return P


# ----------------------------------------------------------------------------- placement of rows
def row_key(r):
    return r.gene_id if isinstance(r.gene_id, str) and r.gene_id else r.locus_id_module10


def wbps_blocks(M):
    cds = wbps_cds_blocks()
    out = {}
    for i, r in M.iterrows():
        g = r.gene_id if isinstance(r.gene_id, str) else ""
        if g and g in cds:
            out[i] = [(c, s, e, st) for c, s, e, st in cds[g]]
        elif isinstance(r.wbps_contig, str) and r.wbps_contig:
            out[i] = [(r.wbps_contig, int(r.wbps_start), int(r.wbps_end), r.wbps_strand)]
    return out


def revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def query_fasta(M, blocks, path):
    need = {c for bl in blocks.values() for c, *_ in bl}
    genome = {n: s for n, s in read_fasta(WBPS_GENOME) if n in need}
    recs = []
    for i, bl in blocks.items():
        st = bl[0][3]
        seq = "".join(genome[c][s - 1:e] for c, s, e, _ in sorted(bl, key=lambda x: x[1]))
        recs.append((row_key(M.loc[i]), revcomp(seq) if st == "-" else seq))
    with open(path, "w") as fh:
        for k, seq in sorted(recs):
            fh.write(f">{k}\n{seq}\n")


def minimap2():
    for c in (os.environ.get("MINIMAP2_BIN"), shutil.which("minimap2")):
        if c and Path(c).exists():
            return c
    raise SystemExit("minimap2 not found: put it on PATH or set MINIMAP2_BIN")


def sam_blocks(path):
    """primary alignments -> {query: (blocks, identity, aligned_query_fraction)}"""
    res = {}
    for line in open(path):
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 4 or flag & 256 or flag & 2048:
            continue
        q = f[0]; contig = f[2]; pos = int(f[3]); cig = f[5]
        strand = "-" if flag & 16 else "+"
        nm = next((int(x[5:]) for x in f[11:] if x.startswith("NM:i:")), 0)
        p, cur, bl, mlen, qaln, ql = pos, None, [], 0, 0, 0
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cig):
            n = int(n)
            if op in "M=X":
                cur = [p, p + n - 1] if cur is None else [cur[0], p + n - 1]
                p += n; mlen += n; qaln += n; ql += n
            elif op == "D":
                cur = [p, p + n - 1] if cur is None else [cur[0], p + n - 1]
                p += n; mlen += n
            elif op == "N":
                if cur: bl.append((contig, cur[0], cur[1], strand))
                cur = None; p += n
            elif op == "I":
                qaln += n; ql += n; mlen += n
            elif op in "SH":
                ql += n
        if cur: bl.append((contig, cur[0], cur[1], strand))
        key = int(q[3:]) if re.fullmatch(r"row\d+", q) else q
        res[key] = (bl, round(1 - nm / max(mlen, 1), 4), round(qaln / max(ql, 1), 3))
    return res


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def map_rows(M, wb, skip=False, threads=2):
    MAP.mkdir(parents=True, exist_ok=True)
    fa = MAP / "master_rows.wbps.fna"
    query_fasta(M, wb, fa)
    qsha = sha256(fa)
    out = {}
    for ds, g in GENOMES.items():
        sam, tag = MAP / f"{ds}.sam", MAP / f"{ds}.sam.query_sha256"
        valid = sam.exists() and tag.exists() and tag.read_text().strip() == qsha
        if skip and not valid:
            print(f"[join_loci] cached placements for {ds} do not match the current rows: re-mapping", file=sys.stderr)
        if not valid:
            with open(str(sam) + ".part", "w") as fh:
                subprocess.run(["nice", "-n", "10", minimap2(), "-t", str(threads), "-ax", "splice:hq", "-uf", "-G",
                                "30000", "--secondary=no", str(g), str(fa)], stdout=fh, stderr=subprocess.DEVNULL,
                               check=True)
            Path(str(sam) + ".part").replace(sam)
            tag.write_text(qsha + "\n")
        out[ds] = sam_blocks(sam)
    return out


# ----------------------------------------------------------------------------- main join
def novel_count(L, mask):
    """count of `mask` among loci without a gene model; not applicable for an assembly without gene models"""
    if (L.annotation_status == NA_ANN).all():
        return NA_ANN
    return int((mask & (L.annotation_status == "novel")).sum())


def join(M: pd.DataFrame, placements: dict, loci_root: Path, presence: pd.DataFrame | None = None,
         allow_pending: bool = False, rule_root: Path = RULE_ROOT, fr: dict | None = None,
         force_pending: tuple = ()):
    """placements: ds -> {row_index: [blocks]}. Returns updated M and per-dataset summary rows.
    presence: the raw locus presence matrix of the WBPS loci (or None = not available)."""
    fr = fixed_rule() if fr is None else fr
    support = fr.get("high_confidence", {}).get("support_rule", "v1")
    M = M.drop(columns=[c for c in M.columns if c.startswith(OBSOLETE_PREFIXES)])
    summary, avail, loci = [], [], {}
    force_pending = tuple(force_pending or ())
    if force_pending and (not allow_pending or set(force_pending) & set(LOCI_ALWAYS)):
        raise LocusContractError(f"--pending {force_pending}: only with --allow-pending and never for {LOCI_ALWAYS}")
    for ds in DATASETS:
        pth = locus_file(loci_root, ds)
        if ds in force_pending:          # interim run (final integration, 2026-12-13): phase-B table present, not final
            for f in LOCUS_FIELDS:
                M[f"{f}__{ds}"] = PENDING
            summary.append(dict(dataset=ds, status=PENDING, locus_file=PENDING,
                                note=("fixed-rule table present (" + (relpath(pth) if pth is not None else "none") + ") but "
                                      "held pending by --pending: phase B (workflow/03_search_next/run_post_driver.sh) has "
                                      "not finished; the final four-assembly join is made after phase B and the migration")))
            continue
        if pth is None:
            if ds == "tsol_wbps" or not allow_pending:
                raise LocusContractError(f"{ds}: no {Path(loci_root) / ds / f'{ds}.loci_final.tsv'} "
                                         f"({'always required' if ds == 'tsol_wbps' else 'use --allow-pending for an interim run'})")
            for f in LOCUS_FIELDS:
                M[f"{f}__{ds}"] = PENDING
            summary.append(dict(dataset=ds, status=PENDING, locus_file=PENDING,
                                note="no results/loci_next/<ds>/<ds>.loci_final.tsv yet (fixed rule not yet re-derived: "
                                     "phase B, workflow/03_search_next/run_post_driver.sh)"))
            continue
        rj = check_rule_json(ds, rule_root)
        avail.append(ds)
        L = load_loci(pth, support)
        loci[ds] = L
        idx = index_loci(L)
        pl = placements.get(ds, {})
        recs = {}
        for i in M.index:
            bl = pl.get(i)
            if not bl:
                d = locus_fields(ds, [])
                d[f"locus_overlap__{ds}"] = "row_not_placed_on_assembly"
            else:
                d = locus_fields(ds, assign(bl, idx))
            recs[i] = d
        R = pd.DataFrame.from_dict(recs, orient="index")
        for c in R.columns:
            M[c] = R[c].astype(object)
        adh = M.row_type == "adhesome_gene"
        hasl = M[f"locus_overlap__{ds}"] == "yes"
        oub = (M.oaf_unit_bearing.astype(str) == "1") if "oaf_unit_bearing" in M.columns else pd.Series(False, index=M.index)
        fam_agree = M.apply(lambda r: family_agrees(r[f"locus_family__{ds}"], r), axis=1)
        dcs = L.domain_confirmed_set
        summary.append(dict(
            dataset=ds, status="available", locus_file=relpath(pth), rule_json=relpath(rj), locus_rule=rule_text(fr),
            n_loci=len(L), n_loci_clean=int(L.clean.sum()), n_loci_high_confidence=int(L.high_confidence.sum()),
            n_loci_novel_high_confidence=novel_count(L, L.high_confidence),
            n_loci_domain_confirmed=int(L.domain_confirmed.sum()),
            n_loci_domain_confirmed_set=int(dcs.sum()),
            n_loci_domain_confirmed_set_novel=novel_count(L, dcs),
            n_loci_domain_confirmed_set_novel_te_pass=novel_count(L, dcs & (L.novel_locus_filter == "pass")),
            master_adhesome_genes=int(adh.sum()), master_adhesome_genes_with_locus=int((adh & hasl).sum()),
            master_adhesome_genes_with_hc_locus=int((adh & (M[f"locus_high_confidence__{ds}"].astype(str) == "True")).sum()),
            master_adhesome_genes_with_domain_confirmed_set_locus=int((adh & (M[f"locus_in_domain_confirmed_set__{ds}"] == "yes")).sum()),
            master_adhesome_genes_locus_family_agrees=int((adh & hasl & fam_agree).sum()),
            master_oaf_unit_bearing_rows=int(oub.sum()), master_oaf_unit_bearing_rows_with_locus=int((oub & hasl).sum())))
    # cross-assembly presence of the row's best WBPS locus (fixed-rule loci, reciprocal + whole-genome alignment)
    if presence is not None:
        P = check_presence(presence, loci["tsol_wbps"]).set_index("locus_id")
        inm = {c[len("state__"):] for c in P.columns if c.startswith("state__")}
    else:
        P, inm = None, set()
    for ds in DATASETS[1:]:
        if ds not in inm or ds in force_pending:
            if not allow_pending:
                raise LocusContractError(f"{ds}: not in the locus presence matrix "
                                         f"({'no matrix' if P is None else 'matrix lacks state__' + ds}); "
                                         "use --allow-pending for an interim run")
            M[f"locus_presence__{ds}"] = PENDING
            continue
        M[f"locus_presence__{ds}"] = [
            (presence_label(P[f"state__{ds}"].get(b, "")) or "not_in_presence_matrix") if isinstance(b, str) and b else
            "no_wbps_locus" for b in M["locus_best__tsol_wbps"]]
    if len(avail) == len(DATASETS):
        M["locus_data_status"] = "complete (4/4 assemblies)"
    else:
        M["locus_data_status"] = (f"partial: {','.join(avail)} available; "
                                  + ",".join(d for d in DATASETS if d not in avail) + f" {PENDING}")
    return M, pending_cells(pd.DataFrame(summary)), loci


def pending_cells(S: pd.DataFrame) -> pd.DataFrame:
    """every empty cell of a pending assembly's summary row reads PENDING (an empty cell would read as zero); counts
    stay integers (a pending row would otherwise turn an integer column into floats: 5715 -> 5715.0)"""
    for c in S.columns:
        if pd.api.types.is_float_dtype(S[c]) and S[c].dropna().map(float.is_integer).all():
            S[c] = S[c].astype("Int64")
    S = S.astype(object)
    pend = S.status == PENDING
    for c in S.columns:
        S.loc[pend & S[c].isna(), c] = PENDING
    return S


def wbps_locus_tables(L, M, presence=None):
    """domain_confirmed_set loci of WBPS (+ those without a gene model); every verdict from the fixed-rule table."""
    A = L[L.domain_confirmed_set].copy()
    P = None if presence is None else presence.set_index("locus_id")
    others = [] if P is None else [c[len("state__"):] for c in P.columns if c.startswith("state__")]
    # round-1 module-10 family loci overlapping the locus (joined by coordinates; independent family evidence)
    lm = read_input("locus_membership"); lm = lm[(lm.tag == "tsol_wbps") & (lm.family_class != "none")]
    fidx = interval_index((r.locus, r.contig, int(r.start), int(r.end), r.strand) for r in lm.itertuples())
    fcls = dict(zip(lm.locus, lm.family_class))
    master_genes = set(M.gene_id.dropna())
    s = lambda x: "" if pd.isna(x) else x  # noqa: E731
    rows = []
    for r in A.sort_values("locus_id").itertuples():
        genes = [g.replace("gene:", "") for g in str(r.gene_ids).split(",") if g and g != "nan"]
        novel = r.annotation_status == "novel"
        fl = overlaps(fidx, r.contig, int(r.start), int(r.end), r.strand)
        p = P.loc[r.locus_id] if P is not None else None
        rows.append(dict(
            locus_id=r.locus_id, contig=r.contig, start=int(r.start), end=int(r.end), strand=r.strand,
            annotation_status=r.annotation_status, novel=novel,
            family_locus=r.family_locus, family_locus_name=FAMILY_NAME.get(r.family_locus, r.family_locus),
            family_locus_basis=r.family_locus_basis,
            families_on_locus=s(r.families_on_locus), fn3_unit_class=r.fn3_unit_class,
            pfam_architecture=s(r.pfam_architecture),
            overlapping_wbps_genes=";".join(genes),
            overlapping_genes_in_master=";".join(g for g in genes if g in master_genes),
            module10_family_loci_r1=";".join(f"{x.split(':')[1]}({fcls[x]})" for x in sorted(fl)),
            high_confidence=bool(r.high_confidence), clean=bool(r.clean),
            n_nonself_targets=int(r.n_nonself_targets), best_chain_bits=r.best_chain_bits,
            best_chain_evalue=r.best_chain_evalue, best_chain_evalue_std=r.best_chain_evalue_std,
            best_chain_tcov=r.best_chain_tcov, best_tcov=r.best_tcov,
            high_confidence_v0=bool(r.high_confidence_v0), high_confidence_v2=bool(r.high_confidence_v2),
            domain_confirmed_set_v0=bool(r.domain_confirmed_set_v0), domain_confirmed_set_v2=bool(r.domain_confirmed_set_v2),
            te_domain=bool(r.te_domain), te_filter_class=r.te_class, te_filter_copy_number=r.copy_number_80,
            intact_orf_over_domain=r.orf_intact_over_domain, te_filter_verdict=r.novel_locus_filter,
            te_filter_reasons=s(r.te_filter_reasons),
            **{f"presence__{b}": ("" if p is None else presence_label(p[f"state__{b}"])) for b in others},
            **{f"presence_reason__{b}": ("" if p is None else s(p[f"reason__{b}"])) for b in others},
            **{f"presence_reciprocal__{b}": ("" if p is None else s(p[f"reciprocal__{b}"])) for b in others},
            **{f"presence_wga__{b}": ("" if p is None else s(p[f"wga__{b}"])) for b in others}))
    T = pd.DataFrame(rows)
    T["locus_rule"] = LOCUS_RULE_ID
    write_tsv(T, OUT / "wbps_domain_confirmed_set_loci.tsv")
    N = T[T.novel].copy()
    full = L.set_index("locus_id")
    for c in ("best_target", "best_target_description", "best_target_organism", "n_exons_best_chain", "length_nt",
              "contig_len", "frame_shift_or_stop", "partial_at_contig_edge", "antisense_genes"):
        if c in full.columns:
            N[c] = N.locus_id.map(full[c])
    write_tsv(N, OUT / "wbps_novel_loci.tsv")
    return T, N


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", default=str(OUT / "tsol_adhesome_master.tsv"))
    ap.add_argument("--loci-root", default=str(LOCI_NEXT), help="fixed-rule tables <root>/<ds>/<ds>.loci_final.tsv")
    ap.add_argument("--rule-root", default=str(RULE_ROOT), help="<root>/<ds>/RULE.json")
    ap.add_argument("--presence", default=str(PRESENCE_MATRIX), help="locus presence matrix of the WBPS loci")
    ap.add_argument("--allow-pending", action="store_true",
                    help=f"interim run: assemblies without a fixed-rule table / presence column are `{PENDING}` "
                         "(never tsol_wbps; the final integration run must not use this flag)")
    ap.add_argument("--pending", action="append", default=[], metavar="DS",
                    help=f"INTERIM only (with --allow-pending): treat assembly DS as `{PENDING}` although its fixed-rule "
                         "table exists (phase B still running; final integration 2026-12-13); repeatable; never tsol_wbps / tsol_mex")
    ap.add_argument("--skip-mapping", action="store_true", help="reuse cached minimap2 alignments if still valid")
    ap.add_argument("--no-mapping", action="store_true", help="do not place rows on the other assemblies")
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args(argv)
    fr = fixed_rule()
    M = pd.read_csv(a.master, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    wb = wbps_blocks(M)
    placements = {"tsol_wbps": wb}
    if not a.no_mapping:
        mp = map_rows(M, wb, skip=a.skip_mapping, threads=a.threads)
        keys = [row_key(r) for r in M.itertuples()]
        for ds, res in mp.items():
            placements[ds] = {i: res[k][0] for i, k in enumerate(keys) if k in res}
            M[f"cds_maps_to__{ds}"] = ["yes" if k in res and res[k][2] >= 0.5 else
                                       ("partial" if k in res else ("no" if i in wb else "not_placed"))
                                       for i, k in enumerate(keys)]
            M[f"cds_map_identity__{ds}"] = [res[k][1] if k in res else "" for k in keys]
    presence = (pd.read_csv(a.presence, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
                if Path(a.presence).exists() else None)
    M, S, loci = join(M, placements, Path(a.loci_root), presence, a.allow_pending, Path(a.rule_root), fr,
                      force_pending=tuple(a.pending))
    write_tsv(M, a.master)
    if Path(a.loci_root).resolve() == LOCI_NEXT.resolve():
        T, N = wbps_locus_tables(loci["tsol_wbps"], M, presence)
        pc = pd.read_csv(LOCI_NEXT / "tsol_wbps/tsol_wbps.positive_controls.tsv", sep="\t", keep_default_na=False)
        ctl = pc[pc.method == "gene_model"]
        rec = ctl[ctl.loci != ""]
        hc = rec[rec.high_confidence.astype(str).str.split(",").map(lambda x: all(v == "True" for v in x))]
        i = S.index[S.dataset == "tsol_wbps"][0]
        S.loc[i, "positive_controls_recovered"] = f"{len(rec)}/{len(ctl)}"
        S.loc[i, "positive_controls_recovered_high_confidence"] = f"{len(hc)}/{len(ctl)}"
        # sensitivity rows of every available assembly (fixed rule = bits_v1; written by export_fixed_rule.py)
        for j in S.index[S.status == "available"]:
            ds = S.loc[j, "dataset"]
            sr = pd.read_csv(LOCI_NEXT / ds / f"{ds}.sensitivity_rules.tsv", sep="\t")
            for r in sr.itertuples():
                st = SENS_TAGS[r.rule]
                S.loc[j, f"reported_{st}_loci"] = int(r.loci)
                S.loc[j, f"reported_{st}_high_confidence"] = int(r.high_confidence)
                S.loc[j, f"reported_{st}_domain_confirmed_set"] = int(r.domain_confirmed_set)
                c_ = f"reported_{st}_domain_confirmed_set_novel"     # unannotated assemblies: text marker (object column)
                if c_ in S.columns and S[c_].dtype != object:
                    S[c_] = S[c_].astype(object)
                S.loc[j, c_] = r.novel_domain_confirmed_set
            S.loc[j, "reported_source"] = f"results/loci_next/{ds}/{ds}.sensitivity_rules.tsv (not recomputed here)"
    S = pending_cells(S)
    S = S.where(S.notna(), "not_measured")      # e.g. positive controls: measured on WBPS only
    write_tsv(S, OUT / "loci_join_summary.tsv")
    print(S.T.to_string(), file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except LocusContractError as e:
        sys.exit(f"[join_loci] ERROR: {e}")
