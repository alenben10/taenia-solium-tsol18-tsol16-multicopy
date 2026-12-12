#!/usr/bin/env python
"""Join genome-wide locus calls (production search, workflow/04_loci + 07_run) to the integrated master table.

    python workflow/11_integration/join_loci.py                 # place rows (minimap2) + join every finished dataset
    python workflow/11_integration/join_loci.py --skip-mapping  # reuse cached placements when they are still valid

A dataset is joined ONLY when its validated locus table data/loci/<ds>/<ds>.loci_final.tsv exists (written by
07_run/validate_loci.py: high_confidence, hc_fail_reasons, adhesome_set, domain confirmation). Without loci_final the
dataset is `pending` (round 1: tsol_mex, tsol_hua, tsol_pun are still being searched). There is NO fallback to
loci_annotated / loci.tsv and no re-computation of high_confidence with an older rule (MIGRATION item 5).

Family of a locus: the inherited best-target label (`family`) is wrong in most cases (6.3 % precision against gene
models; results/loci/wbps_validation.md section 4, results/loci_validation/bench_family_precision_*), so it is NEVER
joined or reported. Only the domain-confirmed family (`domain_family`, `family_domain_status` from
locus_domains.py) and the operator's `adhesome_set` flag are used; a locus of a family without a Pfam signature has
domain family 'unverified_no_pfam_signature'.

Placement of rows
  tsol_wbps : WBPS19 CDS blocks of the gene (GFF3), or the module-10 locus span for rows without a gene model.
  tsol_mex / tsol_hua / tsol_pun : the same WBPS19 sequence is aligned with minimap2 -x splice:hq to the FCS-cleaned
      assembly (cds_maps_to__<ds>, cds_map_identity__<ds>); queries are named by row key (gene id or locus id) and the
      cache is reused only if the query FASTA is unchanged (sha256).
A locus is assigned to a row when its exon segments overlap the row's blocks on the same strand by >= MIN_OV bp; the
best locus is the one with the highest chained bit score.

Cross-assembly presence of the row's WBPS locus: the validation team's SEQUENCE-PLACEMENT states (present /
present_degraded / not_assessable; `absent` is passed through if it ever occurs -- none does in round 1), read from
data/search_validation/crossasm/tsol_wbps_production/locus_presence_matrix.tsv and marked
`sequence_placement_only_reciprocal_pending` (reciprocal mode needs the other assemblies' loci).

Outputs: locus columns of results/integrated/tsol_adhesome_master.tsv (in place);
results/integrated/loci_join_summary.tsv; results/integrated/wbps_adhesome_set_loci.tsv (the adhesome-set loci with
the validation team's per-locus verdicts joined by locus id); results/integrated/wbps_novel_loci.tsv.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (INPUTS, OUT, REPO, WBPS_GENOME, WORK, interval_index, overlaps, read_fasta, read_input,  # noqa: E402
                    relpath, wbps_cds_blocks, write_tsv)

DATASETS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
GENOMES = {"tsol_mex": REPO / "data/genomes/tsol_mex.GCA_001870725.1.fcs_clean.fna.gz",
           "tsol_hua": REPO / "data/genomes/tsol_hua.GCA_002082475.1.fcs_clean.fna.gz",
           "tsol_pun": REPO / "data/genomes/tsol_pun.GCA_002221735.1.fcs_clean.fna.gz"}
MIN_OV = 30
FLAG_COLS = ["low_complexity", "mito_contig", "self_only", "repeat_like", "frame_shift_or_stop", "partial_at_contig_edge"]
CLEAN_FLAGS = ["low_complexity", "mito_contig", "self_only", "repeat_like"]
REQUIRED = ["locus_id", "contig", "start", "end", "strand", "segments", "best_chain_bits", "best_chain_evalue",
            "best_chain_tcov", "n_nonself_targets", "annotation_status", "high_confidence", "adhesome_set",
            "domain_family", "family_domain_status"]
MAP = WORK / "assembly_map"
PRESENCE_TAG = "sequence_placement_only_reciprocal_pending"
STATES = ("present", "present_degraded", "not_assessable", "absent")
NOSIG = "unverified_no_pfam_signature"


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
    """Only the validated table counts; anything else means the dataset is not finished."""
    p = Path(root) / ds / f"{ds}.loci_final.tsv"
    return p if p.exists() else None


def load_loci(path: Path) -> pd.DataFrame:
    L = pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    miss = [c for c in REQUIRED if c not in L.columns]
    if miss:
        raise ValueError(f"{path}: missing documented columns {miss}")
    for c in FLAG_COLS:
        L[c] = L[c].map(as_bool) if c in L.columns else False
    L["clean"] = ~L[CLEAN_FLAGS].any(axis=1)
    L["high_confidence"] = L.high_confidence.map(as_bool)
    L["adhesome_set"] = L.adhesome_set.map(as_bool)
    st = L.family_domain_status.fillna("").astype(str)
    L["domain_family_out"] = np.where(st == "confirmed", L.domain_family.astype(object).fillna("").astype(str),
                                      np.where(st == "no_pfam_signature", NOSIG, ""))
    L["segs"] = L.segments.map(parse_segments)
    # the inherited best-target family label is dropped here so it cannot reach any output
    return L.drop(columns=[c for c in ("family", "family_vote_frac", "family_basis", "best_target_family",
                                       "family_distribution_topk", "family_distribution_all") if c in L.columns])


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
        return {f"locus_ids__{ds}": "", f"locus_best__{ds}": "", f"locus_domain_family__{ds}": "",
                f"locus_family_domain_status__{ds}": "", f"locus_annotation_status__{ds}": "",
                f"locus_n_nonself_targets__{ds}": "", f"locus_best_tcov__{ds}": "", f"locus_best_evalue__{ds}": "",
                f"locus_high_confidence__{ds}": "", f"locus_in_adhesome_set__{ds}": "", f"locus_flags__{ds}": "",
                f"locus_overlap__{ds}": "no"}
    b = hits[0][0]
    flags = [c for c in FLAG_COLS if getattr(b, c)]
    return {f"locus_ids__{ds}": ";".join(h[0].locus_id for h in hits), f"locus_best__{ds}": b.locus_id,
            f"locus_domain_family__{ds}": b.domain_family_out,
            f"locus_family_domain_status__{ds}": b.family_domain_status,
            f"locus_annotation_status__{ds}": b.annotation_status,
            f"locus_n_nonself_targets__{ds}": int(b.n_nonself_targets), f"locus_best_tcov__{ds}": b.best_chain_tcov,
            f"locus_best_evalue__{ds}": b.best_chain_evalue, f"locus_high_confidence__{ds}": bool(b.high_confidence),
            f"locus_in_adhesome_set__{ds}": "yes" if any(h[0].adhesome_set for h in hits) else "no",
            f"locus_flags__{ds}": ";".join(flags), f"locus_overlap__{ds}": "yes"}


def presence_label(state):
    """Three-state sequence-placement result of the validation team -> master value (never a boolean)."""
    s = str(state).strip()
    if s not in STATES:
        return ""
    return f"{s} [{PRESENCE_TAG}]"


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
def join(M: pd.DataFrame, placements: dict, loci_root: Path, presence: pd.DataFrame | None = None):
    """placements: ds -> {row_index: [blocks]}. Returns updated M and per-dataset summary rows."""
    summary, avail, loci = [], [], {}
    for ds in DATASETS:
        pth = locus_file(loci_root, ds)
        cols = [c for c in M.columns if c.endswith(f"__{ds}") and c.startswith("locus_")
                and not c.startswith("locus_presence_seqplacement")]
        if pth is None:
            for c in cols:
                M[c] = "pending"
            summary.append(dict(dataset=ds, status="pending", locus_file="",
                                note="no data/loci/<ds>/<ds>.loci_final.tsv: search or validation not finished"))
            continue
        avail.append(ds)
        L = load_loci(pth)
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
        fam_agree = M.apply(lambda r: str(r[f"locus_domain_family__{ds}"]) in str(r.families).split(";"), axis=1)
        summary.append(dict(
            dataset=ds, status="available", locus_file=relpath(pth),
            locus_rule="production loci: per-ORF E-value anchor rule (E <= 1e-10, id >= 30 %, >= 50 aa); hc / "
                       "adhesome_set from 07_run/validate_loci.py (12 Dec 02:18); bit-score rule of workflow/04_loci_next "
                       "NOT migrated (production search still running)",
            n_loci=len(L), n_loci_clean=int(L.clean.sum()), n_loci_high_confidence=int(L.high_confidence.sum()),
            n_loci_novel_high_confidence=int((L.high_confidence & (L.annotation_status == "novel")).sum()),
            n_loci_family_domain_confirmed=int((L.family_domain_status == "confirmed").sum()),
            n_loci_adhesome_set=int(L.adhesome_set.sum()),
            n_loci_adhesome_set_novel=int((L.adhesome_set & (L.annotation_status == "novel")).sum()),
            n_loci_adhesome_set_no_pfam_signature=int((L.adhesome_set & (L.family_domain_status == "no_pfam_signature")).sum()),
            master_adhesome_genes=int(adh.sum()), master_adhesome_genes_with_locus=int((adh & hasl).sum()),
            master_adhesome_genes_with_hc_locus=int((adh & (M[f"locus_high_confidence__{ds}"].astype(str) == "True")).sum()),
            master_adhesome_genes_with_adhesome_set_locus=int((adh & (M[f"locus_in_adhesome_set__{ds}"] == "yes")).sum()),
            master_adhesome_genes_domain_family_agrees=int((adh & hasl & fam_agree).sum()),
            master_oaf_unit_bearing_rows=int(oub.sum()), master_oaf_unit_bearing_rows_with_locus=int((oub & hasl).sum())))
    # cross-assembly presence of the row's best WBPS locus (validation team, sequence placement)
    if "tsol_wbps" in avail and presence is not None:
        P = presence.set_index("locus_id")
        for ds in DATASETS[1:]:
            col = f"state__{ds}"
            M[f"locus_presence_seqplacement__{ds}"] = [
                (presence_label(P[col].get(b, "")) or "not_in_presence_matrix") if isinstance(b, str) and b else
                "no_wbps_locus" for b in M["locus_best__tsol_wbps"]]
    else:
        for ds in DATASETS[1:]:
            M[f"locus_presence_seqplacement__{ds}"] = "pending"
    if len(avail) == len(DATASETS):
        M["locus_data_status"] = "complete (4/4 assemblies)"
    elif avail:
        M["locus_data_status"] = (f"partial: {','.join(avail)} available; "
                                  + ",".join(d for d in DATASETS if d not in avail) + " pending")
    else:
        M["locus_data_status"] = "pending: genome-wide search running (workflow/07_run)"
    return M, pd.DataFrame(summary), loci


def wbps_locus_tables(L, M):
    """adhesome-set loci + novel adhesome-set loci with the validation team's per-locus verdicts (joined by id)."""
    A = L[L.adhesome_set].copy()
    eff = read_input("loci_bit_effect")
    gone = set(eff[eff.change.str.startswith("disappeared")].locus_id)
    stch = eff[eff.change.str.startswith("status_change")].groupby("locus_id").change.apply(lambda x: ";".join(sorted(x)))
    nh = read_input("loci_novel_hc").set_index("production_locus")
    v2 = read_input("loci_v2_evalue").set_index("locus_id")
    te = read_input("te_filter").set_index("locus_id")
    pr = read_input("crossasm_matrix").set_index("locus_id")
    # round-1 module-10 family loci overlapping the locus (independent family evidence for no-signature loci)
    lm = read_input("locus_membership"); lm = lm[(lm.tag == "tsol_wbps") & (lm.family_class != "none")]
    fidx = interval_index((r.locus, r.contig, int(r.start), int(r.end), r.strand) for r in lm.itertuples())
    fcls = dict(zip(lm.locus, lm.family_class))
    master_genes = set(M.gene_id.dropna())
    rows = []
    for r in A.sort_values("locus_id").itertuples():
        genes = [g.replace("gene:", "") for g in str(r.gene_ids).split(",") if g and g != "nan"]
        novel = r.annotation_status == "novel"
        fl = overlaps(fidx, r.contig, int(r.start), int(r.end), r.strand)
        n = nh.loc[r.locus_id] if r.locus_id in nh.index else None
        t = te.loc[r.locus_id] if r.locus_id in te.index else None
        p = pr.loc[r.locus_id] if r.locus_id in pr.index else None
        rows.append(dict(
            locus_id=r.locus_id, contig=r.contig, start=int(r.start), end=int(r.end), strand=r.strand,
            annotation_status=r.annotation_status, novel=novel,
            domain_family=r.domain_family_out, family_domain_status=r.family_domain_status,
            pfam_architecture=("" if pd.isna(r.pfam_architecture) else r.pfam_architecture),
            overlapping_wbps_genes=";".join(genes),
            overlapping_genes_in_master=";".join(g for g in genes if g in master_genes),
            module10_family_loci_r1=";".join(f"{x.split(':')[1]}({fcls[x]})" for x in sorted(fl)),
            high_confidence=bool(r.high_confidence), clean=bool(r.clean),
            n_nonself_targets=int(r.n_nonself_targets), best_chain_bits=r.best_chain_bits,
            best_chain_evalue=r.best_chain_evalue, best_chain_tcov=r.best_chain_tcov,
            bit_rule_63_43_survives=("no (disappears: anchored only by the per-ORF E-value rule)" if r.locus_id in gone
                                     else "yes"),
            bit_rule_status_changes=stch.get(r.locus_id, ""),
            hc_support_v0=bool(r.high_confidence),
            hc_support_v1=(("" if n is None else str(n.hc_v1)) if novel else "same as v0 (support rule applies to novel loci only)"),
            hc_support_v2=(("" if n is None else str(n.hc_v2)) if novel else "same as v0 (support rule applies to novel loci only)"),
            support_rule_source=("classes_novel_hc_tsol_wbps.tsv (matched bit-rule locus "
                                 f"{'' if n is None else n.bits_locus})" if novel else "validate_loci rule definition"),
            hc_support_v2_evalue_anchors=(str(v2.high_confidence_v2.get(r.locus_id, "")) if r.locus_id in v2.index else ""),
            te_filter_class=("" if t is None else t.te_class), te_filter_copy_number=("" if t is None else t.copy_number_80),
            intact_orf_over_domain=("" if t is None else t.orf_intact_over_domain),
            te_filter_verdict=("" if t is None else t.novel_locus_filter),
            te_filter_reasons=("" if t is None or pd.isna(t.filter_reasons) else t.filter_reasons),
            **{f"presence_seqplacement__{ds}": ("" if p is None else presence_label(p[f"state__{ds}"]))
               for ds in DATASETS[1:]},
            **{f"presence_reason__{ds}": ("" if p is None or pd.isna(p[f"reason__{ds}"]) else p[f"reason__{ds}"])
               for ds in DATASETS[1:]}))
    T = pd.DataFrame(rows)
    T["locus_rule"] = "production E-value anchor rule (bit-score rule not migrated; see loci_join_summary.tsv)"
    write_tsv(T, OUT / "wbps_adhesome_set_loci.tsv")
    N = T[T.novel].copy()
    full = L.set_index("locus_id")
    for c in ("best_target", "best_target_description", "best_target_organism", "n_exons_best_chain", "length_nt",
              "contig_len", "frame_shift_or_stop", "partial_at_contig_edge", "antisense_genes", "te_domain"):
        if c in full.columns:
            N[c] = N.locus_id.map(full[c])
    write_tsv(N, OUT / "wbps_novel_loci.tsv")
    return T, N


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", default=str(OUT / "tsol_adhesome_master.tsv"))
    ap.add_argument("--loci-root", default=str(REPO / "data/loci"))
    ap.add_argument("--skip-mapping", action="store_true", help="reuse cached minimap2 alignments if still valid")
    ap.add_argument("--no-mapping", action="store_true", help="do not place rows on the other assemblies")
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args(argv)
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
    pres_path = INPUTS["crossasm_matrix"][0]
    presence = read_input("crossasm_matrix") if Path(pres_path).exists() else None
    M, S, loci = join(M, placements, Path(a.loci_root), presence)
    write_tsv(M, a.master)
    if "tsol_wbps" in loci and Path(a.loci_root).resolve() == (REPO / "data/loci").resolve():
        T, N = wbps_locus_tables(loci["tsol_wbps"], M)
        ctl = read_input("loci_controls")
        rec = ctl[ctl.loci.fillna("") != ""]
        hc = rec[rec.locus_high_confidence.astype(str).str.split(",").map(lambda x: all(v == "True" for v in x))]
        cls = read_input("loci_classes")
        cls = cls[cls.region == "all"].set_index("setting")
        i = S.index[S.dataset == "tsol_wbps"][0]
        S.loc[i, "positive_controls_recovered"] = f"{len(rec)}/{len(ctl)}"
        S.loc[i, "positive_controls_recovered_high_confidence"] = f"{len(hc)}/{len(ctl)}"
        S.loc[i, "adhesome_set_loci_surviving_bit_rule"] = f"{(T.bit_rule_63_43_survives == 'yes').sum()}/{len(T)}"
        for st in ("bits_v0", "bits_v1", "bits_v2"):
            S.loc[i, f"reported_{st}_loci"] = int(cls.loc[st, "loci"])
            S.loc[i, f"reported_{st}_high_confidence"] = int(cls.loc[st, "high_confidence"])
            S.loc[i, f"reported_{st}_adhesome_set"] = int(cls.loc[st, "adhesome_set"])
            S.loc[i, f"reported_{st}_adhesome_set_novel"] = int(cls.loc[st, "novel_adhesome_set"])
        S["reported_source"] = np.where(S.dataset == "tsol_wbps", "results/loci_validation/classes_confidence_tsol_wbps.tsv "
                                        "(validation team; bit-rule loci, rebased validate_loci; not recomputed here)", "")
    write_tsv(S, OUT / "loci_join_summary.tsv")
    print(S.T.to_string(), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
