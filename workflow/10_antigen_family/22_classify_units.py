#!/usr/bin/env python3
"""R1 domain-level OAF / oncA-like / generic-FnIII classifier (referee points R1-01, R1-04, R3-06, R3-40).

Re-usable command (env `adhesome`, from the repository root):

    nice -n 10 python3 -I workflow/10_antigen_family/22_classify_units.py \
        --faa <proteins.faa> --tag <species_tag> --out <prefix> [--species "<species name>"] [--cpu 2]

<species_tag> is used to exclude same-species reference units (see SPECIES below; an unknown tag
excludes nothing unless --species names a species present in the reference).  Outputs:
    <prefix>.units.tsv     one row per detected FnIII-like unit (coordinates, detectors, class, margins)
    <prefix>.proteins.tsv  one row per input protein with >= 1 unit or a full-length type-HMM hit
                           (family_class, unit counts, integrity flags)
    <prefix>.units.faa     excised units

All thresholds come from workflow/10_antigen_family/r1_family_rule.tsv; no decision uses an E-value.

Algorithm (identical for every input; see docs/r1_membership.md):
 1. Units: hmmsearch of the detector library (20_build_unit_detectors.py) with fixed Z; domain hits
    >= detect_min_domain_bits are merged (overlap > merge_overlap_frac of the shorter envelope) into
    units, minimum min_unit_len aa.  Homology sweep: MMseqs2 -s 7.5 of the reference unit catalogue
    against the input; uncovered regions with a unit hit >= sweep_min_bits become units.
 2. Unit class: phmmer of every unit against the labelled reference unit set (24_build_reference_classes.py;
    classes OAF / oncA_like / generic_FnIII derived from the family-agnostic clustering, 23_*).  For each
    class the best bit score to a reference unit of that class is taken (self and identical-sequence
    hits excluded; same-species reference units excluded in the production call, reported both ways).
    A unit gets class C if  best(C) >= class_min_bits  and  best(C) - best(any other class) > margin_bits;
    otherwise 'unassigned'.
 3. Protein class (one column family_class), from its units (only units with hmm/unit coverage >=
    min_unit_coverage count as 'complete'; partial units still count but are flagged):
      OAF_member      >= 1 OAF unit and no oncA_like unit
      oncA_like       >= 1 oncA_like unit and no OAF unit
      OAF_oncA_mixed  units of both groups
      FnIII_ambiguous >= 1 FnIII-like unit, none assigned OAF/oncA_like, but >= 1 'unassigned' unit whose
                      top class is OAF or oncA_like (margin <= margin_bits or best < class_min_bits)
      generic_FnIII   >= 1 FnIII-like unit, none OAF/oncA_like/ambiguous
      family_associated_noFnIII  no FnIII-like unit at all AND a full-length prototype HMM
                      (OAF_subfamilies.hmm) full-sequence score >= noFnIII_min_bits (signal-peptide/tail-only genes)
      none            otherwise
"""
import argparse, collections, importlib.util, os, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# working roots (override for a clean re-run: R1_WORKDIR, R1_RESULTS)
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
MOD = ROOT / "workflow/10_antigen_family"
DET = R1 / "detectors/detectors.hmm"
FULL_HMM = ROOT / "data/antigen_family/profiles/OAF_subfamilies.hmm"
REF_DIR = R1 / "reference"
CATALOGUE_FA = R1 / "units/fn3_units.faa"
SWEEP_QUERIES = R1 / "units/sweep_queries.faa"
RULE = MOD / "r1_family_rule.tsv"

# species of each tag (proteomes, genome assemblies, reference sequences)
SPECIES = {"tsol_wbps": "Taenia solium", "tsol_gb": "Taenia solium", "tsol_mex": "Taenia solium",
           "tsol_hua": "Taenia solium", "tsol_pun": "Taenia solium", "tsag": "Taenia saginata",
           "tasi": "Taenia asiatica", "tmul": "Taenia multiceps", "htae": "Hydatigera taeniaeformis",
           "emul": "Echinococcus multilocularis", "egra": "Echinococcus granulosus",
           "hmic": "Hymenolepis microstoma", "mcor": "Mesocestoides corti", "ssol": "Schistocephalus solidus",
           "sman": "Schistosoma mansoni", "smed": "Schmidtea mediterranea", "mlig": "Macrostomum lignano",
           "hsap": "Homo sapiens", "sscr": "Sus scrofa"}
DETECTOR_CLASS = {"OAF_FN3": "OAF_FN3", "U_oncA": "oncA_unit"}


def rule():
    r = pd.read_csv(RULE, sep="\t")
    out = {}
    for k, v in zip(r.name, r.value):
        try:
            out[k] = float(v)
        except ValueError:
            out[k] = v
    return out


def sh(c):
    subprocess.run(c, shell=True, check=True, executable="/bin/bash")


def read_fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v).rstrip("*") for k, v in d.items()}


def write_fasta(d, p):
    with open(p, "w") as f:
        for k, s in d.items():
            f.write(f">{k}\n{s}\n")


def _md5(paths):
    import hashlib
    h = hashlib.md5()
    for p in paths:
        with open(p, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
    return h.hexdigest()


def cache_ok(out, inputs):
    """a cached result is re-used only if it exists AND was made from byte-identical inputs
    (md5 of the inputs stored in <out>.inputs_md5)."""
    out = Path(out); key = Path(str(out) + ".inputs_md5")
    return out.exists() and key.exists() and key.read_text().strip() == _md5(inputs)


def cache_mark(out, inputs):
    Path(str(out) + ".inputs_md5").write_text(_md5(inputs) + "\n")


def detector_class(m):
    if m in DETECTOR_CLASS:
        return DETECTOR_CLASS[m]
    if m.startswith("U_"):
        return "type_unit_hmm"
    return "pfam_CL0159"


# ---------------------------------------------------------------- unit detection
def run_detectors(faa, out, cpu, R):
    if not cache_ok(out, [faa, DET]):
        sh(f"hmmsearch --cpu {cpu} -Z {int(R['hmmer_fixed_Z'])} --domZ {int(R['hmmer_fixed_Z'])} "
           f"-T {R['detect_report_bits']} --domT {R['detect_report_bits']} --noali -o /dev/null "
           f"--domtblout {out}.tmp {DET} {faa} && mv {out}.tmp {out}")
        cache_mark(out, [faa, DET])


def parse_domtbl(p):
    rows = []
    for l in open(p):
        if l.startswith("#"):
            continue
        x = l.split()
        rows.append((x[0], int(x[2]), x[3], int(x[5]), float(x[12]), float(x[13]), int(x[15]), int(x[16]),
                     int(x[19]), int(x[20])))
    return pd.DataFrame(rows, columns=["protein", "protein_len", "model", "model_len", "dom_ievalue_fixedZ",
                                       "dom_bits", "hmm_from", "hmm_to", "env_from", "env_to"])


def _overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0) + 1)


def merge_units(d, R):
    """Greedy merge of detector envelopes into units (highest score first)."""
    # deterministic order (ties broken by model name and coordinates)
    d = d[d.dom_bits >= R["detect_min_domain_bits"]].sort_values(
        ["protein", "dom_bits", "model", "env_from", "env_to"], ascending=[True, False, True, True, True], kind="mergesort")
    out = []
    for prot, g in d.groupby("protein", sort=True):
        acc = []
        for r in g.itertuples():
            L = r.env_to - r.env_from + 1
            hit = None
            for u in acc:
                if _overlap(u["unit_start"], u["unit_end"], r.env_from, r.env_to) > R["merge_overlap_frac"] * min(L, u["unit_end"] - u["unit_start"] + 1):
                    hit = u; break
            if hit is None:
                acc.append(dict(protein=prot, protein_len=r.protein_len, unit_start=r.env_from, unit_end=r.env_to,
                                best_detector=r.model, best_detector_bits=r.dom_bits,
                                best_detector_ievalue_fixedZ=r.dom_ievalue_fixedZ, hmm_from=r.hmm_from, hmm_to=r.hmm_to,
                                model_len=r.model_len, hmm_coverage=round((r.hmm_to - r.hmm_from + 1) / r.model_len, 3),
                                detectors={r.model: r.dom_bits}))
            elif r.model not in hit["detectors"]:
                hit["detectors"][r.model] = r.dom_bits
        out += acc
    U = pd.DataFrame(out)
    if len(U) == 0:
        return U
    U["unit_len"] = U.unit_end - U.unit_start + 1
    U = U[U.unit_len >= R["min_unit_len"]].copy()
    U["n_detectors"] = U.detectors.map(len)
    U["detector_classes"] = U.detectors.map(lambda d: ";".join(sorted({detector_class(m) for m in d})))
    U["detectors"] = U.detectors.map(lambda d: ";".join(f"{m}:{b:.1f}" for m, b in sorted(d.items(), key=lambda x: -x[1])))
    U["detected_by"] = "hmm"
    return U


def homology_sweep(query_fa, target_faa, units, work, cpu, R, qbits=None, min_bits=None):
    """MMseqs2 search of unit sequences against the targets; regions not covered by an HMM unit and
    hit with >= sweep_min_bits become additional units (detected_by = homology_sweep)."""
    work = Path(work); work.mkdir(parents=True, exist_ok=True)
    res = work / "sweep.m8"
    if not cache_ok(res, [query_fa, target_faa]):
        tmp = work / "mmseqs_tmp"
        sh(f"mmseqs createdb {query_fa} {work}/qdb -v 1 && mmseqs createdb {target_faa} {work}/tdb -v 1 && "
           f"mmseqs search {work}/qdb {work}/tdb {work}/res {tmp} -s {R['sweep_sensitivity']} --threads {cpu} "
           f"-e 10 --max-seqs 2000 -v 1 && "
           f"mmseqs convertalis {work}/qdb {work}/tdb {work}/res {res}.tmp --threads {cpu} -v 1 "
           f"--format-output query,target,bits,evalue,qstart,qend,qlen,tstart,tend,tlen && mv {res}.tmp {res}")
        for f in work.glob("qdb*"):
            f.unlink()
        for f in list(work.glob("tdb*")) + list(work.glob("res*")):
            f.unlink()
        shutil.rmtree(tmp, ignore_errors=True)
        cache_mark(res, [query_fa, target_faa])
    m = pd.read_csv(res, sep="\t", header=None, names=["query", "protein", "bits", "evalue", "qstart", "qend", "qlen",
                                                       "tstart", "tend", "tlen"])
    if qbits is not None:  # restrict queries to confident HMM units (sweep_query_min_bits)
        m = m[m["query"].map(qbits).fillna(0) >= R["sweep_query_min_bits"]]
    m = m[(m.bits >= (R["sweep_min_bits"] if min_bits is None else min_bits)) & (m.tend - m.tstart + 1 >= R["min_unit_len"])]
    m = m[m["query"].str.split("/").str[0] != m.protein]  # a unit never rescues its own protein
    have = collections.defaultdict(list)
    for r in units.itertuples():
        have[r.protein].append((r.unit_start, r.unit_end))
    # deterministic: MMseqs2 output order varies between runs; ties broken by query id and coordinates
    m = m.sort_values(["protein", "bits", "query", "tstart", "tend"], ascending=[True, False, True, True, True], kind="mergesort")
    out = []
    for prot, g in m.groupby("protein", sort=True):
        acc = []
        for r in g.itertuples():
            L = r.tend - r.tstart + 1
            if any(_overlap(a, b, r.tstart, r.tend) > R["merge_overlap_frac"] * min(L, b - a + 1) for a, b in have[prot]):
                continue
            hit = None
            for u in acc:
                if _overlap(u["unit_start"], u["unit_end"], r.tstart, r.tend) > R["merge_overlap_frac"] * min(L, u["unit_end"] - u["unit_start"] + 1):
                    hit = u; break
            if hit is None:
                acc.append(dict(protein=prot, protein_len=r.tlen, unit_start=r.tstart, unit_end=r.tend,
                                best_detector="sweep:" + r.query, best_detector_bits=r.bits,
                                best_detector_ievalue_fixedZ=float("nan"), hmm_from=r.qstart, hmm_to=r.qend,
                                model_len=r.qlen, hmm_coverage=round((r.qend - r.qstart + 1) / r.qlen, 3), n_hits=1))
            else:
                hit["n_hits"] += 1
        out += acc
    S = pd.DataFrame(out)
    if len(S):
        S["unit_len"] = S.unit_end - S.unit_start + 1
        S["detectors"] = "homology_sweep(" + S.n_hits.astype(str) + " unit hits)"
        S["n_detectors"] = 1
        S["detector_classes"] = "homology_sweep"
        S["detected_by"] = "homology_sweep"
        S = S.drop(columns="n_hits")
    return S


UNIT_COLS = ["protein", "protein_len", "unit_start", "unit_end", "best_detector", "best_detector_bits",
             "best_detector_ievalue_fixedZ", "hmm_from", "hmm_to", "model_len", "hmm_coverage", "detectors",
             "unit_len", "n_detectors", "detector_classes", "detected_by"]


def finish_units(U, seqs):
    if len(U) == 0:
        U = pd.DataFrame(columns=UNIT_COLS)
    U = U.sort_values(["protein", "unit_start"]).reset_index(drop=True)
    U["unit_id"] = U.protein + "/" + U.unit_start.astype(str) + "-" + U.unit_end.astype(str)
    U["unit_index"] = U.groupby("protein").cumcount() + 1
    U["n_units_in_protein"] = U.groupby("protein").unit_index.transform("max")
    U["tag"] = U.protein.str.split("|").str[0]
    U["unit_seq"] = [seqs[p][a - 1:b] for p, a, b in zip(U.protein, U.unit_start, U.unit_end)]
    return U


def detect(faa, work, cpu, R, sweep_queries):
    """Full unit detection on one FASTA (HMM detectors + homology sweep with `sweep_queries`)."""
    work = Path(work); work.mkdir(parents=True, exist_ok=True)
    seqs = read_fasta(faa)
    clean = work / "input.clean.faa"
    write_fasta(seqs, clean)
    run_detectors(clean, work / "detectors.domtbl", cpu, R)
    raw = parse_domtbl(work / "detectors.domtbl")
    U = merge_units(raw, R)
    S = homology_sweep(sweep_queries, clean, U, work / "sweep", cpu, R)
    U = pd.concat([U, S], ignore_index=True) if len(S) else U
    return finish_units(U, seqs), raw, seqs


# ---------------------------------------------------------------- classification
CLASSES = ["OAF", "oncA_like", "generic_FnIII"]
FAMILY = {"OAF", "oncA_like"}


def load_reference():
    return pd.read_csv(REF_DIR / "reference_units.tsv", sep="\t")


def phmmer_units(units_fa, ref_fa, out, cpu, R):
    """phmmer of units vs reference units (cached: an existing table is re-used)."""
    if units_fa is not None and not cache_ok(out, [units_fa, ref_fa]):
        sh(f"phmmer --cpu {cpu} -Z {int(R['hmmer_fixed_Z'])} --domZ {int(R['hmmer_fixed_Z'])} -T {R['phmmer_report_bits']} "
           f"--domT {R['phmmer_report_bits']} --noali -o /dev/null --tblout {out}.tmp {units_fa} {ref_fa} && mv {out}.tmp {out}")
        cache_mark(out, [units_fa, ref_fa])
    rows = []
    for l in open(out):
        if l.startswith("#"):
            continue
        x = l.split()
        rows.append((x[2], x[0], float(x[5]), float(x[4])))
    return pd.DataFrame(rows, columns=["unit_id", "ref_unit", "bits", "evalue_fixedZ"])


def subclass_min(R, sub):
    """minimum score of a reference subclass (e.g. 'oncA_N+oncA_C' -> max of its parts)."""
    if sub == "generic_FnIII":
        return R["min_bits_generic_FnIII"]
    return max(R[f"min_bits_{x}"] for x in sub.split("+"))


def class_scores(hits, units, lab, exclude_same_species, species_of_unit):
    """Best bit score per reference SUBCLASS (OAF, oncA_*, generic_FnIII) for each unit.  Excluded: the
    unit itself, reference units with an identical sequence, and (exclude_same_species) reference units of
    the same species.  Returns (scores, best reference unit), columns = subclasses."""
    subs = sorted(lab.ref_subclass.unique())
    lab = lab.set_index("ref_unit")
    h = hits.join(lab[["ref_subclass", "ref_species", "ref_seq_md5"]], on="ref_unit", how="inner")
    md5 = dict(zip(units.unit_id, units.unit_md5))
    h = h[(h.ref_unit != h.unit_id) & (h.ref_seq_md5 != h.unit_id.map(md5))]
    if exclude_same_species:
        sp = h.unit_id.map(species_of_unit)
        h = h[sp.isna() | (h.ref_species != sp)]
    best = h.sort_values(["unit_id", "ref_subclass", "bits", "ref_unit"], ascending=[True, True, False, True],
                         kind="mergesort").drop_duplicates(["unit_id", "ref_subclass"])
    B = best.pivot(index="unit_id", columns="ref_subclass", values="bits").reindex(columns=subs)
    H = best.pivot(index="unit_id", columns="ref_subclass", values="ref_unit").reindex(columns=subs)
    return B.reindex(units.unit_id).fillna(0.0), H.reindex(units.unit_id)


def group_of(sub):
    return "OAF" if sub == "OAF" else "oncA_like" if sub.startswith("oncA") else "generic_FnIII"


def group_scores(B):
    """collapse subclass scores to the three classes; also return the subclass giving each class max."""
    G, S = pd.DataFrame(index=B.index), pd.DataFrame(index=B.index)
    for c in CLASSES:
        cols = [x for x in B.columns if group_of(x) == c]
        G[c] = B[cols].max(axis=1) if cols else 0.0
        S[c] = B[cols].idxmax(axis=1) if cols else c
    return G, S


def call_units(B, R, margin=None, min_override=None):
    """ONE test for every class: top class C if best(C) >= min_bits of the reference subclass that gives
    best(C) (min_bits_OAF = ceil(L_OAF), min_bits_oncA_* = ceil(L_oncA_*), min_bits_generic_FnIII) and
    best(C) - best(second class) > margin_bits, else 'unassigned'.  B = subclass scores (class_scores)
    or class scores (columns = CLASSES).  min_override: a flat minimum for all classes (sweep)."""
    margin = R["margin_bits"] if margin is None else margin
    if set(B.columns) == set(CLASSES):
        G, S = B[CLASSES], pd.DataFrame({c: c if c != "oncA_like" else "oncA_N+oncA_C" for c in CLASSES}, index=B.index)
    else:
        G, S = group_scores(B)
    v = G[CLASSES].to_numpy()
    order = v.argsort(axis=1, kind="stable")[:, ::-1]
    best = v[range(len(v)), order[:, 0]]
    second = v[range(len(v)), order[:, 1]]
    top = pd.Series([CLASSES[k] for k in order[:, 0]], index=G.index)
    topsub = pd.Series([S.iloc[n][CLASSES[k]] for n, k in enumerate(order[:, 0])], index=G.index, dtype=object)
    mins = np.array([min_override if min_override is not None else subclass_min(R, s) for s in topsub]) if len(G) else np.array([])
    ok = (best >= mins) & (best - second > margin)
    cls = top.where(ok, "unassigned")
    return cls, top, pd.Series(best, index=G.index), pd.Series(best - second, index=G.index), topsub


def protein_class(classes, top_unassigned, has_units, full_bits, R):
    n_oaf = sum(c == "OAF" for c in classes); n_onca = sum(c == "oncA_like" for c in classes)
    if n_oaf and n_onca:
        return "OAF_oncA_mixed"
    if n_oaf:
        return "OAF_member"
    if n_onca:
        return "oncA_like"
    if has_units:
        return "FnIII_ambiguous" if any(t in FAMILY for t in top_unassigned) else "generic_FnIII"
    if pd.notna(full_bits) and full_bits >= R["noFnIII_min_bits"]:
        return "family_associated_noFnIII"
    return "none"


def architecture(cls):
    """gene-level architecture from the ordered unit classes (model integrity, R1-04 / lead review)."""
    if not cls:
        return "noFnIII"
    has = {c for c in cls}
    parts = [n for c, n in [("OAF", "OAF"), ("oncA_like", "oncA"), ("generic_FnIII", "generic_FnIII")] if c in has]
    if not parts:
        return "unassigned_only"
    a = parts[0] + ("_only" if len(parts) == 1 else "_plus_" + "_plus_".join(parts[1:]))
    return a + ("_plus_unassigned" if "unassigned" in has else "")


def protein_table(U, seqs, full_hits, short_frag, sp_tab, R, cls_col="unit_class", margin_col="margin"):
    """Aggregate unit classes to proteins + model-integrity flags (definitions: docs/r1_membership.md)."""
    rows = []
    byp = {p: g for p, g in U.groupby("protein")}
    prots = sorted(set(byp) | set(full_hits.index))
    for p in prots:
        seq = seqs.get(p, "")
        L = len(seq)
        g = byp.get(p)
        fh = full_hits.loc[p] if p in full_hits.index else None
        fb = fh.full_seq_bits if fh is not None else float("nan")
        if g is None:
            cls, tops, cov, margins, st, en = [], [], [], [], [], []
        else:
            cls, tops = list(g[cls_col]), list(g.top_class)
            cov, margins, st, en = list(g.unit_coverage), list(g[margin_col]), list(g.unit_start), list(g.unit_end)
        tu = [t for c, t in zip(cls, tops) if c == "unassigned"]
        fc = protein_class(cls, tu, g is not None, fb, R)
        fam = [k for k, c in enumerate(cls) if c in FAMILY]
        flags = []
        if any(cov[k] < R["min_unit_coverage"] for k in fam):
            flags.append("unit_truncated")
        if fc == "OAF_oncA_mixed":
            flags.append("mixed_group_units")
        if fam and (any(c == "generic_FnIII" for c in cls) or L > R["merged_model_min_len"]):
            flags.append("possible_merged_model")
        if fam and any(cov[k] < R["min_unit_coverage"] and (st[k] <= 5 or en[k] >= L - 5) for k in fam):
            flags.append("possible_split_model")
        if (fam or fc == "family_associated_noFnIII") and not seq.startswith("M"):
            flags.append("no_start_met")
        if fam and L < R["fragment_max_len"]:
            flags.append("fragment")
        if p in short_frag:
            flags.append("short_unit_fragment_below_min_len")
        if any(c == "unassigned" for c in cls):
            flags.append("has_unassigned_unit")
        def best_m(want):
            m = [margins[k] for k, c in enumerate(cls) if c == want]
            return max(m) if m else float("nan")
        arch = architecture(cls)
        canonical = bool(cls) and all(c == "OAF" for c in cls) and len(cls) <= 2 and L <= R["canonical_max_len"]
        rows.append(dict(protein=p, tag=p.split("|")[0] if "|" in p else p.split(":")[0],
                         gene_id=p.split("|")[1] if "|" in p else p, length=L, family_class=fc,
                         n_units=len(cls), n_OAF_units=sum(c == "OAF" for c in cls),
                         n_oncA_like_units=sum(c == "oncA_like" for c in cls),
                         n_generic_units=sum(c == "generic_FnIII" for c in cls),
                         n_unassigned_units=sum(c == "unassigned" for c in cls),
                         architecture=arch, canonical_small_antigen=canonical,
                         unit_order="-".join({"OAF": "OAF", "oncA_like": "oncA", "generic_FnIII": "gen",
                                              "unassigned": "unas"}[c] for c in cls) or "NA",
                         unit_classes=";".join(cls) or "NA",
                         units=";".join(f"{a}-{b}:{c}:{m:.1f}" for a, b, c, m in zip(st, en, cls, margins)) or "NA",
                         unit_coverages=";".join(f"{x:.2f}" for x in cov) or "NA",
                         best_OAF_unit_margin=best_m("OAF"), best_oncA_like_unit_margin=best_m("oncA_like"),
                         full_hmm_best=fh.full_best_model if fh is not None else "NA",
                         full_hmm_seq_bits=fb,
                         full_hmm_hit=fh.full_span if fh is not None else "NA",
                         signal_peptide_deepsig=sp_tab.get(p, "NA"),
                         integrity_flags=";".join(flags) or "none"))
    cols = ["protein", "tag", "gene_id", "length", "family_class", "n_units", "n_OAF_units", "n_oncA_like_units",
            "n_generic_units", "n_unassigned_units", "architecture", "canonical_small_antigen", "unit_order", "unit_classes", "units", "unit_coverages", "best_OAF_unit_margin",
            "best_oncA_like_unit_margin", "full_hmm_best", "full_hmm_seq_bits", "full_hmm_hit",
            "signal_peptide_deepsig", "integrity_flags"]
    return pd.DataFrame(rows, columns=cols)


def full_length_hits(faa, out, cpu, R):
    """Full-length prototype HMMs (signal peptide + FnIII + tail): used only for the no-FnIII class.
    Score = full-sequence bit score of the best prototype HMM (fixed Z)."""
    if not cache_ok(out, [faa, FULL_HMM]):
        sh(f"hmmsearch --cpu {cpu} -Z {int(R['hmmer_fixed_Z'])} --domZ {int(R['hmmer_fixed_Z'])} -T {R['detect_report_bits']} "
           f"--domT {R['detect_report_bits']} --noali -o /dev/null --domtblout {out}.tmp {FULL_HMM} {faa} && mv {out}.tmp {out}")
        cache_mark(out, [faa, FULL_HMM])
    rows = []
    for l in open(out):
        if l.startswith("#"):
            continue
        x = l.split()
        rows.append((x[0], x[3], int(x[5]), float(x[7]), float(x[13]), int(x[15]), int(x[16]), int(x[19]), int(x[20])))
    d = pd.DataFrame(rows, columns=["protein", "model", "mlen", "seq_bits", "dom_bits", "hf", "ht", "ef", "et"])
    if len(d) == 0:
        return pd.DataFrame(columns=["full_best_model", "full_seq_bits", "full_span"])
    d = d.sort_values(["protein", "seq_bits", "dom_bits", "model"], ascending=[True, False, False, True],
                      kind="mergesort").drop_duplicates("protein").set_index("protein")
    return pd.DataFrame({"full_best_model": d.model, "full_seq_bits": d.seq_bits,
                         "full_span": [f"{m}:seq_{a}-{b}:hmm_{c}-{e}/{L}" for m, a, b, c, e, L in
                                       zip(d.model, d.ef, d.et, d.hf, d.ht, d.mlen)]})


def signal_peptides(tag):
    p = ROOT / f"data/topology/deepsig/{tag}.deepsig.gff3"
    if not p.exists():
        return {}
    sp = {}
    for l in open(p):
        x = l.split("\t")
        if len(x) > 3:
            sp.setdefault(x[0], False)
            if x[2] == "Signal peptide":
                sp[x[0]] = True
    return sp


def short_fragments(raw, U, R):
    """proteins with a detector hit >= detect_min_domain_bits whose envelope is shorter than
    min_unit_len and overlaps no unit (e.g. a 30-aa C-terminal FnIII remnant)."""
    r = raw[(raw.dom_bits >= R["detect_min_domain_bits"]) & (raw.env_to - raw.env_from + 1 < R["min_unit_len"])]
    have = collections.defaultdict(list)
    for x in U.itertuples():
        have[x.protein].append((x.unit_start, x.unit_end))
    return {x.protein for x in r.itertuples()
            if not any(_overlap(a, b, x.env_from, x.env_to) > 0 for a, b in have[x.protein])}


def score_units(U, hits, lab, sp_of_unit, R):
    """subclass and class scores with and without same-species exclusion + calls at production settings."""
    B_ex, H_ex = class_scores(hits, U, lab, True, sp_of_unit)
    B_all, _ = class_scores(hits, U, lab, False, sp_of_unit)
    for c in B_ex.columns:
        U[f"best_{c}_bits"] = B_ex[c].values
        U[f"best_{c}_ref"] = H_ex[c].astype(object).fillna("NA").values
        U[f"best_{c}_bits_incl_same_species"] = B_all[c].values
    G_ex, _ = group_scores(B_ex); G_all, _ = group_scores(B_all)
    for c in CLASSES:
        U[f"class_{c}_bits"] = G_ex[c].values
        U[f"class_{c}_bits_incl_same_species"] = G_all[c].values
    cls, top, best, marg, sub = call_units(B_ex, R)
    U["unit_class"], U["top_class"], U["top_subclass"] = cls.values, top.values, sub.values
    U["best_bits"], U["margin"] = best.values, marg.round(1).values
    U["unit_subclass"] = np.where(U.unit_class.isin(["OAF", "oncA_like"]), U.top_subclass, "NA")
    cls2, top2, _, m2, _ = call_units(B_all, R)
    U["unit_class_incl_same_species"], U["top_class_incl_same_species"] = cls2.values, top2.values
    U["margin_incl_same_species"] = m2.round(1).values
    U["unit_coverage"] = U.hmm_coverage
    gs = dict(zip(lab.ref_unit, lab.generic_subtype))
    U["generic_subtype"] = [gs.get(r, "other") if c == "generic_FnIII" else "NA"
                            for c, r in zip(U.unit_class, U.get("best_generic_FnIII_ref", pd.Series(["NA"] * len(U))))]
    return U


def classify(faa, tag, out, cpu="2", species=None):
    import hashlib
    R = rule()
    out = Path(out); out.parent.mkdir(parents=True, exist_ok=True)
    work = Path(str(out) + ".work")
    U, raw, seqs = detect(faa, work, cpu, R, SWEEP_QUERIES)
    sp_name = species or SPECIES.get(tag)
    U["unit_md5"] = [hashlib.md5(s.encode()).hexdigest() for s in U.unit_seq]
    write_fasta(dict(zip(U.unit_id, U.unit_seq)), Path(str(out) + ".units.faa"))
    lab = load_reference()
    if len(U):
        hits = phmmer_units(Path(str(out) + ".units.faa"), REF_DIR / "reference_units.faa", work / "units_vs_ref.tbl", cpu, R)
        U = score_units(U, hits, lab, {u: sp_name for u in U.unit_id}, R)
    else:  # no FnIII-like unit in the whole input
        subs = sorted(lab.ref_subclass.unique())
        for c in ["unit_class", "top_class", "top_subclass", "unit_subclass", "best_bits", "margin",
                  "unit_class_incl_same_species", "top_class_incl_same_species", "margin_incl_same_species",
                  "unit_coverage", "generic_subtype"] + \
                [f"best_{c}{s}" for c in subs for s in ["_bits", "_ref", "_bits_incl_same_species"]] + \
                [f"class_{c}_bits{s}" for c in CLASSES for s in ["", "_incl_same_species"]]:
            U[c] = pd.Series(dtype=object)
    fh = full_length_hits(work / "input.clean.faa", work / "full_hmm.domtbl", cpu, R)
    sp = signal_peptides(tag)
    sf = short_fragments(raw, U, R)
    P = protein_table(U, seqs, fh, sf, sp, R)
    P2 = protein_table(U, seqs, fh, sf, sp, R, cls_col="unit_class_incl_same_species", margin_col="margin_incl_same_species")
    P["family_class_incl_same_species"] = P2.set_index("protein").family_class.reindex(P.protein).values
    P["call_depends_on_same_species_exclusion"] = P.family_class != P.family_class_incl_same_species
    P["species"] = sp_name or "NA"
    P["n_proteins_in_input"] = len(seqs)
    U.drop(columns=["unit_seq"]).to_csv(Path(str(out) + ".units.tsv"), sep="\t", index=False, na_rep="NA")
    P.to_csv(Path(str(out) + ".proteins.tsv"), sep="\t", index=False, na_rep="NA")
    return U, P


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--faa", required=True, help="protein FASTA")
    ap.add_argument("--tag", required=True, help="species tag (same-species reference exclusion), e.g. tsol_wbps")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--species", default=None, help="species name if the tag is not in SPECIES")
    ap.add_argument("--cpu", default="2")
    a = ap.parse_args()
    U, P = classify(a.faa, a.tag, a.out, a.cpu, a.species)
    print(P.family_class.value_counts().to_string())


if __name__ == "__main__":
    main()
