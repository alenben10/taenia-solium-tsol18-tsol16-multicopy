"""Shared helpers for the round-1 genome-wide screens of workflow/09_orthology (scripts 20-23)
and for workflow/14_host_interface/30-31 (egg table).

Pure functions (the RULES) are kept here so that tests/test_2*.py can test them on toy data:
  * te_flag_gene / te_flag_unit ............ TE-derived flag (Pfam accession list te_pfam_accessions.tsv)
  * te_suspect_no_domain ................... unannotated-repeat suspicion rule
  * size_bin, share_matrix, bin_summary .... large-family share arithmetic (R1-10)
  * size_matched_expectation ............... observed vs size-matched expected share
  * restriction_level, expansion_calls ..... family-agnostic expansion classes (R1-06)
  * superfamily_components ................. orthogroup merge rule on a link graph (L2 units)
  * tandem_clusters ........................ tandem arrangement in the T. solium assembly
  * uniform_topology ....................... module-08 uniform SP/GPI/TM rule (imported verbatim)
Importing this module has no side effects (no file is written, no directory created).
"""
from __future__ import annotations

import ast
import gzip
import hashlib
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
OF_DIR = REPO / "data/orthology/orthofinder/run/Results_ultrasens"
RES = REPO / "results/orthology"
SCREEN_DATA = REPO / "data/orthology/screens"
TE_TABLE = Path(__file__).resolve().parent / "te_pfam_accessions.tsv"
WBPS_GFF = REPO / ("data/annotation/raw/wbps/taenia_solium.PRJNA170813/"
                   "taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz")

SPECIES = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra",
           "hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]
TAENIA = ["tsol_wbps", "tsag", "tasi", "tmul"]
TAENIIDAE = TAENIA + ["htae", "emul", "egra"]
CESTODA = TAENIIDAE + ["hmic", "mcor"]
REF_FLATWORMS = ["hmic", "mcor", "sman", "smed"]     # mlig excluded (redundant annotation), as in module 09
NONTAENIID = [s for s in SPECIES if s not in TAENIIDAE]
LABEL = {"tsol_wbps": "T. solium", "tsag": "T. saginata", "tasi": "T. asiatica",
         "tmul": "T. multiceps", "htae": "H. taeniaeformis", "emul": "E. multilocularis",
         "egra": "E. granulosus", "hmic": "H. microstoma", "mcor": "M. corti",
         "sman": "S. mansoni", "smed": "S. mediterranea", "mlig": "M. lignano",
         "hsap": "H. sapiens", "sscr": "S. scrofa"}
LINEAGE_ORDER = ["Tsolium_specific", "Taenia_specific", "taeniid_specific", "cestode_specific",
                 "Neodermata_specific", "flatworm_specific", "shared_with_hosts_patchy", "widespread"]

EGG_LIBS = ["SRR14668032", "SRR14668033"]
# reviewer-named host-interface Pfam families (brief C1): hint column only, the panel table is agent A's
PFAM_HOST_INTERFACE_HINT = {"PF00335": "tetraspanin", "PF05596": "Taeniidae_antigen_8kDa",
                            "PF00014": "Kunitz", "PF00112": "Peptidase_C1_cathepsin",
                            "PF00188": "CAP"}

# Family membership: ONLY through the frozen-membership loader (workflow/lib/family_membership.py, S3-04).
# PRIMARY = "current" (config/frozen, the freeze of the module-10 round-1 tables); "round0" (pre-revision) is the
# named baseline of the compact sensitivity runs (suffix .membership_round0). Scripts take --membership {current,round0}.
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(REPO / "workflow" / "lib"))
import family_membership as fm  # noqa: E402
MEMBERSHIP_VERSIONS = fm.VERSIONS
DEFAULT_MEMBERSHIP = "current"
DEFAULT_RECON = REPO / "results/integrated/antigen_family_reconciliation.tsv"
DEFAULT_PANEL = REPO / "results/host_interface/panel_membership_all_species.tsv"
DEFAULT_MASTER = REPO / "results/integrated/tsol_adhesome_master.tsv"
DEFAULT_M08 = REPO / "data/interpro/adhesome_work/all_species_adhesome_genes.tsv"


# ------------------------------------------------------------------ small utilities
def md5(path) -> str:
    p = Path(path)
    if not p.exists():
        return ""
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_tsv(df: pd.DataFrame, path, index=False, float_format=None):
    """atomic write (tmp + rename), deterministic float formatting"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    df.to_csv(tmp, sep="\t", index=index, float_format=float_format, lineterminator="\n")
    tmp.replace(path)
    return path


def write_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, sort_keys=True, default=str) + "\n")


def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def proteome(tag):
    """gene_id -> (seq_id, sequence) for data/proteomes/<tag>.longest_isoform.faa (headers tag|gene|protein)"""
    out = {}
    for n, s in read_fasta(REPO / f"data/proteomes/{tag}.longest_isoform.faa"):
        out[n.split("|")[1]] = (n, s)
    return out


def split_ids(x):
    if not isinstance(x, str) or not x.strip():
        return []
    return [g.strip() for g in x.split(",") if g.strip()]


def tool_versions():
    import platform
    import scipy
    v = {"python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__,
         "scipy": scipy.__version__}
    try:
        import matplotlib
        v["matplotlib"] = matplotlib.__version__
    except Exception:  # pragma: no cover
        pass
    return v


# ------------------------------------------------------------------ module-08 uniform topology rule
_M08_FUNCS = ("tm_segments", "kd_segments", "topo")
_M08_CONSTS = ("KD",)


def load_module08_rules():
    """Import kd_segments / topo / tm_segments from workflow/08_adhesome/40_topology_classify.py verbatim
    (AST extraction, as workflow/11_integration/intlib.py::load_module08_rules does), without executing
    that script's top-level code."""
    src = (REPO / "workflow/08_adhesome/40_topology_classify.py").read_text()
    tree = ast.parse(src)
    keep = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in _M08_FUNCS:
            keep.append(node)
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in _M08_CONSTS
                                                   for t in node.targets):
            keep.append(node)
    ns = {"re": re}
    exec(compile(ast.Module(body=keep, type_ignores=[]),
                 "workflow/08_adhesome/40_topology_classify.py[rules]", "exec"), ns)
    missing = [n for n in _M08_FUNCS + _M08_CONSTS if n not in ns]
    if missing:
        raise RuntimeError(f"module-08 rules not found: {missing}")
    return ns


def uniform_topology(seq, sp_end, gpi_score, rules):
    """Module-08 'uniform' variant (40_topology_classify.py, block 'uniform comparative variant'):
    SP = DeepSig only (unknown if no SP and no initiator Met); TM = Kyte-Doolittle scan after the SP;
    GPI = PredGPI score >= 0.70 AND SP; a C-terminal hydrophobic segment of a GPI protein is the GPI
    signal, not a TM. Returns (sp_u, gpi_u, segs, topology_class)."""
    L = len(seq)
    met = seq[:1] == "M"
    sp_u = "yes" if sp_end is not None else ("unknown" if not met else "no")
    segs = rules["kd_segments"](seq, sp_end or 0)
    gpi_u = bool(gpi_score is not None and gpi_score >= 0.70 and sp_u == "yes")
    if gpi_u and segs and segs[-1][0] >= L - 40:
        segs = segs[:-1]
    tclass, _ = rules["topo"](sp_u, gpi_u, segs, L)
    return sp_u, gpi_u, segs, tclass


def secreted_or_surface_pred(sp_u, tclass):
    """secreted (SP, no TM) | gpi (SP + GPI) | sp_tm (SP + >=1 TM) | tm_no_sp (TM without SP) |
    none (complete N-terminus, no SP, no TM) | unknown_nterm (no Met, no SP, no TM)"""
    if tclass == "secreted":
        return "secreted"
    if tclass == "gpi_anchored":
        return "gpi"
    if tclass in ("type_I_single_pass", "other_single_pass", "multi_pass"):
        return "sp_tm" if sp_u == "yes" else "tm_no_sp"
    if tclass == "unknown_nterm_incomplete":
        return "unknown_nterm"
    return "none"


SECRETORY = {"secreted", "gpi", "sp_tm"}   # predicted to enter the secretory pathway with an N-terminal SP


def read_deepsig(tag):
    """seq_id -> SP end (DeepSig 'Signal peptide' feature)"""
    out = {}
    p = REPO / f"data/topology/deepsig/{tag}.deepsig.gff3"
    with open(p) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 5 and f[2] == "Signal peptide":
                out[f[0]] = int(f[4])
    return out


def read_predgpi(tag):
    """seq_id -> PredGPI score of the 'GPI-anchor' feature"""
    out = {}
    p = REPO / f"data/topology/predgpi_out/{tag}.predgpi.gff3"
    with open(p) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 5 and f[2] == "GPI-anchor":
                out[f[0]] = float(f[5])
    return out


def species_topology(tag, rules):
    """per-gene uniform topology for a whole gene set: DataFrame gene_id, length, met, sp, gpi, n_tm, tclass, sec"""
    prot = proteome(tag)
    ds, gp = read_deepsig(tag), read_predgpi(tag)
    rows = []
    for g, (sid, seq) in prot.items():
        sp_u, gpi_u, segs, tcl = uniform_topology(seq, ds.get(sid), gp.get(sid), rules)
        rows.append((g, len(seq), int(seq[:1] == "M"), sp_u, int(gpi_u), len(segs), tcl,
                     secreted_or_surface_pred(sp_u, tcl)))
    return pd.DataFrame(rows, columns=["gene_id", "length", "met", "sp_uniform", "gpi_uniform", "n_tm_uniform",
                                       "topology_class_uniform", "secreted_or_surface_pred"])


def gene_pfam_sets(tags=SPECIES):
    """(tag, gene_id) -> set of Pfam-GA accessions (results/domains/<tag>.pfam.tsv)"""
    out = {}
    for t in tags:
        p = pd.read_csv(REPO / f"results/domains/{t}.pfam.tsv", sep="\t", usecols=["gene_id", "pfam_acc"],
                        dtype=str)
        for g, s in p.groupby("gene_id").pfam_acc:
            out[(t, g)] = set(s)
    return out


def gene_pfam_names(tags=SPECIES):
    """(tag, gene_id) -> tuple of Pfam names ordered by env_from"""
    out = {}
    for t in tags:
        p = pd.read_csv(REPO / f"results/domains/{t}.pfam.tsv", sep="\t",
                        usecols=["gene_id", "pfam_name", "env_from"], dtype={"gene_id": str})
        p = p.sort_values(["gene_id", "env_from"])
        for g, s in p.groupby("gene_id").pfam_name:
            out[(t, g)] = tuple(s)
    return out


# ------------------------------------------------------------------ TE flag
def load_te_accessions(path=TE_TABLE):
    t = pd.read_csv(path, sep="\t", dtype=str)
    flag = set(t.loc[t.rule == "flag", "pfam_acc"])
    ctx = set(t.loc[t.rule == "rt_context_only", "pfam_acc"])
    return flag, ctx, t


def te_flag_gene(accs, flag_set, ctx_set=frozenset()):
    """A protein is TE-related if it carries >= 1 accession with rule 'flag'. 'rt_context_only' accessions
    (RNase_H, Exo_endo_phos) count only together with a flagged retroelement domain in the same protein,
    which flags the protein anyway, so on their own they never flag."""
    accs = set(accs)
    return bool(accs & set(flag_set))


def te_flag_unit(member_flags):
    """unit (orthogroup / HOG / component) is TE-derived if ANY member protein is TE-related"""
    return bool(any(member_flags))


TE_SUSPECT_MIN_TOTAL = 56      # total taeniid copies (top size bin of R1-10)
TE_SUSPECT_MIN_FRAC_NODOM = 0.8


def te_suspect_no_domain(n_members, n_without_pfam, total_taeniid_copies,
                         min_total=TE_SUSPECT_MIN_TOTAL, min_frac=TE_SUSPECT_MIN_FRAC_NODOM):
    """Possible unannotated repeat: >= 80 % of members carry no Pfam-GA domain at all AND the unit has
    >= 56 copies summed over the 7 taeniids (the reviewer's 'large family' cut-off)."""
    if n_members == 0:
        return False
    return (n_without_pfam / n_members >= min_frac) and (total_taeniid_copies >= min_total)


# ------------------------------------------------------------------ size bins and shares (R1-10)
SIZE_BINS = [("2-6", 2, 6), ("7-13", 7, 13), ("14-27", 14, 27), ("28-55", 28, 55), (">=56", 56, 10 ** 9)]
BASELINE_BIN = "single_copy_all7"


def size_bin(total, bins=SIZE_BINS):
    for name, lo, hi in bins:
        if lo <= total <= hi:
            return name
    return ""


def share_matrix(counts: pd.DataFrame) -> pd.DataFrame:
    """rows = units, columns = species counts; returns per-row shares (row sums to 1); rows with 0 -> NaN"""
    tot = counts.sum(axis=1)
    return counts.div(tot.where(tot > 0), axis=0)


def bin_summary(counts: pd.DataFrame, bins: pd.Series) -> pd.DataFrame:
    """per bin x species: n_units, median / q1 / q3 of per-unit shares, pooled share (sum n_s / sum total),
    relative_yield = pooled share x number of species (1 = parity)"""
    sh = share_matrix(counts)
    rows = []
    k = counts.shape[1]
    for b in pd.unique(bins):
        m = (bins == b).values
        if not m.any():
            continue
        c, s = counts[m], sh[m]
        tot = c.values.sum()
        for sp in counts.columns:
            pooled = c[sp].sum() / tot if tot else np.nan
            rows.append(dict(size_bin=b, species=sp, n_units=int(m.sum()), copies_total=int(tot),
                             copies_species=int(c[sp].sum()),
                             median_share=s[sp].median(), q1_share=s[sp].quantile(0.25),
                             q3_share=s[sp].quantile(0.75), pooled_share=pooled,
                             relative_yield=pooled * k if tot else np.nan))
    return pd.DataFrame(rows)


def size_matched_expectation(obs_counts: dict, ref_counts: pd.DataFrame, k=50):
    """Observed per-species share of a family vs the shares in the k reference units nearest in
    log(total copies). Returns DataFrame species x [obs_share, matched_median_share, matched_pooled_share,
    percentile (mid-rank, % of matched units with a lower share, ties counted half), ratio_obs_to_median,
    ratio_obs_to_pooled, expected_copies_pooled] and the matched window (min/max total, n)."""
    sp = list(ref_counts.columns)
    total = sum(obs_counts.get(s, 0) for s in sp)
    ref_tot = ref_counts.sum(axis=1)
    ref = ref_counts[ref_tot > 0]
    rt = ref_tot[ref_tot > 0]
    d = (np.log(rt) - math.log(max(total, 1))).abs()
    order = pd.DataFrame({"d": d.values, "idx": range(len(d))}, index=d.index).sort_values(["d", "idx"])
    sel = order.index[:k]
    m = ref.loc[sel]
    msh = share_matrix(m)
    pooled = m.sum(axis=0) / m.values.sum()
    rows = []
    for s in sp:
        o = obs_counts.get(s, 0) / total if total else np.nan
        x = msh[s].values
        pct = 100.0 * (np.sum(x < o) + 0.5 * np.sum(x == o)) / len(x) if len(x) else np.nan
        med = float(np.median(x)) if len(x) else np.nan
        rows.append(dict(species=s, observed_copies=int(obs_counts.get(s, 0)), observed_total=int(total),
                         observed_share=o, matched_median_share=med,
                         matched_q1_share=float(np.quantile(x, 0.25)), matched_q3_share=float(np.quantile(x, 0.75)),
                         matched_pooled_share=float(pooled[s]), percentile_in_matched=pct,
                         ratio_obs_to_matched_median=(o / med) if med else np.nan,
                         ratio_obs_to_matched_pooled=(o / pooled[s]) if pooled[s] else np.nan,
                         expected_copies_from_pooled=float(pooled[s] * total)))
    win = dict(n_matched=int(len(sel)), matched_total_min=int(rt.loc[sel].min()),
               matched_total_max=int(rt.loc[sel].max()))
    return pd.DataFrame(rows), win


# ------------------------------------------------------------------ expansion classes (R1-06)
def restriction_level(counts: dict):
    """narrowest clade containing every species present (orthogroup membership):
    Tsolium | Taenia | Taeniidae | broader | absent"""
    present = {s for s, n in counts.items() if n > 0}
    if not present:
        return "absent"
    if present <= {"tsol_wbps"}:
        return "Tsolium"
    if present <= set(TAENIA):
        return "Taenia"
    if present <= set(TAENIIDAE):
        return "Taeniidae"
    return "broader"


def multicopy(counts: dict, clade, min_species=2, min_copies=2):
    return sum(1 for s in clade if counts.get(s, 0) >= min_copies) >= min_species


def expansion_calls(counts: dict, ref=REF_FLATWORMS, min_ratio=2.0, pseudo=0.5):
    """Class (i)/(ii): lineage-restricted AND multi-copy:
         taeniid_restricted_multicopy: all members in Taeniidae, >= 2 taeniid species with >= 2 copies
         Taenia_restricted_multicopy:  all members in Taenia,    >= 2 Taenia species with >= 2 copies
         Tsolium_restricted_multicopy: only T. solium members,  >= 2 copies
       Class (iii): present in >= 1 non-taeniid species AND expanded (module-08 shape, on counts):
         expanded_taeniid: min over the 7 taeniids  > max over ref flatworms AND
                           (mean taeniid + 0.5) / (mean ref + 0.5) >= 2
         expanded_Taenia:  min over the 4 Taenia    > max over ref flatworms AND
                           (mean Taenia + 0.5) / (mean ref + 0.5) >= 2
       ref = H. microstoma, M. corti, S. mansoni, S. mediterranea (M. lignano excluded: redundant annotation).
    counts may be raw or normalised (floats)."""
    lvl = restriction_level({s: counts.get(s, 0) for s in SPECIES})
    out = dict(restriction_level=lvl)
    out["taeniid_restricted_multicopy"] = lvl in ("Tsolium", "Taenia", "Taeniidae") and multicopy(counts, TAENIIDAE)
    out["Taenia_restricted_multicopy"] = lvl in ("Tsolium", "Taenia") and multicopy(counts, TAENIA)
    out["Tsolium_restricted_multicopy"] = lvl == "Tsolium" and counts.get("tsol_wbps", 0) >= 2
    rmax = max(counts.get(s, 0) for s in ref)
    rmean = float(np.mean([counts.get(s, 0) for s in ref]))
    tmean = float(np.mean([counts.get(s, 0) for s in TAENIIDAE]))
    amean = float(np.mean([counts.get(s, 0) for s in TAENIA]))
    fold_t = (tmean + pseudo) / (rmean + pseudo)
    fold_a = (amean + pseudo) / (rmean + pseudo)
    broader = lvl == "broader"
    out["expanded_taeniid"] = broader and min(counts.get(s, 0) for s in TAENIIDAE) > rmax and fold_t >= min_ratio
    out["expanded_Taenia"] = broader and min(counts.get(s, 0) for s in TAENIA) > rmax and fold_a >= min_ratio
    out["fold_taeniid_vs_ref"] = fold_t
    out["fold_Taenia_vs_ref"] = fold_a
    return out


def explain_calls(counts: dict, ref=REF_FLATWORMS, min_ratio=2.0, pseudo=0.5):
    """plain-language reason why a gene set / unit does or does not fall in each class (same rule as
    expansion_calls)"""
    c = {s: counts.get(s, 0) for s in SPECIES}
    lvl = restriction_level(c)
    out = [f"restriction={lvl}"]
    if lvl == "broader":
        outside = [f"{s} {c[s]:g}" for s in NONTAENIID if c[s] > 0]
        out.append("present outside Taeniidae (" + ", ".join(outside) + ") -> not Taeniidae-restricted")
    elif lvl != "absent":
        n2 = sum(1 for s in TAENIIDAE if c[s] >= 2)
        out.append(f"{n2} taeniid species with >= 2 copies (need 2)")
    rmax = max(c[s] for s in ref)
    rarg = [s for s in ref if c[s] == rmax][0]
    rmean = float(np.mean([c[s] for s in ref]))
    for name, clade in (("Taenia", TAENIA), ("taeniid", TAENIIDAE)):
        mn = min(c[s] for s in clade)
        fold = (float(np.mean([c[s] for s in clade])) + pseudo) / (rmean + pseudo)
        ok_min, ok_fold = mn > rmax, fold >= min_ratio
        verdict = "PASS" if (lvl == "broader" and ok_min and ok_fold) else "fail"
        why = []
        if lvl != "broader":
            why.append("not shared outside Taeniidae")
        if not ok_min:
            why.append(f"min {name} {mn:g} <= ref max {rmax:g} ({rarg})")
        if not ok_fold:
            why.append(f"fold {fold:.2f} < {min_ratio:g}")
        out.append(f"expanded_{name}: {verdict}" + (f" ({'; '.join(why)})" if why else f" (min {mn:g} > ref max {rmax:g}, fold {fold:.2f})"))
    return " | ".join(out)


def normalise_counts(counts: dict, factors: dict):
    """divide each species' count by its relative large-family yield (factor 1 = parity); species without a
    factor are left unchanged"""
    return {s: (n / factors[s] if factors.get(s) else n) for s, n in counts.items()}


# ------------------------------------------------------------------ superfamily merge rule (L2)
class UnionFind:
    def __init__(self):
        self.p = {}

    def find(self, x):
        p = self.p
        p.setdefault(x, x)
        root = x
        while p[root] != root:
            root = p[root]
        while p[x] != root:
            p[x], x = root, p[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if rb < ra:
                ra, rb = rb, ra
            self.p[rb] = ra


def og_pair_support(links: pd.DataFrame, og_of: dict, n_members: dict):
    """links: gene pairs (gene_a, gene_b) that passed the gene-level filter (different root OGs).
    Returns per OG pair: n_gene_pairs, linked members on each side, fractions of each side's members
    linked, smaller/larger-side fractions."""
    rec = defaultdict(lambda: [0, set(), set()])
    for a, b in zip(links.gene_a.values, links.gene_b.values):
        oa, ob = og_of[a], og_of[b]
        if oa == ob:
            continue
        if ob < oa:
            oa, ob, a, b = ob, oa, b, a
        r = rec[(oa, ob)]
        r[0] += 1
        r[1].add(a)
        r[2].add(b)
    rows = []
    for (oa, ob), (npairs, sa, sb) in rec.items():
        na, nb = n_members[oa], n_members[ob]
        fa, fb = len(sa) / na, len(sb) / nb
        if na <= nb:
            fs, fl, ns = fa, fb, na
        else:
            fs, fl, ns = fb, fa, nb
        rows.append((oa, ob, npairs, len(sa), len(sb), na, nb, fs, fl, ns))
    return pd.DataFrame(rows, columns=["og_a", "og_b", "n_gene_pairs", "n_linked_a", "n_linked_b",
                                       "n_members_a", "n_members_b", "frac_linked_smaller", "frac_linked_larger",
                                       "n_members_smaller"])


def og_pair_passes(r, min_frac_smaller=0.5, min_frac_larger=0.0, min_pairs=2):
    """OG pair is merged if >= min_frac_smaller of the smaller OG's (cestode) members have a qualifying link
    to the other OG, >= min_frac_larger of the larger OG's members do, and there are >= 2 linked gene pairs
    (1 suffices when the smaller OG has a single cestode member)."""
    need_pairs = 1 if r["n_members_smaller"] == 1 else min_pairs
    return (r["frac_linked_smaller"] >= min_frac_smaller and r["frac_linked_larger"] >= min_frac_larger
            and r["n_gene_pairs"] >= need_pairs)


def superfamily_components(all_ogs, pair_table: pd.DataFrame, **rule):
    """connected components of OGs linked by pairs passing og_pair_passes(**rule); component id = 'SF:' +
    smallest OG id in the component (deterministic). Returns dict og -> component id."""
    uf = UnionFind()
    for og in all_ogs:
        uf.find(og)
    if len(pair_table):
        ok = pair_table.apply(lambda r: og_pair_passes(r, **rule), axis=1)
        for a, b in zip(pair_table.og_a[ok], pair_table.og_b[ok]):
            uf.union(a, b)
    return {og: "SF:" + uf.find(og) for og in all_ogs}


# ------------------------------------------------------------------ tandem arrangement
def tandem_clusters(genes: pd.DataFrame, max_gap=20000):
    """genes: gene_id, contig, start, end, rank (order index on the contig, all genes of the assembly).
    Two members are tandem if on the same contig and either adjacent in gene order (rank difference 1) or
    separated by <= 20 kb (gap between the two gene spans). Returns (n members in a tandem pair,
    n clusters (connected components of size >= 2), size of the largest cluster)."""
    g = genes.dropna(subset=["contig"]).sort_values(["contig", "start"])
    uf = UnionFind()
    ids = list(g.gene_id)
    for gid in ids:
        uf.find(gid)
    for _, sub in g.groupby("contig"):
        rows = list(sub.itertuples(index=False))
        for i in range(len(rows)):
            for j in range(i + 1, len(rows)):
                a, b = rows[i], rows[j]
                gap = b.start - a.end
                if abs(b.rank - a.rank) == 1 or gap <= max_gap:
                    uf.union(a.gene_id, b.gene_id)
                elif gap > max_gap:
                    break
    comp = defaultdict(list)
    for gid in ids:
        comp[uf.find(gid)].append(gid)
    big = [c for c in comp.values() if len(c) >= 2]
    return sum(len(c) for c in big), len(big), max([len(c) for c in big], default=0)


# ------------------------------------------------------------------ membership inputs
def load_membership(version, group, tags=None):
    """set of (tag, gene_id) of one membership group from the frozen-membership loader.
    version: "current" (the freeze) or "round0" (named baseline); group: "OAF" (OAF_only + OAF_oncA_mixed) or
    "oncA_like" (oncA_like_only + OAF_oncA_mixed). The mixed genes are in both groups (multi-label), as before."""
    if group not in ("OAF", "oncA_like"):
        raise ValueError(f"membership group {group!r}")
    return fm.pairs(group, tags, version)


def load_panel(path=DEFAULT_PANEL):
    """agent A's host-interface panel membership (any species). Flexible column detection: species column
    in (species_tag, tag, species), gene column in (gene_id, gene), family column in (panel_family,
    family_id, family, panel). Returns DataFrame tag, gene_id, panel_family, or None if absent."""
    p = Path(path)
    if not p.exists():
        return None
    d = pd.read_csv(p, sep="\t", dtype=str).fillna("")
    sc = next((c for c in ("species_tag", "tag", "species") if c in d.columns), None)
    gc = next((c for c in ("gene_id", "gene") if c in d.columns), None)
    fc = next((c for c in ("panel_family", "family_id", "family", "panel") if c in d.columns), None)
    if not (sc and gc and fc):
        raise ValueError(f"panel table {p} lacks species/gene/family columns: {list(d.columns)}")
    d = d.rename(columns={sc: "tag", gc: "gene_id", fc: "panel_family"})
    d = d[d.panel_family != ""]
    return d[["tag", "gene_id", "panel_family"]].drop_duplicates()


def membership_class(version):
    """(tag, gene_id) -> family_class of the OAF / oncA-like members (round-1 schema); {} for the round-0 baseline
    (no family_class there, as before)"""
    if version == "round0":
        return {}
    d = fm.load(version=version)
    d = d[d.in_union]
    return dict(zip(zip(d.tag, d.gene_id), d.family_class.fillna("")))


def membership_inputs_record(membership=None, **paths):
    """provenance of the inputs; membership = version name -> freeze id + sha256 of the frozen table"""
    rec = {k: {"path": str(Path(v).resolve().relative_to(REPO)) if str(Path(v).resolve()).startswith(str(REPO))
               else str(v), "md5": md5(v), "exists": Path(v).exists()} for k, v in paths.items()}
    if membership is not None:
        rec["family_membership"] = fm.provenance(membership)
    return rec


# ------------------------------------------------------------------ GFF
def wbps_gene_models(gff=WBPS_GFF):
    """gene -> dict(contig, start, end, strand, exons=[(s,e)...] union over transcripts, biotype)"""
    genes, tx2gene, exons = {}, {}, defaultdict(set)
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[1] != "WormBase_imported":
                continue
            if f[2] == "gene":
                gid = re.search(r"ID=gene:([^;]+)", f[8]).group(1)
                bt = re.search(r"biotype=([^;]+)", f[8])
                genes[gid] = dict(contig=f[0], start=int(f[3]), end=int(f[4]), strand=f[6],
                                  biotype=bt.group(1) if bt else "")
            elif f[2] in ("mRNA", "transcript", "nontranslating_transcript"):
                tid = re.search(r"ID=transcript:([^;]+)", f[8]).group(1)
                tx2gene[tid] = re.search(r"Parent=gene:([^;]+)", f[8]).group(1)
            elif f[2] == "exon":
                tid = re.search(r"Parent=transcript:([^;,]+)", f[8]).group(1)
                exons[tid].add((int(f[3]), int(f[4])))
    for tid, ex in exons.items():
        g = tx2gene.get(tid)
        if g in genes:
            genes[g].setdefault("exons_tx", {})[tid] = sorted(ex)
    for g, d in genes.items():
        tx = d.get("exons_tx", {})
        d["exons"] = sorted({e for v in tx.values() for e in v})
        intr = set()
        for v in tx.values():
            for (a, b), (c, _) in zip(v[:-1], v[1:]):
                intr.add((b + 1, c - 1))
        d["introns"] = sorted(intr)
    return genes


def merge_intervals(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(x) for x in out]
