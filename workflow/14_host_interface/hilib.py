"""Shared definitions for the host-interface comparator panel (workflow/14_host_interface) and the Pfam-only
outgroup counts (workflow/08_adhesome/outgroups/20_pfam_only_counts.py).

Contents
  * gene-set registry: 15 core sets (data/proteomes, full Pfam-A tables) + 5 outgroups (data/outgroups,
    clan-complete Pfam subset tables); group / clade labels;
  * the membership rule: a gene is a member of a Pfam-defined family when its one-protein-per-gene protein
    carries clan-resolved Pfam-A 39.0 GA domains satisfying the family's membership_expression
    (CNF over Pfam accessions: 'A', 'A OR B', 'A AND (B OR C) AND D'); evidence 'pfam_ga';
  * the uniform cross-species topology (module 08 'uniform' variant: DeepSig SP + Kyte-Doolittle TM scan +
    PredGPI GPI with SP). The functions KD/kd_segments/topo/gff_feats are taken from
    workflow/08_adhesome/40_topology_classify.py by extracting their source with `ast` and executing ONLY those
    definitions (importing that script would run the whole module-08 classification and rewrite its outputs).
    The few lines that combine them (the per-gene 'uniform' block inside that script's main loop) are
    re-stated in uniform_topology() below, line for line.
No network, no heavy compute; pure Python + the repository's tables.
"""
from __future__ import annotations

import ast
import csv
import gzip
import hashlib
import re
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

CORE15 = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
OUTGROUPS = ["gsal", "fhep", "mgig", "lgig", "ctel"]
ALL20 = CORE15 + OUTGROUPS
TAENIA = ["tsol_wbps", "tsag", "tasi", "tmul"]
TAEN = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra"]          # module-08 'Taeniidae' (n = 7)
OTHERFLAT = ["hmic", "mcor", "sman", "smed", "mlig"]                          # module-08 'other flatworms' (n = 5)
OTHERFLAT_EXT = OTHERFLAT + ["gsal", "fhep"]                                  # + the two new neodermatans
HOSTS = ["hsap", "sscr"]
LOPHO = ["mgig", "lgig", "ctel"]
GROUP = {**{t: "Taeniidae" for t in TAEN}, "tsol_gb": "Taeniidae (GenBank annot.)", "hmic": "other cestode",
         "mcor": "other cestode", "sman": "trematode", "fhep": "trematode", "gsal": "monogenean",
         "smed": "free-living", "mlig": "free-living", "hsap": "host", "sscr": "host",
         "mgig": "lophotrochozoan outgroup", "lgig": "lophotrochozoan outgroup", "ctel": "lophotrochozoan outgroup"}
# clades of the lineage summary (tsol_gb excluded: second annotation of the T. solium genome)
CLADES = [("Taenia", TAENIA), ("Taeniidae", TAEN), ("other_cestodes", ["hmic", "mcor"]),
          ("trematodes", ["sman", "fhep"]), ("monogenean", ["gsal"]), ("free_living_flatworms", ["smed", "mlig"]),
          ("lophotrochozoan_outgroups", LOPHO), ("hosts", HOSTS)]
SPECIES_NAME = {"tsol_wbps": "T. solium", "tsag": "T. saginata", "tasi": "T. asiatica", "tmul": "T. multiceps",
                "htae": "H. taeniaeformis", "emul": "E. multilocularis", "egra": "E. granulosus",
                "hmic": "H. microstoma", "mcor": "M. corti", "sman": "S. mansoni", "fhep": "F. hepatica",
                "gsal": "G. salaris", "smed": "S. mediterranea", "mlig": "M. lignano", "hsap": "H. sapiens",
                "sscr": "S. scrofa", "mgig": "M. gigas", "lgig": "L. gigantea", "ctel": "C. teleta",
                "tsol_gb": "T. solium (GenBank annotation)"}
PSEUDO = 0.5   # per-10k pseudo-count of module 08 (50_comparative.py)


# ----------------------------------------------------------------------------- files
def proteome_path(tag: str) -> Path:
    return (REPO / "data/outgroups" if tag in OUTGROUPS else REPO / "data/proteomes") / f"{tag}.longest_isoform.faa"


def domain_table_path(tag: str) -> Path:
    """Clan-resolved Pfam-A 39.0 GA table: full scan (core sets) or clan-complete subset (outgroups)."""
    return REPO / "results/domains" / (f"{tag}.pfam.clansubset.tsv" if tag in OUTGROUPS else f"{tag}.pfam.tsv")


def rel(p) -> str:
    """Repository-relative path string (absolute if outside the repository)."""
    p = Path(p).resolve()
    return str(p.relative_to(REPO)) if REPO in p.parents else str(p)


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict]:
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: fmt(r.get(c, "")) for c in cols})
    tmp.replace(path)


def fmt(v):
    if isinstance(v, float):
        if v != v:
            return "NA"
        return f"{v:.4g}" if abs(v) < 1e-3 and v != 0 else (f"{v:.3f}".rstrip("0").rstrip(".") if v != int(v) else str(int(v)))
    return v


def read_fasta(path: Path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def proteome(tag: str) -> dict:
    """gene_id -> (seq_id, sequence)."""
    return {n.split("|")[1]: (n, s) for n, s in read_fasta(proteome_path(tag))}


def n_genes(tag: str) -> int:
    with open(proteome_path(tag)) as fh:
        return sum(1 for l in fh if l.startswith(">"))


def load_domains(tag: str) -> dict:
    """gene_id -> list of domain dicts (pfam_acc, pfam_name, env_from, env_to, domain_score), env order."""
    d = defaultdict(list)
    with open(domain_table_path(tag)) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d[r["gene_id"]].append(dict(pfam_acc=r["pfam_acc"], pfam_name=r["pfam_name"],
                                        env_from=int(r["env_from"]), env_to=int(r["env_to"]),
                                        domain_score=float(r["domain_score"])))
    for g in d:
        d[g].sort(key=lambda x: (x["env_from"], x["pfam_acc"]))
    return d


# ----------------------------------------------------------------------------- membership rule
def parse_expression(expr: str) -> list[set]:
    """CNF: 'PF1 AND (PF2 OR PF3) AND PF4' -> [{PF1}, {PF2, PF3}, {PF4}]; 'PF1 OR PF2' -> [{PF1, PF2}]."""
    expr = expr.strip()
    if not expr:
        raise ValueError("empty membership expression")
    clauses = []
    for term in re.split(r"\s+AND\s+", expr):
        term = term.strip().strip("()").strip()
        accs = {a.strip() for a in re.split(r"\s+OR\s+", term)}
        if not all(re.fullmatch(r"PF\d{5}", a) for a in accs):
            raise ValueError(f"bad term in membership expression: {term!r}")
        clauses.append(accs)
    return clauses


def expression_accessions(clauses: list[set]) -> set:
    return set().union(*clauses)


def is_member(gene_accs: set, clauses: list[set]) -> bool:
    """True iff the protein has >= 1 clan-resolved GA domain from every clause."""
    return all(gene_accs & c for c in clauses)


def members(domains_by_gene: dict, clauses: list[set]) -> list[str]:
    """Sorted gene ids satisfying the expression (multi-label: a gene may be returned for several families)."""
    return sorted(g for g, ds in domains_by_gene.items() if is_member({x["pfam_acc"] for x in ds}, clauses))


def per_10k(n: int, n_genes_total: int) -> float:
    return 1e4 * n / n_genes_total


def ceiling_margin(ga: float, noncestode_best: float | None) -> dict:
    """Outgroup calibration of a taeniid-seeded Pfam family: margin = GA - best non-cestode bit score.
    status: 'no_noncestode_hit' (nothing reported at E <= 10), 'ga_above_ceiling' (margin > 0) or
    'noncestode_reaches_GA' (margin <= 0: the GA threshold would admit non-cestode proteins)."""
    if noncestode_best is None:
        return dict(margin="NA", status="no_noncestode_hit")
    m = round(ga - noncestode_best, 1)
    return dict(margin=m, status="ga_above_ceiling" if m > 0 else "noncestode_reaches_GA")


def member_evidence(domains: list[dict], clauses: list[set]):
    """(score, n_domains) of the defining domains: best bit score and number of domains from the expression."""
    accs = expression_accessions(clauses)
    ds = [x for x in domains if x["pfam_acc"] in accs]
    return (max(x["domain_score"] for x in ds) if ds else float("nan")), len(ds)


def load_panel(path: Path | None = None) -> list[dict]:
    rows = read_tsv(path or REPO / "config/host_interface_families.tsv")
    for r in rows:
        r["clauses"] = parse_expression(r["membership_expression"])
        listed = {a for a in r["pfam_accessions"].split(";") if a}
        if expression_accessions(r["clauses"]) != listed:
            raise ValueError(f"{r['family_id']}: membership_expression and pfam_accessions disagree")
    return rows


def architecture_string(domains: list[dict]) -> str:
    """Pfam names in N->C envelope order, consecutive repeats collapsed as NAMExN."""
    out = []
    for x in domains:
        if out and out[-1][0] == x["pfam_name"]:
            out[-1][1] += 1
        else:
            out.append([x["pfam_name"], 1])
    return "-".join(n if k == 1 else f"{n}x{k}" for n, k in out) or "none"


# ----------------------------------------------------------------------------- uniform topology
_TOPO_NAMES = ("KD", "kd_segments", "topo", "gff_feats")


def _load_topology_functions() -> dict:
    src_path = REPO / "workflow/08_adhesome/40_topology_classify.py"
    tree = ast.parse(src_path.read_text())
    keep = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in _TOPO_NAMES:
            keep.append(node)
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in _TOPO_NAMES for t in node.targets):
            keep.append(node)
    found = {getattr(n, "name", None) or n.targets[0].id for n in keep}
    if found != set(_TOPO_NAMES):
        raise ImportError(f"could not find {set(_TOPO_NAMES) - found} in {src_path}")
    ns: dict = {"re": re}
    exec(compile(ast.Module(body=keep, type_ignores=[]), str(src_path), "exec"), ns)
    return ns


_T = _load_topology_functions()
kd_segments, topo, gff_feats = _T["kd_segments"], _T["topo"], _T["gff_feats"]
TOPOLOGY_SOURCE_MD5 = md5(REPO / "workflow/08_adhesome/40_topology_classify.py")


def topology_inputs(tag: str):
    """(DeepSig SP dict, PredGPI dict) for one core gene set; None for sets without whole-proteome predictions."""
    ds = REPO / f"data/topology/deepsig/{tag}.deepsig.gff3"
    gp = REPO / f"data/topology/predgpi_out/{tag}.predgpi.gff3"
    if not ds.exists() or not gp.exists():
        return None
    return gff_feats(ds, "Signal peptide"), gff_feats(gp, "GPI-anchor")


def uniform_topology(seq_id: str, seq: str, ds: dict, gpi: dict) -> dict:
    """Module-08 'uniform' comparative topology (40_topology_classify.py, block '# uniform comparative variant'):
    sp = DeepSig SP ('unknown' if no SP and no initiator Met); TM = Kyte-Doolittle segments after the SP;
    GPI = PredGPI score >= 0.70 AND sp == yes (a C-terminal segment within 40 aa of the end is the GPI signal)."""
    L = len(seq)
    met = seq[:1] == "M"
    sp_ds = seq_id in ds
    sp_u = "yes" if sp_ds else ("unknown" if not met else "no")
    sp_end_u = ds[seq_id][1] if sp_ds else 0
    segs_u = kd_segments(seq, sp_end_u)
    gp = gpi.get(seq_id)
    gpi_u = bool(gp and gp[2] >= 0.70 and sp_u == "yes")
    if gpi_u and segs_u and segs_u[-1][0] >= L - 40:
        segs_u = segs_u[:-1]
    tclass_u, _ = topo(sp_u, gpi_u, segs_u, L)
    return dict(sp_deepsig="yes" if sp_ds else "no", sp_deepsig_end=sp_end_u if sp_ds else "",
                sp_call_uniform=sp_u, predgpi_score=(gp[2] if gp else ""), gpi_call_uniform="yes" if gpi_u else "no",
                n_tm_kd=len(segs_u), tm_segments_kd=";".join(f"{a}-{b}" for a, b, _ in segs_u),
                topology_class_uniform=tclass_u,
                secreted_or_membrane="yes" if (sp_u == "yes" or gpi_u or len(segs_u) >= 1) else "no")


# ----------------------------------------------------------------------------- lineage statistics
def log2_ratio(a: list[float], b: list[float]) -> float:
    import math
    return math.log2((sum(a) / len(a) + PSEUDO) / (sum(b) / len(b) + PSEUDO))


def membership_inputs(version: str = "current") -> dict:
    """OAF / oncA-like membership from the frozen-membership loader (workflow/lib/family_membership.py; version
    "current" = config/frozen, "round0" = named baseline) -> {name: {tag: set(gene_id)}}; mixed genes in both."""
    import sys
    sys.path.insert(0, str(REPO / "workflow" / "lib"))
    import family_membership as fm
    out = {}
    for name in ("OAF", "oncA_like"):
        d = defaultdict(set)
        for t, g in fm.pairs(name, None, version):
            d[t].add(g)
        out[name] = d
    return out


def membership_provenance(version: str = "current") -> dict:
    """freeze id + sha256 of the frozen membership table (for run.json records)"""
    import sys
    sys.path.insert(0, str(REPO / "workflow" / "lib"))
    import family_membership as fm
    return fm.provenance(version)
