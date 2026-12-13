#!/usr/bin/env python3
"""Shared helpers of WP-E (gene models and per-member description), workflow/11_integration/gene_models.

No absolute paths: the repository root is derived from this file; external tools come from the active
conda environment's PATH (env names from config/paths.yml via workflow/lib/adhesome_paths.py).
All tables are written with write_tsv(): fixed column order, deterministic row order, NA for missing values.
"""
from __future__ import annotations

import gzip
import hashlib
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
OUT = Path(os.environ.get("WPE_OUT", ROOT / "results/integrated/gene_models"))
WORK = Path(os.environ.get("WPE_WORK", OUT / "work"))      # cache of external-tool results (kept between runs)
SNAP = HERE / "inputs_round0"                                # frozen round-0 integration tables (e00)

AF = ROOT / "results/antigen_family"
SE = ROOT / "results/expression/splice_evidence"
EXPR = ROOT / "results/expression"
XS = ROOT / "results/xspecies_expression"
RB = ROOT / "results/read_based"
ORTH = ROOT / "results/orthology"
ADH = ROOT / "results/adhesome"
GENOME = ROOT / "data/antigen_family/genomes_tsol/tsol_wbps.fa"
PROTEOME = ROOT / "data/proteomes/tsol_wbps.longest_isoform.faa"
GENE_MAP = ROOT / "data/proteomes/tsol_wbps.gene_map.tsv"
MOD10 = ROOT / "workflow/10_antigen_family"
MOD08 = ROOT / "workflow/08_adhesome"
EST_RECORDS = ROOT / "manifests/rnaseq_est_records.tsv"
PUB_SEQS = ROOT / "manifests/antigen_published_sequences.tsv"
UNIPROT_SEEDS = ROOT / "manifests/antigen_uniprot_seed_set.tsv"

sys.path.insert(0, str(ROOT / "workflow" / "lib"))
try:
    import adhesome_paths as _ap  # noqa: E402
except Exception:  # pragma: no cover
    _ap = None


def cfg(key, default=None):
    if _ap is None:
        return default
    try:
        v = _ap.get(key)
        return v if v is not None else default
    except Exception:
        return default


def gff_tsol_wbps():
    v = cfg("gff_tsol_wbps")
    p = Path(v) if v else ROOT / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
    return p if p.is_absolute() else ROOT / p


# ----------------------------------------------------------------------------------------------- tables
def rel(p) -> str:
    try:
        return str(Path(p).resolve().relative_to(ROOT))
    except ValueError:
        return str(p)


def read_tsv(p, **kw):
    return pd.read_csv(p, sep="\t", low_memory=False, **kw)


# Module-11 plug-in tables (intlib.load_model_overrides reads them). e03 / e04 / e05 / e02 write their ROUND-1 version;
# e17_r2_plugin_tables.py (last step of run_all.sh) keeps a byte copy of that version as intermediate/round1__<name>
# and rewrites the table with the round-2 selection (column PLUGIN_COL marks the rewritten table). Every script of this
# directory that needs the round-1 selection / features reads them through read_round1(), so a single script re-run
# after a full run still sees the round-1 version.
PLUGIN_TABLES = ("model_selection.tsv", "model_integrity.tsv", "model_features_all.tsv", "intermediate/models_all.tsv")
PLUGIN_COL = "plugin_round"


def round1_copy(name) -> Path:
    return OUT / "intermediate" / ("round1__" + str(name).replace("/", "__"))


def read_round1(name, **kw):
    """round-1 version of a plug-in table (see PLUGIN_TABLES): the table itself unless e17 has rewritten it (column
    PLUGIN_COL present), then the byte copy e17 kept in intermediate/round1__<name>"""
    if name not in PLUGIN_TABLES:
        raise ValueError(f"read_round1: {name} is not a plug-in table {PLUGIN_TABLES}")
    p = OUT / name
    with open(p) as fh:
        head = fh.readline().rstrip("\n").split("\t")
    if PLUGIN_COL in head:
        c = round1_copy(name)
        if not c.exists():
            raise FileNotFoundError(f"{p} is the round-2 plug-in version but its round-1 copy {c} is missing: "
                                    f"re-run bash workflow/11_integration/gene_models/run_all.sh")
        p = c
    return read_tsv(p, **kw)


def family_union(**kw):
    """frozen family membership (S3-04): config/frozen/family_membership.tsv = module-10 family_union_genes.tsv (all
    classes, same columns) + count_class / in_OAF / in_oncA_like / in_union / freeze_id; SHA256SUMS verified first"""
    import sys
    sys.path.insert(0, str(ROOT / "workflow" / "lib"))
    import family_membership as fm
    fm.freeze_id()
    return read_tsv(ROOT / "config" / "frozen" / "family_membership.tsv", **kw)


def _fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, (bool, np.bool_)):
        return "True" if v else "False"
    if isinstance(v, (float, np.floating)):
        if np.isnan(v):
            return "NA"
        if float(v).is_integer() and abs(v) < 1e15:
            return str(int(v))
        return f"{v:.4g}" if abs(v) < 1e-3 else f"{round(float(v), 4)}"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    s = str(v)
    if s in ("", "nan", "None", "<NA>"):
        return "NA"
    return s.replace("\t", " ").replace("\n", " ")


def write_tsv(df: pd.DataFrame, name, sort=None):
    p = OUT / name if not str(name).startswith("/") else Path(name)
    p.parent.mkdir(parents=True, exist_ok=True)
    d = df.copy()
    if sort:
        d = d.sort_values(sort, kind="mergesort").reset_index(drop=True)
    with open(p, "w") as fh:
        fh.write("\t".join(map(str, d.columns)) + "\n")
        for row in d.itertuples(index=False):
            fh.write("\t".join(_fmt(v) for v in row) + "\n")
    return p


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


# ----------------------------------------------------------------------------------------------- sequences
def read_fasta(p, key=lambda h: h.split()[0]):
    d, name, seq = {}, None, []
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    d[name] = "".join(seq)
                name, seq = key(line[1:]), []
            else:
                seq.append(line.strip())
    if name is not None:
        d[name] = "".join(seq)
    return d


def write_fasta(d, p, width=60):
    with open(p, "w") as fh:
        for k, s in d.items():
            fh.write(f">{k}\n")
            for i in range(0, len(s), width):
                fh.write(s[i:i + width] + "\n")


class Genome:
    """Random access to an indexed (samtools .fai) FASTA without external dependencies."""

    def __init__(self, fa=GENOME):
        self.fa = Path(fa)
        self.idx = {}
        for line in open(str(self.fa) + ".fai"):
            n, L, off, lb, lw = line.split("\t")[:5]
            self.idx[n] = (int(L), int(off), int(lb), int(lw))
        self.fh = open(self.fa, "rb")

    def length(self, contig):
        return self.idx[contig][0]

    def fetch(self, contig, start, end):
        """1-based inclusive coordinates; clipped to the contig."""
        L, off, lb, lw = self.idx[contig]
        start, end = max(1, start), min(L, end)
        if end < start:
            return ""
        s0, e0 = start - 1, end
        b0 = off + (s0 // lb) * lw + s0 % lb
        b1 = off + (e0 // lb) * lw + e0 % lb
        self.fh.seek(b0)
        return self.fh.read(b1 - b0).decode().replace("\n", "").replace("\r", "").upper()


_COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def revcomp(s):
    return s.translate(_COMP)[::-1]


_BASES = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[16 * i + 4 * j + k] for i, a in enumerate(_BASES) for j, b in enumerate(_BASES)
         for k, c in enumerate(_BASES)}
STOPS = {"TAA", "TAG", "TGA"}


def translate(nt, keep_partial=False):
    nt = nt.upper()
    aa = [CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3)]
    return "".join(aa)


# ----------------------------------------------------------------------------------------------- models
def exons_from_str(s):
    """'a-b,c-d' -> [(a,b),(c,d)] sorted by start."""
    out = []
    for x in str(s).split(","):
        x = x.strip()
        if not x:
            continue
        a, b = x.split("-")
        out.append((int(a), int(b)))
    return sorted(out)


def exons_to_str(ex):
    return ",".join(f"{a}-{b}" for a, b in sorted(ex))


def introns_of(ex):
    ex = sorted(ex)
    return [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]


def spliced_seq(genome, contig, strand, ex):
    s = "".join(genome.fetch(contig, a, b) for a, b in sorted(ex))
    return revcomp(s) if strand == "-" else s


def intron_dinuc(genome, contig, strand, s, e):
    """splice dinucleotides on the model strand (donor-acceptor), e.g. GT-AG."""
    seq = genome.fetch(contig, s, e)
    if strand == "-":
        seq = revcomp(seq)
    return f"{seq[:2]}-{seq[-2:]}" if len(seq) >= 4 else "NA"


def orf_check(genome, contig, strand, cds_exons):
    """Translation and ORF integrity of a CDS model (exons = CDS segments incl. or excl. the stop codon).

    Returns dict: cds_len, frame_ok (len % 3 == 0 after removing a terminal stop), start_codon, has_start_met,
    stop_in_cds, stop_after_cds (the codon immediately 3' of the CDS is a stop), has_stop, internal_stops,
    protein (without terminal '*').
    """
    nt = spliced_seq(genome, contig, strand, cds_exons)
    aa = translate(nt)
    stop_in_cds = len(nt) % 3 == 0 and nt[-3:] in STOPS
    core = nt[:-3] if stop_in_cds else nt
    prot = translate(core)
    lo, hi = min(a for a, _ in cds_exons), max(b for _, b in cds_exons)
    if strand == "+":
        nxt = genome.fetch(contig, hi + 1, hi + 3)
    else:
        nxt = revcomp(genome.fetch(contig, lo - 3, lo - 1))
    stop_after = (not stop_in_cds) and len(core) % 3 == 0 and nxt in STOPS
    return dict(cds_len=len(nt), frame_ok=(len(core) % 3 == 0), start_codon=nt[:3],
                has_start_met=nt[:3] == "ATG", stop_in_cds=bool(stop_in_cds), stop_after_cds=bool(stop_after),
                has_stop=bool(stop_in_cds or stop_after), internal_stops=prot.count("*"),
                protein=prot)


def cds_to_genomic(strand, cds_exons, cds_pos):
    """1-based position in the spliced CDS -> genomic coordinate."""
    ex = sorted(cds_exons, reverse=(strand == "-"))
    k = cds_pos
    for a, b in ex:
        n = b - a + 1
        if k <= n:
            return a + k - 1 if strand == "+" else b - k + 1
        k -= n
    return None


def orf_in_transcript(genome, contig, strand, tx_exons, start_genomic):
    """Follow the reading frame from a genomic start codon through the exons of a transcript model to the
    first in-frame stop. Returns (protein, stop_genomic_first_base, cds_exons) or (protein, None, ...) if the
    transcript ends before a stop (open)."""
    ex = sorted(tx_exons, reverse=(strand == "-"))
    # transcript positions
    tx = []
    for a, b in ex:
        rng = range(a, b + 1) if strand == "+" else range(b, a - 1, -1)
        tx.extend(rng)
    if start_genomic not in tx:
        return None, None, None
    i0 = tx.index(start_genomic)
    seq = spliced_seq(genome, contig, strand, tx_exons)
    prot = []
    j = i0
    while j + 3 <= len(seq):
        cod = seq[j:j + 3]
        aa = CODON.get(cod, "X")
        if aa == "*":
            pos = tx[j:j + 3]
            cds_pos = tx[i0:j + 3]
            return "".join(prot), (pos[0], pos[-1]), _blocks(cds_pos)
        prot.append(aa)
        j += 3
    return "".join(prot), None, _blocks(tx[i0:])


def _blocks(positions):
    if not positions:
        return []
    ps = sorted(positions)
    out, a, prev = [], ps[0], ps[0]
    for p in ps[1:]:
        if p != prev + 1:
            out.append((a, prev)); a = p
        prev = p
    out.append((a, prev))
    return out


# ----------------------------------------------------------------------------------------------- GFF
def parse_gff_attrs(s):
    d = {}
    for kv in s.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def wbps_cds_models(gene_ids):
    """CDS segments of the selected (longest-isoform) transcript of each WBPS gene from the WBPS19 GFF3."""
    gm = read_tsv(GENE_MAP, dtype=str)
    gm = gm[gm.selected == "1"].set_index("gene_id").transcript_id.to_dict()
    want_tx = {gm.get(g, g): g for g in gene_ids}
    cds, mrna = {}, {}
    with gzip.open(gff_tsol_wbps(), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("CDS", "mRNA"):
                continue
            at = parse_gff_attrs(f[8])
            if f[2] == "mRNA":
                tid = at.get("ID", "").replace("transcript:", "")
                if tid in want_tx:
                    mrna[tid] = (f[0], f[6])
            else:
                tid = at.get("Parent", "").replace("transcript:", "")
                if tid in want_tx:
                    cds.setdefault(tid, []).append((int(f[3]), int(f[4])))
    out = {}
    for tid, g in want_tx.items():
        if tid in cds:
            c, s = mrna[tid]
            out[g] = dict(transcript_id=tid, contig=c, strand=s, cds=sorted(cds[tid]))
    return out


def curated_models(tag="tsol_wbps"):
    out = {}
    for line in open(AF / "tsol_curated.gff3"):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("gene", "CDS"):
            continue
        at = parse_gff_attrs(f[8])
        if f[2] == "gene":
            gid = at["ID"]
            if not gid.startswith(tag + "_"):
                continue
            loc = gid.replace(tag + "_", tag + ":")
            out[loc] = dict(contig=f[0], strand=f[6], cds=[], gene_attrs=at)
        else:
            par = at["Parent"].rsplit(".t", 1)[0].replace(tag + "_", tag + ":")
            if par in out:
                out[par]["cds"].append((int(f[3]), int(f[4])))
    for v in out.values():
        v["cds"] = sorted(v["cds"])
    return out


# ----------------------------------------------------------------------------------------------- junctions
LIB_TABLE = SE / "libraries.tsv"


def libraries():
    L = read_tsv(LIB_TABLE)
    L = L[L.status == "ok"].copy()
    full_runs = set(L[L.depth == "full_depth_existing_bam"].run)
    L["is_full_egg"] = L.depth == "full_depth_existing_bam"
    L["is_10M_egg_subset"] = (L.depth == "first_10M_pairs") & L.run.isin(full_runs)
    L["in_pool"] = ~L.is_10M_egg_subset
    L["group"] = np.where(L.is_full_egg, L.stage_group + "_fulldepth", L.stage_group)
    return L


def load_junctions(contigs):
    cols = ["library", "contig", "intron_start", "intron_end", "strand", "xs_plus", "xs_minus", "dinuc_fwd",
            "fragments", "fragments_unique"]
    cache = WORK / "junctions_subset.tsv.gz"
    want = sorted(set(contigs))
    key = md5(SE / "junctions_genomewide.tsv.gz") + "|" + hashlib.md5(",".join(want).encode()).hexdigest()
    keyf = WORK / "junctions_subset.key"
    if cache.exists() and keyf.exists() and keyf.read_text().strip() == key:
        return pd.read_csv(cache, sep="\t")
    parts = []
    for ch in pd.read_csv(SE / "junctions_genomewide.tsv.gz", sep="\t", usecols=cols, chunksize=500000):
        parts.append(ch[ch.contig.isin(want)])
    J = pd.concat(parts).sort_values(["contig", "intron_start", "intron_end", "library"]).reset_index(drop=True)
    WORK.mkdir(parents=True, exist_ok=True)
    J.to_csv(cache, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    keyf.write_text(key + "\n")
    return J


class JunctionEvidence:
    """Spliced-read and EST evidence for any intron (contig, start, end; first/last intronic base, 1-based),
    computed from the expression team's genome-wide pass-1 junction table and EST junctions, with their rules:
      support (RNA-seq): >= 2 unique (NH:i:1) fragments in >= 1 library (35 BAMs: 33 x 10 M pairs + 2 full-depth egg);
      pool: all libraries except the 10 M egg BAMs (subsets of the full-depth egg BAMs);
      contradicted: a junction sharing the start or the end has >= max(2, 10 x own) pooled unique fragments
      (workflow/06_expression/28_locus_evidence.py, lines 127-149).
    """

    def __init__(self, contigs):
        self.L = libraries()
        J = load_junctions(contigs)
        self.J = J
        lib = self.L.set_index("library")
        J = J[J.library.isin(lib.index)].copy()
        J["in_pool"] = J.library.map(lib.in_pool)
        J["group"] = J.library.map(lib.group)
        self.per_lib = {(c, s, e): g for (c, s, e), g in J.groupby(["contig", "intron_start", "intron_end"])}
        P = J[J.in_pool].groupby(["contig", "intron_start", "intron_end"]).agg(
            pooled_unique=("fragments_unique", "sum"), pooled_all=("fragments", "sum"),
            xs_plus=("xs_plus", "sum"), xs_minus=("xs_minus", "sum")).reset_index()
        self.pool = {(r.contig, r.intron_start, r.intron_end): r for r in P.itertuples()}
        self.by_s, self.by_e = {}, {}
        for r in P.itertuples():
            self.by_s.setdefault((r.contig, r.intron_start), []).append((int(r.pooled_unique), r.intron_start, r.intron_end))
            self.by_e.setdefault((r.contig, r.intron_end), []).append((int(r.pooled_unique), r.intron_start, r.intron_end))
        # EST
        EJ = pd.read_csv(SE / "est_junctions.tsv.gz", sep="\t")
        EJ = EJ[EJ.anchor_ok & EJ.contig.isin(set(contigs))].copy()
        ER = read_tsv(EST_RECORDS, dtype=str).set_index("accession")
        EJ["clone_lib"] = EJ.accession.map(ER.clone_lib)
        EJ["caveat"] = EJ.accession.map(ER.est_stage_caveat).fillna("")
        EJ["stage_group_est"] = EJ.accession.map(ER.stage_group_est)
        self.est = {(c, s, e): g for (c, s, e), g in EJ.groupby(["contig", "intron_start", "intron_end"])}
        self.groups = sorted(set(self.L[self.L.in_pool].group))

    def intron(self, contig, s, e):
        k = (contig, s, e)
        g = self.per_lib.get(k)
        lib_u = {} if g is None else dict(zip(g.library, g.fragments_unique))
        full = self.L[self.L.is_full_egg].sort_values("library")
        egg1, egg2 = [int(lib_u.get(x, 0)) for x in full.library]
        units = self.L[self.L.in_pool].library
        nlib_ge2 = int(sum(lib_u.get(x, 0) >= 2 for x in units))
        max_lib = max([lib_u.get(x, 0) for x in self.L.library] + [0])
        p = self.pool.get(k)
        own = int(p.pooled_unique) if p is not None else 0
        own_all = int(p.pooled_all) if p is not None else 0
        cs = [x for x in self.by_s.get((contig, s), []) + self.by_e.get((contig, e), []) if not (x[1] == s and x[2] == e)]
        best = max(cs) if cs else (0, None, None)
        contradicted = bool(best[0] >= max(2, 10 * own))
        # per stage group (egg = full-depth BAMs)
        grp = {}
        if g is not None:
            gg = g[g.library.isin(set(units))]
            grp = gg.assign(group=gg.library.map(self.L.set_index("library").group)).groupby("group").fragments_unique.sum().to_dict()
        best_grp = max(sorted(grp.items()), key=lambda kv: kv[1]) if grp and max(grp.values()) > 0 else (None, 0)
        es = self.est.get(k)
        est_all = 0 if es is None else es.accession.nunique()
        est_excl = 0 if es is None else es[es.caveat == ""].accession.nunique()
        est_libs = "" if es is None else ";".join(f"{lb}:{x.accession.nunique()}" for lb, x in es.groupby("clone_lib"))
        return dict(egg_full_rep1_unique=egg1, egg_full_rep2_unique=egg2, pooled_unique=own, pooled_all=own_all,
                    max_unique_one_library=int(max_lib), n_libraries_ge2_unique=nlib_ge2,
                    best_stage_group=best_grp[0], best_stage_group_unique=int(best_grp[1]),
                    stage_groups_with_reads=";".join(f"{k2}:{v}" for k2, v in sorted(grp.items()) if v > 0),
                    est_exact_all=int(est_all), est_exact_excl_caveat=int(est_excl), est_by_library=est_libs,
                    best_competitor=(f"{best[1]}-{best[2]}" if best[1] else ""), best_competitor_pooled_unique=int(best[0]),
                    contradicted=contradicted)

    def junctions_in_window(self, contig, lo, hi, min_pooled=2):
        """all pooled junctions with both ends inside [lo, hi]."""
        out = []
        for (c, s, e), r in self.pool.items():
            if c == contig and s >= lo and e <= hi and r.pooled_unique >= min_pooled:
                st = "+" if r.xs_plus > r.xs_minus else ("-" if r.xs_minus > r.xs_plus else ".")
                out.append(dict(contig=c, intron_start=s, intron_end=e, xs_strand=st, pooled_unique=int(r.pooled_unique)))
        return sorted(out, key=lambda d: (d["intron_start"], d["intron_end"]))


# ----------------------------------------------------------------------------------------------- intron / model rule
SUPPORT_MIN_UNIQUE = 2          # expression team: >= 2 unique fragments in >= 1 library


def intron_class(ev):
    """Intron evidence class from one evidence dict (JunctionEvidence.intron output).
    contradicted_by_RNA takes precedence (the competing junction dominates), then RNA_supported, else
    no_RNA_evidence. Marginal = support resting on exactly 2 unique fragments in the best library and no EST
    outside the caveat library, or only on ESTs of the caveat library."""
    rnaseq = ev["max_unique_one_library"] >= SUPPORT_MIN_UNIQUE
    est_any = ev["est_exact_all"] >= 1
    est_clean = ev["est_exact_excl_caveat"] >= 1
    supported = rnaseq or est_any
    if ev["contradicted"]:
        cls = "contradicted_by_RNA"
    elif supported:
        cls = "RNA_supported"
    else:
        cls = "no_RNA_evidence"
    marginal_reason = ""
    if supported and not ev["contradicted"]:
        if rnaseq and ev["max_unique_one_library"] == SUPPORT_MIN_UNIQUE and not est_clean:
            marginal_reason = "exactly_2_unique_fragments_in_best_library"
        elif not rnaseq and est_any and not est_clean:
            marginal_reason = "only_EST_of_caveat_library_SAMN00168559"
    basis = ";".join(x for x, f in (("RNAseq_ge2_unique_in_1_library", rnaseq), ("EST_exact_splice", est_any)) if f)
    return dict(supported_by_rnaseq=bool(rnaseq), supported_by_est=bool(est_any),
                supported_by_est_excl_caveat=bool(est_clean), support_basis=basis or "none",
                intron_evidence=cls, support_marginal=bool(marginal_reason), marginal_reason=marginal_reason or "")


def model_class(classes):
    """model_evidence_class from the list of its introns' classes."""
    if not classes:
        return "not_assessable_single_exon"
    if any(c == "contradicted_by_RNA" for c in classes):
        return "contradicted_by_RNA"
    ns = sum(c == "RNA_supported" for c in classes)
    if ns == len(classes):
        return "RNA_supported"
    if ns == 0:
        return "homology_only"
    return "RNA_partially_supported"


EVIDENCE_RANK = {"RNA_supported": 0, "RNA_partially_supported": 1, "not_assessable_single_exon": 2,
                 "homology_only": 2, "contradicted_by_RNA": 3}


SUPPORT_STRENGTHS = ("robust", "includes_marginal", "marginal_only", "none", "not_assessable")
AUTOMATIC_SOURCES = ("read_corrected_automatic", "hybrid_automatic")


def support_strength(n_introns, n_supported, n_supported_marginal):
    """model_support_strength: robust = every RNA-supported intron has non-marginal support; includes_marginal =
    >= 1 supported intron is marginal and >= 1 is not; marginal_only = every supported intron is marginal (exactly 2
    unique fragments in the best library, or ESTs of the caveat library only); none = no supported intron (introns
    without evidence or contradicted); not_assessable = no intron (single-exon model)."""
    if int(n_introns) == 0:
        return "not_assessable"
    if int(n_supported) == 0:
        return "none"
    if int(n_supported_marginal) == 0:
        return "robust"
    if int(n_supported_marginal) >= int(n_supported):
        return "marginal_only"
    return "includes_marginal"


def evidence_sources(intron_rows):
    """model_evidence_sources: which sources support >= 1 RNA_supported (not contradicted) intron of the model, in
    the fixed order RNAseq (>= 2 unique spliced fragments in >= 1 of 35 libraries), EST (exact EST splice outside the
    caveat library SAMN00168559) or EST_caveat_library_only (exact EST splice, caveat library only), published_cDNA
    (exact splice of a published T. solium mRNA). 'none' if no intron is supported, 'not_assessable_single_exon' if
    the model has no intron. intron_rows: dicts with intron_evidence, supported_by_rnaseq, supported_by_est,
    supported_by_est_excl_caveat, supported_by_published_cDNA."""
    rows = list(intron_rows)
    if not rows:
        return "not_assessable_single_exon"
    sup = [r for r in rows if r["intron_evidence"] == "RNA_supported"]
    if not sup:
        return "none"
    tok = []
    if any(bool(r["supported_by_rnaseq"]) for r in sup):
        tok.append("RNAseq")
    if any(bool(r["supported_by_est_excl_caveat"]) for r in sup):
        tok.append("EST")
    elif any(bool(r["supported_by_est"]) for r in sup):
        tok.append("EST_caveat_library_only")
    if any(bool(r["supported_by_published_cDNA"]) for r in sup):
        tok.append("published_cDNA")
    return "+".join(tok)


def model_construction(model_id, model_source):
    """WBPS / curated / locus_model (catalogue models) or read_corrected_automatic / hybrid_automatic (revised models
    built by code: automatic constructions, not manual curation)."""
    if model_source != "revised":
        return model_source
    return "read_corrected_automatic" if ":read_corrected:" in str(model_id) else "hybrid_automatic"


def _rna_qualified(c):
    """conflict-free, eligible, RNA-supported (fully or partially) and NOT marginal-only."""
    return (c.get("eligible", True) and c["model_evidence_class"] in ("RNA_supported", "RNA_partially_supported")
            and c.get("n_read_conflicts", 0) == 0 and c.get("n_contradicted", 0) == 0
            and c.get("n_supported_nonmarginal", 0) >= 1)


def select_model(cands, round0_source):
    """Model-selection rule after the lead review (definitions.tsv, rule E2_selection). cands: dicts with keys source
    (model id), model_evidence_class, n_supported, n_supported_nonmarginal, n_contradicted, n_read_conflicts,
    complete_orf, n_shared_with_homology, eligible, supported_introns (set of (start, end) of RNA_supported introns).
    0. A revised model (hybrid, read-corrected) is eligible only with a complete ORF (Met start, stop, no internal
       stop, length a multiple of 3), canonical splice sites (GT-AG / GC-AG) and no premature stop; catalogue models
       are always eligible.
    The round-0 / annotated model (round0_source) is kept UNLESS a candidate may replace it. A candidate may replace
    it only if it is eligible, RNA_supported or RNA_partially_supported, has no contradicted intron and no read
    conflict, rests on >= 1 intron with NON-marginal support (support that is entirely marginal - exactly 2 unique
    fragments in the best library, or caveat-library ESTs only - can never trigger a replacement), AND
      (i)  the round-0 model is contradicted by RNA, or
      (ii) the candidate has strictly more introns with non-marginal RNA support than the round-0 model and lacks no
           intron that the round-0 model has RNA-supported.
    Among the candidates that may replace it: more non-marginal supported introns, more supported introns, fully
    before partially supported, complete ORF, more introns shared with the module-10 homology (curated) model, model
    id. Otherwise the round-0 model is kept whatever its class; if it is contradicted or has a read conflict it is
    flagged model_unresolved. A homology-only model never overrules a read-supported annotation, and a marginal-only
    alternative is listed (alternatives, alternative_models_not_selected.tsv), never selected over the annotation.
    Returns (chosen candidate, reason code, {source: reason the candidate was not selected})."""
    el = [c for c in cands if c.get("eligible", True)]
    why_not = {}
    for c in cands:
        if not c.get("eligible", True):
            why_not[c["source"]] = "ineligible_revised_model(incomplete_ORF_or_noncanonical_splice_or_premature_stop)"
    if not el:
        return None, "no_eligible_model", why_not

    def key(c):
        return (-c.get("n_supported_nonmarginal", 0), -c.get("n_supported", 0), EVIDENCE_RANK[c["model_evidence_class"]],
                0 if c.get("complete_orf") else 1, -c.get("n_shared_with_homology", 0), c["source"])
    r0l = [c for c in el if c["source"] == round0_source]
    r0 = r0l[0] if r0l else None
    if r0 is None:
        q = [c for c in el if _rna_qualified(c)]
        best = sorted(q or el, key=key)[0]
        for c in el:
            if c is not best:
                why_not[c["source"]] = "lost_to_best_available_model(no_round0_model)"
        return best, "c_no_round0_model_best_available", why_not
    r0_contra = r0["model_evidence_class"] == "contradicted_by_RNA"
    r0_sup = set(r0.get("supported_introns", set()))
    allowed = []
    for c in el:
        if c is r0:
            continue
        s = c["source"]
        if c.get("n_contradicted", 0) > 0 or c["model_evidence_class"] == "contradicted_by_RNA":
            why_not[s] = "contradicted_by_RNA"
        elif c.get("n_read_conflicts", 0) > 0:
            why_not[s] = "read_conflict"
        elif c["model_evidence_class"] not in ("RNA_supported", "RNA_partially_supported"):
            why_not[s] = "no_RNA_support(homology_only_or_single_exon_never_replaces_the_annotation)"
        elif c.get("n_supported_nonmarginal", 0) == 0:
            why_not[s] = "marginal_only_support_cannot_replace_the_round0_model"
        elif r0_contra:
            allowed.append(c)
        elif c.get("n_supported_nonmarginal", 0) <= r0.get("n_supported_nonmarginal", 0):
            why_not[s] = (f"not_strictly_better_nonmarginal_support_than_round0({c.get('n_supported_nonmarginal', 0)}"
                          f"_vs_{r0.get('n_supported_nonmarginal', 0)})")
        elif not r0_sup <= set(c.get("supported_introns", set())):
            miss = sorted(r0_sup - set(c.get("supported_introns", set())))
            why_not[s] = "lacks_round0_supported_intron(" + ",".join(f"{a}-{b}" for a, b in miss) + ")"
        else:
            allowed.append(c)
    if allowed:
        best = sorted(allowed, key=key)[0]
        for c in allowed:
            if c is not best:
                why_not[c["source"]] = f"qualified_but_lost_tie_break_to_{best['source']}"
        why_not[r0["source"]] = ("round0_model_contradicted_by_RNA_replaced" if r0_contra else
                                 "round0_model_replaced_by_strictly_better_nonmarginal_RNA_support")
        why = ("a_i_round0_contradicted_replaced_by_" if r0_contra else "a_ii_strictly_better_supported_replaces_round0_") + \
            ("RNA_supported_model" if best["model_evidence_class"] == "RNA_supported" else "partially_RNA_supported_model")
        return best, why, why_not
    cls = r0["model_evidence_class"]
    if cls == "contradicted_by_RNA":
        why = "b_round0_model_contradicted_no_qualified_alternative_model_unresolved"
    elif cls in ("RNA_supported", "RNA_partially_supported") and r0.get("n_read_conflicts", 0) > 0:
        why = "c_keep_round0_model_RNA_supported_but_read_conflict_no_qualified_alternative"
    elif cls == "RNA_supported":
        why = "a_keep_round0_model_RNA_supported"
    elif cls == "RNA_partially_supported":
        why = "a_keep_round0_model_partially_RNA_supported"
    else:
        why = "c_no_qualified_alternative_keep_round0_model"
    return r0, why, why_not


# ----------------------------------------------------------------------------------------------- external tools
def conda_base():
    v = cfg("conda_base")
    if v:
        return Path(v)
    exe = os.environ.get("CONDA_EXE")
    if exe:
        return Path(exe).resolve().parents[1]
    import shutil
    w = shutil.which("conda")
    if w:
        return Path(w).resolve().parents[1]
    raise SystemExit("conda installation not found: set ADHESOME_CONDA_BASE or activate a conda environment")


def env_name(key, default):
    return cfg(key, default) or default


def run_in_env(env, cmd, cwd=None, extra_env=None, log=None):
    """run a shell command inside a conda environment (nice -n 10, no GPU)."""
    base = conda_base()
    full = f"source '{base}/etc/profile.d/conda.sh' && conda activate {env} && {cmd}"
    e = dict(os.environ)
    e.update({"CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
              "PYTHONHASHSEED": "0"})
    if extra_env:
        e.update(extra_env)
    r = subprocess.run(["bash", "-c", full], cwd=cwd, env=e, capture_output=True, text=True)
    if log:
        Path(log).write_text(f"$ {cmd}\n--- stdout\n{r.stdout}\n--- stderr\n{r.stderr}\n")
    if r.returncode != 0:
        raise RuntimeError(f"command failed in env {env}: {cmd}\n{r.stderr[-3000:]}")
    return r
