#!/usr/bin/env python3
"""S2-19 (conservation part), step 2: per-member conservation table of the T. solium OAF members and named antigens
across T. saginata (tsag), T. asiatica (tasi), T. multiceps (tmul, outgroup), with genome-only presence in
T. hydatigena (thyd). Descriptive only (no cross-protection, epitope or sequon statement, no ranking).

Every rule and threshold is in results/conservation/conservation_definitions.tsv (written first by
20_conservation_definitions.py; this script reads the thresholds from it and stops if it is missing).

Inputs (all read only):
  T. solium   results/integrated/gene_models/family_member_table.tsv (read ONCE at start; md5 in run.json),
              intermediate/models_all.tsv + intermediate/r2_model_catalogue.tsv (protein of each r2_model),
              model_features_all.tsv + r2_changed_model_features.tsv (module-10 FnIII units of each model),
              data/antigen_family/r1/classify/loci_tsol_wbps.faa + results/antigen_family/locus_membership_r1.tsv
              (fallback when an r2_model translation has no OAF unit)
  published   data/antigen_family/refseqs/published_proteins.faa, uniprot_candidates.fasta,
              workflow/11_integration/gene_models/inputs_round2/genbank_family_records.gb (GU338867.1 CDS),
              unit boundaries from results/antigen_family/fn3_units.tsv
  species     frozen membership (config/frozen/family_membership.tsv through workflow/lib/family_membership.py,
              OAF genes of the tag), locus_membership_r1.tsv,
              data/antigen_family/r1/classify/loci_<tag>.faa, data/proteomes/<tag>.longest_isoform.faa,
              <tag>.gene_map.tsv, <tag>.flagged.tsv, WBPS19 GFF3 (data/annotation/raw/wbps/), assemblies
              data/antigen_family/genomes/<tag>.fa (+ .fai); T. hydatigena: extra_species_family_calls.tsv (tag thyd)
              and data/antigen_family/genome_search_r1/phase2b/classified/loci_thyd.faa
  tree etc.   phylogeny_r1_tips.tsv, r2_phylogeny_stable_bipartitions.tsv, data/antigen_family/phylogeny_r1/input_final/
              units.faa + units_meta.tsv, synteny_arrays.tsv, OrthoFinder Orthogroups.tsv and N10 (Taenia) HOGs
Outputs (results/conservation/):
  conservation_table.tsv            long: one row per T. solium row x species (tsag, tasi, tmul)
  conservation_table_wide.tsv       one row per T. solium row; species side by side; vaccine-antigen unit identities;
                                    T. hydatigena genome-only presence
  named_antigens_conservation.tsv   TSOL18, TSOL16A, TSOL45-1A d1/d2, TSO45-4, Tso31, Tsol15 x species
  conservation_sanity_checks.tsv    published-vs-published identities vs literature; tsol_gb self-check; low-identity /
                                    no-clear-counterpart list
  conservation_selfcheck_tsol_gb.tsv  T. solium WBPS rows vs the GenBank (Mexico) annotation of T. solium
  SUMMARY.md (written by this script), run.json, rows of r2_key_numbers.tsv whose name starts with 'taenia_cons_'
Work files: data/conservation/taenia/ (alignment cache; delete to recompute).
Run from the repository root, env adhesome (Biopython):
  nice -n 10 python3 workflow/17_conservation/21_taenia_conservation.py
"""
import csv
import gzip
import hashlib
import json
import os
import platform
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import pandas as pd  # noqa: E402
import Bio  # noqa: E402
from Bio import Align, SeqIO  # noqa: E402
from Bio.Align import substitution_matrices  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
GM = ROOT / "results/integrated/gene_models"
AF = ROOT / "results/antigen_family"
DAF = ROOT / "data/antigen_family"
OUT = ROOT / "results/conservation"
W = ROOT / "data/conservation/taenia"
KEYS = OUT / "r2_key_numbers.tsv"
DEFS = OUT / "conservation_definitions.tsv"
KEY_PREFIX = "taenia_cons_"

MT = GM / "family_member_table.tsv"
MODELS_ALL = GM / "intermediate/models_all.tsv"
R2CAT = GM / "intermediate/r2_model_catalogue.tsv"
FEAT_ALL = GM / "model_features_all.tsv"
FEAT_R2 = GM / "r2_changed_model_features.tsv"
LOCMEM = AF / "locus_membership_r1.tsv"
PFM = ROOT / "config/frozen/family_membership.tsv"    # frozen membership; read ONLY through the loader below
sys.path.insert(0, str(ROOT / "workflow" / "lib"))
import family_membership as FM  # noqa: E402
FN3 = AF / "fn3_units.tsv"
TIPS = AF / "phylogeny_r1_tips.tsv"
SPLITS = AF / "r2_phylogeny_stable_bipartitions.tsv"
SYN_ARR = AF / "synteny_arrays.tsv"
EXTRA = AF / "extra_species_family_calls.tsv"
PHY_UNITS = DAF / "phylogeny_r1/input_final/units.faa"
PHY_META = DAF / "phylogeny_r1/input_final/units_meta.tsv"
PUB_FAA = DAF / "refseqs/published_proteins.faa"
UNIPROT_FAA = DAF / "refseqs/uniprot_candidates.fasta"
GB = ROOT / "workflow/11_integration/gene_models/inputs_round2/genbank_family_records.gb"
OFR = ROOT / "data/orthology/orthofinder/run/Results_ultrasens"
OG_TSV = OFR / "Orthogroups/Orthogroups.tsv"
HOG_TAENIA = OFR / "Phylogenetic_Hierarchical_Orthogroups/N10.tsv"
LITFACTS = ROOT / "config/literature_facts.tsv"
TSOL_LOCI_FAA = DAF / "r1/classify/loci_tsol_wbps.faa"
THYD_FAA = DAF / "genome_search_r1/phase2b/classified/loci_thyd.faa"
WBPS = ROOT / "data/annotation/raw/wbps"
SPECIES = {
    "tsag": dict(name="Taenia saginata", gff=WBPS / "taenia_saginata.PRJNA71493/taenia_saginata.PRJNA71493.WBPS19.annotations.gff3.gz"),
    "tasi": dict(name="Taenia asiatica", gff=WBPS / "taenia_asiatica.PRJNA299871/taenia_asiatica.PRJNA299871.WBPS19.annotations.gff3.gz"),
    "tmul": dict(name="Taenia multiceps", gff=WBPS / "taenia_multiceps.PRJNA307624/taenia_multiceps.PRJNA307624.WBPS19.annotations.gff3.gz"),
}
for _t, _d in SPECIES.items():
    _d.update(genome=DAF / f"genomes/{_t}.fa", prot=ROOT / f"data/proteomes/{_t}.longest_isoform.faa",
              gene_map=ROOT / f"data/proteomes/{_t}.gene_map.tsv", flagged=ROOT / f"data/proteomes/{_t}.flagged.tsv",
              loci_faa=DAF / f"r1/classify/loci_{_t}.faa")
SP = list(SPECIES)
STOP = {"TAA", "TAG", "TGA"}
OAF_SCOPE = ("OAF_member", "OAF_oncA_mixed")
BAD_FLAGS = ("possible_merged_model", "possible_split_model", "fragment", "no_start_met", "unit_truncated")

# published T. solium references: accession key in published_proteins.faa -> (antigen, member rows it stands for)
PUBREF = {
    "AF017788.1_cds1": ("TSOL18", ["TsM_000390400"]),
    "AY147841.1_cds1": ("TSOL16A", ["TsM_000130200"]),
    "AF267115.1_cds1": ("TSOL45-1A", ["tsol_wbps:L119", "TsM_000501100"]),
    "AF267124.1_cds1": ("TSO45-4", ["TsM_001089500"]),
    "AY752889.1_cds1": ("Tso31", ["TsM_000203200"]),
    "GU338867.1_cds1": ("Tsol15", ["TsM_000120000", "TsM_000085200"]),
}
# genome-model row that stands for each named antigen (model-vs-model numbers)
NAMED_MODEL_ROW = {"TSOL18": "TsM_000390400", "TSOL16A": "TsM_000130200", "TSOL45-1A_d1": "tsol_wbps:L119",
                   "TSOL45-1A_d2": "TsM_000501100", "TSO45-4": "TsM_001089500", "Tso31": "TsM_000203200",
                   "Tsol15": "TsM_000120000"}
# published homologues per antigen and species: (label, source, key); source pub = published_proteins.faa,
# uni = uniprot_candidates.fasta. Fragments (O76992, O76993) are not used.
_45W_TSAG = [("TSA-9 (AY147845.1)", "pub", "AY147845.1_cds1"),
             ("Ts45W/Ts45S clone tovis13 (UniProt Q8T8D6, AJ430567.1)", "uni", "Q8T8D6"),
             ("Ts45W/Ts45S clone tovis32 (UniProt Q708D9, AJ616849.1)", "uni", "Q708D9"),
             ("Ts45W/Ts45S clone tovis7 (UniProt Q708D7, AJ616851.1)", "uni", "Q708D7")]
_45W_TMUL = [("'45m oncosphere protein' (UniProt E4W679, FJ514241.1, UniProt name, not in the curated synonym table)",
              "uni", "E4W679")]
HOMOLOGUES = {
    "TSOL18": {"tsag": [("TSA-18 (X95983.2)", "pub", "X95983.2_cds1"), ("TSA-18 / hp6 gene (AJ319900.1)", "pub", "AJ319900.1_cds1"),
                        ("TSA-18 18 kDa antigen (HQ318711.1)", "pub", "HQ318711.1_cds1")],
               "tasi": [("TASI18 (HQ318712.1)", "pub", "HQ318712.1_cds1")],
               "tmul": [("Tm18 (UniProt B3FEB8, EF672034.1)", "uni", "B3FEB8"), ("Tm18 (UniProt E4W5V7, FJ461729.1)", "uni", "E4W5V7")]},
    "TSOL16A": {"tsag": [("TSA16 (JX489220.1)", "pub", "JX489220.1_cds1")], "tasi": [],
                "tmul": [("Tm16 (UniProt B3FEC0, EF672036.1)", "uni", "B3FEC0")]},
    "TSOL45-1A": {"tsag": _45W_TSAG, "tasi": [], "tmul": _45W_TMUL},
    "TSO45-4": {"tsag": _45W_TSAG, "tasi": [], "tmul": _45W_TMUL},   # nearest published 45W-type record, not designated
    "Tso31": {"tsag": [], "tasi": [], "tmul": []},
    "Tsol15": {"tsag": [], "tasi": [], "tmul": []},
}
HOMOLOGUE_KIND = {"TSOL18": "designated", "TSOL16A": "designated", "TSOL45-1A": "designated",
                  "TSO45-4": "nearest_published_45W_type_record_not_a_designated_homologue", "Tso31": "none_published",
                  "Tsol15": "none_published"}
VACCINE_UNITS = [("TSOL18", "AF017788.1_cds1", 0), ("TSOL16A", "AY147841.1_cds1", 0),
                 ("TSOL45-1A_d1", "AF267115.1_cds1", 0), ("TSOL45-1A_d2", "AF267115.1_cds1", 1)]


# ----------------------------------------------------------------------------------------------------- helpers
def rel(p):
    return str(Path(p).resolve().relative_to(ROOT))


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(p, key=lambda h: h.split()[0]):
    seqs, name, buf = {}, None, []
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = key(line[1:].strip()), []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, na_values=[])


def isna(v):
    return v is None or (isinstance(v, float) and v != v) or str(v) in ("", "NA", "nan", "NaN", "None")


def parse_units(units, covs=None):
    """'30-125:OAF:194.4;131-218:generic_FnIII:157.2' -> [(start, end, class, bits, cov)]"""
    if isna(units):
        return []
    out = []
    cl = str(covs).split(";") if not isna(covs) else []
    for i, u in enumerate(str(units).split(";")):
        m = re.match(r"(\d+)-(\d+):([^:]+):([-\d.]+)", u)
        if not m:
            continue
        cov = float(cl[i]) if i < len(cl) and cl[i] not in ("", "NA", "nan") else float("nan")
        out.append((int(m.group(1)), int(m.group(2)), m.group(3), float(m.group(4)), cov))
    return out


def clean(s):
    s = str(s).upper().rstrip("*")
    return re.sub(r"[^ACDEFGHIKLMNPQRSTVWYBZX*]", "X", s)


class Fai:
    def __init__(self, fa):
        self.fa = fa
        self.idx = {}
        with open(str(fa) + ".fai") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
        self.fh = open(fa, "rb")

    def length(self, c):
        return self.idx[c][0]

    def fetch(self, c, s, e):   # 1-based inclusive
        ln, off, lb, lw = self.idx[c]
        s, e = max(1, s), min(ln, e)
        if e < s:
            return ""
        out = []
        pos = s - 1
        while pos < e:
            line, col = divmod(pos, lb)
            n = min(lb - col, e - pos)
            self.fh.seek(off + line * lw + col)
            out.append(self.fh.read(n).decode())
            pos += n
        return "".join(out).upper()


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


# ----------------------------------------------------------------------------------------------------- alignment
class Aligner:
    """Global alignment (BLOSUM62, open/extend from the definitions file, free end gaps); cached on disk."""

    def __init__(self, gap_open, gap_extend, cache_path):
        a = Align.PairwiseAligner()
        a.mode = "global"
        a.substitution_matrix = substitution_matrices.load("BLOSUM62")
        a.open_gap_score = -gap_open
        a.extend_gap_score = -gap_extend
        if hasattr(Align.PairwiseAligner, "end_insertion_score"):   # Biopython >= 1.86 names
            a.end_insertion_score = 0.0
            a.end_deletion_score = 0.0
        else:
            a.target_end_gap_score = 0.0
            a.query_end_gap_score = 0.0
        self.a = a
        self.cache_path = cache_path
        self.cache = {}
        self.n_new = 0
        self.tag = f"BLOSUM62|{gap_open}|{gap_extend}|endfree|biopython{Bio.__version__}"
        if cache_path.exists():
            with gzip.open(cache_path, "rt") as fh:
                head = fh.readline().rstrip("\n")
                if head == "#" + self.tag:
                    for line in fh:
                        f = line.rstrip("\n").split("\t")
                        self.cache[f[0]] = tuple(float(x) for x in f[1:])

    @staticmethod
    def key(x, y):
        return hashlib.md5(f"{x}|{y}".encode()).hexdigest()

    def __call__(self, x, y):
        """returns dict(pid, n_ident, cols, cov_x, cov_y, score)"""
        x, y = clean(x), clean(y)
        swap = x > y          # canonical order: the same pair always gets the same alignment
        a, b = (y, x) if swap else (x, y)
        k = self.key(a, b)
        if k not in self.cache:
            self.cache[k] = self._align(a, b)
            self.n_new += 1
        pid, nid, cols, ca, cb, sc = self.cache[k]
        cx, cy = (cb, ca) if swap else (ca, cb)
        return dict(pid=pid, n_ident=int(nid), cols=int(cols), cov_x=cx, cov_y=cy, score=sc)

    def _align(self, x, y):
        if not x or not y:
            return (0.0, 0, 0, 0.0, 0.0, 0.0)
        aln = self.a.align(x, y)[0]
        c = aln.coordinates
        blocks = []
        for k in range(c.shape[1] - 1):
            dx, dy = int(c[0][k + 1] - c[0][k]), int(c[1][k + 1] - c[1][k])
            blocks.append((int(c[0][k]), int(c[1][k]), dx, dy))
        al = [i for i, b in enumerate(blocks) if b[2] > 0 and b[3] > 0]
        if not al:
            return (0.0, 0, 0, 0.0, 0.0, float(aln.score))
        i0, i1 = al[0], al[-1]
        cols = nid = 0
        for b in blocks[i0:i1 + 1]:
            if b[2] > 0 and b[3] > 0:
                cols += b[2]
                nid += sum(1 for t in range(b[2]) if x[b[0] + t] == y[b[1] + t])
            else:
                cols += max(b[2], b[3])
        xs, xe = blocks[i0][0], blocks[i1][0] + blocks[i1][2]
        ys, ye = blocks[i0][1], blocks[i1][1] + blocks[i1][3]
        return (round(100.0 * nid / cols, 2), nid, cols, round((xe - xs) / len(x), 4), round((ye - ys) / len(y), 4),
                float(aln.score))

    def project(self, src, dst, s, e):
        """map 1-based residue interval s..e of src onto dst through the global alignment"""
        aln = self.a.align(clean(src), clean(dst))[0]
        c = aln.coordinates
        m = {}
        for k in range(c.shape[1] - 1):
            dx, dy = int(c[0][k + 1] - c[0][k]), int(c[1][k + 1] - c[1][k])
            if dx > 0 and dy > 0:
                for t in range(dx):
                    m[int(c[0][k]) + t + 1] = int(c[1][k]) + t + 1
        hit = [m[i] for i in range(s, e + 1) if i in m]
        return (min(hit), max(hit)) if hit else (None, None)

    def save(self):
        if not self.n_new:
            return
        tmp = self.cache_path.with_suffix(".tmp.gz")
        with gzip.open(tmp, "wt") as fh:
            fh.write("#" + self.tag + "\n")
            for k, v in self.cache.items():
                fh.write(k + "\t" + "\t".join(str(x) for x in v) + "\n")
        os.replace(tmp, self.cache_path)


# ----------------------------------------------------------------------------------------------------- data model
def mk_units(protein, ulist, owner, min_cov_unit=None):
    """OAF units of a protein -> list of dicts with position labels (single / d1, d2, ...)"""
    oaf = [u for u in ulist if u[2] == "OAF"]
    out = []
    for i, (s, e, cls, bits, cov) in enumerate(oaf):
        lab = "single" if len(oaf) == 1 else f"d{i + 1}"
        out.append(dict(owner=owner, idx=i, pos=lab, start=s, end=e, bits=bits, hmm_cov=cov,
                        seq=protein[s - 1:e], uid=f"{owner}/{s}-{e}"))
    return out


def load_tsol(mt, models, feats, locmem, loci_tr):
    """T. solium rows (blocks gene, gene_less_locus, named_antigen_part)"""
    rows = []
    for r in mt.itertuples(index=False):
        if r.family_class in OAF_SCOPE:
            block = "gene" if r.row_type == "gene" else "gene_less_locus"
        elif r.unit_id == "TsM_000501100":
            block = "named_antigen_part"
        else:
            continue
        prot = models.get(r.r2_model)
        f = feats.get(r.r2_model)
        ul = parse_units(f) if f is not None else []
        src = "r2_model"
        note = []
        if prot is None:
            note.append(f"r2_model {r.r2_model} not found in models_all / r2_model_catalogue")
        units = mk_units(prot, ul, r.unit_id) if prot else []
        if not units:
            # fallback: module-10 locus translation(s)
            for loc in str(r.module10_loci).split(";"):
                lm = locmem.get(loc)
                if lm is not None and loc in loci_tr:
                    lu = mk_units(loci_tr[loc], parse_units(lm["units"], lm["unit_coverages"]), r.unit_id)
                    if lu:
                        prot_fb = loci_tr[loc]
                        units = lu
                        src = f"module10_locus_translation:{loc}"
                        note.append(f"the r2_model translation carries no OAF unit (module-10 classes of its units: "
                                    f"{f if f is not None else 'none'}); unit taken from the module-10 locus translation {loc}")
                        break
            if not units:
                note.append("no OAF unit on the r2_model nor on its module-10 locus translation")
        rows.append(dict(row_id=r.unit_id, block=block, unit_id=r.unit_id, gene_id=r.gene_id, mt=r._asdict(),
                         protein=clean(prot) if prot else "", units=units, unit_source=src, note=note,
                         complete=(r.protein_prediction_status == "complete_protein"),
                         group=r.gene_group_id if not isna(r.gene_group_id) else r.unit_id, member_rows=[r.unit_id]))
    return rows


def load_published(pub, uni, gbprot, fn3, aligner, tsol_by_id):
    rows = []
    for key, (ant, members) in PUBREF.items():
        if key in pub:
            seq = pub[key]
        elif key == "GU338867.1_cds1":
            seq = gbprot["GU338867.1"]
        else:
            raise SystemExit(f"published protein {key} not found")
        seq = clean(seq)
        cat = fn3.get(f"ref_genbank|{key}|{key}")
        if cat:
            ul = [(s, e, "OAF", 0.0, float("nan")) for s, e in cat]
            how = "module-10 unit catalogue (fn3_units.tsv)"
        else:   # project the units of the member row's model protein through a global alignment
            m = tsol_by_id[members[0]]
            ul = []
            for u in m["units"]:
                s, e = aligner.project(m["protein"], seq, u["start"], u["end"])
                if s:
                    ul.append((s, e, "OAF", 0.0, float("nan")))
            how = f"projected from the units of {m['row_id']} ({m['mt']['r2_model']}) through a global alignment"
        acc = key.replace("_cds1", "")
        rid = f"published:{acc}"
        units = mk_units(seq, ul, rid)
        grp = tsol_by_id[members[0]]["group"]
        rows.append(dict(row_id=rid, block="published_reference", unit_id=rid, gene_id=members[0], mt=None,
                         protein=seq, units=units, unit_source=f"published protein; units: {how}", note=[],
                         complete=True, group=grp, member_rows=members, antigen=ant, accession=acc))
    return rows


def gff_cds(gff, wanted):
    """transcript id -> (contig, strand, sorted [(s, e)])"""
    out = {}
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r"Parent=transcript:([^;]+)", f[8])
            if not m:
                continue
            for tid in m.group(1).split(","):
                if tid in wanted:
                    c = out.setdefault(tid, [f[0], f[6], []])
                    c[2].append((int(f[3]), int(f[4])))
    for v in out.values():
        v[2].sort()
    return out


def load_species(tag, pfm, locmem_all, aligner_unused=None):
    d = SPECIES[tag]
    prot = read_fasta(d["prot"])
    gm = tsv(d["gene_map"])
    gm = gm[gm.selected == "1"].drop_duplicates("gene_id").set_index("gene_id")
    flagged = tsv(d["flagged"])
    flagged = dict(zip(flagged.gene_id, flagged.issue))
    P = pfm[(pfm.tag == tag) & (pfm.family_class.isin(OAF_SCOPE))]
    tids = {p.split("|")[2]: p for p in P.protein}
    cds = gff_cds(d["gff"], set(tids))
    fai = Fai(d["genome"])
    members = []
    gene_spans = []
    for r in P.itertuples(index=False):
        seq = clean(prot[r.protein])
        tid = r.protein.split("|")[2]
        units = mk_units(seq, parse_units(r.units, r.unit_coverages), f"{tag}|{r.gene_id}")
        reasons, contig, strand, span = [], None, None, (None, None)
        if tid in cds:
            contig, strand, ex = cds[tid]
            span = (ex[0][0], ex[-1][1])
            gene_spans.append((contig, strand, span[0], span[1], r.gene_id))
            if strand == "+":
                last = fai.fetch(contig, ex[-1][1] - 2, ex[-1][1])
                nxt = fai.fetch(contig, ex[-1][1] + 1, ex[-1][1] + 3)
            else:
                last = revcomp(fai.fetch(contig, ex[0][0], ex[0][0] + 2))
                nxt = revcomp(fai.fetch(contig, ex[0][0] - 3, ex[0][0] - 1))
            has_stop = last in STOP or nxt in STOP
            if not has_stop:
                reasons.append("no_stop_codon")
            clen = fai.length(contig)
            if span[0] <= CONTIG_EDGE or clen - span[1] <= CONTIG_EDGE:
                reasons.append("contig_edge")
        else:
            reasons.append("CDS_not_found_in_GFF")
        if not seq.startswith("M"):
            reasons.append("no_start_Met")
        if "*" in seq:
            reasons.append("internal_stop")
        g = gm.loc[r.gene_id] if r.gene_id in gm.index else None
        if g is not None and str(g["internal_stops"]) not in ("0", ""):
            reasons.append("internal_stop(gene_map)")
        if r.gene_id in flagged:
            reasons.append(f"proteome_flag:{flagged[r.gene_id]}")
        for fl in str(r.integrity_flags).split(";"):
            if fl in BAD_FLAGS:
                reasons.append(f"module10:{fl}")
        members.append(dict(member_id=f"{tag}|{r.gene_id}", kind="gene", species=tag, gene_id=r.gene_id,
                            protein=seq, units=units, named_type=r.named_type_call, family_class=r.family_class,
                            integrity_flags=r.integrity_flags, contig=contig, strand=strand, start=span[0], end=span[1],
                            base_reasons=reasons, overlapping_nonmember_gene=""))
    # gene-less OAF loci: no overlap (same contig and strand) with a member gene's CDS span
    by_contig = defaultdict(list)
    for c, s, a, b, gid in gene_spans:
        by_contig[(c, s)].append((a, b, gid))
    loci_tr = read_fasta(d["loci_faa"])
    L = locmem_all[(locmem_all.tag == tag) & (locmem_all.family_class == "OAF_member")]
    n_overlap = 0
    for r in L.itertuples(index=False):
        s, e = int(float(r.start)), int(float(r.end))
        hit = [g for a, b, g in by_contig.get((r.contig, r.strand), []) if a <= e and s <= b]
        if hit:
            n_overlap += 1
            continue
        if r.locus not in loci_tr:
            continue
        seq = clean(loci_tr[r.locus])
        units = mk_units(seq, parse_units(r.units, r.unit_coverages), r.locus)
        if not units:
            continue
        reasons = [f"module10:{fl}" for fl in str(r.integrity_flags).split(";") if fl not in ("none", "", "NA")]
        if str(r.contig_edge) == "True":
            reasons.append("contig_edge")
        members.append(dict(member_id=r.locus, kind="locus", species=tag, gene_id="", protein=seq, units=units,
                            named_type=r.named_type_call, family_class=r.family_class, integrity_flags=r.integrity_flags,
                            contig=r.contig, strand=r.strand, start=s, end=e, base_reasons=reasons,
                            overlapping_nonmember_gene=""))
    fai.fh.close()
    return members, n_overlap


def nonmember_overlaps(tag, members):
    """for gene-less loci: name any (non-member) annotated gene overlapping the locus (GFF gene features)"""
    loci = [m for m in members if m["kind"] == "locus"]
    if not loci:
        return
    idx = defaultdict(list)
    for m in loci:
        idx[m["contig"]].append(m)
    with gzip.open(SPECIES[tag]["gff"], "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "gene" or f[0] not in idx:
                continue
            s, e = int(f[3]), int(f[4])
            gid = re.search(r"ID=gene:([^;\n]+)", f[8])
            for m in idx[f[0]]:
                if m["start"] <= e and s <= m["end"]:
                    g = gid.group(1) if gid else "?"
                    m["overlapping_nonmember_gene"] = ";".join(x for x in (m["overlapping_nonmember_gene"], f"{g}({f[6]})") if x)


# ----------------------------------------------------------------------------------------------------- comparison
def eligible(r, lx, ly):
    sh, lo = (r["cov_x"], r["cov_y"]) if lx <= ly else (r["cov_y"], r["cov_x"])
    return sh >= MIN_COV_SHORT and lo >= MIN_COV_LONG


def score_single(aln, qu, members):
    """all (member, unit) hits of one query unit, eligibility flag"""
    hits = []
    for m in members:
        for u in m["units"]:
            r = aln(qu["seq"], u["seq"])
            r.update(member=m, unit=u, elig=eligible(r, len(qu["seq"]), len(u["seq"])))
            hits.append(r)
    return hits


def pick(hits):
    el = [h for h in hits if h["elig"]]
    pool = el if el else hits
    pool = sorted(pool, key=lambda h: (-h["pid"], -h["score"], h["member"]["kind"] != "gene", h["member"]["member_id"],
                                       h["unit"]["start"]))
    return pool, bool(el)


def member_best_single(hits):
    """member id -> best eligible identity (or all if none eligible)"""
    pool, el = pick(hits)
    best = {}
    for h in pool:
        mid = h["member"]["member_id"]
        if mid not in best:
            best[mid] = h
    return best, el


def pair_hits(aln, qunits, members):
    """two-unit query (first two OAF units d1, d2... uses all ordered pairs of query units i<j as well): for each
    member with >= 2 OAF units, best order-preserving pair; returns list of dicts"""
    out = []
    q1, q2 = qunits[0], qunits[1]
    for m in members:
        us = m["units"]
        if len(us) < 2:
            continue
        best = None
        for i in range(len(us)):
            for j in range(i + 1, len(us)):
                r1 = aln(q1["seq"], us[i]["seq"])
                r2 = aln(q2["seq"], us[j]["seq"])
                e = eligible(r1, len(q1["seq"]), len(us[i]["seq"])) and eligible(r2, len(q2["seq"]), len(us[j]["seq"]))
                cand = dict(member=m, u1=us[i], u2=us[j], r1=r1, r2=r2, elig=e, pid=round((r1["pid"] + r2["pid"]) / 2, 2),
                            score=r1["score"] + r2["score"])
                if best is None or (cand["elig"], cand["pid"], cand["score"]) > (best["elig"], best["pid"], best["score"]):
                    best = cand
        out.append(best)
    return out


def pick_pairs(ph, best_any):
    """eligible pairs whose two identities are each within PAIR_MAX_DROP of that T. solium unit's best identity at
    any position (best_any = [best d1 pid, best d2 pid])"""
    el = [h for h in ph if h and h["elig"] and h["r1"]["pid"] >= best_any[0] - PAIR_MAX_DROP - 1e-9
          and h["r2"]["pid"] >= best_any[1] - PAIR_MAX_DROP - 1e-9]
    pool = sorted(el, key=lambda h: (-h["pid"], -h["score"], h["member"]["kind"] != "gene", h["member"]["member_id"]))
    return pool


# ----------------------------------------------------------------------------------------------------- main
def main():
    global MIN_COV_SHORT, MIN_COV_LONG, CONTIG_EDGE, PAIR_MAX_DROP
    t0 = time.time()
    if not DEFS.exists():
        raise SystemExit("results/conservation/conservation_definitions.tsv missing: run 20_conservation_definitions.py first")
    defs = tsv(DEFS)
    par = {r.parameter: float(r.value) for r in defs.itertuples() if r.parameter}
    MIN_COV_SHORT, MIN_COV_LONG = par["min_cov_shorter"], par["min_cov_longer"]
    WITHIN, MIN_UNIT_COV, CONTIG_EDGE = par["within_points"], par["min_unit_cov"], int(par["contig_edge_bp"])
    PAIR_MAX_DROP = par["pair_max_drop"]
    W.mkdir(parents=True, exist_ok=True)
    aln = Aligner(par["gap_open"], par["gap_extend"], W / "alignment_cache.tsv.gz")

    # ---- inputs (member table read ONCE)
    mt_md5 = md5(MT)
    mt = tsv(MT)
    models = {}
    for p in (MODELS_ALL, R2CAT):
        t = tsv(p)
        models.update(dict(zip(t.model_id, t.protein)))
    feats = {}
    t = tsv(FEAT_ALL)
    feats.update({k: v for k, v in zip(t.model_id, t.fn3_units) if not isna(v)})
    t = tsv(FEAT_R2)
    feats.update({k: v for k, v in zip(t.model_id, t.fn3_units) if not isna(v)})
    locmem_all = tsv(LOCMEM)
    lm_tsol = {r["locus"]: r for r in locmem_all[locmem_all.tag == "tsol_wbps"].to_dict("records")}
    tsol_loci_tr = read_fasta(TSOL_LOCI_FAA)
    tsol = load_tsol(mt, models, feats, lm_tsol, tsol_loci_tr)
    tsol_by_id = {r["row_id"]: r for r in tsol}
    fn3 = defaultdict(list)
    for r in tsv(FN3).itertuples(index=False):
        if r.tag in ("ref_genbank", "ref_uniprot"):
            fn3[r.protein].append((int(r.unit_start), int(r.unit_end)))
    pub = read_fasta(PUB_FAA)
    uni = read_fasta(UNIPROT_FAA, key=lambda h: h.split("|")[1] if "|" in h else h.split()[0])
    gbprot = {}
    for rec in SeqIO.parse(str(GB), "genbank"):
        for f in rec.features:
            if f.type == "CDS" and "translation" in f.qualifiers:
                gbprot.setdefault(rec.id, f.qualifiers["translation"][0])
    pubrows = load_published(pub, uni, gbprot, fn3, aln, tsol_by_id)
    queries = tsol + pubrows
    # OAF genes of every tag (OAF_only + mixed) in the legacy module-10 column layout, verbatim strings (S3-04 loader)
    pfm = FM.oaf_members_frame(dtype=str, keep_default_na=False, na_values=[])

    def pub_units(src, key):
        """(protein, units) of a published homologue / reference protein"""
        if src == "pub":
            seq, cat = clean(pub[key]), fn3.get(f"ref_genbank|{key}|{key}", [])
        else:
            seq, cat = clean(uni[key]), fn3.get(f"ref_uniprot|{key}|{key}", [])
        return seq, mk_units(seq, [(s, e, "OAF", 0.0, float("nan")) for s, e in cat], key)

    # ---- species member sets
    members, n_overlap = {}, {}
    for tag in SP:
        members[tag], n_overlap[tag] = load_species(tag, pfm, locmem_all)
        nonmember_overlaps(tag, members[tag])
    # tsol_gb self-check set (genes only)
    gbp = read_fasta(ROOT / "data/proteomes/tsol_gb.longest_isoform.faa")
    G = pfm[(pfm.tag == "tsol_gb") & (pfm.family_class.isin(OAF_SCOPE))]
    members["tsol_gb"] = [dict(member_id=f"tsol_gb|{r.gene_id}", kind="gene", species="tsol_gb", gene_id=r.gene_id,
                               protein=clean(gbp[r.protein]),
                               units=mk_units(clean(gbp[r.protein]), parse_units(r.units, r.unit_coverages), f"tsol_gb|{r.gene_id}"),
                               named_type=r.named_type_call, base_reasons=[], integrity_flags=r.integrity_flags)
                          for r in G.itertuples(index=False)]
    # T. hydatigena (genome-only loci)
    thyd_tr = read_fasta(THYD_FAA)
    E = tsv(EXTRA)
    E = E[(E.tag == "thyd") & (E.family_class == "OAF_member")]
    members["thyd"], thyd_no_tr = [], []
    for r in E.itertuples(index=False):
        if r.locus not in thyd_tr:
            thyd_no_tr.append(r.locus)
            continue
        seq = clean(thyd_tr[r.locus])
        members["thyd"].append(dict(member_id=r.locus, kind="locus", species="thyd", gene_id="", protein=seq,
                                    units=mk_units(seq, parse_units(r.units, r.unit_coverages), r.locus),
                                    named_type="NA", contig=r.contig, start=r.start, end=r.end, strand=r.strand,
                                    contaminant=r.on_contaminant_contig, base_reasons=[]))

    # ---- tree, synteny, orthology lookups
    phy_seq = read_fasta(PHY_UNITS)
    pm = tsv(PHY_META)
    phy_by_gene = defaultdict(list)
    for r in pm.itertuples(index=False):
        if r.role != "ingroup":
            continue
        m = re.search(r"/(\d+)-(\d+)$", r.source_unit)
        phy_by_gene[r.gene_id].append((r.unit_id, int(m.group(1)) if m else 0, int(m.group(2)) if m else 0))
    tips = tsv(TIPS)
    unit2tip = {}
    for r in tips.itertuples(index=False):
        for u in str(r.member_units).split(";"):
            unit2tip[u] = r.tip_id
    splits = tsv(SPLITS)
    split_sets = [(r.split_id, int(r.n_tips), set(r.tips.split(","))) for r in splits.itertuples(index=False)]
    tsol_phy = [(r.unit_id, r.gene_id) for r in pm.itertuples(index=False) if r.role == "ingroup" and r.species == "tsol"]
    _tipmemo = {}

    def tip_of_tsol(row, u):
        mk = (row["row_id"], u["uid"])
        if mk not in _tipmemo:
            _tipmemo[mk] = _tip_of_tsol(row, u)
        return _tipmemo[mk]

    def _tip_of_tsol(row, u):
        cands = []
        loci = set(str(row["mt"]["module10_loci"]).split(";")) if row["mt"] else set()
        for mr in row["member_rows"]:
            if mr in tsol_by_id and tsol_by_id[mr]["mt"]:
                loci |= set(str(tsol_by_id[mr]["mt"]["module10_loci"]).split(";"))
        for loc in loci:
            cands += [x[0] for x in phy_by_gene.get(loc, [])]
        best = None
        for uid in cands:
            r = aln(u["seq"], phy_seq[uid])
            if eligible(r, len(u["seq"]), len(phy_seq[uid])) and r["pid"] >= 90 and (best is None or r["pid"] > best[1]):
                best = (uid, r["pid"])
        if best is None:   # any T. solium / published T. solium unit >= 98 % identical
            for uid, gid in tsol_phy:
                r = aln(u["seq"], phy_seq[uid])
                if eligible(r, len(u["seq"]), len(phy_seq[uid])) and r["pid"] >= 98 and (best is None or r["pid"] > best[1]):
                    best = (uid, r["pid"])
        return unit2tip.get(best[0]) if best else None

    def tip_of_member(m, u):
        if m["kind"] != "gene":
            return None
        for uid, s, e in phy_by_gene.get(f"{m['species']}|{m['gene_id']}", []):
            if min(e, u["end"]) - max(s, u["start"]) + 1 >= 0.8 * (u["end"] - u["start"] + 1):
                return unit2tip.get(uid)
        return None

    def common_split(t1, t2):
        if not t1 or not t2:
            return None
        best = None
        for sid, n, ts in split_sets:
            if t1 in ts and t2 in ts and (best is None or n < best[1]):
                best = (sid, n)
        return best

    syn = {}
    for r in tsv(SYN_ARR).itertuples(index=False):
        for loc in re.split(r"[;,]", str(r.member_loci)):
            if loc:
                syn[loc] = r.synteny_group
    loc_by_contig = defaultdict(list)
    for r in locmem_all.itertuples(index=False):
        if r.tag in SP:
            loc_by_contig[(r.tag, r.contig, r.strand)].append((int(float(r.start)), int(float(r.end)), r.locus))

    def sg_of_member(m):
        if m["kind"] == "locus":
            return syn.get(m["member_id"], "NA")
        hits = [loc for a, b, loc in loc_by_contig.get((m["species"], m["contig"], m["strand"]), [])
                if m["start"] and a <= m["end"] and m["start"] <= b]
        sgs = sorted({syn[h] for h in hits if h in syn})
        return ";".join(sgs) if sgs else "NA"

    def sg_of_row(row):
        rr = [tsol_by_id[x] for x in row["member_rows"] if x in tsol_by_id]
        sgs = sorted({syn[l] for x in rr for l in str(x["mt"]["module10_loci"]).split(";") if l in syn})
        return ";".join(sgs) if sgs else "NA"

    og, hog = {}, {}
    with open(OG_TSV) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            for cell in f[1:]:
                for g in cell.split(", "):
                    if g:
                        og[g] = f[0]
    with open(HOG_TAENIA) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            for cell in f[3:]:
                for g in cell.split(", "):
                    if g:
                        hog[g] = f[0]

    def og_of_row(row):
        if row["mt"] is None:
            r0 = tsol_by_id.get(row["member_rows"][0])
            mtr = r0["mt"] if r0 else None
        else:
            mtr = row["mt"]
        if mtr is None or mtr["row_type"] != "gene":
            return "NA", "NA"
        return (mtr["orthogroup"] if not isna(mtr["orthogroup"]) else "NA",
                mtr["hog_Taenia"] if not isna(mtr["hog_Taenia"]) else "NA")

    # ---- reverse (T. solium) reference sets
    base_ref = [r for r in tsol if r["block"] in ("gene", "gene_less_locus", "named_antigen_part")]

    def ref_set(q):
        if q["block"] != "published_reference":
            return base_ref
        drop = set(q["member_rows"])
        return [r for r in base_ref if r["row_id"] not in drop] + [q]

    def reciprocal_single(q, cu):
        refs = ref_set(q)
        hits = []
        for r in refs:
            for u in r["units"]:
                h = aln(cu["seq"], u["seq"])
                h.update(row=r, elig=eligible(h, len(cu["seq"]), len(u["seq"])))
                hits.append(h)
        el = [h for h in hits if h["elig"]] or hits
        top = max(h["pid"] for h in el)
        winners = sorted({h["row"]["row_id"] for h in el if h["pid"] >= top - 1e-9})
        ok = any(tsol_by_id.get(w, q)["group"] == q["group"] or w == q["row_id"] for w in winners)
        return ok, winners, top

    def reciprocal_pair(q, cu1, cu2):
        refs = [r for r in ref_set(q) if len(r["units"]) >= 2]
        best, winners = -1, []
        for r in refs:
            us = r["units"]
            for i in range(len(us)):
                for j in range(i + 1, len(us)):
                    r1, r2 = aln(cu1["seq"], us[i]["seq"]), aln(cu2["seq"], us[j]["seq"])
                    if not (eligible(r1, len(cu1["seq"]), len(us[i]["seq"])) and eligible(r2, len(cu2["seq"]), len(us[j]["seq"]))):
                        continue
                    v = round((r1["pid"] + r2["pid"]) / 2, 2)
                    if v > best + 1e-9:
                        best, winners = v, [r["row_id"]]
                    elif abs(v - best) <= 1e-9:
                        winners.append(r["row_id"])
        winners = sorted(set(winners))
        ok = any(tsol_by_id.get(w, q)["group"] == q["group"] or w == q["row_id"] for w in winners)
        return ok, winners, best

    def base_type(t):
        t = str(t)
        return re.sub(r"_d\d$", "", t)

    def complete_call(m, cus):
        if m["kind"] == "locus":
            return "locus_translation_not_gene_model", ";".join(m["base_reasons"]) or "none"
        reasons = list(m["base_reasons"])
        for cu in cus:
            if not (cu["hmm_cov"] >= MIN_UNIT_COV):
                reasons.append(f"defining_unit_{cu['start']}-{cu['end']}_hmm_coverage_{cu['hmm_cov']}")
        return ("yes" if not reasons else "no"), (";".join(reasons) or "none")

    def coords(m):
        if m.get("contig"):
            return f"{m['contig']}:{m['start']}-{m['end']}({m['strand']})"
        return "NA"

    # ---- main comparison
    long_rows, sel = [], {}
    t_cmp = time.time()
    for q in queries:
        qu = q["units"]
        mtr = q["mt"] or (tsol_by_id[q["member_rows"][0]]["mt"])
        for tag in SP + ["tsol_gb", "thyd"]:
            ms = members[tag]
            res = dict(q=q, tag=tag, flags=[])
            if not qu:
                res.update(status="no_OAF_unit")
                sel[(q["row_id"], tag)] = res
                continue
            two = len(qu) >= 2
            # per-unit best any position (always)
            per_unit = []
            for u in qu:
                hits = score_single(aln, u, ms)
                pool, el = pick(hits)
                per_unit.append((u, pool[0], el, hits))
            res["per_unit"] = per_unit
            chosen = None
            if two:
                ph = pair_hits(aln, qu, ms)
                pool = pick_pairs(ph, [per_unit[0][1]["pid"], per_unit[1][1]["pid"]])
                if pool:
                    b = pool[0]
                    within = [h for h in pool if h["pid"] >= b["pid"] - WITHIN - 1e-9]
                    chosen = dict(mode="pair", member=b["member"], cu=[b["u1"], b["u2"]], r=[b["r1"], b["r2"]],
                                  pid=b["pid"], within=within, eligible=True)
                else:
                    res["flags"].append("no_two_unit_counterpart")
            if chosen is None:
                # single rule on the (first / better) unit
                k = 0
                if two:
                    k = max(range(len(per_unit)), key=lambda i: (per_unit[i][2], per_unit[i][1]["pid"]))
                u, top, el, hits = per_unit[k]
                best, el2 = member_best_single(hits)
                if not el:
                    res["flags"].append("no_eligible_unit_pair")
                ordered = sorted(best.values(), key=lambda h: (-h["pid"], -h["score"], h["member"]["kind"] != "gene",
                                                               h["member"]["member_id"]))
                within = [h for h in ordered if h["pid"] >= top["pid"] - WITHIN - 1e-9]
                chosen = dict(mode="single", member=top["member"], cu=[top["unit"]], r=[top], pid=top["pid"],
                              within=within, eligible=el, qunit=u)
            res.update(status="ok", chosen=chosen)
            m = chosen["member"]
            if tag in SP + ["tsol_gb"]:
                # reciprocal
                if chosen["mode"] == "pair":
                    ok, winners, rv = reciprocal_pair(q, chosen["cu"][0], chosen["cu"][1])
                else:
                    ok, winners, rv = reciprocal_single(q, chosen["cu"][0])
                res.update(reciprocal=ok, reverse_best=winners, reverse_pid=rv)
                # named type / clade
                tq = q["mt"]["named_type"] if q["mt"] else mtr["named_type"]
                same_type = (base_type(tq) == base_type(m["named_type"]) and base_type(tq) not in
                             ("divergent_unnamed", "NA", "nan", "not_applicable_no_OAF_unit", ""))
                clade = []
                if tag in SP:
                    qunits_used = qu[:2] if chosen["mode"] == "pair" else [chosen["qunit"]]
                    for qq, cc in zip(qunits_used, chosen["cu"]):
                        t1, t2 = tip_of_tsol(q, qq), tip_of_member(m, cc)
                        cs = common_split(t1, t2)
                        clade.append(dict(qpos=qq["pos"], tip_q=t1, tip_c=t2, split=cs))
                same_clade = any(c["split"] for c in clade)
                res.update(same_type=same_type, clade=clade, same_clade=same_clade,
                           call="clear_orthologue_or_clade_mate" if ok and (same_type or same_clade) else "no_clear_counterpart")
                # full length
                if q["complete"] and q["protein"]:
                    fl = aln(q["protein"], m["protein"])
                    res["full"] = fl
                res["complete"] = complete_call(m, chosen["cu"]) if tag in SP else ("NA", "NA")
            sel[(q["row_id"], tag)] = res
    t_cmp = time.time() - t_cmp

    # ---- published homologue identities
    def homologue_numbers(ant, tag, cprot=None, tsol_pub_key=None):
        """returns list of dicts per homologue: label, full pid pub-vs-pub, unit pids, counterpart-vs-homologue"""
        out = []
        tp = None
        if tsol_pub_key:
            tp_seq, tp_units = pub_units("pub", tsol_pub_key) if tsol_pub_key in pub else (None, [])
            tp = (tp_seq, tp_units)
        for lab, src, key in HOMOLOGUES.get(ant, {}).get(tag, []):
            hs, hu = pub_units(src, key)
            d = dict(label=lab, key=key, length=len(hs))
            if tp and tp[0]:
                d["pub_full"] = aln(tp[0], hs)
                d["pub_units"] = [aln(a["seq"], b["seq"]) for a, b in zip(tp[1], hu)] if len(tp[1]) == len(hu) else []
            if cprot:
                d["cp_full"] = aln(cprot, hs)
            out.append(d)
        return out

    def best_genome_match(hseq, tag):
        """member of the species with the highest full-length identity to a published protein (homologue coverage
        >= MIN_COV_SHORT preferred)"""
        rs = [(m["member_id"], aln(hseq, m["protein"])) for m in members[tag]]
        el = [x for x in rs if x[1]["cov_x"] >= MIN_COV_SHORT] or rs
        return sorted(el, key=lambda x: (-x[1]["pid"], x[0]))[0]

    def ff(x, nd=1):
        return "NA" if x is None or (isinstance(x, float) and x != x) else (f"{x:.{nd}f}" if isinstance(x, float) else str(x))

    # ---- long table
    ANT_OF_ROW = {}
    for ant, rid in NAMED_MODEL_ROW.items():
        ANT_OF_ROW.setdefault(rid, base_type(ant))
    for key, (ant, mem) in PUBREF.items():
        ANT_OF_ROW[f"published:{key.replace('_cds1', '')}"] = ant
    ANT_OF_ROW["tsol_wbps:L119"] = "TSOL45-1A"
    ANT_OF_ROW["TsM_000501100"] = "TSOL45-1A"
    for q in queries:
        mtr = q["mt"] or tsol_by_id[q["member_rows"][0]]["mt"]
        cn = str(mtr["copy_number_call"])
        coll = ("yes" if cn.startswith("collapsed") else "possible" if cn.startswith("elevated") else
                "not_measured" if cn.startswith("not_measured") else "no")
        q_og, q_hog = og_of_row(q)
        for tag in SP:
            res = sel[(q["row_id"], tag)]
            rec = dict(block=q["block"], unit_id=q["unit_id"], gene_id=q["gene_id"] if not isna(q["gene_id"]) else "NA",
                       species=tag, species_name=SPECIES[tag]["name"],
                       published_name=(q.get("accession", "") + " = " + q.get("antigen", "")) if q["block"] == "published_reference"
                       else (mtr["published_name"] if not isna(mtr["published_name"]) else "NA"),
                       corrected_name=mtr["corrected_name"], family_class=mtr["family_class"], named_type=mtr["named_type"],
                       tsol_model=q["mt"]["r2_model"] if q["mt"] else q["unit_id"],
                       tsol_evidence_class=q["mt"]["r2_evidence_class"] if q["mt"] else "published_protein",
                       tsol_protein_prediction_status=q["mt"]["protein_prediction_status"] if q["mt"] else "published_complete_cds",
                       tsol_fragment_flag=q["mt"]["fragment_flag"] if q["mt"] else "NA",
                       tsol_copy_number_call=cn, tsol_depth_ratio_median_5lib=mtr["depth_ratio_median_5lib"] or "NA",
                       tsol_locus_collapsed=coll,
                       tsol_sequence_is_consensus_of_copies={"yes": "yes", "possible": "possible"}.get(coll, "no" if coll == "no" else "NA"),
                       tsol_unit_source=q["unit_source"],
                       tsol_units=";".join(f"{u['pos']}:{u['start']}-{u['end']}" for u in q["units"]) or "NA")
            if res["status"] != "ok":
                rec.update(counterpart="NA", orthology_call="not_assessed_no_OAF_unit", note="; ".join(q["note"]))
                long_rows.append(rec)
                continue
            c = res["chosen"]
            m = c["member"]
            r0 = c["r"][0]
            r1 = c["r"][1] if c["mode"] == "pair" else None
            pu = res["per_unit"]
            fl = res.get("full")
            cpl, cpl_r = res["complete"]
            notes = list(q["note"])
            if c["mode"] == "single" and len(q["units"]) >= 2:
                notes.append(f"two-unit T. solium row compared on its {c['qunit']['pos']} only (no candidate with an eligible order-preserving unit pair)")
            if m["kind"] == "locus" and m.get("overlapping_nonmember_gene"):
                notes.append(f"locus overlaps the non-member gene model(s) {m['overlapping_nonmember_gene']}")
            if not q["complete"]:
                notes.append(f"full length NA: T. solium protein_prediction_status = {rec['tsol_protein_prediction_status']}")
            qcmp = q["units"][:2] if c["mode"] == "pair" else [c["qunit"]]
            if not res["reciprocal"]:
                basis = "not reciprocal best (reverse best: " + ";".join(res["reverse_best"]) + ")"
            else:
                bits = []
                if res["same_type"]:
                    bits.append("same named type")
                for x in res["clade"]:
                    if x["split"]:
                        bits.append(f"stable clade {x['split'][0]} ({x['qpos']})")
                if bits:
                    basis = "reciprocal best + " + " + ".join(bits)
                elif all(x["tip_q"] and x["tip_c"] for x in res["clade"]) and res["clade"]:
                    basis = "reciprocal best, but no shared named type and no common stable clade"
                else:
                    basis = ("reciprocal best, but no shared named type and the clade test is not available "
                             "(T. solium unit or counterpart not a tip of the tree" +
                             ("; the counterpart is a gene-less locus" if m["kind"] == "locus" else "") + ")")
            rec.update(
                comparison_mode=c["mode"],
                tsol_units_compared=";".join(f"{u['pos']}:{u['start']}-{u['end']} ({len(u['seq'])} aa)" for u in qcmp),
                orthology_call_basis=basis,
                counterpart=m["member_id"], counterpart_kind="gene_model" if m["kind"] == "gene" else "gene_less_locus_translation",
                counterpart_coords=coords(m), counterpart_named_type=m["named_type"],
                counterpart_units_compared=";".join(f"{cu['pos']}:{cu['start']}-{cu['end']}" for cu in c["cu"]),
                reciprocal_best="yes" if res["reciprocal"] else "no",
                reverse_best_tsol_rows=";".join(res["reverse_best"]),
                same_named_type="yes" if res["same_type"] else "no",
                same_stable_clade=("yes" if res["same_clade"] else
                                   "no" if all(x["tip_q"] and x["tip_c"] for x in res["clade"]) else "NA_no_tip"),
                stable_clade_detail=" | ".join(f"{x['qpos']}: tsol_tip={x['tip_q']}; counterpart_tip={x['tip_c']}; "
                                               f"split={x['split'][0] + '(' + str(x['split'][1]) + ' tips)' if x['split'] else 'none'}"
                                               for x in res["clade"]),
                tsol_orthogroup=q_og, tsol_hog_Taenia=q_hog,
                counterpart_orthogroup=og.get(m["member_id"], "NA") if m["kind"] == "gene" else "NA",
                counterpart_hog_Taenia=hog.get(m["member_id"], "NA") if m["kind"] == "gene" else "NA",
                tsol_synteny_group=sg_of_row(q) if q["block"] != "published_reference" else sg_of_row(q),
                counterpart_synteny_group=sg_of_member(m),
                orthology_call=res["call"],
                pct_identity_FnIII_unit=ff(r0["pid"]), unit_aligned_columns=r0["cols"],
                unit_coverage_tsol=ff(r0["cov_x"], 3), unit_coverage_counterpart=ff(r0["cov_y"], 3),
                pct_identity_FnIII_d2=ff(r1["pid"]) if r1 else "NA",
                d2_aligned_columns=r1["cols"] if r1 else "NA",
                d2_coverage_tsol=ff(r1["cov_x"], 3) if r1 else "NA", d2_coverage_counterpart=ff(r1["cov_y"], 3) if r1 else "NA",
                pct_identity_pair_mean=ff(c["pid"]) if c["mode"] == "pair" else "NA",
                unit_pair_eligible="yes" if c["eligible"] else "no",
                best_any_position_per_unit=" | ".join(f"{u['pos']}: {top['member']['member_id']} {top['unit']['pos']}:"
                                                      f"{top['unit']['start']}-{top['unit']['end']} {top['pid']:.1f}"
                                                      + ("" if el else " (no eligible pair)") for u, top, el, _ in pu),
                pct_identity_full_length=ff(fl["pid"]) if fl else "NA",
                full_length_aligned_columns=fl["cols"] if fl else "NA",
                full_length_coverage_tsol=ff(fl["cov_x"], 3) if fl else "NA",
                full_length_coverage_counterpart=ff(fl["cov_y"], 3) if fl else "NA",
                tsol_protein_length=len(q["protein"]) if q["protein"] else "NA", counterpart_protein_length=len(m["protein"]),
                counterpart_model_complete=cpl, counterpart_incomplete_reasons=cpl_r,
                n_counterparts_within_2pct=len(c["within"]),
                counterparts_within_2pct=";".join(f"{h['member']['member_id']}({h['pid']:.1f})" for h in c["within"]),
                flags=";".join(res["flags"]) or "none",
            )
            ant = ANT_OF_ROW.get(q["row_id"])
            if ant and HOMOLOGUES.get(ant, {}).get(tag):
                hn = homologue_numbers(ant, tag, cprot=m["protein"])
                rec["counterpart_vs_published_homologue_full_length"] = "; ".join(
                    f"{h['label']}: {h['cp_full']['pid']:.1f} (cov {h['cp_full']['cov_x']:.2f}/{h['cp_full']['cov_y']:.2f})" for h in hn)
            else:
                rec["counterpart_vs_published_homologue_full_length"] = ("NA (no published homologue in this species)"
                                                                         if ant else "NA (not a named antigen)")
            rec["note"] = "; ".join(notes) if notes else "none"
            long_rows.append(rec)
    LCOLS = ["block", "unit_id", "gene_id", "species", "species_name", "published_name", "corrected_name", "family_class",
             "named_type", "tsol_model", "tsol_evidence_class", "tsol_protein_prediction_status", "tsol_fragment_flag",
             "tsol_copy_number_call", "tsol_depth_ratio_median_5lib", "tsol_locus_collapsed",
             "tsol_sequence_is_consensus_of_copies", "tsol_unit_source", "tsol_units", "comparison_mode",
             "tsol_units_compared", "counterpart",
             "counterpart_kind", "counterpart_coords", "counterpart_named_type", "counterpart_units_compared",
             "reciprocal_best", "reverse_best_tsol_rows", "same_named_type", "same_stable_clade", "stable_clade_detail",
             "tsol_orthogroup", "tsol_hog_Taenia", "counterpart_orthogroup", "counterpart_hog_Taenia",
             "tsol_synteny_group", "counterpart_synteny_group", "orthology_call", "orthology_call_basis",
             "pct_identity_FnIII_unit", "unit_aligned_columns", "unit_coverage_tsol", "unit_coverage_counterpart",
             "pct_identity_FnIII_d2", "d2_aligned_columns", "d2_coverage_tsol", "d2_coverage_counterpart",
             "pct_identity_pair_mean", "unit_pair_eligible", "best_any_position_per_unit",
             "pct_identity_full_length", "full_length_aligned_columns", "full_length_coverage_tsol",
             "full_length_coverage_counterpart", "tsol_protein_length", "counterpart_protein_length",
             "counterpart_model_complete", "counterpart_incomplete_reasons", "n_counterparts_within_2pct",
             "counterparts_within_2pct", "counterpart_vs_published_homologue_full_length", "flags", "note"]
    LT = pd.DataFrame(long_rows).reindex(columns=LCOLS).fillna("NA")
    LT.to_csv(OUT / "conservation_table.tsv", sep="\t", index=False)

    # ---- vaccine-antigen unit identities and T. hydatigena
    vac = {}
    for lab, key, k in VACCINE_UNITS:
        s, us = pub_units("pub", key)
        vac[lab] = us[k]
    wide = []
    for q in queries:
        rec = dict(block=q["block"], unit_id=q["unit_id"], gene_id=q["gene_id"] if not isna(q["gene_id"]) else "NA")
        sub = LT[LT.unit_id == q["unit_id"]].set_index("species")
        rec.update({c: sub.loc[SP[0], c] for c in ("published_name", "corrected_name", "family_class", "named_type",
                                                   "tsol_model", "tsol_protein_prediction_status", "tsol_locus_collapsed",
                                                   "tsol_units")})
        for tag in SP:
            s = sub.loc[tag]
            rec.update({f"{tag}_counterpart": s["counterpart"], f"{tag}_pct_identity_unit": s["pct_identity_FnIII_unit"],
                        f"{tag}_pct_identity_d2": s["pct_identity_FnIII_d2"],
                        f"{tag}_pct_identity_full_length": s["pct_identity_full_length"],
                        f"{tag}_counterpart_model_complete": s["counterpart_model_complete"],
                        f"{tag}_orthology_call": s["orthology_call"],
                        f"{tag}_n_within_2pct": s["n_counterparts_within_2pct"]})
        for lab, vu in vac.items():
            best = None
            for u in q["units"]:
                r = aln(u["seq"], vu["seq"])
                if best is None or r["pid"] > best[1]["pid"]:
                    best = (u, r)
            rec[f"pct_identity_unit_to_{lab}"] = ff(best[1]["pid"]) if best else "NA"
            rec[f"unit_used_for_{lab}"] = f"{best[0]['pos']}:{best[0]['start']}-{best[0]['end']}" if best else "NA"
        rt = sel[(q["row_id"], "thyd")]
        if rt["status"] == "ok":
            c = rt["chosen"]
            m = c["member"]
            rec.update(thyd_presence="locus called (genome-only, unannotated locus translation)",
                       thyd_best_locus=m["member_id"], thyd_locus_coords=f"{m['contig']}:{m['start']}-{m['end']}({m['strand']})",
                       thyd_pct_identity_unit=ff(c["r"][0]["pid"]),
                       thyd_pct_identity_d2=ff(c["r"][1]["pid"]) if c["mode"] == "pair" else "NA",
                       thyd_unit_pair_eligible="yes" if c["eligible"] else "no",
                       thyd_n_within_2pct=len(c["within"]),
                       thyd_best_any_position_per_unit=" | ".join(
                           f"{u['pos']}: {top['member']['member_id']} {top['pid']:.1f}" + ("" if el else " (no eligible pair)")
                           for u, top, el, _ in rt["per_unit"]),
                       thyd_on_contaminant_contig=m.get("contaminant", "NA"))
        else:
            rec.update(thyd_presence="not assessed (no OAF unit)")
        rec["note"] = "; ".join(q["note"]) or "none"
        wide.append(rec)
    WT = pd.DataFrame(wide).fillna("NA")
    WT.to_csv(OUT / "conservation_table_wide.tsv", sep="\t", index=False)

    # ---- named antigens table
    named = []
    NAMED_ROWS = [("TSOL18", "AF017788.1", None), ("TSOL16A", "AY147841.1", None), ("TSOL45-1A_d1", "AF267115.1", 0),
                  ("TSOL45-1A_d2", "AF267115.1", 1), ("TSO45-4", "AF267124.1", None), ("Tso31", "AY752889.1", None),
                  ("Tsol15", "GU338867.1", None)]
    for ant, acc, dom in NAMED_ROWS:
        base = ant.split("_d")[0]
        prow = f"published:{acc}"
        mrow = NAMED_MODEL_ROW[ant]
        mq = tsol_by_id[mrow]
        rec = dict(antigen=ant, tsol_published_reference=acc, tsol_genome_model_row=mrow,
                   tsol_genome_model=mq["mt"]["r2_model"], tsol_genome_model_status=mq["mt"]["protein_prediction_status"],
                   tsol_locus_collapsed=LT[(LT.unit_id == mrow)].iloc[0]["tsol_locus_collapsed"],
                   tsol_depth_ratio_median_5lib=mq["mt"]["depth_ratio_median_5lib"] or "NA",
                   homologue_kind=HOMOLOGUE_KIND[base])
        for tag in SP:
            pl = LT[(LT.unit_id == prow) & (LT.species == tag)].iloc[0]
            ml = LT[(LT.unit_id == mrow) & (LT.species == tag)].iloc[0]
            # published-reference-based counterpart (the T. solium published protein as query)
            if dom is None:
                pu = pl["pct_identity_FnIII_unit"] if pl["comparison_mode"] != "pair" else (
                    f"{pl['pct_identity_pair_mean']} (d1 {pl['pct_identity_FnIII_unit']}, d2 {pl['pct_identity_FnIII_d2']})")
            else:
                pu = pl["pct_identity_FnIII_unit"] if dom == 0 else pl["pct_identity_FnIII_d2"]
            if ml["counterpart"] == "NA":
                mu = "NA"
            elif ml["comparison_mode"] == "pair":
                mu = f"{ml['pct_identity_pair_mean']} (d1 {ml['pct_identity_FnIII_unit']}, d2 {ml['pct_identity_FnIII_d2']})"
            else:
                mu = f"{ml['pct_identity_FnIII_unit']} (T. solium model unit {ml['tsol_units_compared']})"
            bgm = []
            for lab, src, key in HOMOLOGUES.get(base, {}).get(tag, []):
                hs, hu = pub_units(src, key)
                bm = best_genome_match(hs, tag)
                bgm.append(f"{lab}: {bm[0]} {bm[1]['pid']:.1f} (cov homologue {bm[1]['cov_x']:.2f})")
            hn = homologue_numbers(base, tag, cprot=None, tsol_pub_key=f"{acc}_cds1" if f"{acc}_cds1" in pub else None)
            if not hn:
                pvp_full = pvp_unit = "NA (no published homologue in this species)"
            else:
                pvp_full = "; ".join(f"{h['label']}: {h['pub_full']['pid']:.1f}" for h in hn if "pub_full" in h)
                if dom is None:
                    pvp_unit = "; ".join(f"{h['label']}: " + "/".join(f"{x['pid']:.1f}" for x in h["pub_units"]) for h in hn
                                         if h.get("pub_units"))
                else:
                    pvp_unit = "; ".join(f"{h['label']}: {h['pub_units'][dom]['pid']:.1f}" for h in hn
                                         if h.get("pub_units") and len(h["pub_units"]) > dom)
            rec.update({
                f"{tag}_counterpart_of_published_protein": pl["counterpart"],
                f"{tag}_counterpart_of_genome_model": ml["counterpart"],
                f"{tag}_counterparts_within_2pct": pl["counterparts_within_2pct"],
                f"{tag}_n_near_identical_copies": pl["n_counterparts_within_2pct"],
                f"{tag}_unit_identity_published_tsol_vs_counterpart": pu,
                f"{tag}_full_identity_published_tsol_vs_counterpart": pl["pct_identity_full_length"],
                f"{tag}_unit_identity_model_vs_model": mu,
                f"{tag}_full_identity_model_vs_model": ml["pct_identity_full_length"],
                f"{tag}_counterpart_complete": f"{pl['counterpart_model_complete']} ({pl['counterpart_incomplete_reasons']})",
                f"{tag}_orthology_call": pl["orthology_call"],
                f"{tag}_published_homologue": "; ".join(h["label"] for h in hn) if hn else "none published",
                f"{tag}_unit_identity_published_vs_published": pvp_unit if hn else "NA",
                f"{tag}_full_identity_published_vs_published": pvp_full if hn else "NA",
                f"{tag}_counterpart_vs_published_homologue_full": pl["counterpart_vs_published_homologue_full_length"],
                f"{tag}_best_genome_match_of_published_homologue_full": "; ".join(bgm) if bgm else "NA",
                f"{tag}_best_any_position_per_unit_published_tsol": pl["best_any_position_per_unit"],
            })
        wt = WT[WT.unit_id == prow].iloc[0]
        rec.update(thyd_best_locus=wt.get("thyd_best_locus", "NA"),
                   thyd_pct_identity_unit=(wt.get("thyd_pct_identity_unit", "NA") if dom in (None, 0) else wt.get("thyd_pct_identity_d2", "NA")))
        named.append(rec)
    NT = pd.DataFrame(named).fillna("NA")
    NT.to_csv(OUT / "named_antigens_conservation.tsv", sep="\t", index=False)

    # ---- tsol_gb self-check
    selfc = []
    for q in tsol:
        if q["block"] != "gene":
            continue
        res = sel[(q["row_id"], "tsol_gb")]
        if res["status"] != "ok":
            continue
        c = res["chosen"]
        fl = res.get("full")
        mdl = q["mt"]["r2_model"]
        selfc.append(dict(unit_id=q["row_id"], tsol_model=mdl,
                          model_class="WBPS_model_unchanged" if mdl.startswith("WBPS:") else "curated_revised_or_round2_model",
                          tsol_gb_counterpart=c["member"]["member_id"], pct_identity_unit=c["pid"],
                          pct_identity_full_length=fl["pid"] if fl else "NA",
                          full_coverage_tsol=fl["cov_x"] if fl else "NA", full_coverage_gb=fl["cov_y"] if fl else "NA",
                          reciprocal_best="yes" if res["reciprocal"] else "no"))
    SC = pd.DataFrame(selfc)
    SC.to_csv(OUT / "conservation_selfcheck_tsol_gb.tsv", sep="\t", index=False, na_rep="NA")

    # ---- sanity checks
    lit = tsv(LITFACTS)
    lf19 = lit[lit.fact_id == "LF19"].statement.iloc[0] if (lit.fact_id == "LF19").any() else "NA"
    chk = []

    def pp(a, b, la, lb, expect, src):
        sa, ua = pub_units(*a)
        sb, ub = pub_units(*b)
        f = aln(sa, sb)
        u = aln(ua[0]["seq"], ub[0]["seq"]) if ua and ub else None
        ndiff = sum(1 for x, y in zip(sa, sb) if x != y) if len(sa) == len(sb) else "NA (lengths differ)"
        chk.append(dict(check="i_published_vs_published", item=f"{la} vs {lb}", value_full_length_pct=f["pid"],
                        value_unit_pct=u["pid"] if u else "NA", n_differing_positions_same_length=ndiff,
                        literature=expect, literature_source=src))
    pp(("pub", "AF017788.1_cds1"), ("pub", "X95983.2_cds1"), "TSOL18 AF017788.1", "TSA-18 X95983.2",
       "'TSOL18 and HP6 are homologs according to the high similarity shared (61%)' (secondary statement in "
       "PMC3124692, citing its ref. 3; similarity, not identity)", "data/literature_r2/fulltext/epmc_PMC3124692.xml")
    pp(("pub", "AF017788.1_cds1"), ("pub", "HQ318711.1_cds1"), "TSOL18 AF017788.1", "TSA-18 HQ318711.1", "see above", "")
    pp(("pub", "AF017788.1_cds1"), ("pub", "HQ318712.1_cds1"), "TSOL18 AF017788.1", "TASI18 HQ318712.1", "no number on disk", "")
    pp(("pub", "X95983.2_cds1"), ("pub", "HQ318711.1_cds1"), "TSA-18 X95983.2", "TSA-18 HQ318711.1",
       "LF19: two T. saginata TSA18 genotypes differ at 21 amino-acid positions, mainly in the FnIII exon (Gonzalez et al. 2011)",
       "config/literature_facts.tsv LF19")
    pp(("pub", "X95983.2_cds1"), ("pub", "AJ319900.1_cds1"), "TSA-18 X95983.2", "TSA-18 AJ319900.1", "LF19 (see above)",
       "config/literature_facts.tsv LF19")
    pp(("pub", "AJ319900.1_cds1"), ("pub", "HQ318711.1_cds1"), "TSA-18 AJ319900.1", "TSA-18 HQ318711.1", "LF19 (see above)",
       "config/literature_facts.tsv LF19")
    pp(("pub", "HQ318711.1_cds1"), ("pub", "HQ318712.1_cds1"), "TSA-18 HQ318711.1", "TASI18 HQ318712.1",
       "LF19: TASI18 'very similar to the T. saginata genes'", "config/literature_facts.tsv LF19")
    pp(("pub", "AY147841.1_cds1"), ("pub", "JX489220.1_cds1"), "TSOL16A AY147841.1", "TSA16 JX489220.1",
       "no identity stated in config/literature_facts.tsv", "")
    pp(("pub", "AY147841.1_cds1"), ("uni", "B3FEC0"), "TSOL16A AY147841.1", "Tm16 B3FEC0", "no number on disk", "")
    pp(("pub", "AF017788.1_cds1"), ("uni", "B3FEB8"), "TSOL18 AF017788.1", "Tm18 B3FEB8", "no number on disk", "")
    pp(("pub", "AY752889.1_cds1"), ("pub", "AF267115.1_cds1"), "Tso31a AY752889.1", "TSOL45-1A AF267115.1",
       "'Tso31 shares about 40% amino acid identity with the Tsol45 protein family' (Mayta et al. 2007)",
       "data/literature_r2/fulltext/ncbi_pmc_PMC2082053.xml")
    pp(("pub", "AF267115.1_cds1"), ("pub", "AY147845.1_cds1"), "TSOL45-1A AF267115.1", "TSA-9 AY147845.1", "no number on disk", "")
    # (ii) self-check summary
    if len(SC):
        for cls, s in SC.groupby("model_class"):
            v = pd.to_numeric(s.pct_identity_full_length, errors="coerce").dropna()
            u = pd.to_numeric(s.pct_identity_unit, errors="coerce")
            chk.append(dict(check="ii_selfcheck_tsol_gb", item=cls, n=len(s),
                            value_unit_pct=f"median {u.median():.1f}; >= 98: {int((u >= 98).sum())}/{len(u)}",
                            value_full_length_pct=(f"median {v.median():.1f}; >= 98: {int((v >= 98).sum())}/{len(v)}"
                                                   if len(v) else "NA"),
                            literature="expected ~100 where the model is unchanged (same genome, isolate-level differences "
                                       "and annotation differences only)"))
    # (iii) low identity / no clear counterpart
    core = LT[LT.block.isin(["gene", "gene_less_locus", "named_antigen_part", "published_reference"])]
    for r in core.itertuples(index=False):
        pid = pd.to_numeric(r.pct_identity_FnIII_unit, errors="coerce")
        if (pid == pid and pid < 40) or r.orthology_call != "clear_orthologue_or_clade_mate":
            alt = [x for x in str(r.counterparts_within_2pct).split(";") if x and not x.startswith(str(r.counterpart) + "(")]
            chk.append(dict(check="iii_low_identity_or_no_clear_counterpart", item=f"{r.unit_id} x {r.species}",
                            value_unit_pct=r.pct_identity_FnIII_unit,
                            literature=f"call={r.orthology_call}; counterpart={r.counterpart}; reciprocal={r.reciprocal_best}; "
                                       f"reverse_best={r.reverse_best_tsol_rows}; same_type={r.same_named_type}; "
                                       f"same_clade={r.same_stable_clade}; nearest alternatives (within 2 points)="
                                       f"{';'.join(alt) or 'none'}; best any position={r.best_any_position_per_unit}"))
    CK = pd.DataFrame(chk)
    CK.to_csv(OUT / "conservation_sanity_checks.tsv", sep="\t", index=False, na_rep="NA")

    # ---- key numbers
    mem = LT[LT.block.isin(["gene", "gene_less_locus"])]
    genes = LT[LT.block == "gene"]
    kn = []

    def K(name, value, definition, src="results/conservation/conservation_table.tsv"):
        kn.append(dict(name=KEY_PREFIX + name, value=str(value), definition=definition, source_file=src))
    n_rows = mem.unit_id.nunique()
    K("tsol_rows_compared", f"{genes.unit_id.nunique()} genes + {mem[mem.block == 'gene_less_locus'].unit_id.nunique()} gene-less loci",
      "T. solium OAF member-table rows compared (OAF_member + OAF_oncA_mixed genes; OAF loci without gene model)")
    K("oncA_like_out_of_scope", int((mt.family_class == "oncA_like").sum()), "oncA-like member-table rows not compared (out of scope)",
      rel(MT))
    clear = {}
    for tag in SP:
        s = mem[mem.species == tag]
        clear[tag] = set(s[s.orthology_call == "clear_orthologue_or_clade_mate"].unit_id)
        sg = genes[genes.species == tag]
        K(f"clear_counterpart_{tag}", f"{len(clear[tag])}/{n_rows} (genes {int((sg.orthology_call == 'clear_orthologue_or_clade_mate').sum())}/{sg.unit_id.nunique()})",
          f"T. solium OAF rows with a clear orthologue or clade-mate in {SPECIES[tag]['name']} (rule c5)")
        v = pd.to_numeric(s.pct_identity_FnIII_unit, errors="coerce").dropna()
        K(f"unit_identity_{tag}_median_iqr", f"{v.median():.1f} ({v.quantile(.25):.1f}-{v.quantile(.75):.1f}); min {v.min():.1f}, max {v.max():.1f}",
          f"identity of the compared FnIII unit (d1 for two-unit rows compared as a pair) to the counterpart in {SPECIES[tag]['name']}, all compared rows")
        rec_ = s[s.reciprocal_best == "yes"]
        K(f"reciprocal_best_{tag}", f"{len(rec_)}/{n_rows}; of the reciprocal rows without a clear call: "
          f"{int(((rec_.orthology_call != 'clear_orthologue_or_clade_mate') & rec_.orthology_call_basis.str.contains('not available')).sum())} clade test not available (no tip; "
          f"{int(((rec_.orthology_call != 'clear_orthologue_or_clade_mate') & rec_.orthology_call_basis.str.contains('not available') & (rec_.counterpart_kind == 'gene_less_locus_translation')).sum())} with a gene-less locus as counterpart), "
          f"{int(rec_.orthology_call_basis.str.contains('no common stable clade').sum())} tested and no common stable clade",
          f"T. solium OAF rows whose counterpart in {SPECIES[tag]['name']} is a reciprocal best hit (rule c1/c2)")
        K(f"counterparts_incomplete_{tag}", f"{int((s.counterpart_model_complete == 'no').sum())} no / "
          f"{int((s.counterpart_model_complete == 'yes').sum())} yes / "
          f"{int((s.counterpart_model_complete == 'locus_translation_not_gene_model').sum())} gene-less locus",
          f"completeness of the counterpart gene models in {SPECIES[tag]['name']} (rule e1), over compared rows")
        K(f"one_to_many_{tag}", int((pd.to_numeric(s.n_counterparts_within_2pct, errors='coerce') > 1).sum()),
          f"rows with > 1 member of {SPECIES[tag]['name']} within 2 identity points of the best counterpart")
    K("clear_counterpart_tsag_and_tasi", len(clear["tsag"] & clear["tasi"]), "rows with a clear orthologue / clade-mate in both T. saginata and T. asiatica")
    K("clear_counterpart_all_three", len(clear["tsag"] & clear["tasi"] & clear["tmul"]), "rows with a clear orthologue / clade-mate in T. saginata, T. asiatica and T. multiceps")
    for ant in ("TSOL18", "TSOL16A", "TSOL45-1A_d1", "TSOL45-1A_d2"):
        r = NT[NT.antigen == ant].iloc[0]
        for tag in ("tsag", "tasi", "tmul"):
            K(f"{ant}_unit_identity_{tag}", f"{r[f'{tag}_unit_identity_published_tsol_vs_counterpart']} "
              f"(counterpart {r[f'{tag}_counterpart_of_published_protein']}; n within 2 points {r[f'{tag}_n_near_identical_copies']})",
              f"identity of the {ant} unit (published T. solium protein) to its counterpart in {SPECIES[tag]['name']}",
              "results/conservation/named_antigens_conservation.tsv")
    K("thyd_oaf_loci_compared", f"{len(members['thyd'])} (without translation: {len(thyd_no_tr)})",
      "T. hydatigena OAF loci (module-10 genome-only calls) used for the presence column")
    keys = pd.DataFrame(kn)
    old = pd.read_csv(KEYS, sep="\t", dtype=str) if KEYS.exists() else pd.DataFrame(columns=["name", "value", "definition", "source_file"])
    pd.concat([old[~old.name.astype(str).str.startswith(KEY_PREFIX)], keys]).to_csv(KEYS, sep="\t", index=False)

    # ---- run.json
    inputs = [MT, MODELS_ALL, R2CAT, FEAT_ALL, FEAT_R2, LOCMEM, PFM, FN3, TIPS, SPLITS, SYN_ARR, EXTRA, PHY_UNITS, PHY_META,
              PUB_FAA, UNIPROT_FAA, GB, OG_TSV, HOG_TAENIA, LITFACTS, TSOL_LOCI_FAA, THYD_FAA, DEFS,
              ROOT / "data/proteomes/tsol_gb.longest_isoform.faa"]
    for d in SPECIES.values():
        inputs += [d["prot"], d["gene_map"], d["flagged"], d["loci_faa"], d["gff"], d["genome"], Path(str(d["genome"]) + ".fai")]
    json.dump(dict(script=rel(__file__), python=platform.python_version(), biopython=Bio.__version__, pandas=pd.__version__,
                   aligner="Bio.Align.PairwiseAligner global BLOSUM62 open %.1f extend %.1f, end gaps free" % (par["gap_open"], par["gap_extend"]),
                   parameters=par, member_table_md5_at_start=mt_md5,
                   member_table_md5_at_end=md5(MT),
                   inputs={rel(p): md5(p) for p in inputs if Path(p).exists()},
                   n_alignments_cached=len(aln.cache), n_alignments_new=aln.n_new,
                   n_members={k: len(v) for k, v in members.items()},
                   n_loci_overlapping_member_genes=n_overlap, thyd_loci_without_translation=thyd_no_tr,
                   runtime_compare_s=round(t_cmp, 1), total_s=round(time.time() - t0, 1)),
              open(OUT / "run.json", "w"), indent=1)
    write_summary(LT, WT, NT, CK, SC, keys, members, n_overlap, mt, mt_md5, thyd_no_tr)
    aln.save()
    print(f"done in {time.time() - t0:.0f} s; {aln.n_new} new alignments", file=sys.stderr)


def _num(x):
    return pd.to_numeric(x, errors="coerce")


def _dist(v):
    v = _num(v).dropna()
    if not len(v):
        return "NA"
    bins = [(0, 40), (40, 60), (60, 70), (70, 80), (80, 90), (90, 100.01)]
    b = ", ".join(f"{lo}-{min(hi, 100):.0f}: {int(((v >= lo) & (v < hi)).sum())}" for lo, hi in bins)
    return (f"median {v.median():.1f} (IQR {v.quantile(.25):.1f}-{v.quantile(.75):.1f}), range {v.min():.1f}-{v.max():.1f}, "
            f"n = {len(v)}; bins {b}")


def write_summary(LT, WT, NT, CK, SC, keys, members, n_overlap, mt, mt_md5, thyd_no_tr):
    K = dict(zip(keys.name.str.replace(KEY_PREFIX, "", regex=False), keys.value))
    mem = LT[LT.block.isin(["gene", "gene_less_locus"])]
    n_gene = mem[mem.block == "gene"].unit_id.nunique()
    n_loc = mem[mem.block == "gene_less_locus"].unit_id.nunique()
    o = []
    w = o.append
    w("# Per-member conservation of the T. solium OAF across Taenia (review point S2-19, conservation part)\n")
    w("Descriptive only: identities of each T. solium OAF member and named antigen to its nearest family member in "
      "T. saginata (tsag), T. asiatica (tasi) and T. multiceps (tmul, outgroup), and genome-only presence in "
      "T. hydatigena. No inference about cross-protection, no epitope prediction, no N-glycosylation sequon column, "
      "no ranking. All rules: `conservation_definitions.tsv` (written before computing; ids a1-g1 below).\n")
    w("## Numbers first\n")
    w(f"* **Rows compared:** {n_gene} T. solium genes (39 OAF_member + 3 OAF_oncA_mixed) and {n_loc} gene-less OAF loci "
      f"of the WBPS assembly (member table, md5 `{mt_md5}` at the start of the run), plus TsM_000501100 (3' part of the "
      f"TSO45-1 locus) and 6 published T. solium references (AF017788.1 TSOL18, AY147841.1 TSOL16A, AF267115.1 "
      f"TSOL45-1A, AF267124.1 TSO45-4, AY752889.1 Tso31a, GU338867.1 Tsol15). {K['oncA_like_out_of_scope']} oncA-like "
      f"rows are out of scope.")
    w(f"* **Candidate members per species** (genes of the frozen membership + gene-less OAF loci not overlapping a "
      f"member gene): " + "; ".join(
          f"{SPECIES[t]['name']} {len(members[t])} ({sum(m['kind'] == 'gene' for m in members[t])} genes + "
          f"{sum(m['kind'] == 'locus' for m in members[t])} gene-less loci; {n_overlap[t]} further OAF loci overlap a "
          f"member gene)" for t in SP) + f"; T. hydatigena {len(members['thyd'])} genome-only OAF loci.")
    w("* **Clear orthologue or clade-mate** (rule c5: reciprocal best AND same named type or common stable clade), "
      f"of {n_gene + n_loc} rows: T. saginata {K['clear_counterpart_tsag']}, T. asiatica {K['clear_counterpart_tasi']}, "
      f"T. multiceps {K['clear_counterpart_tmul']}; in both T. saginata and T. asiatica "
      f"{K['clear_counterpart_tsag_and_tasi']}; in all three {K['clear_counterpart_all_three']}.")
    w(f"* **Reciprocal best counterpart** (c1/c2): T. saginata {K['reciprocal_best_tsag']}; T. asiatica "
      f"{K['reciprocal_best_tasi']}; T. multiceps {K['reciprocal_best_tmul']}. Most 'no_clear_counterpart' calls "
      f"with a reciprocal best hit are untestable rather than negative: the counterpart is a gene-less locus "
      f"(not in the tree) or one of the two units is not a tip; column `orthology_call_basis` gives the reason per row.")
    w("* **Unit identity to the counterpart** (compared unit; d1 for rows compared as a pair):")
    for t in SP:
        w(f"  * {SPECIES[t]['name']}: {_dist(mem[mem.species == t].pct_identity_FnIII_unit)}")
    w(f"  * T. hydatigena (genome-only locus translations): {_dist(WT[WT.block.isin(['gene', 'gene_less_locus'])].thyd_pct_identity_unit)}. "
      "These values are lower than for T. multiceps; module 10's own miniprot identities of the T. hydatigena loci "
      "to their best family query are in the same range (median 0.52, results/antigen_family/"
      "extra_species_family_calls.tsv), and 464 of the 715 locus translations lack a start Met; no interpretation is "
      "attached.")
    w("* **Full-length identity** (only rows with a complete T. solium protein): " + "; ".join(
        f"{SPECIES[t]['name']} {_dist(mem[mem.species == t].pct_identity_full_length)}" for t in SP))
    w("* **Counterpart completeness** (rule e1; gene models only): " + "; ".join(
        f"{SPECIES[t]['name']} {K[f'counterparts_incomplete_{t}']}" for t in SP) + ".")
    w("* **One-to-many** (> 1 member within 2 identity points of the best): " + "; ".join(
        f"{SPECIES[t]['name']} {K[f'one_to_many_{t}']} rows" for t in SP) + ". Largest: " + "; ".join(
        f"{r.unit_id} x {r.species} {r.n_counterparts_within_2pct}" for r in
        mem.assign(n=_num(mem.n_counterparts_within_2pct)).sort_values("n", ascending=False).head(6).itertuples()) + ".")
    w("\n## Named antigens (`named_antigens_conservation.tsv`)\n")
    w("Unit identity = the published T. solium protein's FnIII unit vs its counterpart (pair mean with d1/d2 for "
      "two-unit antigens; TSOL45-1A d1 and d2 are the two units of the pair counterpart); 'model' = the T. solium genome "
      "model vs the same species' counterpart; 'pub-vs-pub' = published T. solium protein vs the published homologue "
      "(full length); 'genome counterpart = published homologue?' = full-length identity of the counterpart to the "
      "homologue and the species' best genome match of the homologue.\n")
    w("Only the first published homologue per species is shown here (all records: the TSV). Model-vs-model numbers "
      "use the genome model's own counterpart, named when it differs from the published protein's counterpart.\n")
    w("| antigen | species | counterpart (n within 2 points) | unit identity: published / model | full length: published / model | counterpart complete | call | first published homologue: pub-vs-pub full | counterpart vs that homologue | homologue's best genome match |")
    w("|---|---|---|---|---|---|---|---|---|---|")

    def md(x):
        return str(x).replace("|", "\\|")

    def first(x):
        x = str(x)
        return x.split("; ")[0] if x not in ("NA", "nan") else "NA"
    for r in NT.to_dict("records"):
        for t in SP:
            cp, cm = r[f"{t}_counterpart_of_published_protein"], r[f"{t}_counterpart_of_genome_model"]
            mu = str(r[f"{t}_unit_identity_model_vs_model"]).replace("T. solium model unit ", "model unit ")
            if cm != cp:
                mu += f" vs {cm}"
            w(f"| {r['antigen']} | {t} | {md(cp)} ({r[f'{t}_n_near_identical_copies']}) | "
              f"{r[f'{t}_unit_identity_published_tsol_vs_counterpart']} / {md(mu)} | "
              f"{r[f'{t}_full_identity_published_tsol_vs_counterpart']} / {r[f'{t}_full_identity_model_vs_model']} | "
              f"{r[f'{t}_counterpart_complete']} | {r[f'{t}_orthology_call']} | {md(first(r[f'{t}_full_identity_published_vs_published']))} | "
              f"{md(first(r[f'{t}_counterpart_vs_published_homologue_full']))} | {md(first(r[f'{t}_best_genome_match_of_published_homologue_full']))} |")
    w("\nT. hydatigena (genome-only, best locus by unit identity): " + "; ".join(
        f"{r['antigen']} {r['thyd_best_locus']} {r['thyd_pct_identity_unit']}" for r in NT.to_dict("records")) + ".\n")
    w("## Sanity checks (`conservation_sanity_checks.tsv`)\n")
    for r in CK[CK.check == "i_published_vs_published"].itertuples():
        w(f"* (i) {r.item}: full length {r.value_full_length_pct}, unit {r.value_unit_pct}, differing positions "
          f"{r.n_differing_positions_same_length}; literature: {r.literature}")
    for r in CK[CK.check == "ii_selfcheck_tsol_gb"].itertuples():
        w(f"* (ii) self-check against the GenBank (Mexico) annotation of T. solium, {r.item} (n = {int(r.n)}): unit "
          f"{r.value_unit_pct}; full length {r.value_full_length_pct}. Rows below 98 % are model-extent differences or "
          f"WBPS members whose GenBank gene is not an OAF member (`conservation_selfcheck_tsol_gb.tsv`).")
    if len(SC):
        bad = SC[(_num(SC.pct_identity_unit) < 98) | (_num(SC.pct_identity_full_length) < 98)]
        w("  Rows below 98 %: " + "; ".join(
            f"{r.unit_id} ({r.model_class}; unit {r.pct_identity_unit}, full {r.pct_identity_full_length}, coverage "
            f"WBPS/GenBank {r.full_coverage_tsol}/{r.full_coverage_gb}; {r.tsol_gb_counterpart})" for r in bad.itertuples()) + ".")
    n3 = int((CK.check == "iii_low_identity_or_no_clear_counterpart").sum())
    low = LT[_num(LT.pct_identity_FnIII_unit) < 40]
    w(f"* (iii) {n3} row x species pairs with unit identity < 40 % or no clear counterpart are listed with the nearest "
      f"alternatives; < 40 %: " + ("; ".join(f"{r.unit_id} x {r.species} {r.pct_identity_FnIII_unit} ({r.counterpart})"
                                            for r in low.itertuples()) or "none") + ".\n")
    w("## Definitions (short; full text in `conservation_definitions.tsv`)\n")
    w("* Protein of a T. solium row: the protein of its `r2_model` (models_all / r2_model_catalogue, as e04/e12); FnIII "
      "units from the module-10 classifier on that model; fallback for translations with internal stops (L100, L112, "
      "L127, L130): the module-10 locus translation. Full-length identity only for complete_protein rows (a7).")
    w("* Defining units = OAF-class units; two-unit rows are compared d1 with d1 and d2 with d2 (order-preserving pair; "
      "each identity within 15 points of that unit's best hit anywhere), otherwise on one unit (flag "
      "no_two_unit_counterpart) (b1-b5).")
    w("* Identity: Biopython PairwiseAligner global, BLOSUM62, gap 10/0.5, free end gaps; identical pairs / columns "
      "between the first and last aligned residue pair (internal gaps counted); coverage reported per sequence (f1). "
      "Eligible unit pair: >= 70 % of the shorter and >= 50 % of the longer unit in the aligned region (b5).")
    w("* Counterpart = highest unit identity (ties: score, gene model before locus). clear_orthologue_or_clade_mate = "
      "reciprocal best (same gene group counts) AND (same named type OR common stable split of the round-1 tree) (c1-c5). "
      "One-to-many = members within 2 points (d1). Complete = start Met, stop codon, no internal stop / X, defining "
      "unit HMM coverage >= 0.90, no module-10 merged/split/fragment/truncation flag, not within 100 bp of a contig end "
      "(e1).\n")
    w("## Table caption (for the supplement)\n")
    w("Per-member conservation of the T. solium FnIII-like oncosphere-antigen family (OAF) in T. saginata, "
      "T. asiatica and T. multiceps, with genome-only presence in T. hydatigena. For each T. solium member (final "
      "round-2 model, or locus translation for loci without a gene model) and each named antigen, the counterpart is "
      "the family member of the other species with the highest global amino-acid identity over the defining FnIII "
      "unit(s) (two-unit proteins compared d1 with d1 and d2 with d2); 'clear orthologue or clade-mate' requires a "
      "reciprocal best hit and the same named type or a common stable clade of the family tree. Sequences from "
      "collapsed loci are consensus sequences of copies; 'nearest locus' is one-to-many in arrays (column "
      "n_counterparts_within_2pct); identities are from assembled gene models or locus translations, not from the "
      "copies themselves; T. hydatigena values are from unannotated genome locus translations. The table is "
      "descriptive and carries no inference about cross-protection.\n")
    w("## Limitations\n")
    w("* Identities are between assembled consensus sequences: in collapsed T. solium loci (TSOL18, TSOL16, TSO45-1, "
      "TSO45-4 and others, column tsol_locus_collapsed) and in the arrays of the other species, the copies may differ "
      "from the model; no read-level copy sequences were used.")
    w("* Gene-less loci (other species) are miniprot / ORF translations: often without a start Met or with frameshifts, "
      "never in the tree; rows whose counterpart is such a locus cannot pass the clade test and pass rule c5 only "
      "through a shared named type.")
    w("* Named types are similarity labels (module 10), and most OAF members are divergent_unnamed; the clade test uses "
      "the round-1 tree (short, saturated alignment) and is available only for units that are tips.")
    w("* The pairing is by identity of one or two ~97-residue units; reciprocal-best ties within arrays are counted as "
      "reciprocal, so 'clear' calls in arrays are one-to-many by construction.")
    w("* Published homologues of T. asiatica exist only for the 18-kDa type (TASI18); T. asiatica 16K and 45W and all "
      "Tso31 / Tsol15 homologues have no published sequence. TSO45-4 has no designated homologue; the nearest published "
      "45W-type records are listed and labelled as such. The T. multiceps '45m oncosphere protein' (E4W679) is named as "
      "in UniProt and is not in the curated synonym table.")
    w(f"* T. hydatigena: {len(members['thyd'])} OAF loci (2-3 times the other Taenia; haplotig duplication not tested by "
      f"module 10), translations from module-10 miniprot / ORF calls ({len(thyd_no_tr)} without translation); no named "
      "types were assigned to these loci, so presence is by unit identity only.")
    w("\n## Not done\n")
    w("* No new genome-wide search (all loci are module-10 calls); no structure, epitope, sequon or selection analysis; "
      "no statement on cross-protection; no read-level (copy-resolved) comparison; T. pisiformis and T. crassiceps not "
      "tabulated.\n")
    w("## Files\n")
    w("`conservation_definitions.tsv` (rules, written first), `conservation_table.tsv` (long: row x species), "
      "`conservation_table_wide.tsv` (one row per T. solium row; vaccine-antigen unit identities; T. hydatigena), "
      "`named_antigens_conservation.tsv`, `conservation_sanity_checks.tsv`, `conservation_selfcheck_tsol_gb.tsv`, "
      "`run.json` (input md5, versions, member-table md5 at start and end); key numbers: rows `taenia_cons_*` of "
      "`r2_key_numbers.tsv`. Work files: `data/conservation/taenia/` (alignment cache).\n")
    w("Re-run (repository root, env adhesome, 1 thread, ~20 s without cache):\n")
    w("    python3 workflow/17_conservation/20_conservation_definitions.py")
    w("    nice -n 10 python3 workflow/17_conservation/21_taenia_conservation.py")
    w("    python3 -m pytest -q workflow/17_conservation/tests/test_conservation.py\n")
    (OUT / "SUMMARY.md").write_text("\n".join(o) + "\n")


if __name__ == "__main__":
    main()
