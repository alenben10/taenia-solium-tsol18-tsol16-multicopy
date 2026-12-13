"""Shared helpers for the round-1 recall / absence scripts (32-38) of module 10.

Imported by path (file name starts with a digit):
    sys.path.insert(0, str(Path(__file__).resolve().parent)); C = importlib.import_module("39_r1_common")

Contents: FASTA / HMMER table I/O, niced shell calls, fixed search settings, type and genus
definitions, the LG substitution model (PAML lg.dat) with discrete-gamma rates, maximum-
likelihood pairwise distances and pairwise alignment identity.
"""
import collections, subprocess
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PROF = ROOT / "data/antigen_family/profiles"
SRCH = ROOT / "data/antigen_family/search"
RES = ROOT / "results/antigen_family"
RW = ROOT / "data/antigen_family/r1_recall"

# ---- member lists used for recall --------------------------------------------------------------
# Default: the round-0 member lists the calibration was designed on (snapshot taken before the round-1
# domain-level rule replaced results/antigen_family/proteome_*.tsv). Override with environment variables
# OAF_MEMBERS / OAF_ONCA_LIKE / OAF_LOCI to recompute recall for another membership; the type of a member
# is the subfamily of its best core seed (round-0 schema) or, for the round-1 schema, of its best
# full-length HMM (column full_hmm_best).
import os
import sys  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)
R0 = ROOT / "data/antigen_family/round0_snapshot/results_antigen_family"
MEMBERS = Path(os.environ.get("OAF_MEMBERS", R0 / "proteome_family_members.tsv"))
ONCA_LIKE = Path(os.environ.get("OAF_ONCA_LIKE", R0 / "proteome_oncA_like.tsv"))
LOCI = Path(os.environ.get("OAF_LOCI", R0 / "family_loci.tsv"))


def member_type(df):
    """type label of member rows (round-0 or round-1 schema)"""
    if "best_core_hit" in df:
        return df.best_core_hit.str.split("|").str[1].map(SUB2TYPE)
    return df.full_hmm_best.map(SUB2TYPE)


# ---- fixed search settings (documented in docs/r1_recall_absence.md) -------------------------
# E-values are normalised to a fixed database size so that they are comparable between
# proteomes, genomes and the small calibration sets: Z = 12,000 sequences (median taeniid
# proteome is 12,356 proteins), so "E <= 1e-5" approximates the production rule on a taeniid
# proteome. Bit scores are the primary quantity everywhere.
Z = 12000
HMMSEARCH = f"hmmsearch --cpu 0 -Z {Z} --domZ {Z}"
PHMMER = f"phmmer --cpu 0 -Z {Z} --domZ {Z}"
BIT_GRID = [10, 15, 20, 25, 30, 40, 50]
PROD_E = 1e-5
SEED = 20261211

# ---- types and genera ---------------------------------------------------------------------------
TYPES = collections.OrderedDict([
    ("18K", ["OAF18"]), ("16K", ["OAF16"]), ("45W_Tso31", ["OAF45W", "OAF31"]),
    ("EG95", ["OAF95"]), ("oncB", ["OAFhtB"]), ("oncA", ["OAFhtA"])])
SUB2TYPE = {s: t for t, v in TYPES.items() for s in v}
CORE_SUBS = ["OAF18", "OAF16", "OAF45W", "OAF31", "OAF95", "OAFhtB"]
ALL_SUBS = CORE_SUBS + ["OAFhtA"]
GENERA = ["Taenia", "Echinococcus", "Hydatigera"]
TAG2GENUS = {"tsol_wbps": "Taenia", "tsol_gb": "Taenia", "tsag": "Taenia", "tasi": "Taenia", "tmul": "Taenia",
             "tsol_mex": "Taenia", "tsol_hua": "Taenia", "tsol_pun": "Taenia",
             "emul": "Echinococcus", "egra": "Echinococcus", "htae": "Hydatigera",
             "hmic": "Hymenolepis", "mcor": "Mesocestoides", "ssol": "Schistocephalus",
             "sman": "Schistosoma", "smed": "Schmidtea", "mlig": "Macrostomum", "hsap": "Homo", "sscr": "Sus"}


def sh(cmd, quiet=False):
    """run a shell command at nice 10 (bash, -o pipefail)"""
    subprocess.run(f"set -o pipefail; nice -n 10 {cmd}", shell=True, check=True, executable="/bin/bash",
                   stdout=subprocess.DEVNULL if quiet else None)


def read_fasta(p):
    d, n = collections.OrderedDict(), None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return collections.OrderedDict((k, "".join(v)) for k, v in d.items())


def write_fasta(d, p):
    with open(p, "w") as f:
        for k, s in d.items():
            f.write(f">{k}\n{s}\n")


def domtbl(p):
    """hmmsearch --domtblout -> list of dicts"""
    rows = []
    for l in open(p):
        if l.startswith("#"):
            continue
        x = l.split()
        rows.append(dict(target=x[0], tlen=int(x[2]), model=x[3], qlen=int(x[5]), E=float(x[6]), bits=float(x[7]),
                         dom_i=int(x[9]), dom_n=int(x[10]), iE=float(x[12]), dbits=float(x[13]),
                         hmm_from=int(x[15]), hmm_to=int(x[16]), ali_from=int(x[17]), ali_to=int(x[18]),
                         env_from=int(x[19]), env_to=int(x[20])))
    return rows


def tblout(p):
    """hmmsearch/phmmer --tblout -> list of dicts (target, query, E, bits)"""
    rows = []
    for l in open(p):
        if l.startswith("#"):
            continue
        x = l.split()
        rows.append(dict(target=x[0], query=x[2], E=float(x[4]), bits=float(x[5])))
    return rows


# ---- LG model --------------------------------------------------------------------------------------
AA = "ARNDCQEGHILKMFPSTWYV"
LG_DAT = Path(os.path.join(_ap.env_prefix("adhesome-antigen"), "dat/lg.dat"))  # PAML 4.10.7 copy of LG (Le & Gascuel 2008)


class LG:
    def __init__(self, alpha=1.0, ncat=4, path=LG_DAT):
        nums = []
        for l in open(path):
            for t in l.split():
                try:
                    nums.append(float(t))
                except ValueError:
                    pass
        S = np.zeros((20, 20)); k = 0
        for i in range(1, 20):
            for j in range(i):
                S[i, j] = S[j, i] = nums[k]; k += 1
        pi = np.array(nums[190:210]); pi /= pi.sum()
        Q = S * pi[None, :]
        np.fill_diagonal(Q, -Q.sum(axis=1))
        Q /= -(pi * np.diag(Q)).sum()  # 1 expected substitution per site per unit time
        self.pi, self.Q = pi, Q
        # symmetrised eigendecomposition (reversible model)
        sq = np.sqrt(pi)
        B = (sq[:, None] * Q) / sq[None, :]
        w, U = np.linalg.eigh((B + B.T) / 2)
        self.w, self.Uleft, self.Uright = w, U / sq[:, None], (U * sq[:, None]).T
        self.alpha, self.ncat = alpha, ncat
        self.rates = discrete_gamma(alpha, ncat) if alpha else np.array([1.0])

    def P(self, t):
        return np.clip((self.Uleft * np.exp(self.w * t)[None, :]) @ self.Uright, 0, None)

    def Pg(self, t):
        return sum(self.P(t * r) for r in self.rates) / len(self.rates)

    def expected_identity(self, t):
        return float((self.pi * np.diag(self.Pg(t))).sum())

    def ml_distance(self, a, b, tmax=10.0):
        """ML distance between two aligned sequences (gap columns / non-standard residues skipped).
        Returns (d, n_sites); d = tmax means saturated."""
        idx = {c: i for i, c in enumerate(AA)}
        N = np.zeros((20, 20))
        n = 0
        for x, y in zip(a, b):
            if x in idx and y in idx:
                N[idx[x], idx[y]] += 1; n += 1
        if n == 0:
            return float("nan"), 0
        from scipy.optimize import minimize_scalar
        f = lambda t: -(N * np.log(np.maximum(self.Pg(t), 1e-300))).sum()
        r = minimize_scalar(f, bounds=(1e-5, tmax), method="bounded", options=dict(xatol=1e-4))
        return float(r.x), n


def discrete_gamma(alpha, ncat):
    """mean rates of ncat equal-probability gamma categories (Yang 1994), mean 1"""
    from scipy.stats import gamma
    from scipy.special import gammainc
    q = gamma.ppf(np.linspace(0, 1, ncat + 1), a=alpha, scale=1 / alpha)
    q[-1] = np.inf
    cdf1 = gammainc(alpha + 1, q * alpha)
    r = (cdf1[1:] - cdf1[:-1]) * ncat
    return r / r.mean()


# ---- pairwise alignment ------------------------------------------------------------------------------
_ALN = None


def aligner():
    global _ALN
    if _ALN is None:
        from Bio import Align
        from Bio.Align import substitution_matrices
        a = Align.PairwiseAligner()
        a.substitution_matrix = substitution_matrices.load("BLOSUM62")
        a.open_gap_score, a.extend_gap_score = -11, -1
        a.mode = "global"
        a.end_gap_score = 0  # free end gaps (semi-global): units/proteins of different extent
        _ALN = a
    return _ALN


def clean(s):
    return "".join(c if c in AA else "X" for c in s.upper().rstrip("*"))


def pair_aln(a, b):
    """semi-global BLOSUM62 alignment -> (aligned a, aligned b, identity over aligned columns,
    aligned columns, coverage of the shorter sequence)"""
    A = aligner()
    a, b = clean(a), clean(b)
    aln = A.align(a, b)[0]
    sa, sb = aln[0], aln[1]
    cols = [(x, y) for x, y in zip(sa, sb) if x != "-" and y != "-"]
    n = len(cols)
    ident = sum(1 for x, y in cols if x == y and x != "X")
    return sa, sb, (ident / n if n else 0.0), n, (n / min(len(a), len(b)) if min(len(a), len(b)) else 0.0)


def aln_score(a, b):
    return aligner().score(clean(a), clean(b))
