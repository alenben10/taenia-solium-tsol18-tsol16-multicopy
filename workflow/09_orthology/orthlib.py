"""Shared definitions for workflow/09_orthology."""
import gzip
import re
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
OF_DIR = REPO / "data/orthology/orthofinder/run/Results_ultrasens"
RES = REPO / "results/orthology"

SPECIES = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra",
           "hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]
LABEL = {"tsol_wbps": "T. solium", "tsag": "T. saginata", "tasi": "T. asiatica",
         "tmul": "T. multiceps", "htae": "H. taeniaeformis", "emul": "E. multilocularis",
         "egra": "E. granulosus", "hmic": "H. microstoma", "mcor": "M. corti",
         "sman": "S. mansoni", "smed": "S. mediterranea", "mlig": "M. lignano",
         "hsap": "H. sapiens", "sscr": "S. scrofa"}

# nested clades used for phyletic classes (each includes the previous one)
TAENIA = ["tsol_wbps", "tsag", "tasi", "tmul"]
TAENIIDAE = TAENIA + ["htae", "emul", "egra"]
CESTODA = TAENIIDAE + ["hmic", "mcor"]
NEODERMATA = CESTODA + ["sman"]
PLATYHELMINTHES = NEODERMATA + ["smed", "mlig"]
HOSTS = ["hsap", "sscr"]
CLADES = [  # (class name, clade species)
    ("Tsolium_specific", ["tsol_wbps"]),
    ("Taenia_specific", TAENIA),
    ("taeniid_specific", TAENIIDAE),
    ("cestode_specific", CESTODA),
    ("Neodermata_specific", NEODERMATA),
    ("flatworm_specific", PLATYHELMINTHES),
]
CLASS_ORDER = [c for c, _ in CLADES] + ["shared_with_hosts_patchy", "widespread"]

# reference (non-taeniid) flatworms for expansion baselines; mlig excluded (redundant,
# partly polyploid annotation inflates copy numbers)
REF_FLATWORMS = ["hmic", "mcor", "sman", "smed"]

# accepted topology (rooted on the vertebrate hosts). Within-Taeniidae and the position of
# Mesocestoides relative to Hymenolepis are the parts that are not settled; compare.
EXPECTED_TREE = ("((hsap,sscr),(mlig,(smed,(sman,(mcor,(hmic,(htae,((egra,emul),"
                 "(tmul,(tsol_wbps,(tsag,tasi)))))))))));")
# splits regarded as settled (checked against the inferred tree); others are reported only
SETTLED_CLADES = {
    "hosts": {"hsap", "sscr"},
    "Platyhelminthes": set(PLATYHELMINTHES),
    "Rhabditophora_minus_Macrostomorpha": set(NEODERMATA) | {"smed"},
    "Neodermata": set(NEODERMATA),
    "Cestoda(Cyclophyllidea)": set(CESTODA),
    "Taeniidae": set(TAENIIDAE),
    "Echinococcus": {"egra", "emul"},
    "Taenia": set(TAENIA),
    "T.saginata+T.asiatica": {"tsag", "tasi"},
}
UNSETTLED_NOTE = ("Branching order within Taeniidae (Hydatigera vs Echinococcus vs Taenia), the "
                  "position of T. solium within Taenia and of Mesocestoides vs Hymenolepis are "
                  "not settled in the literature and are reported, not imposed.")

ANTIGEN_GENES = {  # probable WBPS ids (brief)
    "TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16",
    "TsM_000794200": "TSO45 family", "TsM_001089600": "TSO45 family",
    "TsM_001089500": "TSO45 family", "TsM_000203200": "Tso31",
}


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


def tsol_gene_order():
    """gene_id, contig, start, end, strand, rank (order on contig) from the WBPS19 GFF3"""
    gff = REPO / ("data/annotation/raw/wbps/taenia_solium.PRJNA170813/"
                  "taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz")
    rows = []
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            m = re.search(r"ID=gene:([^;]+)", f[8])
            if m:
                rows.append((m.group(1), f[0], int(f[3]), int(f[4]), f[6]))
    d = pd.DataFrame(rows, columns=["gene_id", "contig", "start", "end", "strand"])
    d = d.sort_values(["contig", "start"]).reset_index(drop=True)
    d["rank"] = d.groupby("contig").cumcount()
    return d


def adhesion_families():
    fam = pd.read_csv(REPO / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
    fam["precedence"] = fam.precedence.astype(int)
    return fam


SPECIFIC_FAMILIES = {"protocadherin", "cadherin", "integrin", "adhesion_gpcr", "icam", "claudin",
                     "laminin", "fibronectin_matrix", "aggrecan_link", "galectin", "collagen",
                     "vinculin_talin", "taeniid_onco_antigen"}


def pfam_membership(tag):
    """Per-gene adhesion-family membership from the Pfam GA scans (b_route=yes families).

    Returns DataFrame gene_id, families (';'-sorted by precedence), primary_family.
    Replace with load_adhesome_table() once results/adhesome/tsol_adhesome_genes.tsv exists.
    """
    fam = adhesion_families()
    fam = fam[fam.b_route == "yes"]
    acc2fam = {}
    for _, r in fam.iterrows():
        for a in r.pfam_accessions.split(";"):
            if a:
                acc2fam.setdefault(a, []).append((r.precedence, r.family_id))
    p = pd.read_csv(REPO / f"results/domains/{tag}.pfam.tsv", sep="\t",
                    usecols=["gene_id", "pfam_acc"], dtype=str)
    p = p[p.pfam_acc.isin(acc2fam)]
    out = {}
    for g, accs in p.groupby("gene_id").pfam_acc:
        fs = sorted({x for a in accs for x in acc2fam[a]})
        out[g] = [f for _, f in fs]
    d = pd.DataFrame({"gene_id": list(out), "families": [";".join(v) for v in out.values()],
                      "primary_family": [v[0] for v in out.values()]})
    return d


def load_adhesome_table(path=REPO / "results/adhesome/tsol_adhesome_genes.tsv"):
    """Swap-in hook for the final domain-defined adhesome table (other agent's output).

    Expects a gene_id column (WBPS TsM_ id) and one of primary_family / family_id / family;
    an optional `families` column (';'-separated) is used for multi-family membership.
    """
    d = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    gcol = next(c for c in ("gene_id", "wbps_gene", "gene") if c in d.columns)
    fcol = next(c for c in ("primary_family", "family_id", "family") if c in d.columns)
    d = d.rename(columns={gcol: "gene_id", fcol: "primary_family"})
    if "families" not in d.columns:
        d["families"] = d.primary_family
    return d[["gene_id", "families", "primary_family"]].drop_duplicates("gene_id")
