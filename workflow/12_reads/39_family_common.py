"""Shared paths and helpers for the read-backed variant analysis at the antigen-family loci
(agent C2; scripts 30-39 of workflow/12_reads).  Imported by the other 3x scripts via importlib.

Coordinates: everything in this module is 1-based inclusive (GFF style) unless a name ends in 0
(0-based, half-open, BED style).  Locus keys are the curated locus ids of
results/antigen_family/family_loci.tsv ("tsol_wbps:L050") and WBPS gene ids for oncA-like genes
("TsM_000905300"); every output table also carries WBPS contig + position so it can be re-joined if
family membership changes.
"""
from __future__ import annotations

import gzip
import importlib.util
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
_es = importlib.util.spec_from_file_location("_env", Path(__file__).with_name("_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)  # ENVBIN; override: ADHESOME_READS_BIN
ENVBIN = _env.ENVBIN  # override: ADHESOME_READS_BIN
PY = f"{ENVBIN}/python"
REF = ROOT / "data/reads/ref/tsol_wbps_mt.fa"
BAMDIR = ROOT / "data/reads/bam"
FAMBAMDIR = ROOT / "data/reads/bam_family"
VARDIR = ROOT / "data/reads/variants/family"
RES = ROOT / "results/read_based"
# Label of the per-site counts of the round-1 variant tables written by 32 / 33 (and rebuilt by 56): final integration,
# 2026-12-13 (one canonical count per quantity: workflow/12_reads/93_variant_count_reconciliation.py).
R1_COUNT_DEFINITION = (
    "fragments by the round-1 rule of 32_classify_sites.py / 33_summaries.py on the family BAMs (data/reads/bam_family/): "
    "columns *_q0 = MAPQ >= 0, *_q20 = MAPQ >= 20 (q = MAPQ, NOT base quality); base quality >= 20 on the best-quality "
    "record of the fragment (mates that disagree at equal quality dropped); duplicate-flagged records dropped record by "
    "record; supplementary alignments INCLUDED. NOT the canonical count of the published diagnostic sites "
    "(r2_variant_counts_summary.tsv; definition r2_variant_count_definition.tsv; differences "
    "r2_variant_count_reconciliation.tsv)")
# class_note of shared PSV candidates: round-1 text ended in a retired phrase (orchestrator ruling 5 / 12)
PSV_SHARED_NOTE_R1 = "PSV candidate shared by all three Illumina runs (Mexico + Peru): collapsed paralogue, not an allele"
PSV_SHARED_NOTE = ("PSV candidate shared by all three Illumina runs (Mexico + Peru): collapsed paralogue (a difference "
                   "between copies of the collapsed locus in these genotypes)")
FAMILY_LOCI = ROOT / "results/antigen_family/family_loci.tsv"
CURATED_GFF = ROOT / "results/antigen_family/tsol_curated.gff3"
CURATED_FAA = ROOT / "results/antigen_family/tsol_curated.faa"
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(ROOT / "workflow" / "lib"))
import family_membership as fm  # noqa: E402  (frozen family membership, S3-04)
WBPS_GFF = ROOT / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
WBPS_PROT = ROOT / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.protein.fa.gz"
TARGETS = RES / "targets.tsv"
DEPTH_TABLE = RES / "locus_depth_copy_number.tsv"

ILLUMINA = ["SRR524725", "SRR646564", "SRR650708"]
R454 = ["SRR522868", "SRR522869", "SRR644531"]
ZAMBIA = ["SRR14668031"]
RUNS = ILLUMINA + R454 + ZAMBIA
RUN_LABEL = {
    "SRR524725": "Mexico TsM (GA IIx PE 2x74)",
    "SRR646564": "Peru (specimen contested), HiSeq PE",
    "SRR650708": "Peru (specimen contested), HiSeq mate-pair",
    "SRR522868": "Mexico TsM 454 GS20 (~104 bp)",
    "SRR522869": "Mexico TsM 454 Titanium (~440 bp)",
    "SRR644531": "Peru 454 (human-derived proglottid?)",
    "SRR14668031": "Zambia MiSeq (0.43x)",
}
RUN_ORIGIN = {"SRR524725": "Mexico", "SRR522868": "Mexico", "SRR522869": "Mexico",
              "SRR646564": "Peru", "SRR650708": "Peru", "SRR644531": "Peru", "SRR14668031": "Zambia"}

# named antigens (curated locus -> label); TSO45-type = OAF45W named subfamily loci
NAMED = {
    "tsol_wbps:L050": "TSOL18",
    "tsol_wbps:L079": "TSOL16",
    "tsol_wbps:L012": "Tso31",
    "tsol_wbps:L013": "Tso31-like",
    "tsol_wbps:L111": "Tso31-like",
    "tsol_wbps:L011": "TSO45-type",
    "tsol_wbps:L014": "TSO45-type",
    "tsol_wbps:L047": "TSO45-type",
    "tsol_wbps:L119": "TSO45-type",
    "tsol_wbps:O185": "TSO45-type",
}
WHOLE_CONTIGS = ["pathogen_TSM_contig_01408", "pathogen_TSM_contig_02541",
                 "pathogen_TSM_contig_00794", "pathogen_TSM_contig_01377"]

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for x in _b:
    for y in _b:
        for z in _b:
            CODON[x + y + z] = _aa[_i]
            _i += 1


def translate(s: str) -> str:
    s = s.upper()
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def read_fasta(path) -> dict:
    op = gzip.open if str(path).endswith(".gz") else open
    out, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


def load_family_loci() -> pd.DataFrame:
    d = pd.read_csv(FAMILY_LOCI, sep="\t")
    d = d[d.assembly_tag == "tsol_wbps"].copy()
    return d


def parse_exons(s: str):
    out = []
    for part in str(s).split(","):
        a, b = part.split("-")
        out.append((int(a), int(b)))
    return sorted(out)


def wbps_gene_models(gene_ids) -> dict:
    """gene -> dict(contig, strand, cds=[(s,e)...] 1-based, phase of first CDS in transcription order)."""
    want = set(gene_ids)
    out = {}
    with gzip.open(WBPS_GFF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] == "gene":
                m = re.search(r"ID=gene:([^;]+)", f[8])
                if m and m.group(1) in want:
                    out.setdefault(m.group(1), dict(contig=f[0], strand=f[6], gene_start=int(f[3]),
                                                    gene_end=int(f[4]), cds=[], phases=[]))
            elif f[2] == "CDS":
                m = re.search(r"Parent=transcript:([^;]+)", f[8])
                if m and m.group(1) in want:
                    g = out.setdefault(m.group(1), dict(contig=f[0], strand=f[6], cds=[], phases=[]))
                    g["cds"].append((int(f[3]), int(f[4])))
                    g["phases"].append((int(f[3]), int(f[7])))
    for g in out.values():
        g["cds"].sort()
    return out


def onca_genes() -> pd.DataFrame:
    """Union of the current oncA-like list (proteome_oncA_like.tsv, tag tsol_wbps) and the list used
    for the depth targets (targets.tsv class oncA_like); flags say which list a gene is on."""
    cur = fm.onca_like_frame()
    cur = cur[cur.tag == "tsol_wbps"]
    cur_ids = list(cur.gene_id)
    t = pd.read_csv(TARGETS, sep="\t", usecols=["target_id", "class", "parent", "feature_type"])
    old_ids = sorted(set(t[(t["class"] == "oncA_like") & (t.feature_type == "gene_span")].parent))
    ids = sorted(set(cur_ids) | set(old_ids))
    models = wbps_gene_models(ids)
    rows = []
    for g in ids:
        m = models[g]
        r = cur[cur.gene_id == g]
        rows.append(dict(locus=g, contig=m["contig"], start=min(a for a, b in m["cds"]),
                         end=max(b for a, b in m["cds"]), strand=m["strand"],
                         exons=",".join(f"{a}-{b}" for a, b in m["cds"]),
                         in_current_oncA_list=g in cur_ids, in_depth_targets=g in old_ids,
                         family_class=r.family_class.iloc[0] if len(r) else "not_in_current_list",
                         units=r.units.iloc[0] if len(r) else "",
                         sp_deepsig=r.signal_peptide_deepsig.iloc[0] if len(r) else ""))
    return pd.DataFrame(rows)


def all_loci() -> pd.DataFrame:
    """One row per family / oncA-like locus on the WBPS assembly with uniform columns."""
    fl = load_family_loci()
    a = pd.DataFrame(dict(locus=fl.locus, kind="OAF_locus", contig=fl.contig, start=fl.start, end=fl.end,
                          strand=fl.strand, exons=fl.exons, subfamily=fl.subfamily,
                          completeness=fl.completeness, in_final_OAF_set=fl.in_final_OAF_set,
                          named_antigen=fl.locus.map(NAMED).fillna("")))
    o = onca_genes()
    b = pd.DataFrame(dict(locus=o.locus, kind="oncA_like_gene", contig=o.contig, start=o.start, end=o.end,
                          strand=o.strand, exons=o.exons, subfamily="oncA_like:" + o.family_class.astype(str),
                          completeness="WBPS_model", in_final_OAF_set=False, named_antigen=""))
    b["in_current_oncA_list"] = o.in_current_oncA_list.values
    a["in_current_oncA_list"] = False
    return pd.concat([a, b], ignore_index=True)


def merge_intervals(iv):
    iv = sorted(iv)
    out = []
    for c, s, e, n in iv:
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
            out[-1][3] = out[-1][3] + "," + n if n not in out[-1][3].split(",") else out[-1][3]
        else:
            out.append([c, s, e, n])
    return out


def fai_lengths(path=None) -> dict:
    path = path or str(REF) + ".fai"
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(path)}


# ---------------------------------------------------------------------------------------------
# Published sequences: align T. solium GenBank records / CDS to the named-antigen contigs and
# return, per alignment, a map reference position (1-based) -> published base ('-' = deleted in the
# published sequence).  Insertions in the published sequence are recorded at the preceding reference
# position as '+SEQ'.
# ---------------------------------------------------------------------------------------------
PUB_TSV = ROOT / "data/antigen_family/refseqs/published_records.tsv"
PUB_REC = ROOT / "data/antigen_family/refseqs/published_records.fna"
PUB_CDS = ROOT / "data/antigen_family/refseqs/published_cds.fna"


def parse_cs_long(cs: str, tstart0: int, strand: str, qseq: str = None):
    """minimap2 --cs=long on the TARGET (reference) forward strand.  Returns {pos1: base}; for
    insertions in the query (published) relative to reference: {pos1_of_preceding_base: '+seq'} in a
    second dict.  Bases are given on the reference forward strand."""
    pos = tstart0  # 0-based next reference position
    subs, ins = {}, {}
    for m in re.finditer(r"(=[ACGTNacgtn]+|\*[acgtn][acgtn]|\+[acgtn]+|\-[acgtn]+|~[acgtn]{2}\d+[acgtn]{2})", cs):
        tok = m.group(0)
        if tok[0] == "=":
            for ch in tok[1:]:
                subs[pos + 1] = ch.upper()
                pos += 1
        elif tok[0] == "*":
            subs[pos + 1] = tok[2].upper()
            pos += 1
        elif tok[0] == "+":
            ins[pos] = tok[1:].upper()
        elif tok[0] == "-":
            for _ in tok[1:]:
                subs[pos + 1] = "-"
                pos += 1
        elif tok[0] == "~":
            n = int(re.search(r"\d+", tok).group(0))
            pos += n  # intron: not covered
    return subs, ins


def published_alignments(contigs, workdir: Path, minimap2=f"{ENVBIN}/minimap2", min_ident=0.85):
    """Align T. solium published records (genomic: asm20; mRNA/CDS: splice) to the given contigs.
    Returns list of dicts with keys: pub_id, accession, product, mol_type, contig, tstart0, tend,
    strand, ident, alen, subs, ins (+ 'primary' flag)."""
    import subprocess
    from pyfaidx import Fasta
    workdir.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(PUB_TSV, sep="\t")
    meta = meta[meta.organism == "Taenia solium"]
    rec = read_fasta(PUB_REC)
    cds = read_fasta(PUB_CDS)
    ref = Fasta(str(REF))
    tfa = workdir / "named_contigs.fa"
    with open(tfa, "w") as fh:
        for c in contigs:
            fh.write(f">{c}\n{str(ref[c][:])}\n")
    gen_fa, spl_fa = workdir / "pub_genomic.fa", workdir / "pub_spliced.fa"
    info = {}
    with open(gen_fa, "w") as g, open(spl_fa, "w") as s:
        for r in meta.itertuples():
            acc = r.accession
            if acc in rec and acc not in info:
                (g if r.mol_type == "genomic DNA" else s).write(f">{acc}\n{rec[acc]}\n")
                info[acc] = dict(accession=acc, product=r.product, mol_type=r.mol_type, kind="record")
            if r.cds_id in cds:
                s.write(f">{r.cds_id}\n{cds[r.cds_id]}\n")
                info[r.cds_id] = dict(accession=acc, product=r.product, mol_type=r.mol_type, kind="cds")
    out = []
    for fa, preset in ((gen_fa, "asm20"), (spl_fa, "splice")):
        paf = workdir / f"pub_{preset}.paf"
        cmd = ["nice", "-n", "10", minimap2, "-t", "1", "-c", "--cs=long", "-x", preset, "-N", "50", "-p", "0.1",
               "--secondary=yes", str(tfa), str(fa)]
        if preset == "splice":
            cmd[cmd.index("-x") + 2:cmd.index("-x") + 2] = ["-G", "5000"]
        with open(paf, "w") as fh:
            subprocess.run(cmd, stdout=fh, stderr=subprocess.DEVNULL, check=True)
        for line in open(paf):
            f = line.rstrip("\n").split("\t")
            tags = dict((t[:2], t[5:]) for t in f[12:])
            nm = int(tags.get("NM", 0))
            alen = int(f[10])
            matches = int(f[9])
            ident = matches / alen if alen else 0
            if ident < min_ident:
                continue
            subs, ins = parse_cs_long(tags["cs"], int(f[7]), f[4])
            out.append(dict(pub_id=f[0], **info.get(f[0], {}), contig=f[5], tstart0=int(f[7]), tend=int(f[8]),
                            qlen=int(f[1]), qstart=int(f[2]), qend=int(f[3]), strand=f[4], ident=round(ident, 4),
                            alen=alen, nm=nm, primary=tags.get("tp", "P") == "P", preset=preset, subs=subs, ins=ins))
    return out
