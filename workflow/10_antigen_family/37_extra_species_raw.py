#!/usr/bin/env python3
"""R2-22 / R1-23 / R1-12 (Task 2c-d): raw candidate tables, first-pass summary and best-hit read-out
for the extra genomes searched by 31_genome_search_r1.sh. NO family calls are made here (the
uniform domain-level classifier is applied later); scores are reported as they are.

Per genome tag (data/antigen_family/genome_search_r1/):
  <tag>.miniprot_raw.tsv        every miniprot alignment (coordinates, query, query type, coverage,
                                identity, AS, frameshifts/stops, exons, translation)
  <tag>.miniprot_proteins.faa   translated miniprot alignments
  <tag>.orf_domains_raw.tsv     every ORF domain hit >= 5 bits (ORF + genomic coordinates, model, bits,
                                E at fixed Z = 12000); ORF sequences: <tag>.orf.hits.faa
  <tag>.proteome_domains_raw.tsv  (annotated sets) every protein domain hit >= 5 bits
Summary: results/antigen_family/genome_search_extra_species_raw.tsv (tidy; one row per tag x search x
  model/query type x threshold).
Read-out (2d): candidates of the non-taeniid sets = for every OAF type model, the OAF_FN3 unit model and
  the oncA model, the 5 best ORF domain hits and best proteome domain hits, and the 5 best miniprot
  alignments per query type; each candidate unit (envelope +-10 aa) / translation is searched with
  phmmer (fixed Z) against (i) OAF seed units by type and the oncA (P22080) units, (ii) generic FnIII
  units: Pfam fn3 units of human, pig, S. mansoni, S. mediterranea, M. lignano background proteins
  (rbh_ref.fa) and of cestode proteomes (T. solium WBPS, E. multilocularis, H. microstoma, M. corti;
  Pfam fn3 GA proteins minus OAF members and oncA-like proteins). Best hit per reference class,
  margins. -> data/antigen_family/genome_search_r1/readout_candidates.tsv (copied to the lead summary).
Positive control: rows with role 'positive_control' (emul, tsag) compare raw hits with the known loci
  in results/antigen_family/family_loci.tsv.
Contamination screen (non-taeniid assemblies): every contig carrying a candidate (miniprot qcov >= 0.3, or
  an OAF/oncA-model ORF domain >= 20 bits) is aligned with minimap2 2.28 (-x asm10, 1 thread; env
  adhesome-antigen) to 9 taeniid genomes (T. multiceps, T. saginata, T. asiatica, T. solium WBPS,
  E. multilocularis, E. granulosus, H. taeniaeformis, T. pisiformis, T. hydatigena); per contig the best
  reference, aligned fraction (union of primary alignments) and identity of the longest alignment. Genome-wide: all contigs of
  each non-taeniid assembly against T. multiceps and T. saginata (contigs >= 50 % aligned at >= 90 % and
  >= 97 % identity). -> contamination_screen.tsv, contamination_genomewide.tsv; flags merged into the
  read-out (likely_taeniid_contaminant = contig >= 50 % aligned at >= 90 % identity (longest alignment) to a
  taeniid genome; calibration: H. diminuta, H. nana and M. expansa have 0 such contigs even at >= 80 %).
Run:  nice -n 10 python3 -I workflow/10_antigen_family/37_extra_species_raw.py
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import collections, importlib, re, sys
from pathlib import Path

import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, P, S, RES, RW = C.ROOT, C.PROF, C.SRCH, C.RES, C.RW
G = ROOT / "data/antigen_family/genome_search_r1"
SPECIES = {  # tag: (species, family (order), source, taeniid?, role)
    "dcan": ("Dipylidium caninum", "Dipylidiidae (Cyclophyllidea)", "GCA_017562135.1", False, "new"),
    "mexp": ("Moniezia expansa", "Anoplocephalidae (Cyclophyllidea)", "GCA_019097775.1", False, "new"),
    "hdim": ("Hymenolepis diminuta", "Hymenolepididae (Cyclophyllidea)", "GCA_056153285.1", False, "new"),
    "hdim_wbps": ("Hymenolepis diminuta", "Hymenolepididae (Cyclophyllidea)", "WBPS19 PRJEB30942 (proteins only)", False, "new"),
    "hnan": ("Hymenolepis nana", "Hymenolepididae (Cyclophyllidea)", "WBPS19 PRJEB508", False, "new"),
    "tpis": ("Taenia pisiformis", "Taeniidae (Cyclophyllidea)", "GCA_023968675.1", True, "new"),
    "thyd": ("Taenia hydatigena", "Taeniidae (Cyclophyllidea)", "GCA_036345935.2", True, "new"),
    "tcra": ("Taenia crassiceps", "Taeniidae (Cyclophyllidea)", "GCA_023375655.1", True, "new"),
    "emul": ("Echinococcus multilocularis", "Taeniidae (Cyclophyllidea)", "WBPS19 PRJEB122", True, "positive_control"),
    "tsag": ("Taenia saginata", "Taeniidae (Cyclophyllidea)", "WBPS19 PRJNA71493", True, "positive_control"),
}
MODELS = C.ALL_SUBS + ["OAF_FN3", "fn3"]


def parse_miniprot(p, tag):
    rows, prots, cur, paf, sta = [], {}, None, None, None
    for l in open(p):
        if l.startswith("##PAF"):
            paf = l.rstrip("\n").split("\t"); continue
        if l.startswith("##STA"):
            sta = l.rstrip("\n").split("\t")[1]; continue
        if l.startswith("#"):
            continue
        x = l.rstrip("\n").split("\t")
        if len(x) < 9:
            continue
        a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
        if x[2] == "mRNA":
            q, qs, qe = a["Target"].split()
            tg = {t.split(":")[0]: t.split(":")[-1] for t in paf[12:] if t.count(":") >= 2}
            src = q.split("~")[0] if "~" in q else "uniprot"
            cur = dict(tag=tag, aln_id=a["ID"], contig=x[0], start=int(x[3]), end=int(x[4]), strand=x[6], query=q,
                       query_type=q.rsplit("|", 1)[1], query_type_group=C.SUB2TYPE.get(q.rsplit("|", 1)[1], "NA"),
                       query_source=src, qlen=int(paf[2]), q_from=int(qs), q_to=int(qe),
                       qcov=round((int(qe) - int(qs) + 1) / int(paf[2]), 3), identity=float(a.get("Identity", 0)),
                       positive=float(a.get("Positive", 0)), AS=int(tg.get("AS", 0)), frameshift=int(a.get("Frameshift", 0)),
                       stopcodon=int(a.get("StopCodon", 0)), cds=[])
            rows.append(cur)
            prots[a["ID"]] = (sta or "").rstrip("*")
        elif x[2] == "CDS" and cur is not None:
            cur["cds"].append((int(x[3]), int(x[4])))
    for r in rows:
        r["cds"].sort(); r["n_exons"] = len(r["cds"]); r["exons"] = ",".join(f"{s}-{e}" for s, e in r["cds"]); del r["cds"]
        r["protein"] = prots.get(r["aln_id"], "")
    return pd.DataFrame(rows)


def parse_orfs(domtbl, faa, tag):
    hdr = {}
    for l in open(faa):
        if l.startswith(">"):
            m = re.search(r"^>(\S+) .*source=(\S+) coords=(\d+)\.\.(\d+) length=(\d+) frame=(\d+)", l)
            hdr[m.group(1)] = (m.group(2), int(m.group(3)), int(m.group(4)), int(m.group(5)), int(m.group(6)))
    rows = []
    for r in C.domtbl(domtbl):
        ctg, c1, c2, ln, fr = hdr[r["target"]]
        ef, et = r["env_from"], r["env_to"]
        if c1 <= c2:
            gs, ge, st = c1 + 3 * (ef - 1), c1 + 3 * et - 1, "+"
        else:
            gs, ge, st = c1 - 3 * et + 1, c1 - 3 * (ef - 1), "-"
        rows.append(dict(tag=tag, orf_id=r["target"], contig=ctg, orf_nt_from=c1, orf_nt_to=c2, orf_len_aa=ln, frame=fr,
                         strand=st, model=r["model"], seq_bits=r["bits"], seq_E_Z12000=r["E"], dom_i=r["dom_i"], dom_n=r["dom_n"],
                         dom_bits=r["dbits"], dom_iE_Z12000=r["iE"], hmm_from=r["hmm_from"], hmm_to=r["hmm_to"],
                         env_from=ef, env_to=et, g_from=gs, g_to=ge))
    return pd.DataFrame(rows)


def n_loci(df, s="g_from", e="g_to", gap=2000):
    """number of loci: hits on the same contig and strand merged when <= gap bp apart"""
    if len(df) == 0:
        return 0
    n = 0
    for (c, st), g in df.groupby(["contig", "strand"]):
        last = -10 ** 12
        for a, b in sorted(zip(g[s], g[e])):
            if a - last > gap:
                n += 1
            last = max(last, b)
    return n


MM2 = _ap.env_tool("minimap2", "adhesome-antigen")
TAENIID_REF = {"tmul": "genomes/tmul.fa", "tsag": "genomes/tsag.fa", "tasi": "genomes/tasi.fa", "tsol_wbps": "genomes_tsol/tsol_wbps.fa",
               "emul": "genomes/emul.fa", "egra": "genomes/egra.fa", "htae": "genomes/htae.fa",
               "tpis": "genomes_r1/tpis/tpis.fa", "thyd": "genomes_r1/thyd/thyd.fa"}
NONTAEN_GENOME = {"dcan": "genomes_r1/dcan/dcan.fa", "mexp": "genomes_r1/mexp/mexp.fa", "hdim": "genomes_r1/hdim/hdim.fa",
                  "hnan": "genomes_r1/hnan/hnan.fa"}


def paf_best(paf):
    """per query contig: aligned fraction (union of query intervals, primary alignments) and identity of the
    longest primary alignment (PAF matches / alignment block length)"""
    by = collections.defaultdict(list)
    if paf.exists():
        for l in open(paf):
            x = l.rstrip("\n").split("\t")
            if len(x) < 12 or "tp:A:P" not in l:
                continue
            by[x[0]].append((int(x[1]), int(x[2]), int(x[3]), int(x[9]), int(x[10])))
    out = {}
    for q, v in by.items():
        iv = sorted((a, b) for _, a, b, _, _ in v)
        cov, cs, ce = 0, -1, -1
        for a, b in iv:
            if a > ce:
                cov += max(0, ce - cs); cs, ce = a, b
            else:
                ce = max(ce, b)
        cov += max(0, ce - cs)
        lg_ = max(v, key=lambda x: x[4])  # identity of the longest primary alignment
        out[q] = (v[0][0], cov / v[0][0], lg_[3] / lg_[4] if lg_[4] else 0.0)
    return out


def contamination(cand_contigs):
    A = ROOT / "data/antigen_family"
    rows = []
    for tag, ctgs in cand_contigs.items():
        if not ctgs:
            continue
        fa = G / f"contam_{tag}_candidate_contigs.fa"
        (G / f"contam_{tag}.ids").write_text("\n".join(sorted(ctgs)) + "\n")
        C.sh(f"seqkit grep -j 1 -f {G}/contam_{tag}.ids {A / NONTAEN_GENOME[tag]} > {fa} 2> /dev/null")
        for ref, rp in TAENIID_REF.items():
            paf = G / f"contam_{tag}_vs_{ref}.paf"
            if not paf.exists():
                C.sh(f"{MM2} -x asm10 -t 1 --secondary=no {A / rp} {fa} > {paf}.tmp 2> /dev/null && mv {paf}.tmp {paf}")
            for q, (ln, fr, idt) in paf_best(paf).items():
                rows.append(dict(tag=tag, contig=q, contig_len=ln, reference=ref, aligned_fraction=round(fr, 4), identity=round(idt, 4)))
        fa.unlink()  # contig copies are an intermediate (chromosome-size for hdim); PAFs are kept
    D = pd.DataFrame(rows, columns=["tag", "contig", "contig_len", "reference", "aligned_fraction", "identity"])
    D.to_csv(G / "contamination_screen.tsv", sep="\t", index=False)
    # genome-wide: whole non-taeniid assemblies vs T. multiceps / T. saginata
    gw = []
    for tag, gp in NONTAEN_GENOME.items():
        fai = {l.split()[0]: int(l.split()[1]) for l in open(ROOT / "data/antigen_family" / (gp + ".fai"))}
        for ref in ("tmul", "tsag"):
            paf = G / f"contam_genomewide_{tag}_vs_{ref}.paf"
            if not paf.exists():
                C.sh(f"{MM2} -x asm10 -t 1 --secondary=no {A / TAENIID_REF[ref]} {A / gp} > {paf}.tmp 2> /dev/null && mv {paf}.tmp {paf}")
            b = paf_best(paf)
            h90 = {q: v for q, v in b.items() if v[1] >= 0.5 and v[2] >= 0.90}
            h97 = {q: v for q, v in b.items() if v[1] >= 0.5 and v[2] >= 0.97}
            gw.append(dict(tag=tag, reference=ref, assembly_bp=sum(fai.values()), n_contigs=len(fai),
                           n_contigs_ge50pct_aligned_ge90pct_id=len(h90), bp_in_contigs_ge90pct_id=sum(v[0] for v in h90.values()),
                           n_contigs_ge50pct_aligned_ge97pct_id=len(h97), bp_in_contigs_ge97pct_id=sum(v[0] for v in h97.values()),
                           aligned_bp_any=int(sum(v[0] * v[1] for v in b.values()))))
    pd.DataFrame(gw).to_csv(G / "contamination_genomewide.tsv", sep="\t", index=False)
    return D


def main():
    summ, cand = [], []
    cand_contigs = collections.defaultdict(set)
    known = pd.read_csv(C.LOCI, sep="\t")
    for tag, (sp, fam, src, taen, role) in SPECIES.items():
        base = dict(tag=tag, species=sp, family_order=fam, assembly=src, taeniid=taen, role=role)
        # ---------------- miniprot ----------------
        if (G / f"{tag}.miniprot.gff").exists():
            mp = parse_miniprot(G / f"{tag}.miniprot.gff", tag)
            mp.drop(columns=["protein"]).to_csv(G / f"{tag}.miniprot_raw.tsv", sep="\t", index=False)
            C.write_fasta({f"{tag}|{r.aln_id}|{r.contig}:{r.start}-{r.end}{r.strand}|{r.query}": r.protein for r in mp.itertuples()},
                          G / f"{tag}.miniprot_proteins.faa")
            for qt in ["all"] + C.ALL_SUBS:
                for cov in (0.0, 0.3):
                    g = mp if len(mp) == 0 else mp[((mp.query_type == qt) | (qt == "all")) & (mp.qcov >= cov)]
                    b = g.sort_values(["identity", "AS"]).iloc[-1] if len(g) else None
                    summ.append(dict(base, search="miniprot", model_or_query_type=qt, threshold_kind="qcov", threshold=cov,
                                     n_hits=len(g), n_loci=n_loci(g, "start", "end", 0),
                                     best_bits=np.nan, best_identity=b.identity if b is not None else np.nan,
                                     best_hit=f"{b.contig}:{b.start}-{b.end}{b.strand} {b.query} qcov={b.qcov}" if b is not None else "NA"))
            if not taen:
                mp2 = mp[mp.qcov >= 0.3] if len(mp) else mp
                cand_contigs[tag].update(mp2.contig)
                for qt, g in mp2.groupby("query_type"):
                    for r in g.sort_values(["identity", "AS"], ascending=False).head(5).itertuples():
                        cand.append(dict(base, search="miniprot", model=qt, cand_id=f"{tag}|{r.aln_id}",
                                         coords=f"{r.contig}:{r.start}-{r.end}{r.strand}", score=r.AS, identity=r.identity,
                                         qcov=r.qcov, query=r.query, seq=r.protein))
        # ---------------- six-frame ORFs ----------------
        if (G / f"{tag}.orf.domtbl").exists():
            od = parse_orfs(G / f"{tag}.orf.domtbl", G / f"{tag}.orf.hits.faa", tag)
            od.to_csv(G / f"{tag}.orf_domains_raw.tsv", sep="\t", index=False)
            orfseq = C.read_fasta(G / f"{tag}.orf.hits.faa")
            for m in MODELS:
                g0 = od[od.model == m] if len(od) else od
                for th in [5] + C.BIT_GRID:
                    g = g0[g0.dom_bits >= th] if len(g0) else g0
                    b = g.sort_values("dom_bits").iloc[-1] if len(g) else None
                    summ.append(dict(base, search="orf_hmmsearch", model_or_query_type=m, threshold_kind="domain_bits", threshold=th,
                                     n_hits=len(g), n_loci=n_loci(g), best_bits=b.dom_bits if b is not None else np.nan,
                                     best_identity=np.nan,
                                     best_hit=f"{b.contig}:{b.g_from}-{b.g_to}{b.strand} {b.orf_id}" if b is not None else "NA"))
                if not taen and len(g0):
                    if m != "fn3":
                        cand_contigs[tag].update(g0[g0.dom_bits >= 20].contig)
                    for r in g0.sort_values("dom_bits", ascending=False).head(5).itertuples():
                        s = orfseq[r.orf_id]
                        cand.append(dict(base, search="orf_hmmsearch", model=m, cand_id=f"{tag}|{r.orf_id}|{r.env_from}-{r.env_to}",
                                         coords=f"{r.contig}:{r.g_from}-{r.g_to}{r.strand}", score=r.dom_bits, identity=np.nan,
                                         qcov=np.nan, query="", seq=s[max(0, r.env_from - 11):r.env_to + 10]))
            if role == "positive_control":
                K = known[known.assembly_tag == tag]
                mp3 = mp[mp.qcov >= 0.3] if len(mp) else mp
                for th in [5] + C.BIT_GRID:
                    oo = od[od.dom_bits >= th]
                    rec = 0
                    for r in K.itertuples():
                        hit_o = ((oo.contig == r.contig) & (oo.strand == r.strand) & (oo.g_to >= r.start) & (oo.g_from <= r.end)).any()
                        hit_m = ((mp3.contig == r.contig) & (mp3.strand == r.strand) & (mp3.end >= r.start) & (mp3.start <= r.end)).any()
                        rec += bool(hit_o or hit_m)
                    summ.append(dict(base, search="positive_control_known_loci", model_or_query_type="miniprot_or_orf_any",
                                     threshold_kind="domain_bits", threshold=th, n_hits=len(K), n_loci=rec,
                                     best_bits=np.nan, best_identity=np.nan, best_hit=f"{rec}/{len(K)} known family_loci recovered"))
        # ---------------- proteome ----------------
        if (G / f"{tag}.proteome.domtbl").exists():
            pd_ = pd.DataFrame(C.domtbl(G / f"{tag}.proteome.domtbl"))
            pd_.insert(0, "tag", tag)
            pd_.to_csv(G / f"{tag}.proteome_domains_raw.tsv", sep="\t", index=False)
            n_prot = int(open(G / f"{tag}.proteins.count").read())
            pseq = C.read_fasta(G / f"{tag}.proteins.fa")
            for m in MODELS:
                g0 = pd_[pd_.model == m]
                for th in [5] + C.BIT_GRID:
                    g = g0[g0.dbits >= th]
                    b = g.sort_values("dbits").iloc[-1] if len(g) else None
                    summ.append(dict(base, search="proteome_hmmsearch", model_or_query_type=m, threshold_kind="domain_bits",
                                     threshold=th, n_hits=g.target.nunique(), n_loci=np.nan,
                                     best_bits=b.dbits if b is not None else np.nan, best_identity=np.nan,
                                     best_hit=f"{b.target} (E={b.E:.2g}, {n_prot} proteins)" if b is not None else "NA"))
                g = g0.drop_duplicates("target")
                summ.append(dict(base, search="proteome_hmmsearch", model_or_query_type=m, threshold_kind="seq_E_Z12000",
                                 threshold=C.PROD_E, n_hits=int((g.E <= C.PROD_E).sum()), n_loci=np.nan,
                                 best_bits=g.bits.max() if len(g) else np.nan, best_identity=np.nan, best_hit="NA"))
                if not taen and len(g0):
                    for r in g0.sort_values("dbits", ascending=False).drop_duplicates("target").head(5).itertuples():
                        s = pseq[r.target]
                        cand.append(dict(base, search="proteome_hmmsearch", model=m, cand_id=f"{tag}|{r.target}|{r.env_from}-{r.env_to}",
                                         coords=f"{r.target}:{r.env_from}-{r.env_to}", score=r.dbits, identity=np.nan, qcov=np.nan,
                                         query="", seq=s[max(0, r.env_from - 11):r.env_to + 10]))
    S_ = pd.DataFrame(summ)
    S_.to_csv(RES / "genome_search_extra_species_raw.tsv", sep="\t", index=False, na_rep="NA")
    # ---------------- 2d read-out: best hits against OAF units vs generic FnIII units ----------------
    Cd = pd.DataFrame(cand)
    Cd = Cd[Cd.seq.str.len() >= 20].drop_duplicates(["tag", "seq"]).reset_index(drop=True)
    Cd["qid"] = [f"q{i:05d}" for i in range(len(Cd))]
    C.write_fasta(dict(zip(Cd.qid, Cd.seq)), G / "readout_candidates.fa")
    refU = C.read_fasta(RW / "targets/refU.fa")  # FAMU (seed units incl. oncA P22080) + BGU (non-cestode generic)
    mem = set(pd.read_csv(C.MEMBERS, sep="\t").protein) | set(pd.read_csv(C.ONCA_LIKE, sep="\t").protein)
    cest = collections.OrderedDict()
    for t in ("tsol_wbps", "emul", "hmic", "mcor"):
        pf = pd.read_csv(ROOT / f"results/domains/{t}.pfam.tsv", sep="\t", usecols=["seq_id", "pfam_name"])
        ids = set(pf[pf.pfam_name == "fn3"].seq_id) - mem
        sq = C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa")
        cest.update((k, sq[k]) for k in ids if k in sq)
    C.write_fasta(cest, G / "readout_cestode_fn3_proteins.fa")
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {G}/readout_cestode_fn3.domtbl {P}/pfam_fn3.hmm {G}/readout_cestode_fn3_proteins.fa")
    for r in C.domtbl(G / "readout_cestode_fn3.domtbl"):
        if r["iE"] < 1e-3:
            s = cest[r["target"]]; a5, b5 = max(1, r["env_from"] - 5), min(len(s), r["env_to"] + 5)
            refU[f"CGU|{r['target']}/{a5}-{b5}"] = s[a5 - 1:b5]
    C.write_fasta(refU, G / "readout_ref_units.fa")
    C.sh(f"{C.PHMMER} -E 1000 --noali -o /dev/null --tblout {G}/readout_phmmer.tbl {G}/readout_candidates.fa {G}/readout_ref_units.fa")
    hits = collections.defaultdict(list)
    for r in C.tblout(G / "readout_phmmer.tbl"):
        hits[r["query"]].append((r["bits"], r["target"]))
    out = []
    for r in Cd.itertuples():
        h = sorted(hits.get(r.qid, []), reverse=True)
        def best(f):
            x = [y for y in h if f(y[1])]
            return x[0] if x else (0.0, "")
        core = best(lambda t: t.startswith("FAMU|") and t.split("|")[1] in C.CORE_SUBS)
        onca = best(lambda t: t.startswith("FAMU|OAFhtA"))
        bg = best(lambda t: t.startswith("BGU|"))
        cg = best(lambda t: t.startswith("CGU|"))
        gen = max(bg, cg)
        out.append(dict(tag=r.tag, species=r.species, family_order=r.family_order, search=r.search, model=r.model,
                        candidate=r.cand_id, coords=r.coords, search_score=r.score, miniprot_identity=r.identity, miniprot_qcov=r.qcov,
                        miniprot_query=r.query, cand_len=len(r.seq),
                        best_oaf_unit_bits=core[0], best_oaf_unit=core[1], best_oncA_unit_bits=onca[0], best_oncA_unit=onca[1],
                        best_noncestode_generic_bits=bg[0], best_noncestode_generic=bg[1],
                        best_cestode_generic_bits=cg[0], best_cestode_generic=cg[1],
                        oaf_minus_generic_bits=round(core[0] - gen[0], 1), oncA_minus_generic_bits=round(onca[0] - gen[0], 1),
                        top_hit_class=("OAF_core" if core[0] > max(onca[0], gen[0]) else "oncA" if onca[0] > gen[0] else
                                       "generic_FnIII" if gen[0] > 0 else "no_hit"),
                        sequence=r.seq))
    Ro = pd.DataFrame(out)
    Dc = contamination({t: c for t, c in cand_contigs.items() if t in NONTAEN_GENOME})
    best = Dc.sort_values(["aligned_fraction", "identity"]).drop_duplicates(["tag", "contig"], keep="last").set_index(["tag", "contig"]) \
        if len(Dc) else pd.DataFrame(columns=["reference", "aligned_fraction", "identity", "contig_len"])
    ctg = [c.split(":")[0] if s_ != "proteome_hmmsearch" else "" for c, s_ in zip(Ro.coords, Ro.search)]
    look = lambda t, c, k: best.at[(t, c), k] if (t, c) in best.index else np.nan
    Ro["contig_len"] = [look(t, c, "contig_len") for t, c in zip(Ro.tag, ctg)]
    Ro["contig_best_taeniid_ref"] = [look(t, c, "reference") for t, c in zip(Ro.tag, ctg)]
    Ro["contig_taeniid_aligned_fraction"] = [look(t, c, "aligned_fraction") for t, c in zip(Ro.tag, ctg)]
    Ro["contig_taeniid_identity"] = [look(t, c, "identity") for t, c in zip(Ro.tag, ctg)]
    Ro["likely_taeniid_contaminant"] = (Ro.contig_taeniid_aligned_fraction >= 0.5) & (Ro.contig_taeniid_identity >= 0.90)
    Ro.to_csv(G / "readout_candidates.tsv", sep="\t", index=False, na_rep="NA")
    print(pd.read_csv(G / "contamination_genomewide.tsv", sep="\t").to_string())
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 40)
    print(Ro.groupby(["tag", "top_hit_class"]).size().unstack(fill_value=0).to_string())
    print(Ro.sort_values("oaf_minus_generic_bits", ascending=False).groupby("tag").head(3)[
        ["tag", "search", "model", "candidate", "search_score", "best_oaf_unit_bits", "best_oncA_unit_bits",
         "best_noncestode_generic_bits", "best_cestode_generic_bits", "top_hit_class"]].to_string())


if __name__ == "__main__":
    main()
