#!/usr/bin/env python3
"""R1: named cases (R1-01, R1-04, R1-39, R2-06, R2-38, R2-39, C14) -> results/antigen_family/membership_named_cases.tsv

Evidence per case is taken from the classifier outputs (25_*), the unit clustering (23_*), the GFF,
the GenBank/WBPS crosswalk, miniprot alignments of the protein to the 4 T. solium assemblies, blastp
best hits in the other taeniid proteomes, and spliced reads in the egg/cyst BAMs.
Also writes results/antigen_family/oaf_orthogroup_OG0000011_r1.tsv (composition of the root orthogroup
under the final classes), oaf_oncA_mixed_architecture.tsv (every OAF+oncA gene with its best blastp hit in
each cestode proteome and that hit's unit architecture), nontaeniid_OAF_like_candidates.tsv (every
non-taeniid unit whose top class is OAF or whose best OAF score is >= 20 bits; reported, never called)
and data/antigen_family/r1/named_cases/* (raw evidence).
Run: nice -n 10 python3 -I workflow/10_antigen_family/26_named_cases.py
"""
import collections, gzip, importlib.util, re, subprocess
import os
from pathlib import Path
import pandas as pd
import sys  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

ROOT = Path(__file__).resolve().parents[2]
# working roots (override for a clean re-run: R1_WORKDIR, R1_RESULTS)
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
spec = importlib.util.spec_from_file_location("r1c", ROOT / "workflow/10_antigen_family/22_classify_units.py")
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
RES = RESDIR
CL = R1 / "classify"
O = R1 / "named_cases"; O.mkdir(parents=True, exist_ok=True)
SAMTOOLS = _ap.env_tool("samtools", "adhesome-antigen")
BAMS = {"SRR14668032": "egg_rep1", "SRR14668033": "egg_rep2", "SRR28956998": "cyst", "SRR28957002": "cyst",
        "SRR32203151": "cyst"}
GFF = ROOT / "data/rnaseq/ref/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
TAENIID_OTHER = ["tsag", "tasi", "tmul", "htae", "emul", "egra"]
CESTODE = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor"]
NONTAENIID = ["hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]
spec25 = importlib.util.spec_from_file_location("r1a", ROOT / "workflow/10_antigen_family/25_apply_rule.py")
A25 = importlib.util.module_from_spec(spec25); spec25.loader.exec_module(A25)
EXTRA_GFF = {"sman": "data/annotation/raw/wbps/schistosoma_mansoni.PRJEA36577/schistosoma_mansoni.PRJEA36577.WBPS19.annotations.gff3.gz",
             "smed": "data/annotation/raw/wbps/schmidtea_mediterranea.S2F19H1_PRJNA885486/schmidtea_mediterranea.S2F19H1_PRJNA885486.WBPS19.annotations.gff3.gz",
             "mlig": "data/annotation/raw/wbps/macrostomum_lignano.PRJNA371498/macrostomum_lignano.PRJNA371498.WBPS19.annotations.gff3.gz"}
CPU = "2"


def sh(c):
    return subprocess.run(c, shell=True, check=True, executable="/bin/bash", capture_output=True, text=True).stdout


def gff_model(gene):
    ex = []
    with gzip.open(GFF, "rt") as f:
        for l in f:
            if gene in l:
                x = l.split("\t")
                if len(x) > 8 and x[2] == "CDS" and f"transcript:{gene}" in x[8]:
                    ex.append((x[0], int(x[3]), int(x[4]), x[6]))
    return sorted(ex, key=lambda e: e[1])


def junctions(ctg, a, b):
    """spliced-read junction counts (intron start-end) per BAM in a region"""
    out = {}
    for run in BAMS:
        bam = ROOT / f"data/antigen_family/rnaseq/{run}.tsol_wbps.bam"
        cnt = collections.Counter()
        for l in sh(f"nice -n 10 {SAMTOOLS} view -F 0x904 {bam} {ctg}:{a}-{b}").splitlines():
            x = l.split("\t"); pos = int(x[3])
            for n, op in re.findall(r"(\d+)([MIDNSHP=X])", x[5]):
                n = int(n)
                if op == "N":
                    cnt[(pos, pos + n - 1)] += 1
                if op in "MDN=X":
                    pos += n
        reads = int(sh(f"{SAMTOOLS} view -c -F 0x904 {bam} {ctg}:{a}-{b}").strip())
        out[run] = (cnt, reads)
    return out


def miniprot_other_assemblies(name, seq):
    q = O / f"{name}.faa"
    C.write_fasta({name: seq}, q)
    rows = []
    for t in ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]:
        out = O / f"{name}.{t}.miniprot.gff"
        if not out.exists():
            g = ROOT / f"data/antigen_family/genomes_tsol/{t}.fa"
            sh(f"nice -n 10 miniprot -t {CPU} --gff -N 3 {g} {q} > {out}.tmp && mv {out}.tmp {out}")
        for l in open(out):
            if l.startswith("##PAF"):
                x = l.rstrip("\n").split("\t")
                rows.append(dict(assembly=t, contig=x[6], contig_len=int(x[7]), t_start=int(x[8]), t_end=int(x[9]),
                                 strand=x[5], q_start=int(x[3]) + 1, q_end=int(x[4]), qlen=int(x[2]),
                                 n_match=int(x[10]), aln_len=int(x[11])))
    return pd.DataFrame(rows)


def blast_other_species(name, seq):
    q = O / f"{name}.faa"
    C.write_fasta({name: seq}, q)
    db = O / "taeniid_other_db"
    if not Path(str(db) + ".pin").exists():
        allf = O / "taeniid_other.faa"
        with open(allf, "w") as f:
            for t in TAENIID_OTHER:
                for k, s in C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa").items():
                    f.write(f">{k}\n{s}\n")
        sh(f"makeblastdb -in {allf} -dbtype prot -out {db}")
        allf.unlink()
    out = sh(f"nice -n 10 blastp -num_threads {CPU} -query {q} -db {db} -evalue 1e-10 -max_target_seqs 50 "
             f"-outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen'")
    b = pd.DataFrame([l.split("\t") for l in out.splitlines()],
                     columns="q s pident length qstart qend sstart send evalue bits slen".split())
    if len(b) == 0:
        return b
    b["bits"] = b.bits.astype(float)
    b["tag"] = b.s.str.split("|").str[0]
    return b


def cestode_blastdb():
    db = O / "cestode_db"
    if not Path(str(db) + ".pin").exists():
        allf = O / "cestode.faa"
        with open(allf, "w") as f:
            for t in CESTODE:
                for k, x in C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa").items():
                    f.write(f">{k}\n{x}\n")
        sh(f"makeblastdb -in {allf} -dbtype prot -out {db}")
        allf.unlink()
    return db


def mixed_architecture(Pall, allseq):
    """every OAF_oncA_mixed gene + its best blastp hit (E <= 1e-10) in each cestode proteome and the
    architecture of that hit (tsol_gb excluded from the hit search: same genome as tsol_wbps)."""
    M = Pall[Pall.family_class == "OAF_oncA_mixed"]
    q = O / "mixed.faa"
    C.write_fasta({p: allseq[p] for p in M.protein}, q)
    db = cestode_blastdb()
    out = sh(f"nice -n 10 blastp -num_threads {CPU} -query {q} -db {db} -evalue 1e-10 -max_target_seqs 200 "
             f"-outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen'")
    b = pd.DataFrame([l.split("\t") for l in out.splitlines()],
                     columns="q s pident length qstart qend sstart send evalue bits slen".split())
    b["bits"] = b.bits.astype(float); b["tag"] = b.s.str.split("|").str[0]
    b = b[b.q != b.s].sort_values(["q", "tag", "bits", "s"], ascending=[True, True, False, True], kind="mergesort").drop_duplicates(["q", "tag"])
    Pi = Pall.set_index("protein")
    g2h = pd.read_csv(ROOT / "data/orthology/gene2hog.tsv", sep="\t").set_index("of_id").hog_N0
    rows = []
    for r in M.itertuples():
        hits = b[b.q == r.protein]
        d = dict(protein=r.protein, tag=r.tag, gene_id=r.gene_id, length=r.length, unit_order=r.unit_order, units=r.units,
                 integrity_flags=r.integrity_flags, orthogroup_N0=g2h.get(f"{r.tag}|{r.gene_id}", "NA"))
        n_mixed = 0
        for t in CESTODE:
            h = hits[hits.tag == t]
            if r.tag in (t, "tsol_gb" if t == "tsol_wbps" else None) or not len(h):
                d[f"best_hit_{t}"] = "self species" if r.tag in (t, "tsol_gb" if t == "tsol_wbps" else None) else "none"
                continue
            h = h.iloc[0]
            fc = Pi.family_class.get(h.s, "none"); uo = Pi.unit_order.get(h.s, "NA")
            n_mixed += fc == "OAF_oncA_mixed"
            d[f"best_hit_{t}"] = f"{h.s.split('|')[1]} ({h.slen} aa, {float(h.bits):.0f} bits, {fc}, {uo})"
        d["n_other_species_best_hit_mixed"] = n_mixed
        rows.append(d)
    T = pd.DataFrame(rows)
    T.to_csv(RES / "oaf_oncA_mixed_architecture.tsv", sep="\t", index=False, na_rep="NA")
    return T


def candidates(R):
    """non-taeniid units with top class OAF or best OAF score >= 20 bits (with or without same-species exclusion)."""
    cat = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t").set_index("unit_id")
    E = pd.read_csv(R1 / "cluster/unit_edges.tsv.gz", sep="\t")
    E = E[E.bits > 50]
    rep_members = cat.reset_index().groupby("rep_unit").unit_id.agg(list)
    named = pd.read_csv(RES / "fn3_units.tsv", sep="\t")
    named = named[named.named_type.notna() & ~named.named_type.fillna("").str.startswith("generic")]
    useq = C.read_fasta(R1 / "units/fn3_units.faa")
    C.write_fasta({f"{n}|{u}": useq[u] for n, u in zip(named.named_prototype, named.unit_id)}, O / "named_units.faa")
    refseq = C.read_fasta(R1 / "reference/reference_units.faa")
    rows = []
    for t in NONTAENIID:
        U = pd.read_csv(CL / f"{t}.units.tsv", sep="\t")
        P = pd.read_csv(CL / f"{t}.proteins.tsv", sep="\t").set_index("protein")
        sel = U[(U.top_class == "OAF") | (U.class_OAF_bits >= 20) | (U.class_OAF_bits_incl_same_species >= 20)]
        if not len(sel):
            continue
        order = A25.gene_order(t) if t in A25.GFF else {}
        if t in EXTRA_GFF:
            A25.GFF[t] = EXTRA_GFF[t]; order = A25.gene_order(t)
        useqs = C.read_fasta(CL / f"{t}.units.faa")
        for r in sel.itertuples():
            rep = cat.rep_unit.get(r.unit_id)
            par = set()
            if isinstance(rep, str):
                e = E[(E.unit_a == rep) | (E.unit_b == rep)]
                for x in list(e.unit_a) + list(e.unit_b):
                    for m in rep_members.get(x, []):
                        if m.split("|")[0] == t and m.split("/")[0] != r.protein:
                            par.add(m.split("|")[1])
            gid = r.protein.split("|")[1]
            pos = order.get(gid)
            neigh = "NA"
            if pos:
                near = [g for g, v in order.items() if v[0] == pos[0] and 0 < abs(v[1] - pos[1]) <= 2]
                neigh = ";".join(sorted(near)) or "none"
            rows.append(dict(protein=r.protein, tag=t, gene_id=gid, length=r.protein_len,
                             unit=f"{r.unit_start}-{r.unit_end}", detector=r.best_detector, detector_bits=r.best_detector_bits,
                             detectors=r.detectors, n_units_in_protein=r.n_units_in_protein,
                             best_OAF_bits=r.class_OAF_bits, best_OAF_ref=r.best_OAF_ref,
                             best_oncA_like_bits=r.class_oncA_like_bits, best_generic_bits=r.class_generic_FnIII_bits,
                             best_generic_ref=r.best_generic_FnIII_ref,
                             best_OAF_bits_incl_same_species=r.class_OAF_bits_incl_same_species,
                             best_oncA_like_bits_incl_same_species=r.class_oncA_like_bits_incl_same_species,
                             best_generic_bits_incl_same_species=r.class_generic_FnIII_bits_incl_same_species,
                             top_class=r.top_class, unit_class=r.unit_class, unit_class_incl_same_species=r.unit_class_incl_same_species,
                             family_class=P.family_class.get(r.protein, "NA"),
                             signal_peptide_deepsig=P.signal_peptide_deepsig.get(r.protein, "NA"),
                             mcl_I1_4=cat["mcl_I1.4"].get(r.unit_id, "NA"), mcl_I2_0=cat["mcl_I2.0"].get(r.unit_id, "NA"),
                             mcl_I4_0=cat["mcl_I4.0"].get(r.unit_id, "NA"),
                             sl_35bits=cat["single_linkage_35bits"].get(r.unit_id, "NA"),
                             sl_50bits=cat["single_linkage_50bits"].get(r.unit_id, "NA"),
                             same_species_paralogues_gt50bits=";".join(sorted(par)) or "none",
                             gene_neighbours_within_1_gene=neigh, _seq=useqs.get(r.unit_id, "")))
    T = pd.DataFrame(rows)
    # nearest named OAF prototype and pairwise alignment to the best OAF reference unit
    q = O / "cand_units.faa"
    C.write_fasta({f"c{k}": s_ for k, s_ in enumerate(T._seq)}, q)
    out = sh(f"phmmer --cpu {CPU} -Z 250000 --domZ 250000 -T 5 --domT 5 --noali -o /dev/null --tblout /dev/stdout {q} {O}/named_units.faa")
    nb = {}
    for l in out.splitlines():
        if not l.startswith("#"):
            x = l.split()
            if x[2] not in nb or float(x[5]) > nb[x[2]][1]:
                nb[x[2]] = (x[0].split("|")[0], float(x[5]))
    T["nearest_named_OAF_prototype"] = [f"{nb[f'c{k}'][0]} ({nb[f'c{k}'][1]:.1f} bits)" if f"c{k}" in nb else "none >= 5 bits"
                                        for k in range(len(T))]
    al = []
    for k, r in T.iterrows():
        ref = refseq.get(r.best_OAF_ref) if isinstance(r.best_OAF_ref, str) else None
        if not ref:
            al.append("NA"); continue
        C.write_fasta({"q": r._seq}, O / "pq.faa"); C.write_fasta({"s": ref}, O / "ps.faa")
        o = sh(f"blastp -query {O}/pq.faa -subject {O}/ps.faa -outfmt '6 pident length qstart qend sstart send evalue bitscore qlen slen' -evalue 10")
        if not o.strip():
            al.append("no blastp alignment (E<=10)"); continue
        x = o.splitlines()[0].split("\t")
        al.append(f"{float(x[0]):.0f}% identity over {x[1]} aa (query {x[2]}-{x[3]}/{x[8]}, subject {x[4]}-{x[5]}/{x[9]}; blastp E={x[6]}, {x[7]} bits)")
    T["alignment_to_best_OAF_ref"] = al
    minb = R["min_bits_OAF"]
    T["candidate_status"] = ["OAF member under the rule (check)" if c == "OAF" else
                             f"sub-threshold OAF-like candidate (best OAF {b:.1f} < min_bits_OAF {minb:.0f})" if b < minb else
                             "OAF top class but margin <= margin_bits" if tc == "OAF" else "best OAF >= 20 bits, other class on top"
                             for c, b, tc in zip(T.unit_class, T.best_OAF_bits, T.top_class)]
    T = T.drop(columns="_seq")
    T.to_csv(RES / "nontaeniid_OAF_like_candidates.tsv", sep="\t", index=False, na_rep="NA")
    for f in ["pq.faa", "ps.faa"]:
        (O / f).unlink(missing_ok=True)
    return T


def main():
    P = pd.concat([pd.read_csv(CL / f"{t}.proteins.tsv", sep="\t") for t in ["tsol_wbps", "tsol_gb"] + TAENIID_OTHER])
    P = P.set_index("protein")
    U = pd.concat([pd.read_csv(CL / f"{t}.units.tsv", sep="\t") for t in ["tsol_wbps", "tsol_gb"] + TAENIID_OTHER])
    old = pd.read_csv(ROOT / "data/antigen_family/round0_snapshot/results_antigen_family/profile_specificity.tsv", sep="\t", index_col=0)
    clus = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t").set_index("unit_id")
    cat = pd.read_csv(RES / "fn3_units.tsv", sep="\t")
    cat_key = dict(zip(cat.protein + "/" + cat.unit_start.astype(str) + "-" + cat.unit_end.astype(str), cat.unit_id))
    seqs = {**C.read_fasta(ROOT / "data/proteomes/tsol_wbps.longest_isoform.faa"),
            **C.read_fasta(ROOT / "data/proteomes/tsol_gb.longest_isoform.faa")}
    gid2p = {k.split("|")[1]: k for k in seqs}
    rows = []

    def prot_row(case, gene, extra=""):
        p = gid2p[gene]
        r = P.loc[p] if p in P.index else None
        oc = old.category.get(p, "not in round-0 table")
        u = U[U.protein == p]
        ucl = []
        for x in u.itertuples():
            cu = cat_key.get(x.unit_id)
            cl = (f"mcl1.4={clus.loc[cu, 'mcl_I1.4']},mcl2={clus.loc[cu, 'mcl_I2.0']},mcl4={clus.loc[cu, 'mcl_I4.0']}"
                  if cu in clus.index else "not in catalogue")
            ucl.append(f"{x.unit_start}-{x.unit_end}:{x.unit_class}(OAF {x.class_OAF_bits:.0f}/oncA {x.class_oncA_like_bits:.0f}/"
                       f"generic {x.class_generic_FnIII_bits:.0f} bits; cov {x.unit_coverage:.2f}; {cl})")
        rows.append(dict(case=case, gene_id=gene, tag=p.split("|")[0], length=len(seqs[p]),
                         old_class=oc, old_core_minus_background_bits=old.core_minus_background_bits.get(p, float("nan")),
                         new_family_class=r.family_class if r is not None else "none",
                         new_family_class_incl_same_species=r.family_class_incl_same_species if r is not None else "none",
                         units_detail=" | ".join(ucl) or "no FnIII-like unit",
                         full_hmm=(f"{r.full_hmm_hit} ({r.full_hmm_seq_bits} bits)" if r is not None else "NA"),
                         integrity_flags=r.integrity_flags if r is not None else "NA",
                         evidence=extra))

    # 1-2: signal-peptide/tail-only genes
    for g in ["TsM_000308000", "TSMEX_002970", "TsM_000235800"]:
        prot_row("R1-04/R2-06 no-FnIII signal-peptide + C-terminal-tail gene", g,
                 "uniform rule: no FnIII-like unit (no detector >= 15 bits, no sweep hit >= 40 bits) and full-length "
                 "prototype-HMM full-sequence score >= noFnIII_min_bits -> family_associated_noFnIII")
    # 3: TsM_000495600 merged-model question
    g = "TsM_000495600"; s = seqs[gid2p[g]]
    ex = gff_model(g)
    ctg = ex[0][0]
    J = junctions(ctg, ex[0][1] - 200, ex[-1][2] + 200)
    introns = [(ex[i][2] + 1, ex[i + 1][1] - 1) for i in range(len(ex) - 1)]
    jtxt = []
    for run, (cnt, reads) in J.items():
        jtxt.append(f"{run}({BAMS[run]}): {reads} reads in locus; annotated introns " +
                    ",".join(str(cnt.get(iv, 0)) for iv in introns))
    mp = miniprot_other_assemblies(g, s)
    mp.to_csv(O / f"{g}.miniprot_summary.tsv", sep="\t", index=False)
    mtxt = []
    for t, h in mp.groupby("assembly"):
        h = h.sort_values(["n_match", "contig", "t_start"], ascending=[False, True, True], kind="mergesort")
        top = h.iloc[0]
        mtxt.append(f"{t}: best {top.contig}:{top.t_start}-{top.t_end} covers query {top.q_start}-{top.q_end}/{top.qlen} "
                    f"({top.n_match}/{top.aln_len} identical)" + (f"; {len(h) - 1} further alignments" if len(h) > 1 else ""))
    bl = blast_other_species(g, s)
    btxt = []
    if len(bl):
        best = bl.sort_values(["tag", "bits", "s"], ascending=[True, False, True], kind="mergesort").drop_duplicates("tag")
        for x in best.itertuples():
            pc = P.family_class.get(x.s, "NA"); pu = P.unit_classes.get(x.s, "NA")
            qcov = bl[bl.s == x.s]
            btxt.append(f"{x.tag} {x.s.split('|')[1]} ({x.slen} aa; {pc}; units {pu}; query {qcov.qstart.astype(int).min()}-{qcov.qend.astype(int).max()})")
        bl.to_csv(O / f"{g}.blastp_taeniids.tsv", sep="\t", index=False)
    cw = pd.read_csv(ROOT / "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv", sep="\t")
    gb = cw[cw.validated_wbps_gene == g]
    gbtxt = "; ".join(f"{r.tsol_gb_gene} {r.len_gb} aa ({r.validated_relation}, {r.validated_pident}% id)" for r in gb.itertuples())
    exon_aa, pos = [], 1
    for e in sorted(ex, key=lambda e: -e[1]) if ex[0][3] == "-" else ex:
        n = (e[2] - e[1] + 1) / 3; exon_aa.append(f"{pos:.0f}-{pos + n - 1:.0f}"); pos += n
    prot_row("R1-01 bridging 499-aa protein (UniProt A0ACN2YQD6)", g,
             f"WBPS model {ctg} {ex[0][3]} {len(ex)} coding exons (protein aa per exon {', '.join(exon_aa)}); "
             f"GenBank model of the same locus: {gbtxt or 'none'} (same annotation evidence, not independent); "
             f"RNA-seq: {' | '.join(jtxt)}; other assemblies (miniprot): {' | '.join(mtxt)}; "
             f"best blastp hits in other taeniid proteomes: {' | '.join(btxt) or 'none (E<=1e-10)'}")
    prot_row("R1-01 bridging protein, GenBank model", gb.tsol_gb_gene.iloc[0], "GenBank model of the TsM_000495600 locus")
    # 4: TsM_000955400 next to TSOL18
    prot_row("R2-39 TSOL18-adjacent FnIII gene", "TsM_000955400",
             "N-terminal unit first in row; cluster ids are those of fn3_unit_clusters.tsv (see fn3_cluster_summary.tsv for content)")
    prot_row("R2-39 reference: TSOL18 WBPS model", "TsM_000390400", "TSOL18 (WBPS model, 151 aa incl. mis-annotated 3' end)")
    # 5: usherin control
    prot_row("control: usherin-like", "TsM_001066600", "round-0 OAF18 HMM hit at E=5e-14 but best hit usherin")
    # 6: TsM_000958000 and the 18 vs 17 discrepancy
    prot_row("R2-38/R1-39 18 vs 17 oncA-like genes", "TsM_000958000",
             "absent from results/integrated/tsol_adhesome_master.tsv because it has no Pfam-A GA domain at all "
             "(results/domains/tsol_wbps.pfam.tsv) and no other adhesion family, so it is not in the canonical permissive "
             "adhesome (results/integrated/parasite_specific_adhesion_dropped_vs_module09.tsv: 'not in canonical permissive "
             "adhesome (oncA-like / generic FnIII without another adhesion family)'); the master table carries OAF rows "
             "beyond the adhesome only for core OAF loci, not for oncA-like genes -> 18 (module 10) vs 17 (master)")
    # 7: C14 pairs
    for a, b in [("TSMEX_008042", "TsM_001169900"), ("TSMEX_011772", "TsM_001221200")]:
        for gg in (a, b):
            prot_row(f"C14 WBPS/GenBank pair {a}/{b}", gg, "same locus, different gene-model extent")
    T = pd.DataFrame(rows)
    allP = pd.concat([pd.read_csv(CL / f"{t}.proteins.tsv", sep="\t") for t in ["tsol_wbps", "tsol_gb"] + TAENIID_OTHER + NONTAENIID])
    allseq = {}
    for t in ["tsol_wbps", "tsol_gb"] + TAENIID_OTHER + NONTAENIID:
        allseq.update(C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa"))
    MX = mixed_architecture(allP, allseq)
    print(MX[["tag", "gene_id", "length", "unit_order", "n_other_species_best_hit_mixed"]].to_string())
    CA = candidates(C.rule())
    print(CA[["gene_id", "length", "unit", "best_OAF_bits", "best_generic_bits", "best_OAF_bits_incl_same_species",
              "best_generic_bits_incl_same_species", "nearest_named_OAF_prototype", "candidate_status"]].to_string())
    T.to_csv(RES / "membership_named_cases.tsv", sep="\t", index=False, na_rep="NA")
    print(T[["case", "gene_id", "old_class", "new_family_class", "integrity_flags"]].to_string())
    # 8: OG0000011 composition under the new classes
    g2h = pd.read_csv(ROOT / "data/orthology/gene2hog.tsv", sep="\t")
    og = g2h[g2h.hog_N0 == "OG0000011"].copy()
    allP = pd.concat([pd.read_csv(CL / f"{t}.proteins.tsv", sep="\t") for t in
                      ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor"]])
    gid = dict(zip(allP.tag + "|" + allP.gene_id, allP.family_class))
    og["tag"] = og.of_id.str.split("|").str[0]
    og["new_family_class"] = og.of_id.map(gid).fillna("none (no unit, no full-length hit)")
    oldc = {**{f"{t}|{i.split('|')[1]}": c for i, t, c in zip(old.index, old.tag, old.category)}}
    og["old_category"] = og.of_id.map(oldc).fillna("not in round-0 table")
    og.to_csv(RES / "oaf_orthogroup_OG0000011_r1.tsv", sep="\t", index=False)
    print(og.groupby(["tag", "new_family_class"]).size().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main()
