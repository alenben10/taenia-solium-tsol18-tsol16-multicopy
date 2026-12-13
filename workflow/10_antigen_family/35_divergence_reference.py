#!/usr/bin/env python3
"""R1-03 (e): put the Taeniidae-Hymenolepididae (and Taeniidae-Mesocestoides, cestode-trematode)
divergence on the same axis as the recall calibration.

(i) Genome-wide: orthogroups of the OrthoFinder run on disk (data/orthology/orthofinder/run/
    Results_ultrasens/Orthogroups/Orthogroups.GeneCount.tsv) that are single-copy in all of
    tsol_wbps, emul, htae, hmic, mcor and sman (the same gene set for every pair). Each pair is
    aligned (semi-global BLOSUM62, gap -11/-1); kept if >= 50 aligned columns covering >= 50 % of the
    shorter protein. Per pair: identity over aligned columns, p-distance, Poisson distance -ln(1-p) and
    the ML distance under LG + discrete gamma (alpha 1, 4 categories; same model as the simulation).
(ii) Family-specific: FnIII units of OAF members (32_recall_leave_out.py targets: UniProt seed units +
    proteome member units, type = subfamily of the best core seed) compared across genera within the
    same type: for every unit of genus A the nearest unit (highest identity) of genus B; median of the
    nearest-unit ML distances and identities. Rate ratio = family median distance / genome-wide median
    distance of the matching genus pair (Taenia-Echinococcus: tsol-emul; Taenia-Hydatigera: tsol-htae).
    Nearest-unit distances among expanded paralogues are a LOWER bound of orthologue distances, so the
    ratio (and the extrapolated distance) is conservative towards detectability.
    A conservative variant uses the 5th percentile of the family nearest-unit distances (slowest plausible
    rate; columns *_conservative_q05).
    These nearest-unit distances are PARALOGUE distances for 18K/16K/45W (no Echinococcus orthologue exists)
    and are kept only as an UPPER BOUND of the family rate (kind = paralogue_*).
(iv) ORTHOLOGUE-based rate (function orthologue_rates, the estimate used for the deliverable): one-to-one
    orthologues by unambiguous reciprocal best hit (phmmer, fixed Z; best and reciprocal best >= 1/0.9 x the
    second-best hit to a different sequence; sequences >= 90 % identical to the best hit / to the query are
    treated as the same copy: UniProt cDNA vs gene model of the same gene, isolate variants, collapsed duplicates) from named anchors: 18K TSOL18 O96346, 16K TSOL16A Q867R3, Tso31 Tso31a Q08EV8 (Taenia
    species only), EG95 Q24797 (EG95 - EM95), plus every EG95-type Echinococcus sequence vs Taenia /
    Hydatigera pools (cross-genus RBH pairs). Species pools: UniProt family entries (by organism), round-0
    proteome members, and for T. pisiformis / T. hydatigena / T. crassiceps the genome copies (miniprot
    translations, qcov >= 0.8, no frameshift/stop, best alignment per locus) of 31_genome_search_r1.sh.
    Distances on mature proteins (EMBOSS sigcleave top site, minweight 3.5, cleavage after residue 14-40,
    else untrimmed) and on FnIII units (production OAF_FN3 envelopes >= 10 bits +-5 aa, paired by order).
    Genome-wide reference for the SAME species pair: 1,543 orthogroups single-copy in tsol_wbps, tsag, tasi,
    tmul, emul, egra, htae, hmic and mcor. Ratio = family ML distance / genome-wide median ML distance of the
    pair; pairs with genome-wide median < 0.05 substitutions/site (sister species) are reported but not
    used in the summary. Expected distance at Taeniidae-Hymenolepididae / -Mesocestoididae = ratio x
    genome-wide median of tsol-hmic / tsol-mcor (9-species set); interval = inter-quartile and full range
    of the ratios.
(iii) Expected distance of an OAF orthologue at older splits = ratio x genome-wide median distance of
    tsol-hmic (Taeniidae-Hymenolepididae), tsol-mcor (-Mesocestoididae), tsol-sman (cestode-trematode);
    expected identity from the LG+G4 model at that distance. 95 % intervals from 1000 bootstrap
    resamples of orthogroups and of family units (fixed seed).
Output: results/antigen_family/divergence_reference_points.tsv (+ per-pair detail in
        data/antigen_family/r1_recall/divergence/).
Run:  nice -n 10 python3 -I workflow/10_antigen_family/35_divergence_reference.py
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import collections, importlib, itertools, sys
from pathlib import Path

import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, P, RES, RW = C.ROOT, C.PROF, C.RES, C.RW
O = RW / "divergence"; O.mkdir(parents=True, exist_ok=True)
OF = ROOT / "data/orthology/orthofinder/run/Results_ultrasens/Orthogroups"
SP = ["tsol_wbps", "emul", "htae", "hmic", "mcor", "sman"]
PAIRS = [("tsol_wbps", "emul"), ("tsol_wbps", "htae"), ("tsol_wbps", "hmic"), ("tsol_wbps", "mcor"), ("tsol_wbps", "sman"),
         ("emul", "hmic"), ("emul", "mcor")]
SPLIT = {"tsol_wbps-emul": "Taenia-Echinococcus", "tsol_wbps-htae": "Taenia-Hydatigera",
         "tsol_wbps-hmic": "Taeniidae-Hymenolepididae", "tsol_wbps-mcor": "Taeniidae-Mesocestoididae",
         "tsol_wbps-sman": "Cestoda-Trematoda", "emul-hmic": "Taeniidae-Hymenolepididae (Echinococcus)",
         "emul-mcor": "Taeniidae-Mesocestoididae (Echinococcus)"}
Q = [5, 25, 50, 75, 95]


def main():
    lg = C.LG(alpha=1.0, ncat=4)
    rng = np.random.default_rng(C.SEED)
    # ---------------- (i) genome-wide single-copy orthologues ----------------
    det_f = O / "sco_pairs.tsv"
    if not det_f.exists():
        gc = pd.read_csv(OF / "Orthogroups.GeneCount.tsv", sep="\t", index_col=0)
        ogs = gc.index[(gc[SP] == 1).all(axis=1)]
        og = pd.read_csv(OF / "Orthogroups.tsv", sep="\t", index_col=0).loc[ogs, SP]
        seq = {}
        for t in SP:
            for k, v in C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa").items():
                seq["|".join(k.split("|")[:2])] = v
        rows = []
        for i, (o, r) in enumerate(og.iterrows()):
            for a, b in PAIRS:
                ga, gb = r[a].strip(), r[b].strip()
                if ga not in seq or gb not in seq:
                    continue
                sa, sb, pid, n, cov = C.pair_aln(seq[ga], seq[gb])
                if n < 50 or cov < 0.5:
                    continue
                d, _ = lg.ml_distance(sa, sb)
                rows.append(dict(orthogroup=o, pair=f"{a}-{b}", gene_a=ga, gene_b=gb, aligned_cols=n, coverage=round(cov, 3),
                                 identity=round(100 * pid, 2), p_distance=round(1 - pid, 4),
                                 poisson_distance=round(-np.log(max(pid, 1e-6)), 4), ml_distance_lg_g4=round(d, 4)))
            if i % 200 == 0:
                print("orthogroups", i, len(ogs), flush=True)
        pd.DataFrame(rows).to_csv(det_f, sep="\t", index=False)
    D = pd.read_csv(det_f, sep="\t")
    out = []
    gmed = {}
    for pair, g in D.groupby("pair"):
        row = dict(kind="genome_wide_single_copy_orthologues", comparison=pair, split=SPLIT[pair], type="NA", n=len(g))
        for col in ("identity", "poisson_distance", "ml_distance_lg_g4"):
            for q in Q:
                row[f"{col}_q{q:02d}"] = round(float(np.percentile(g[col], q)), 4)
        row["n_saturated_ml"] = int((g.ml_distance_lg_g4 >= 9.99).sum())
        bs = [np.median(rng.choice(g.ml_distance_lg_g4.values, len(g))) for _ in range(1000)]
        row["ml_distance_median_ci95"] = f"{np.percentile(bs, 2.5):.4f}-{np.percentile(bs, 97.5):.4f}"
        gmed[pair] = (g.ml_distance_lg_g4.values, float(np.median(g.ml_distance_lg_g4)))
        out.append(row)
    # ---------------- (ii) family-specific cross-genus distances ----------------
    tg = C.read_fasta(RW / "targets/targets.fa")
    H = pd.read_csv(RW / "heldout_scores.tsv", sep="\t")
    U = H[(H.scenario == "full") & (H.target_set.isin(["seed_unit", "member_unit"]))].copy()
    U["seq"] = [tg[("seedU|" if ts == "seed_unit" else "memU|") + t] for ts, t in zip(U.target_set, U.target_id)]
    U = U.drop_duplicates("seq")  # identical units (seed and proteome copy of the same gene) counted once
    U = U[U.type.isin(["18K", "16K", "45W_Tso31", "EG95", "oncB"])]
    fam_rows = []
    for ty, g in U.groupby("type"):
        for A, B, gp in (("Taenia", "Echinococcus", "tsol_wbps-emul"), ("Taenia", "Hydatigera", "tsol_wbps-htae"),
                         ("Echinococcus", "Hydatigera", None)):
            a, b = g[g.genus == A], g[g.genus == B]
            if len(a) == 0 or len(b) == 0:
                continue
            for direction, (X, Y) in (("A_to_B", (a, b)), ("B_to_A", (b, a))):
                for r in X.itertuples():
                    cand = sorted(((C.aln_score(r.seq, s), k) for k, s in zip(Y.target_id, Y.seq)), reverse=True)[:5]
                    best = None
                    for _, k in cand:
                        sa, sb, pid, n, cov = C.pair_aln(r.seq, Y.loc[Y.target_id == k, "seq"].iloc[0])
                        if n >= 40 and (best is None or pid > best[0]):
                            best = (pid, sa, sb, k, n)
                    if best:
                        d, _ = lg.ml_distance(best[1], best[2])
                        fam_rows.append(dict(type=ty, genera=f"{A}-{B}", direction=direction, unit=r.target_id, nearest=best[3],
                                             identity=round(100 * best[0], 2), ml_distance_lg_g4=round(d, 4), aligned_cols=best[4],
                                             genome_pair=gp or "NA"))
    F = pd.DataFrame(fam_rows)
    F.to_csv(O / "family_cross_genus_nearest.tsv", sep="\t", index=False)
    for (ty, gen), g in F.groupby(["type", "genera"]):
        row = dict(kind="paralogue_nearest_unit_cross_genus", comparison=gen, split=gen, type=ty, n=len(g))
        for col in ("identity", "ml_distance_lg_g4"):
            for q in Q:
                row[f"{col}_q{q:02d}"] = round(float(np.percentile(g[col], q)), 4)
        out.append(row)
        gp = g.genome_pair.iloc[0]
        if gp == "NA":
            continue
        gvals, gm = gmed[gp]
        fm = float(np.median(g.ml_distance_lg_g4))
        ratio = fm / gm
        # conservative (slowest plausible family rate): 5th percentile of the nearest-unit distances
        ratio_c = float(np.percentile(g.ml_distance_lg_g4, 5)) / gm
        bsr = []
        for _ in range(1000):
            bsr.append(np.median(rng.choice(g.ml_distance_lg_g4.values, len(g))) / np.median(rng.choice(gvals, len(gvals))))
        lo, hi = np.percentile(bsr, [2.5, 97.5])
        out.append(dict(kind="paralogue_rate_ratio_upper_bound", comparison=f"{gen} family / {gp} genome-wide", split=gen, type=ty, n=len(g),
                        ratio=round(ratio, 3), ratio_ci95=f"{lo:.3f}-{hi:.3f}", family_median_ml=round(fm, 4), genome_median_ml=round(gm, 4)))
        for sp in ("tsol_wbps-hmic", "tsol_wbps-mcor", "tsol_wbps-sman"):
            sv, sm = gmed[sp]
            exp = ratio * sm
            bse = [r_ * np.median(rng.choice(sv, len(sv))) for r_ in bsr]
            elo, ehi = np.percentile(bse, [2.5, 97.5])
            out.append(dict(kind="expected_distance_paralogue_upper_bound", comparison=f"rate from {gen} ({ty}) x {sp}", split=SPLIT[sp],
                            type=ty, n=len(g), ratio=round(ratio, 3), ratio_ci95=f"{lo:.3f}-{hi:.3f}",
                            expected_ml_distance=round(exp, 3), expected_ml_distance_ci95=f"{elo:.3f}-{ehi:.3f}",
                            expected_identity=round(100 * lg.expected_identity(min(exp, 10)), 1),
                            expected_identity_ci95=f"{100 * lg.expected_identity(min(ehi, 10)):.1f}-{100 * lg.expected_identity(min(elo, 10)):.1f}",
                            genome_median_ml=round(sm, 4),
                            ratio_conservative_q05=round(ratio_c, 3), expected_ml_distance_conservative_q05=round(ratio_c * sm, 3),
                            expected_identity_conservative_q05=round(100 * lg.expected_identity(min(ratio_c * sm, 10)), 1)))
    out += orthologue_rates(lg, rng)
    R = pd.DataFrame(out)
    R.to_csv(RES / "divergence_reference_points.tsv", sep="\t", index=False, na_rep="NA")
    pd.set_option("display.width", 250)
    print(R.drop(columns=[c for c in R.columns if c.endswith(("q05", "q95"))]).to_string())



# ---------------- (iv) orthologue-based family rate ----------------
ORG2SP = {"Taenia solium": "tsol", "Taenia saginata": "tsag", "Taenia asiatica": "tasi", "Taenia multiceps": "tmul",
          "Taenia ovis": "tovi", "Taenia pisiformis": "tpis", "Echinococcus granulosus": "egra",
          "Echinococcus multilocularis": "emul", "Hydatigera taeniaeformis": "htae"}
TAG2SP = {"tsol_wbps": "tsol", "tsag": "tsag", "tasi": "tasi", "tmul": "tmul", "emul": "emul", "egra": "egra", "htae": "htae"}
SP2OF = {"tsol": "tsol_wbps", "tsag": "tsag", "tasi": "tasi", "tmul": "tmul", "emul": "emul", "egra": "egra", "htae": "htae", "tcra": "tcra"}
MIN_GW = 0.02  # pairs whose genome-wide median is below this (T. saginata-T. asiatica, 0.006) are not summarised
TAENIA = ["tsol", "tsag", "tasi", "tmul", "tovi", "tpis", "thyd", "tcra"]
ANCHORS = {"18K": ("O96346", TAENIA), "16K": ("Q867R3", TAENIA), "Tso31": ("Q08EV8", TAENIA), "EG95": ("Q24797", ["emul"])}
SAME = 0.90  # sequences >= 90 % identical within a species = one copy (same gene / allele / collapsed duplicate)
SP9 = ["tsol_wbps", "tsag", "tasi", "tmul", "emul", "egra", "htae", "hmic", "mcor"]


def build_pool():
    seedtab = pd.read_csv(P / "family_uniprot_seed_table.tsv", sep="\t")
    useq = C.read_fasta(P / "family_uniprot.fa")
    pool, sp_of, sub_of = {}, {}, {}
    for r in seedtab.itertuples():
        sp = ORG2SP.get(" ".join(str(r.organism).split()[:2]))
        if sp:
            pool[r.accession] = useq[r.accession]; sp_of[r.accession] = sp; sub_of[r.accession] = r.seed_subfamily
    mem = pd.read_csv(C.MEMBERS, sep="\t")
    mem["sub"] = mem.best_core_hit.str.split("|").str[1]
    for t in TAG2SP:
        sq = C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa")
        for r in mem[mem.tag == t].itertuples():
            pool[r.protein] = sq[r.protein].rstrip("*"); sp_of[r.protein] = TAG2SP[t]; sub_of[r.protein] = r.sub
    G = ROOT / "data/antigen_family/genome_search_r1"
    for t in ("tpis", "thyd", "tcra"):
        m = pd.read_csv(G / f"{t}.miniprot_raw.tsv", sep="\t")
        pr = {k.split("|")[1]: v for k, v in C.read_fasta(G / f"{t}.miniprot_proteins.faa").items()}
        m = m[(m.qcov >= 0.8) & (m.frameshift == 0) & (m.stopcodon == 0)].sort_values("AS", ascending=False)
        kept = []
        for r in m.itertuples():
            if any(k.contig == r.contig and k.strand == r.strand and k.end >= r.start and k.start <= r.end for k in kept):
                continue
            kept.append(r)
            nm = f"{t}|{r.contig}:{r.start}-{r.end}{r.strand}"
            seq_ = pr[r.aln_id].replace("*", "")
            if len(seq_) >= 80:
                pool[nm] = seq_; sp_of[nm] = t; sub_of[nm] = r.query_type
    # identical sequences within a species once
    seen, out = set(), {}
    for k, v in pool.items():
        if (sp_of[k], v) not in seen:
            seen.add((sp_of[k], v)); out[k] = v
    return out, sp_of, sub_of


def mature(pool):
    f = O / "orth_pool.fa"
    C.write_fasta(pool, f)
    rep = O / "orth_pool.sigcleave.tsv"
    import hashlib
    sig = hashlib.md5("".join(f">{k}{v}" for k, v in pool.items()).encode()).hexdigest()
    done = O / "orth_pool.sigcleave.done"
    if not rep.exists() or not done.exists() or done.read_text().strip() != sig:
        # sigcleave (EMBOSS 6.6, env adhesome-antigen) reads ONE sequence per call: called per sequence,
        # -auto (never prompt), stdin closed
        import os, subprocess, tempfile
        env_ = _ap.env_prefix("adhesome-antigen")
        ev = dict(os.environ, EMBOSS_ACDROOT=f"{env_}/share/EMBOSS/acd/", EMBOSS_DATA=f"{env_}/share/EMBOSS/data/")
        lines = []
        with tempfile.TemporaryDirectory(dir=O) as td:
            for k, v in pool.items():
                tf = Path(td) / "q.fa"; tf.write_text(f">q\n{v}\n")  # neutral id: EMBOSS parses ':'/'-' in ids (slow)
                r = subprocess.run(["nice", "-n", "10", f"{env_}/bin/_sigcleave", "-auto", "-sequence", str(tf), "-minweight", "3.5",
                                    "-outfile", "stdout", "-rformat2", "excel"], env=ev, stdin=subprocess.DEVNULL,
                                   capture_output=True, text=True)
                lines += [k + l[l.index("\t"):] for l in r.stdout.splitlines() if l and not l.startswith(("Report on", "SeqName"))]
        rep.write_text("SeqName\tStart\tEnd\tScore\tStrand\tmature_peptide\n" + "\n".join(lines) + "\n")
        done.write_text(sig + "\n")
    cut = {}
    for l in open(rep):
        x = l.rstrip("\n").split("\t")
        if len(x) < 4 or x[0] == "SeqName":
            continue
        k, e, sc = x[0], int(x[2]), float(x[3])
        if 14 <= e <= 40 and (k not in cut or sc > cut[k][1]):
            cut[k] = (e, sc)
    return {k: v[cut[k][0]:] if k in cut else v for k, v in pool.items()}, cut


def units_of(pool):
    f = O / "orth_pool.fa"
    dt = O / "orth_pool_fn3.domtbl"
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {dt} {P}/OAF_FN3.hmm {f}")
    u = collections.defaultdict(list)
    for r in C.domtbl(dt):
        if r["dbits"] >= 10:
            u[r["target"]].append((r["env_from"], r["env_to"]))
    res = {}
    for k, iv in u.items():
        s_ = pool[k]; keep = []
        for a, b in sorted(iv):
            if keep and a <= keep[-1][1]:
                continue
            keep.append((a, b))
        res[k] = [s_[max(0, a - 6):min(len(s_), b + 5)] for a, b in keep]
    return res


def tcra_reference(lg):
    """genome-wide T. solium - T. crassiceps reference: tsol genes of the 9-species single-copy orthogroups,
    reciprocal best blastp hit in the T. crassiceps GCA_023375655.1 proteome (vs the whole tsol proteome back)"""
    gc = pd.read_csv(OF / "Orthogroups.GeneCount.tsv", sep="\t", index_col=0)
    og = pd.read_csv(OF / "Orthogroups.tsv", sep="\t", index_col=0).loc[gc.index[(gc[SP9] == 1).all(axis=1)], "tsol_wbps"]
    ts = {"|".join(k.split("|")[:2]): (k, v.rstrip("*")) for k, v in C.read_fasta(ROOT / "data/proteomes/tsol_wbps.longest_isoform.faa").items()}
    q = {g.strip(): ts[g.strip()][1] for g in og if g.strip() in ts}
    C.write_fasta(q, O / "tcra_ref_query.fa")
    tc = C.read_fasta(ROOT / "data/antigen_family/genome_search_r1/tcra.proteins.fa")
    C.write_fasta({k: v.rstrip("*") for k, v in tc.items()}, O / "tcra_db.fa")
    C.write_fasta({k: v[1] for k, v in ts.items()}, O / "tsol_db.fa")
    for d in ("tcra_db", "tsol_db"):
        C.sh(f"makeblastdb -in {O}/{d}.fa -dbtype prot -out {O}/{d} > /dev/null")
    fw, rv = O / "tcra_fw.tsv", O / "tcra_rv.tsv"
    if not fw.exists():
        C.sh(f"blastp -num_threads 1 -evalue 1e-5 -max_target_seqs 5 -outfmt '6 qseqid sseqid bitscore' -query {O}/tcra_ref_query.fa -db {O}/tcra_db > {fw}.tmp && mv {fw}.tmp {fw}")
    bf = {}
    for l in open(fw):
        a, b, sc = l.split(); sc = float(sc)
        if a not in bf or sc > bf[a][1]:
            bf[a] = (b, sc)
    C.write_fasta({b: tc[b].rstrip("*") for b, _ in set(bf.values())}, O / "tcra_back_query.fa")
    if not rv.exists():
        C.sh(f"blastp -num_threads 1 -evalue 1e-5 -max_target_seqs 5 -outfmt '6 qseqid sseqid bitscore' -query {O}/tcra_back_query.fa -db {O}/tsol_db > {rv}.tmp && mv {rv}.tmp {rv}")
    br = {}
    for l in open(rv):
        a, b, sc = l.split(); sc = float(sc)
        if a not in br or sc > br[a][1]:
            br[a] = (b, sc)
    rows = []
    for g, (b, _) in bf.items():
        if "|".join(br.get(b, ("", 0))[0].split("|")[:2]) == g:
            sa, sb, pid, n, cov = C.pair_aln(q[g], tc[b])
            if n >= 50 and cov >= 0.5:
                rows.append(dict(pair="tcra-tsol_wbps", orthogroup=g, identity=round(100 * pid, 2), ml=round(lg.ml_distance(sa, sb)[0], 4)))
    print("tcra reference RBH pairs:", len(rows), "of", len(q), flush=True)
    return pd.DataFrame(rows)


def orthologue_rates(lg, rng):
    pool, sp_of, sub_of = build_pool()
    mat, cut = mature(pool)
    U = units_of(pool)
    tbl = O / "orth_pool_phmmer.tbl"
    if not tbl.exists():
        C.sh(f"{C.PHMMER} -E 10 --noali -o /dev/null --tblout {tbl}.tmp {O}/orth_pool.fa {O}/orth_pool.fa && mv {tbl}.tmp {tbl}")
    hits = collections.defaultdict(dict)
    for r in C.tblout(tbl):
        if r["target"] != r["query"]:
            hits[r["query"]][r["target"]] = max(r["bits"], hits[r["query"]].get(r["target"], 0))
    ident_cache = {}

    def ident(a, b):
        k = tuple(sorted((a, b)))
        if k not in ident_cache:
            ident_cache[k] = C.pair_aln(pool[a], pool[b])[2]
        return ident_cache[k]

    def best_in(q, sp):
        h = sorted(((b, t) for t, b in hits[q].items() if sp_of[t] == sp), reverse=True)
        if not h:
            return None, 0.0, 0.0
        top = h[0][1]
        sec = [b for b, t in h[1:] if ident(top, t) < SAME]
        return top, h[0][0], (sec[0] if sec else 0.0)

    def rbh(q, sp):
        b, bb, b2 = best_in(q, sp)
        if b is None:
            return None, "no_hit"
        back, kb, k2 = best_in(b, sp_of[q])
        if back is None or not (back == q or ident(back, q) >= SAME):
            return None, "not_reciprocal"
        if b2 > 0.9 * bb or k2 > 0.9 * kb:
            return None, "ambiguous"
        return b, "ok"

    pairs, setlog = [], []
    for ty, (anc, species) in ANCHORS.items():
        members = {sp_of[anc]: anc}
        for sp in species:
            if sp == sp_of[anc]:
                continue
            b, st = rbh(anc, sp)
            setlog.append(dict(type=ty, anchor=anc, species=sp, partner=b or "NA", status=st))
            if b:
                members[sp] = b
        for a, b in itertools.combinations(sorted(members), 2):
            pairs.append((ty, "named_orthologue_set", members[a], members[b]))
    # EG95-type cross-genus RBH pairs (Echinococcus vs Taenia / Hydatigera species pools)
    n_try = 0
    for q in [k for k in pool if sp_of[k] in ("egra", "emul") and sub_of.get(k) == "OAF95"]:
        for sp in ("tsol", "tsag", "tasi", "tmul", "htae", "emul" if sp_of[q] == "egra" else "egra"):
            n_try += 1
            b, st = rbh(q, sp)
            setlog.append(dict(type="EG95_cross_genus", anchor=q, species=sp, partner=b or "NA", status=st))
            if b:
                how = "within_Echinococcus_rbh" if sp in ("egra", "emul") else "cross_genus_rbh"
                if not any(p_[2:] in ((q, b), (b, q)) for p_ in pairs):
                    pairs.append(("EG95", how, q, b))
    pd.DataFrame(setlog).to_csv(O / "orthologue_rbh_log.tsv", sep="\t", index=False)
    # genome-wide reference on the 9-species single-copy set
    gwf = O / "sco9_pairs.tsv"
    needed = set()
    for ty, how, a, b in pairs:
        x, y = SP2OF.get(sp_of[a]), SP2OF.get(sp_of[b])
        if x and y:
            needed.add(tuple(sorted((x, y))))
    needed |= {("hmic", "tsol_wbps"), ("mcor", "tsol_wbps")}
    done = pd.read_csv(gwf, sep="\t") if gwf.exists() else pd.DataFrame(columns=["pair"])
    if ("tcra", "tsol_wbps") in needed and "tcra-tsol_wbps" not in set(done.pair):
        done = pd.concat([done, tcra_reference(lg)], ignore_index=True)
        done.to_csv(gwf, sep="\t", index=False)
    todo = [p_ for p_ in sorted(needed) if f"{p_[0]}-{p_[1]}" not in set(done.pair) and "tcra" not in p_]
    if todo:
        gc = pd.read_csv(OF / "Orthogroups.GeneCount.tsv", sep="\t", index_col=0)
        og = pd.read_csv(OF / "Orthogroups.tsv", sep="\t", index_col=0).loc[gc.index[(gc[SP9] == 1).all(axis=1)], SP9]
        seq = {}
        for t in set(x for p_ in todo for x in p_):
            for k, v in C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa").items():
                seq["|".join(k.split("|")[:2])] = v
        rows = []
        for a, b in todo:
            for o, r in og.iterrows():
                ga, gb = r[a].strip(), r[b].strip()
                if ga in seq and gb in seq:
                    sa, sb, pid, n, cov = C.pair_aln(seq[ga], seq[gb])
                    if n >= 50 and cov >= 0.5:
                        rows.append(dict(pair=f"{a}-{b}", orthogroup=o, identity=round(100 * pid, 2), ml=round(lg.ml_distance(sa, sb)[0], 4)))
            print("genome-wide pair done", a, b, flush=True)
        done = pd.concat([done, pd.DataFrame(rows)], ignore_index=True)
        done.to_csv(gwf, sep="\t", index=False)
    gw = done.groupby("pair").agg(n=("ml", "size"), med=("ml", "median"), idm=("identity", "median"))
    out, det = [], []
    for ty, how, a, b in pairs:
        x, y = SP2OF.get(sp_of[a]), SP2OF.get(sp_of[b])
        key = "-".join(sorted((x, y))) if x and y else None
        for level in ("mature_protein", "fnIII_unit"):
            if level == "mature_protein":
                comps = [(mat[a], mat[b], "")]
            else:
                ua, ub = U.get(a, []), U.get(b, [])
                comps = [(ua[i], ub[i], f"unit{i + 1}") for i in range(min(len(ua), len(ub)))]
            for sa_, sb_, lab in comps:
                al_a, al_b, pid, n, cov = C.pair_aln(sa_, sb_)
                d = lg.ml_distance(al_a, al_b)[0]
                gm = gw.at[key, "med"] if key in gw.index else np.nan
                det.append(dict(type=ty, set=how, seq_a=a, species_a=sp_of[a], seq_b=b, species_b=sp_of[b], level=level, unit=lab,
                                identity=round(100 * pid, 2), ml_distance=round(d, 4), aligned_cols=n,
                                genome_pair=key or "NA", genome_median_ml=gm,
                                genome_median_identity=gw.at[key, "idm"] if key in gw.index else np.nan,
                                ratio=d / gm if gm == gm and gm > 0 else np.nan,
                                used_in_summary=bool(gm == gm and gm >= MIN_GW)))
    D = pd.DataFrame(det)
    D.to_csv(O / "orthologue_pair_distances.tsv", sep="\t", index=False, na_rep="NA")
    for r in D.itertuples():
        out.append(dict(kind="orthologue_pair", comparison=f"{r.seq_a} ({r.species_a}) - {r.seq_b} ({r.species_b}) {r.unit}".strip(),
                        split=r.genome_pair, type=r.type, n=1, level=r.level, identity_q50=r.identity, ml_distance_lg_g4_q50=r.ml_distance,
                        genome_median_ml=r.genome_median_ml, ratio=round(r.ratio, 3) if r.ratio == r.ratio else np.nan,
                        orthologue_set=r.set, used_in_summary=r.used_in_summary))
    for k, g in gw.iterrows():
        out.append(dict(kind="genome_wide_sco9_pair", comparison=k, split=k, type="NA", n=int(g.n), identity_q50=g.idm,
                        ml_distance_lg_g4_q50=round(g.med, 4)))
    sv = {sp_: gw.at["-".join(sorted(("tsol_wbps", sp_))), "med"] for sp_ in ("hmic", "mcor")}
    use = D[D.used_in_summary]
    use = use.assign(setclass=np.where(use.set == "cross_genus_rbh", "cross_genus_EG95_rbh", "within_genus_orthologues"))
    groups = [(f"{ty}:{st}", lev, g) for (ty, st, lev), g in use.groupby(["type", "set", "level"])] + \
             [(f"all_types:{sc}", lev, g) for (sc, lev), g in use.groupby(["setclass", "level"])]
    for ty, lev, g in groups:
        r_ = g.ratio.values
        q = np.percentile(r_, [0, 25, 50, 75, 100])
        out.append(dict(kind="orthologue_rate_ratio", comparison=f"{ty} {lev} (pairs with genome-wide median >= {MIN_GW})", split="NA",
                        type=ty, level=lev, n=len(g), ratio=round(q[2], 3), ratio_iqr=f"{q[1]:.3f}-{q[3]:.3f}",
                        ratio_range=f"{q[0]:.3f}-{q[4]:.3f}", n_species_pairs=g.genome_pair.nunique()))
        for sp_, lab in (("hmic", "Taeniidae-Hymenolepididae"), ("mcor", "Taeniidae-Mesocestoididae")):
            e = q * sv[sp_]
            out.append(dict(kind="expected_oaf_orthologue_distance_orthologue_rate", comparison=f"{ty} {lev} ratio x tsol_wbps-{sp_} genome-wide",
                            split=lab, type=ty, level=lev, n=len(g), ratio=round(q[2], 3), genome_median_ml=round(sv[sp_], 4),
                            expected_ml_distance=round(e[2], 3), expected_ml_distance_iqr=f"{e[1]:.3f}-{e[3]:.3f}",
                            expected_ml_distance_range=f"{e[0]:.3f}-{e[4]:.3f}",
                            expected_identity=round(100 * lg.expected_identity(min(e[2], 10)), 1),
                            expected_identity_iqr=f"{100 * lg.expected_identity(min(e[3], 10)):.1f}-{100 * lg.expected_identity(min(e[1], 10)):.1f}",
                            expected_identity_range=f"{100 * lg.expected_identity(min(e[4], 10)):.1f}-{100 * lg.expected_identity(min(e[0], 10)):.1f}"))
    print("orthologue sets:", pd.DataFrame(setlog).groupby(["type", "status"]).size().to_dict(), "cross-genus EG95 tries:", n_try)
    return out


if __name__ == "__main__":
    main()
