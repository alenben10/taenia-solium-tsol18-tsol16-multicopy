#!/usr/bin/env python3
"""Annotation-based search of the 15 proteomes with the OAF profiles + specificity tests.

* hmmsearch of the 7 subfamily HMMs and the OAF_FN3 domain HMM against every proteome
  (reporting threshold E <= 10 so that the generic FnIII background gets a score as well).
* Generic FnIII background = proteins with Pfam fn3 (PF00041) at the gathering threshold
  (module 05 tables, results/domains/*.pfam.tsv).
* Reciprocal-best-hit (RBH-style) specificity test: every protein with any profile hit at
  E <= 1 is searched with phmmer against REF = OAF seed sequences (subfamily-labelled)
  + all Pfam-fn3(GA) proteins from human, pig, S. mansoni, S. mediterranea, M. lignano
  (generic FnIII proteins: titin/receptor/etc.). The best non-self hit decides the class.
* jackhmmer drift table from 03_build_profiles.py.

Outputs: data/antigen_family/search/*, results/antigen_family/proteome_hits.tsv,
         results/antigen_family/profile_specificity.tsv, jackhmmer_drift.tsv
"""
import collections, re, subprocess
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "data/antigen_family/profiles"
W = ROOT / "data/antigen_family/search"; W.mkdir(parents=True, exist_ok=True)
RES = ROOT / "results/antigen_family"
CPU = "4"
TAGS = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor",
        "sman", "smed", "mlig", "hsap", "sscr"]
BG_TAGS = ["hsap", "sscr", "sman", "smed", "mlig"]


def sh(c):
    subprocess.run(c, shell=True, check=True, executable="/bin/bash")


def read_fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def write_fasta(d, p):
    with open(p, "w") as f:
        for k, s in d.items():
            f.write(f">{k}\n{s}\n")


def domtbl(p):
    rows = []
    for l in open(p):
        if l.startswith("#"):
            continue
        x = l.split()
        rows.append(dict(target=x[0], tlen=int(x[2]), query=x[3], E=float(x[6]), bits=float(x[7]),
                         dom_i=int(x[9]), dom_n=int(x[10]), iE=float(x[12]), dbits=float(x[13]),
                         hmm_from=int(x[15]), hmm_to=int(x[16]), env_from=int(x[19]), env_to=int(x[20])))
    return pd.DataFrame(rows)


def jack_drift(out, core_ids, fn3_bg, label):
    """Per jackhmmer round: targets above the inclusion threshold, split into core-family seeds
    (UniProt OAF core subfamilies), Pfam-fn3(GA) proteins and human/pig proteins."""
    rows, rnd, state, cur = [], 1, None, []
    for l in open(out):
        if l.startswith("@@ Round:"):
            rnd = int(l.split()[-1])
        elif l.startswith("Scores for complete sequences"):
            state, cur = "table", []
        elif state == "table" and "inclusion threshold" in l:
            state = "below"
        elif state == "table":
            x = l[1:].split()  # column 1 holds the jackhmmer +/-/* inclusion marker
            if len(x) >= 9 and re.match(r"^[\d.e+-]+$", x[0]):
                cur.append(x[8])
            elif not l.strip() and cur:
                state = "below"
        if l.startswith("@@ New targets included") or (l.startswith("//") and state is not None):
            if state is None:
                continue
            rows.append(dict(query=label, round=rnd, n_included=len(cur),
                             n_core_family_seeds=sum(1 for t in cur if t in core_ids),
                             n_taeniid_proteome=sum(1 for t in cur if t.split("|")[0] in ("tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra")),
                             n_pfam_fn3_GA_proteins=sum(1 for t in cur if t in fn3_bg),
                             n_noncestode=sum(1 for t in cur if t.split("|")[0] in BG_TAGS),
                             n_human_or_pig=sum(1 for t in cur if t.split("|")[0] in ("hsap", "sscr"))))
            state = None
    return rows


def main():
    sh(f"cat {P}/OAF_subfamilies.hmm {P}/OAF_FN3.hmm > {W}/OAF_all.hmm")
    fam_seed = pd.read_csv(P / "family_uniprot_seed_table.tsv", sep="\t")
    seeds = fam_seed[fam_seed.seed_subfamily != "unassigned"]
    useq = read_fasta(P / "family_uniprot.fa")
    allseq = {}
    for t in TAGS:
        f = ROOT / f"data/proteomes/{t}.longest_isoform.faa"
        allseq.update(read_fasta(f))
        out = W / f"{t}.OAF.domtbl"
        if not out.exists():
            sh(f"hmmsearch --cpu {CPU} -E 10 --domE 10 --noali -o /dev/null --domtblout {out} {W}/OAF_all.hmm {f}")
    d = pd.concat([domtbl(W / f"{t}.OAF.domtbl").assign(tag=t) for t in TAGS])
    d.to_csv(W / "all_proteomes.OAF.domtbl.tsv", sep="\t", index=False)
    # generic FnIII background: Pfam fn3 at GA
    fn3 = set()
    fn3_count = collections.Counter()
    for t in TAGS:
        pf = pd.read_csv(ROOT / f"results/domains/{t}.pfam.tsv", sep="\t", usecols=["seq_id", "pfam_name"])
        ids = pf[pf.pfam_name == "fn3"].seq_id
        fn3.update(ids); fn3_count.update(pf[pf.pfam_name == "fn3"].seq_id)
    # per-protein summary: best subfamily HMM (full-seq) and domain-HMM
    sub = d[d["query"] != "OAF_FN3"].sort_values("bits", ascending=False).drop_duplicates(["target", "query"])
    best = sub.sort_values("bits", ascending=False).drop_duplicates("target").set_index("target")
    dom = d[d["query"] == "OAF_FN3"]
    domsum = dom[dom.iE <= 1e-2].groupby("target").agg(n_fn3_units=("dom_i", "size"), best_unit_bits=("dbits", "max"))
    fullfn3 = d[d["query"] == "OAF_FN3"].drop_duplicates("target").set_index("target")
    prot = pd.DataFrame(index=sorted(set(d.target) | fn3))
    prot["tag"] = [i.split("|")[0] for i in prot.index]
    prot["length"] = [len(allseq.get(i, "")) for i in prot.index]
    prot["best_subfamily_hmm"] = best["query"].reindex(prot.index)
    prot["best_subfamily_bits"] = best["bits"].reindex(prot.index)
    prot["best_subfamily_E"] = best["E"].reindex(prot.index)
    prot["fn3dom_seq_bits"] = fullfn3["bits"].reindex(prot.index)
    prot["fn3dom_seq_E"] = fullfn3["E"].reindex(prot.index)
    prot = prot.join(domsum)
    prot["pfam_fn3_GA"] = prot.index.isin(fn3)
    prot["n_pfam_fn3_GA_domains"] = [fn3_count.get(i, 0) for i in prot.index]
    # second-best subfamily (margin)
    sec = sub.groupby("target")["bits"].apply(lambda s: sorted(s, reverse=True)[1] if len(s) > 1 else float("nan"))
    prot["second_subfamily_bits"] = sec.reindex(prot.index)
    # RBH-style specificity test
    cand = prot[(prot.best_subfamily_E <= 1) | (prot.fn3dom_seq_E <= 1)].index.tolist()
    ref = {f"FAM|{r.seed_subfamily}|{r.accession}": useq[r.accession] for r in seeds.itertuples()}
    bgids = [i for i in fn3 if i.split("|")[0] in BG_TAGS]
    ref.update({f"BG|{i}": allseq[i] for i in bgids})
    write_fasta(ref, W / "rbh_ref.fa")
    # Two-stage RBH (CPU-bounded on a shared machine): blastp of all candidates against REF;
    # phmmer (more sensitive) for candidates <= 1500 aa that blastp cannot place (no hit at
    # E <= 1e-3, or best family and best background hit within 10 % bit score of each other).
    write_fasta({i: allseq[i] for i in cand}, W / "rbh_query_all.fa")
    sh(f"makeblastdb -in {W}/rbh_ref.fa -dbtype prot -out {W}/rbh_ref > /dev/null")
    if not (W / "rbh_blastp.tsv").exists():
        sh(f"blastp -num_threads {CPU} -evalue 1 -max_target_seqs 100 -outfmt '6 qseqid sseqid evalue bitscore' "
           f"-query {W}/rbh_query_all.fa -db {W}/rbh_ref > {W}/rbh_blastp.tmp && mv {W}/rbh_blastp.tmp {W}/rbh_blastp.tsv")
    hits = collections.defaultdict(list)
    for l in open(W / "rbh_blastp.tsv"):
        q, t, E, b = l.split()
        if t.endswith("|" + q) or t == f"BG|{q}":
            continue
        hits[q].append((float(b), float(E), t, "blastp"))
    redo = []
    for q in cand:
        h = sorted([x for x in hits.get(q, []) if x[1] <= 1e-3], reverse=True)
        fb = [x[0] for x in h if x[2].startswith("FAM|")]
        bb = [x[0] for x in h if x[2].startswith("BG|")]
        amb = fb and bb and abs(fb[0] - bb[0]) <= 0.1 * max(fb[0], bb[0])
        if (not h or amb) and len(allseq[q]) <= 1500:
            redo.append(q)
    write_fasta({i: allseq[i] for i in redo}, W / "rbh_query_phmmer.fa")
    if not (W / "rbh_phmmer.tbl.done").exists():
        sh(f"phmmer --cpu {CPU} --noali -E 1 --tblout {W}/rbh_phmmer.tbl -o /dev/null {W}/rbh_query_phmmer.fa {W}/rbh_ref.fa && touch {W}/rbh_phmmer.tbl.done")
    for q in redo:
        hits[q] = []
    for l in open(W / "rbh_phmmer.tbl"):
        if l.startswith("#"):
            continue
        x = l.split()
        t, q, E, b = x[0], x[2], float(x[4]), float(x[5])
        if t.endswith("|" + q) or t == f"BG|{q}":
            continue
        hits[q].append((b, E, t, "phmmer"))
    print("RBH: blastp for", len(cand), "; phmmer re-run for", len(redo))
    rb = []
    for q in prot.index:
        h = sorted(hits.get(q, []), reverse=True)
        fam = [x for x in h if x[2].startswith("FAM|")]
        bg = [x for x in h if x[2].startswith("BG|")]
        rb.append(dict(target=q, rbh_method=h[0][3] if h else "", best_ref_hit=h[0][2] if h else "",
                       best_ref_bits=h[0][0] if h else float("nan"),
                       best_family_bits=fam[0][0] if fam else float("nan"),
                       best_family_hit=fam[0][2] if fam else "",
                       best_background_bits=bg[0][0] if bg else float("nan"),
                       best_background_hit=bg[0][2] if bg else ""))
    rb = pd.DataFrame(rb).set_index("target")
    prot = prot.join(rb)
    prot["rbh_class"] = "no_ref_hit"
    prot.loc[prot.best_ref_hit.str.startswith("FAM|", na=False), "rbh_class"] = "family"
    prot.loc[prot.best_ref_hit.str.startswith("BG|", na=False), "rbh_class"] = "generic_FnIII"
    prot["rbh_subfamily"] = prot.best_family_hit.str.split("|").str[1]
    prot.index.name = "protein"
    prot.to_csv(W / "proteome_profile_scores.tsv", sep="\t")
    # jackhmmer drift
    core_ids = set(fam_seed[~fam_seed.seed_subfamily.isin(["unassigned", "OAFhtA"])].accession)
    rows = jack_drift(P / "jack_TSOL18.out", core_ids, fn3, "TSOL18 (O96346)") + \
        jack_drift(P / "jack_To45W.out", core_ids, fn3, "To45W (P19617)")
    pd.DataFrame(rows).to_csv(RES / "jackhmmer_drift.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string())


if __name__ == "__main__":
    main()
