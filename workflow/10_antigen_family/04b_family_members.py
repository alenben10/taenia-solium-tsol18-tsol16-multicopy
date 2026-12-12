#!/usr/bin/env python3
"""Round-0 whole-protein rule, kept ONLY as CANDIDATE NOMINATION for the genome search (05/06).

THIS IS NOT THE MEMBERSHIP RULE ANY MORE.  Family membership (OAF / oncA-like / mixed / ...) is decided by the
frozen domain-level rule of round 1 (20-25, parameters in r1_family_rule.tsv; docs/r1_membership.md), which
writes results/antigen_family/proteome_family_members.tsv, proteome_oncA_like.tsv and profile_specificity.tsv.
This script never writes into results/.

Why it is kept: its candidate list defines the miniprot query set data/antigen_family/search/family_queries.fa
(UniProt seeds + round-0 candidates <= 450 aa) used by 05_genome_search.sh / 06_call_loci.py.  The genome loci
L### and every round-1 table keyed on them depend on exactly this query set, so the round-0 nomination is
reproduced unchanged.  The genome loci found with these queries are then re-classified by the round-1 rule
(25_apply_rule.py -> locus_membership_r1.tsv).  15_compile_tables.py reads the round-0 candidate table below.

Outputs (default --outdir data/antigen_family/search/round0_rule/; schemas = round-0 snapshot files of the same
content in data/antigen_family/round0_snapshot/results_antigen_family/):
  * proteome_candidates_round0.tsv     round-0 "core family" candidates   (round-0 proteome_family_members.tsv)
  * proteome_oncA_like_round0.tsv      round-0 oncA-like candidates       (round-0 proteome_oncA_like.tsv)
  * profile_specificity_round0.tsv     round-0 score table                (round-0 profile_specificity.tsv)
  * data/antigen_family/search/family_queries.fa   miniprot queries for 05 (--queries).  GUARDED: if the file
    exists and the new content differs, it is NOT overwritten (the new version is written next to the tables as
    family_queries.differs.fa and the script exits with status 2), because changed queries would change the
    locus set and the locus ids.  --overwrite-queries forces the overwrite (then re-run 05, 06 and everything
    downstream, including 25-29 and 41-46).

Round-0 nomination rule (unchanged), core OAF types (TSOL18 / TSOL16 / TSOL45-45W / Tso31 / EG95 / oncB):
   (1) best subfamily HMM is a core subfamily HMM with full-sequence E <= INC_E (1e-5; per-proteome Z), and
   (2) best bit score against the core seed sequences  >  best bit score against the generic FnIII background
       (all Pfam fn3-GA proteins of human, pig, S. mansoni, S. mediterranea, M. lignano)
       [reciprocal-best-hit criterion; blastp, phmmer when blastp is ambiguous].
oncA-like candidates: best HMM = OAFhtA (single P22080 sequence), E <= INC_E, best hit to P22080 > background.

Inputs (written by 03/04; only re-read here, no search is run): data/antigen_family/search/
proteome_profile_scores.tsv, rbh_blastp.tsv, rbh_query_phmmer.fa, rbh_phmmer.tbl; profiles/family_uniprot.fa,
family_uniprot_seed_table.tsv; data/proteomes/<tag>.longest_isoform.faa.  Runtime: seconds, 1 thread.

Run: nice -n 10 python3 -I workflow/10_antigen_family/04b_family_members.py [--inc-e 1e-5] [--outdir DIR]
         [--queries FILE] [--overwrite-queries]
"""
import argparse, collections, sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
S = ROOT / "data/antigen_family/search"; P = ROOT / "data/antigen_family/profiles"
CORE = ["OAF18", "OAF16", "OAF45W", "OAF31", "OAF95", "OAFhtB"]

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--inc-e", type=float, default=1e-5, help="subfamily-HMM full-sequence E threshold (round 0: 1e-5)")
ap.add_argument("--outdir", type=Path, default=S / "round0_rule", help="directory for the three round-0 candidate tables")
ap.add_argument("--queries", type=Path, default=S / "family_queries.fa", help="miniprot query FASTA (input of 05)")
ap.add_argument("--overwrite-queries", action="store_true", help="overwrite --queries even if its content changes")
args = ap.parse_args()
INC_E = args.inc_e
OUT = args.outdir.resolve()
if OUT == (ROOT / "results").resolve() or (ROOT / "results").resolve() in OUT.parents:
    sys.exit("04b writes round-0 CANDIDATE tables only; refusing to write into results/ (use data/antigen_family/search/round0_rule/)")
OUT.mkdir(parents=True, exist_ok=True)


def read_fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def rbh_hits():
    hits = collections.defaultdict(list)
    for l in open(S / "rbh_blastp.tsv"):
        q, t, E, b = l.split()
        hits[q].append((float(b), t))
    redo = [l[1:].split()[0] for l in open(S / "rbh_query_phmmer.fa") if l.startswith(">")]
    for q in redo:
        hits[q] = []
    for l in open(S / "rbh_phmmer.tbl"):
        if not l.startswith("#"):
            x = l.split(); hits[x[2]].append((float(x[5]), x[0]))
    return hits, set(redo)


d = pd.read_csv(S / "proteome_profile_scores.tsv", sep="\t", index_col=0)
hits, redo = rbh_hits()
core_b, core_hit, hta_b, bg_b, bg_hit = [], [], [], [], []
for q in d.index:
    h = sorted([x for x in hits.get(q, []) if not x[1].endswith("|" + q) and x[1] != "BG|" + q], reverse=True)
    c = [x for x in h if x[1].startswith("FAM|") and x[1].split("|")[1] in CORE]
    a = [x for x in h if x[1].startswith("FAM|OAFhtA")]
    g = [x for x in h if x[1].startswith("BG|")]
    core_b.append(c[0][0] if c else 0.0); core_hit.append(c[0][1] if c else "")
    hta_b.append(a[0][0] if a else 0.0)
    bg_b.append(g[0][0] if g else 0.0); bg_hit.append(g[0][1] if g else "")
d["best_core_bits"], d["best_core_hit"], d["best_oncA_bits"] = core_b, core_hit, hta_b
d["best_background_bits"], d["best_background_hit"] = bg_b, bg_hit
d["rbh_method"] = ["phmmer" if q in redo else "blastp" for q in d.index]
d["core_minus_background_bits"] = d.best_core_bits - d.best_background_bits
d["hmm_pass"] = d.best_subfamily_E <= INC_E
d["family_member"] = d.hmm_pass & d.best_subfamily_hmm.isin(CORE) & (d.best_core_bits > d.best_background_bits)
d["oncA_like"] = d.hmm_pass & (d.best_subfamily_hmm == "OAFhtA") & (d.best_oncA_bits > d.best_background_bits)
# confidence tier for core candidates: margin over the generic-FnIII background
d["confidence"] = ""
d.loc[d.family_member, "confidence"] = "moderate (5-20 bits over background)"
d.loc[d.family_member & (d.core_minus_background_bits >= 20), "confidence"] = "high (>=20 bits over background)"
d["category"] = "other"
d.loc[d.pfam_fn3_GA, "category"] = "generic FnIII (Pfam fn3 GA)"
d.loc[d.hmm_pass & ~d.family_member & ~d.oncA_like, "category"] = "profile hit, closer to generic FnIII"
d.loc[d.oncA_like, "category"] = "oncA-like (separate group)"
d.loc[d.family_member, "category"] = "OAF core family"
d.to_csv(OUT / "profile_specificity_round0.tsv", sep="\t")
cols = ["tag", "gene_id", "length", "best_subfamily_hmm", "best_subfamily_bits", "best_subfamily_E", "second_subfamily_bits",
        "best_core_hit", "best_core_bits", "best_background_hit", "best_background_bits", "core_minus_background_bits",
        "rbh_method", "confidence", "n_fn3_units", "pfam_fn3_GA", "n_pfam_fn3_GA_domains"]
for flag, name in [("family_member", "proteome_candidates_round0.tsv"), ("oncA_like", "proteome_oncA_like_round0.tsv")]:
    m = d[d[flag]].copy()
    m["gene_id"] = [i.split("|")[1] for i in m.index]
    m[cols].sort_values(["tag", "best_subfamily_hmm", "best_subfamily_E"]).to_csv(OUT / name, sep="\t")
    print(name); print(m.groupby(["tag", "best_subfamily_hmm"]).size().unstack(fill_value=0).to_string())
print("profile hits (E<=%g) assigned to generic FnIII:" % INC_E, (d.category == "profile hit, closer to generic FnIII").sum(),
      d[d.category == "profile hit, closer to generic FnIII"].groupby("tag").size().to_dict())
# miniprot queries: UniProt core seeds + oncA anchor + proteome core candidates <= 450 aa (longer models
# are likely merged/mis-predicted), exact duplicates removed. oncA-like proteins are included as
# queries too, so that genome loci of that group are found and can be classified/excluded.
seq = {}
for t in d.tag.unique():
    seq.update(read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa"))
u = read_fasta(P / "family_uniprot.fa")
seeds = pd.read_csv(P / "family_uniprot_seed_table.tsv", sep="\t")
q, seen = {}, set()
for r in seeds[seeds.seed_subfamily != "unassigned"].itertuples():
    s = u[r.accession]
    if s not in seen:
        q[f"{r.accession}|{r.seed_subfamily}"] = s; seen.add(s)
for i, r in d[d.family_member | d.oncA_like].iterrows():
    s = seq[i].rstrip("*")
    if r.length <= 450 and s not in seen:
        q[f"{i.replace('|', '~')}|{r.best_subfamily_hmm}"] = s; seen.add(s)
text = "".join(f">{k}\n{s}\n" for k, s in q.items())
qf = args.queries
if qf.exists() and qf.read_text() != text and not args.overwrite_queries:
    alt = OUT / "family_queries.differs.fa"
    alt.write_text(text)
    print(f"ERROR: the nominated query set differs from {qf}; NOT overwritten (locus ids would change). "
          f"New version: {alt}. Use --overwrite-queries only if 05/06 and everything downstream will be re-run.", file=sys.stderr)
    sys.exit(2)
if not qf.exists() or qf.read_text() != text:
    qf.write_text(text)
    print("miniprot queries written:", len(q), qf)
else:
    print("miniprot queries:", len(q), "(identical to the existing", qf.name + "; not rewritten)")
