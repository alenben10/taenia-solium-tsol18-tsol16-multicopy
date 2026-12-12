#!/usr/bin/env python
"""Taeniid oncosphere-antigen (FnIII-like) family: sequence homology of every proteome to the
curated positive-control set (workflow/02_library/positive_controls.tsv).

Controls used = all control accessions EXCEPT those annotated 'NOT an FnIII protein'
(Tso22 troponins, Q8MUH7 'oncosphere-specific antigen' = Taeniidae-antigen PF05596, TSO1 zinc finger).
Sequences come from data/library/self_set.fasta (T. solium) and data/library/library_main.fasta.gz
(T. ovis / T. saginata / Echinococcus / Hydatigera orthologues).

Search: pyhmmer phmmer (HMMER 3.4 engine, BLOSUM62, default priors), every control vs every
one-protein-per-gene proteome, Z fixed to 250,000 (approx. total target proteins, so E-values are
comparable across species). Reported: per target protein the best control (lowest full-sequence E).
Membership rule (written into the output, column onco_hom_member):
    full-sequence E <= 1e-5  AND  best-domain E <= 1e-3  AND  alignment covers >= 40 % of the control.
Output: results/adhesome/onco_antigen_homology.tsv (all hits with E <= 1e-2, for transparency).
"""
import gzip, sys, os, csv
from pathlib import Path
import pyhmmer
from pyhmmer.easel import SequenceFile, Alphabet, TextSequence

R = Path(__file__).resolve().parents[2]
TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
E_SEQ, E_DOM, COV = 1e-5, 1e-3, 0.40
Z = 250000

ctrl = list(csv.DictReader(open(R/"workflow/02_library/positive_controls.tsv"), delimiter="\t"))
keep = {r["accession"]: r for r in ctrl if "NOT an FnIII" not in r["domain_note"]}
alpha = Alphabet.amino()
nm = lambda x: x if isinstance(x, str) else x.decode()

def read_fa(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name: yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name: yield name, "".join(seq)

queries = []
for p in (R/"data/library/self_set.fasta", R/"data/library/library_main.fasta.gz"):
    for n, s in read_fa(p):
        if n in keep and n not in {nm(q.name) for q in queries}:
            queries.append(TextSequence(name=n, sequence=s.replace("*", "")).digitize(alpha))
missing = set(keep) - {nm(q.name) for q in queries}
print(f"controls used: {len(queries)}; missing: {sorted(missing)}", file=sys.stderr)

out = R/"results/adhesome/onco_antigen_homology.tsv"
rows = []
for tag in TAGS:
    with SequenceFile(str(R/f"data/proteomes/{tag}.longest_isoform.faa"), digital=True, alphabet=alpha) as sf:
        targets = sf.read_block()
    best = {}
    for hits in pyhmmer.hmmer.phmmer(queries, targets, cpus=int(os.environ.get("THREADS", 4)), E=1e-2, domE=1e-2, Z=Z):
        q = nm(hits.query.name)
        qlen = len(next(x for x in queries if nm(x.name) == q).sequence)
        for h in hits:
            d = h.best_domain
            cov = (d.alignment.hmm_to - d.alignment.hmm_from + 1) / qlen
            t = nm(h.name)
            rec = dict(species_tag=tag, seq_id=t, gene_id=t.split("|")[1], best_control=q,
                       control_label=keep[q]["antigen"], full_evalue=h.evalue, full_bits=round(h.score, 1),
                       dom_evalue=d.i_evalue, control_cov=round(cov, 3),
                       ali_from=d.alignment.target_from, ali_to=d.alignment.target_to)
            if t not in best or rec["full_evalue"] < best[t]["full_evalue"]:
                best[t] = rec
    for r in best.values():
        r["onco_hom_member"] = int(r["full_evalue"] <= E_SEQ and r["dom_evalue"] <= E_DOM and r["control_cov"] >= COV)
        rows.append(r)
    print(tag, len(best), sum(r["onco_hom_member"] for r in best.values()), file=sys.stderr)

cols = list(rows[0].keys())
with open(out, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in sorted(rows, key=lambda r: (TAGS.index(r["species_tag"]), r["full_evalue"])):
        fh.write("\t".join(f"{r[c]:.3g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
