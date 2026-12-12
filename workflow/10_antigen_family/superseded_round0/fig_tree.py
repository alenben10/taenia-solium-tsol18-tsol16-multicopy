#!/usr/bin/env python3
"""Figure (a): FnIII-domain ML tree (IQ-TREE) with subfamily colours and species labels; plus
clade table: for every node with SH-aLRT >= 80 and UFBoot >= 95, the species and subfamily composition.
Outputs: results/antigen_family/figA_fn3_tree.{png,pdf}, figA_tree_tips_data.tsv, tree_supported_clades.tsv,
         oaf_fn3.treefile (copy), oaf_fn3_alignment.trim.fasta (copy)."""
import re, shutil, sys
from pathlib import Path
import pandas as pd
from Bio import Phylo
sys.path.insert(0, str(Path(__file__).parent))
import figstyle as fs
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]; RES = ROOT / "results/antigen_family"; P = ROOT / "data/antigen_family/phylogeny"
fs.setup()
shutil.copy(P / "fn3_tree.treefile", RES / "oaf_fn3.treefile")
shutil.copy(P / "fn3_units.trim.afa", RES / "oaf_fn3_alignment.trim.fasta")
shutil.copy(P / "fn3_units.mafft.afa", RES / "oaf_fn3_alignment.mafft.fasta")
shutil.copy(P / "fn3_tree.iqtree", RES / "oaf_fn3_tree.iqtree")
meta = pd.read_csv(RES / "phylogeny_tip_metadata.tsv", sep="\t").set_index("tip_protein")
PUBSUB = {"Tovi_To18": "OAF18", "Tpis_18kDa": "OAF18", "Tovi_To16": "OAF16", "Tovi_45W": "OAF45W", "Tovi_ToW6": "OAF45W",
          "Tovi_ToW4": "OAF45W", "Tovi_ToW5-7": "OAF45W", "Egra_EG95_cDNA": "OAF95", "Emul_EM95_cDNA": "OAF95",
          "Tsag_TSA18_cDNA": "OAF18", "Tsag_TSA9_cDNA": "OAF45W", "Htae_oncB_cDNA": "OAFhtB"}
T = Phylo.read(P / "fn3_tree.treefile", "newick")
T.ladderize()
tips = T.get_terminals()
rows = []
for t in tips:
    raw = t.name
    prot = re.sub(r"_d\d$", "", raw).replace("__", "|")
    dom = re.search(r"_(d\d)$", raw)
    sp = raw.split("__")[0].split("_")[0] if not raw.startswith("OUT_") else "Hsap"
    sub = PUBSUB.get(prot, meta.loc[prot, "subfamily_hmm"] if prot in meta.index else "")
    rows.append(dict(tip=raw, protein=prot, domain=dom.group(1) if dom else "single", species=sp,
                     subfamily=sub if isinstance(sub, str) else "", source=meta.loc[prot, "source"] if prot in meta.index else "outgroup"))
tipdf = pd.DataFrame(rows).set_index("tip")
tipdf.to_csv(RES / "figA_tree_tips_data.tsv", sep="\t")
# node support: IQ-TREE writes "SHaLRT/UFBoot" as internal node names
def sup(c):
    if c.name and "/" in str(c.name):
        a, b = c.name.split("/")[:2]
        return float(a), float(b)
    if c.confidence is not None:
        return None, float(c.confidence)
    return None, None
cl = []
for c in T.get_nonterminals():
    a, b = sup(c)
    if a is not None and a >= 80 and b >= 95:
        names = [x.name for x in c.get_terminals()]
        d = tipdf.loc[names]
        cl.append(dict(n_tips=len(names), sh_alrt=a, ufboot=b, species=";".join(f"{k}:{v}" for k, v in d.species.value_counts().items()),
                       subfamilies=";".join(f"{k}:{v}" for k, v in d.subfamily.replace("", "NA").value_counts().items()),
                       domains=";".join(f"{k}:{v}" for k, v in d.domain.value_counts().items()),
                       tips=",".join(names[:60]) + (",..." if len(names) > 60 else "")))
pd.DataFrame(cl).sort_values("n_tips", ascending=False).to_csv(RES / "tree_supported_clades.tsv", sep="\t", index=False)
# draw
depths = T.depths()
if not max(depths.values()):
    depths = T.depths(unit_branch_lengths=True)
ys = {t: i for i, t in enumerate(tips)}
def y(c):
    if c in ys:
        return ys[c]
    v = [y(k) for k in c.clades]; ys[c] = (min(v) + max(v)) / 2; return ys[c]
y(T.root)
H = max(8, len(tips) * 0.085)
fig, ax = plt.subplots(figsize=(8.5, H))
for c in T.find_clades(order="preorder"):
    for k in c.clades:
        ax.plot([depths[c], depths[c]], [ys[c], ys[k]], color=fs.TEXT2, lw=0.5)
        ax.plot([depths[c], depths[k]], [ys[k], ys[k]], color=fs.TEXT2, lw=0.5)
    if not c.is_terminal():
        a, b = sup(c)
        if a is not None and a >= 80 and b >= 95 and len(c.get_terminals()) >= 3:
            ax.plot(depths[c], ys[c], "o", ms=2.5, color=fs.TEXT)
xm = max(depths.values())
for t in tips:
    r = tipdf.loc[t.name]
    col = fs.COL.get(r.subfamily, fs.COL["other"]) if r.species != "Hsap" else fs.COL["generic"]
    ax.add_patch(plt.Rectangle((xm * 1.01, ys[t] - 0.45), xm * 0.03, 0.9, color=col, lw=0))
    lab = t.name.replace("__", " ")
    ax.text(xm * 1.05, ys[t], lab, fontsize=3.2, va="center", color=fs.TEXT)
ax.set_ylim(len(tips), -1); ax.set_xlim(0, xm * 1.45)
ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_xlabel("substitutions per site")
handles = [plt.Rectangle((0, 0), 1, 1, color=fs.COL[k]) for k in ["OAF18", "OAF16", "OAF45W", "OAF31", "OAF95", "OAFhtB"]] + \
          [plt.Rectangle((0, 0), 1, 1, color=fs.COL["generic"]), plt.Line2D([], [], marker="o", ls="", color=fs.TEXT, ms=3)]
ax.legend(handles, [fs.SUBFAM_LABEL[k] for k in ["OAF18", "OAF16", "OAF45W", "OAF31", "OAF95", "OAFhtB"]] +
          ["outgroup: human FN1/TNC FnIII", "SH-aLRT >= 80 and UFBoot >= 95"], loc="lower left", fontsize=6, frameon=False)
mod = re.search(r"Best-fit model according to BIC: (\S+)", open(P / "fn3_tree.iqtree").read())
ax.set_title(f"OAF FnIII-domain ML tree ({len(tips)} domain units; {mod.group(1) if mod else ''}; colour = best-seed subfamily of the protein;"
             f"\n tips: species|gene[_d1/_d2 = first/second FnIII unit]; Tsol = curated T. solium loci)", loc="left", fontsize=7)
fs.save(fig, RES / "figA_fn3_tree")
print(len(tips), "tips;", len(cl), "supported clades")
