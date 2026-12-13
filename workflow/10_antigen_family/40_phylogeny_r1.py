#!/usr/bin/env python3
"""R1-16 (round-1 part): re-runnable, de-replicated, robustness-tested FnIII-unit phylogeny.

Inputs
  --units FASTA    unit sequences (one FnIII unit per record; ids unique)
  --meta  TSV      one row per unit: unit_id, gene_id (gene or locus id), species (tag), assembly, class,
                   named_type, domain_index (0 = single-unit protein), n_domains, role (ingroup | context_oncA |
                   context_generic), same_locus_group (T. solium isolate orthogroup or NA), label (vaccine antigen /
                   prototype name or NA), ref_tags (';'-separated reference-clade tags or NA)
  --ref-clades TSV clade, allowed_types (';'), definition, optional exclude_tags (';': tips carrying these
                   ref_tags count as foreign, e.g. the d2 tag for the d1 clade).  Anchor tips of a clade = tips with >= 1 member unit
                   whose ref_tags contain the clade name.
Steps (all deterministic; every command gets at most --threads threads)
  1 derep   (a) T. solium: only --tsol-primary (WBPS) units are kept; a unit from another T. solium assembly is
                added to the WBPS unit of the same isolate orthogroup and domain index (same_locus_group), else to a
                WBPS unit at >= cluster-id identity / >= cluster-cov coverage, else KEPT and flagged
                'tsol_non_primary_only' (one per same_locus_group).
            (b) within species and role: greedy clustering (labelled units first, then longer first, then id) at
                >= --cluster-id identity over >= --cluster-cov of the shorter unit; identity = identical / aligned
                (non-gap) columns of a global alignment with free end gaps (Biopython PairwiseAligner, BLOSUM62,
                open -10, extend -0.5); coverage = aligned columns / length of the shorter unit.
            (c) context_oncA units: thinned across species at --context-thin-id (same procedure) - this is
                context sampling, not de-replication.  context_generic units are not clustered.
            Every tip keeps n_units, n_genes_or_loci and all member ids (phylogeny_r1_tips.tsv).
  2 align   MAFFT L-INS-i (mafft --localpair --maxiterate 1000), MUSCLE 5 (muscle -align), FAMSA (famsa) x trimming
            regimes: gappyout (trimal -gappyout), gt50 (trimal -gt 0.5), none.  Alignment statistics per run.
  3 trees   IQ-TREE 3: ModelFinder restricted to -mset LG,WAG,JTT,Q.pfam -mrate G,R -cmax 5 ('mfp'); site-heterogeneous
            mixture --mixture-model (default LG+C20+G4) on the alignments named in --mixture-on; -B 1000 -bnni,
            -alrt 1000, fixed -seed, -T --threads.  Unrooted (rooting is uncertain; display root only in the figure).
  4 summary per-run diagnostics (columns, constant sites, gaps, model, free parameters vs columns, lnL, tree length,
            zero-length terminal branches, sequences failing IQ-TREE's composition chi2 test, runtime), pairwise
            normalised Robinson-Foulds distances, reference-clade and bipartition stability.
            Reference clade in a run = smallest split side containing all anchor tips; 'recovered' = it contains no
            tip whose named types are all outside the clade's allowed types; 'stable' = recovered in ALL runs with
            SH-aLRT >= 80 and UFBoot >= 95 in all runs.  Bipartitions: every non-trivial split seen in any run,
            with the runs containing it and its supports; stable = present in all runs with SH >= 80 and UFB >= 95.
            Splits that are not stable form the unresolved backbone.
Outputs: <outdir>/ (dereplicated FASTA, alignments, IQ-TREE runs, logs); results files with --results-prefix:
  _tips.tsv, _runs.tsv, _rf.tsv, _clade_stability.tsv, _splits.tsv
Example (test on the current unit set):
  nice -n 10 python3 -I workflow/10_antigen_family/40_phylogeny_r1.py \\
     --units data/antigen_family/phylogeny_r1/input_current/units.faa \\
     --meta data/antigen_family/phylogeny_r1/input_current/units_meta.tsv \\
     --ref-clades data/antigen_family/phylogeny_r1/input_current/reference_clades.tsv \\
     --outdir data/antigen_family/phylogeny_r1/test_current --aligners mafft,famsa --trims gappyout \\
     --mixture-on mafft:gappyout --threads 1 --status provisional_test
"""
import argparse, collections, itertools, json, os, re, shutil, subprocess, time
from pathlib import Path
import pandas as pd
import sys  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

ROOT = Path(__file__).resolve().parents[2]
MUSCLE5 = os.path.join(_ap.env_prefix("adhesome-antigen"), "bin/muscle")   # MUSCLE 5.3 (bioconda muscle-5.3-h9948957_3; env adhesome only has 3.8.1551)


def sh(c, log=None):
    t0 = time.time()
    r = subprocess.run(c, shell=True, executable="/bin/bash", capture_output=True, text=True)
    if log:
        with open(log, "a") as f:
            f.write(f"$ {c}\n[exit {r.returncode}; {time.time() - t0:.1f} s]\n{r.stderr[-2000:]}\n")
    if r.returncode:
        raise RuntimeError(f"command failed: {c}\n{r.stderr[-3000:]}")
    return r.stdout


def fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n is not None:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def write_fasta(d, p):
    with open(p, "w") as f:
        for k, s in d.items():
            f.write(f">{k}\n{s}\n")


def safe(x):
    return re.sub(r"[^A-Za-z0-9_.\-]", "_", x)


# ------------------------------------------------------------------ step 1: de-replication
_AL = None


def ident_cov(a, b):
    global _AL
    if _AL is None:
        from Bio import Align
        from Bio.Align import substitution_matrices
        _AL = Align.PairwiseAligner(mode="global")
        _AL.substitution_matrix = substitution_matrices.load("BLOSUM62")
        _AL.open_gap_score = -10; _AL.extend_gap_score = -0.5
        _AL.end_gap_score = 0
    aln = _AL.align(a, b)[0]
    c = aln.counts()
    al = c.identities + c.mismatches
    return (c.identities / al if al else 0.0), al / min(len(a), len(b))


def greedy(ids, seqs, meta, min_id, min_cov):
    """greedy clustering; order: labelled first, then longer, then id. returns {rep: [members]}"""
    order = sorted(ids, key=lambda u: (meta.loc[u, "label"] in ("NA", "", None) or pd.isna(meta.loc[u, "label"]),
                                       -len(seqs[u]), u))
    reps, out = [], collections.OrderedDict()
    for u in order:
        hit = None
        for r in reps:
            ls, ll = sorted([len(seqs[u]), len(seqs[r])])
            if ls / ll < min_cov * 0.5:
                continue
            i, c = ident_cov(seqs[u], seqs[r])
            if i >= min_id and c >= min_cov:
                hit = r; break
        if hit is None:
            reps.append(u); out[u] = [u]
        else:
            out[hit].append(u)
    return out


def derep(a, seqs, meta, outdir):
    meta = meta.set_index("unit_id", drop=False)
    log = []
    groups = collections.OrderedDict()   # rep -> member units
    flags = collections.defaultdict(set)
    # (a) T. solium
    ts = meta[meta.species == "tsol"]
    prim = ts[ts.assembly == a.tsol_primary]
    sec = ts[ts.assembly != a.tsol_primary]
    attach = collections.defaultdict(list)
    keep_sec = {}
    for u, r in sec.iterrows():
        cand = prim[(prim.same_locus_group == r.same_locus_group) & (prim.domain_index == r.domain_index)] \
            if r.same_locus_group not in ("NA", None) and not pd.isna(r.same_locus_group) else prim.iloc[0:0]
        if len(cand):
            attach[cand.index[0]].append(u); log.append((u, cand.index[0], "tsol_same_isolate_orthogroup")); continue
        hit = None
        for p in prim.index:
            i, c = ident_cov(seqs[u], seqs[p])
            if i >= a.cluster_id and c >= a.cluster_cov:
                hit = p; break
        if hit:
            attach[hit].append(u); log.append((u, hit, "tsol_identity_to_primary")); continue
        k = (r.same_locus_group, r.domain_index) if not pd.isna(r.same_locus_group) and r.same_locus_group != "NA" else (u, 0)
        if k in keep_sec:
            attach[keep_sec[k]].append(u); log.append((u, keep_sec[k], "tsol_same_isolate_orthogroup_nonprimary"))
        else:
            keep_sec[k] = u; flags[u].add("tsol_non_primary_only")
    kept = [u for u in meta.index if meta.loc[u, "species"] != "tsol"] + list(prim.index) + list(keep_sec.values())
    # (b) within species x role
    km = meta.loc[kept]
    for (sp, role), d in km.groupby(["species", "role"], sort=True):
        if role == "context_generic":
            for u in d.index:
                groups[u] = [u]
            continue
        if role == "context_oncA":
            continue
        for rep, mem in greedy(list(d.index), seqs, meta, a.cluster_id, a.cluster_cov).items():
            groups[rep] = mem
    # (c) context_oncA thinning across species
    oc = km[km.role == "context_oncA"]
    if len(oc):
        for rep, mem in greedy(list(oc.index), seqs, meta, a.context_thin_id, a.cluster_cov).items():
            groups[rep] = mem
    # expand attached T. solium units
    rows = []
    for rep, mem in groups.items():
        allm = []
        for m in mem:
            allm.append(m); allm.extend(attach.get(m, []))
            for x in attach.get(m, []):
                flags[rep].add("includes_other_tsol_assemblies")
        mm = meta.loc[allm]
        tip = safe(rep)
        if len(set(mm.species)) > 1:
            flags[rep].add("multi_species_context_cluster")
        rows.append(dict(tip_id=tip, representative=rep, role=meta.loc[rep, "role"],
                         species=";".join(sorted(set(mm.species))), n_species=mm.species.nunique(),
                         n_units=len(allm), n_genes_or_loci=mm.gene_id.nunique(),
                         n_assemblies=mm.assembly.nunique(),
                         named_types=";".join(f"{k}:{v}" for k, v in mm.named_type.value_counts().sort_index().items()),
                         classes=";".join(sorted(set(mm["class"]))),
                         labels=";".join(sorted(set(str(x) for x in mm.label if str(x) not in ("NA", "nan")))) or "NA",
                         ref_tags=";".join(sorted(set(t for x in mm.ref_tags if str(x) not in ("NA", "nan") for t in str(x).split(";")))) or "NA",
                         flags=";".join(sorted(flags[rep] | ({"multi_domain_protein:" + ",".join(sorted(set(
                             x for x in mm.architecture if str(x) not in ("NA", "nan", "OAF_only", "published", "oncA_only")
                             and not str(x).startswith(("OAF_only|gene:OAF_only", "oncA_only|gene:oncA_only")))))}
                             if "architecture" in mm and any(str(x) not in ("NA", "nan", "OAF_only", "published", "oncA_only")
                                                             for x in mm.architecture) else set()))) or "NA",
                         architectures=";".join(sorted(set(str(x) for x in mm.architecture))) if "architecture" in mm else "NA",
                         nearest_named=";".join(sorted(set(f"{x}:{y}" for x, y in zip(mm.named_type_call, mm.nearest_named_type_bits))))
                         if "named_type_call" in mm else "NA",
                         member_units=";".join(allm), member_genes_or_loci=";".join(dict.fromkeys(mm.gene_id))))
    tips = pd.DataFrame(rows)
    write_fasta({safe(r.representative): seqs[r.representative] for r in tips.itertuples()}, outdir / "tips.faa")
    pd.DataFrame(log, columns=["unit", "attached_to", "reason"]).to_csv(outdir / "tsol_attach_log.tsv", sep="\t", index=False)
    return tips


# ------------------------------------------------------------------ step 2: alignments
def align(a, outdir):
    tf = outdir / "tips.faa"
    A = outdir / "alignments"; A.mkdir(exist_ok=True)
    log = outdir / "commands.log"
    stats = []
    for al in a.aligners.split(","):
        raw = A / f"{al}.afa"
        t0 = time.time()
        if not raw.exists():
            if al == "mafft":
                sh(f"nice -n 10 mafft --quiet --localpair --maxiterate 1000 --thread {a.threads} {tf} > {raw}", log)
            elif al == "muscle":
                mb = MUSCLE5 if Path(MUSCLE5).exists() else "muscle"
                sh(f"nice -n 10 {mb} -align {tf} -output {raw} -threads {a.threads}", log)
            elif al == "famsa":
                sh(f"nice -n 10 famsa -t {a.threads} {tf} {raw}", log)
            else:
                raise ValueError(al)
        ta = time.time() - t0
        for tr in a.trims.split(","):
            out = A / f"{al}_{tr}.afa"
            if not out.exists():
                if tr == "gappyout":
                    sh(f"trimal -in {raw} -out {out} -gappyout", log)
                elif tr == "gt50":
                    sh(f"trimal -in {raw} -out {out} -gt 0.5", log)
                elif tr == "none":
                    shutil.copy(raw, out)
            stats.append(dict(run_aln=f"{al}_{tr}", aligner=al, trim=tr, align_seconds=round(ta, 1), **aln_stats(out)))
    return pd.DataFrame(stats)


def aln_stats(p):
    a = fasta(p); seqs = list(a.values()); L = len(seqs[0]); n = len(seqs)
    const = pinf = 0; gaps = 0
    for i in range(L):
        col = [s[i].upper() for s in seqs]
        res = [c for c in col if c not in "-X?"]
        gaps += n - len(res)
        cnt = collections.Counter(res)
        if len(cnt) <= 1:
            const += 1
        if sum(1 for v in cnt.values() if v >= 2) >= 2:
            pinf += 1
    return dict(n_seq=n, columns=L, constant_columns=const, parsimony_informative_columns=pinf,
                gap_fraction=round(gaps / (n * L), 4))


# ------------------------------------------------------------------ step 3: trees
def run_trees(a, outdir):
    T = outdir / "iqtree"; T.mkdir(exist_ok=True)
    A = outdir / "alignments"
    runs = []
    mix = set(x for x in a.mixture_on.split(",") if x)
    for al in a.aligners.split(","):
        for tr in a.trims.split(","):
            ra = f"{al}_{tr}"
            jobs = [("mfp", f"-m MFP -mset LG,WAG,JTT,Q.pfam -mrate G,R -cmax 5")]
            if ra in mix or "all" in mix:
                jobs.append((safe(a.mixture_model.replace("+", "")), f"-m {a.mixture_model}"))
            for tag, model in jobs:
                pre = T / f"{ra}.{tag}"
                if a.only_runs and f"{ra}.{tag}" not in a.only_runs.split(","):
                    continue
                t0 = time.time()
                if not Path(str(pre) + ".treefile").exists():
                    sh(f"nice -n 10 iqtree3 -s {A / (ra + '.afa')} {model} -B {a.ufboot} -bnni -alrt {a.alrt} "
                       f"-T {a.threads} -seed {a.seed} --prefix {pre} -redo -quiet", outdir / "commands.log")
                    Path(str(pre) + ".walltime").write_text(f"{time.time() - t0:.1f}\n")
                runs.append(f"{ra}.{tag}")
    return runs


# ------------------------------------------------------------------ step 4: summary
def parse_iqtree(pre):
    r = {}
    txt = open(str(pre) + ".iqtree").read()
    m = re.search(r"Best-fit model according to BIC: (\S+)", txt) or re.search(r"Model of substitution: (\S+)", txt)
    r["model"] = m.group(1) if m else "NA"
    m = re.search(r"Log-likelihood of the tree: (\S+) \(s\.e\. (\S+)\)", txt)
    r["lnL"], r["lnL_se"] = (float(m.group(1)), float(m.group(2))) if m else ("NA", "NA")
    m = re.search(r"Number of free parameters \(#branches \+ #model parameters\): (\d+)", txt)
    r["free_parameters"] = int(m.group(1)) if m else "NA"
    m = re.search(r"Total tree length \(sum of branch lengths\): (\S+)", txt)
    r["tree_length"] = float(m.group(1)) if m else "NA"
    m = re.search(r"Sum of internal branch lengths: (\S+) \((\S+)% of tree length\)", txt)
    r["internal_fraction_pct"] = float(m.group(2)) if m else "NA"
    m = re.search(r"Input data: (\d+) sequences with (\d+) amino-acid sites", txt)
    if m:
        r["iq_sites"] = int(m.group(2))
    m = re.search(r"Number of constant sites: (\d+)", txt)
    r["iq_constant_sites"] = int(m.group(1)) if m else "NA"
    m = re.search(r"Number of parsimony informative sites: (\d+)", txt)
    r["iq_parsimony_informative"] = int(m.group(1)) if m else "NA"
    lg = open(str(pre) + ".log").read()
    m = re.search(r"(\d+) sequences failed composition chi2 test", lg)
    r["n_seq_failed_composition_chi2"] = int(m.group(1)) if m else (0 if "composition chi2 test" in lg else "NA")
    m = re.search(r"Total wall-clock time used: (\S+) sec", lg)
    r["iqtree_wallclock_s"] = float(m.group(1)) if m else "NA"
    m = re.search(r"Total CPU time used: (\S+) sec", lg)
    r["iqtree_cpu_s"] = float(m.group(1)) if m else "NA"
    return r


def read_tree(p):
    from Bio import Phylo
    t = Phylo.read(p, "newick")
    tips = sorted(x.name for x in t.get_terminals())
    ref = tips[0]
    allt = frozenset(tips)
    splits = {}
    for c in t.find_clades(order="preorder"):
        if c.is_terminal() or c == t.root:
            continue
        side = frozenset(x.name for x in c.get_terminals())
        if len(side) < 2 or len(allt) - len(side) < 2:
            continue
        canon = side if ref not in side else allt - side
        lab = c.name if c.name else (str(c.confidence) if c.confidence is not None else "")
        sh_, uf = "NA", "NA"
        if lab and "/" in lab:
            x = lab.split("/"); sh_, uf = float(x[0]), float(x[1])
        elif lab:
            try:
                uf = float(lab)
            except ValueError:
                pass
        splits[canon] = (sh_, uf)
    zero = sum(1 for x in t.get_terminals() if (x.branch_length or 0) < 1e-5)
    return allt, splits, zero


def summary(a, outdir, tips, alnstats, runs):
    T = outdir / "iqtree"
    trees, rows = {}, []
    for r in runs:
        pre = T / r
        if not Path(str(pre) + ".treefile").exists():
            continue
        allt, splits, zero = read_tree(str(pre) + ".treefile")
        trees[r] = (allt, splits)
        st = alnstats[alnstats.run_aln == r.split(".")[0]].iloc[0].to_dict()
        d = parse_iqtree(pre)
        wt = Path(str(pre) + ".walltime")
        rows.append(dict(run=r, status=a.status, threads=a.threads, seed=a.seed, ufboot=a.ufboot, alrt=a.alrt,
                         **{k: st[k] for k in ["aligner", "trim", "n_seq", "columns", "constant_columns",
                                                "parsimony_informative_columns", "gap_fraction", "align_seconds"]},
                         **d, params_per_column=round(d["free_parameters"] / st["columns"], 2) if d["free_parameters"] != "NA" else "NA",
                         zero_length_terminals=zero, zero_length_terminal_fraction=round(zero / len(allt), 3),
                         n_splits=len(splits), n_splits_sh80_ufb95=sum(1 for v in splits.values()
                                                                        if v[0] != "NA" and v[0] >= 80 and v[1] >= 95),
                         tree_wallclock_s=float(wt.read_text()) if wt.exists() else "NA"))
    runs_df = pd.DataFrame(rows)
    names = list(trees)
    rf = []
    for i, j in itertools.combinations(names, 2):
        s1, s2 = set(trees[i][1]), set(trees[j][1])
        rf.append(dict(run_a=i, run_b=j, rf=len(s1 ^ s2), nrf=round(len(s1 ^ s2) / max(1, len(s1) + len(s2)), 4),
                       shared_splits=len(s1 & s2), status=a.status))
    rf = pd.DataFrame(rf, columns=["run_a", "run_b", "rf", "nrf", "shared_splits", "status"])
    # tip annotation
    tinfo = tips.set_index("tip_id")
    ttypes = {t: set(x.split(":")[0] for x in r.named_types.split(";")) for t, r in tinfo.iterrows()}
    ref = pd.read_csv(a.ref_clades, sep="\t")
    cs = []
    for c in ref.itertuples():
        anchors = frozenset(t for t, r in tinfo.iterrows() if c.clade in str(r.ref_tags).split(";"))
        allowed = set(c.allowed_types.split(";"))
        excl = set(str(getattr(c, "exclude_tags", "NA")).split(";")) - {"NA", "nan", ""}
        per = []
        for rn in names:
            allt, splits = trees[rn]
            anc = anchors & allt
            if len(anc) < 2:
                per.append(dict(run=rn, recovered="NA", note="fewer than 2 anchor tips")); continue
            best = None
            for s, sup in splits.items():
                for side in (s, allt - s):
                    if anc <= side and (best is None or len(side) < len(best[0])):
                        best = (side, sup)
            if best is None:
                per.append(dict(run=rn, recovered=False, note="no split contains all anchors")); continue
            side, sup = best
            foreign = sorted(t for t in side - anc if not (ttypes.get(t, set()) & allowed)
                             or (excl & set(str(tinfo.loc[t, "ref_tags"]).split(";"))))
            per.append(dict(run=rn, recovered=len(foreign) == 0, exact=side == anc, n_side=len(side), sh=sup[0],
                            ufb=sup[1], n_foreign=len(foreign), foreign=",".join(foreign[:15]),
                            side=side))
        ok = [p for p in per if p.get("recovered") is True]
        stable = len(per) > 0 and len(ok) == len(per) and all(p["sh"] != "NA" and p["sh"] >= a.stable_sh and
                                                              p["ufb"] >= a.stable_ufb for p in ok)
        sides = [p["side"] for p in per if "side" in p]
        jac = min((len(x & y) / len(x | y) for x, y in itertools.combinations(sides, 2)), default=1.0) if sides else "NA"
        n = len(per)
        verdict = ("stable" if stable else
                   "recovered_in_all_runs_support_below_threshold" if n and len(ok) == n else
                   f"not_recovered_in_{n - len(ok)}_of_{n}_runs" if ok else f"not_recovered_in_any_of_{n}_runs")
        if anchors and len([x for x in anchors]) < 2:
            verdict = "fewer_than_2_anchor_tips"
        cs.append(dict(clade_kind="reference", clade=c.clade, definition=c.definition, allowed_types=c.allowed_types,
                       n_anchor_tips=len(anchors), n_runs=len(per),
                       n_runs_recovered=len(ok), stable=stable, verdict=verdict,
                       min_sh=min((p["sh"] for p in ok if p["sh"] != "NA"), default="NA"),
                       min_ufb=min((p["ufb"] for p in ok if p["ufb"] != "NA"), default="NA"), min_membership_jaccard=round(jac, 3) if jac != "NA" else "NA",
                       per_run=" | ".join(f"{p['run']}:" + ("rec" if p.get("recovered") is True else "NOT" if p.get("recovered") is False else "NA")
                                          + (f"(n={p['n_side']},SH={p['sh']},UFB={p['ufb']},foreign={p['n_foreign']}"
                                             + (f":{p['foreign']}" if p.get('foreign') else "") + ")" if "n_side" in p else f"({p.get('note')})")
                                          for p in per),
                       status=a.status))
    # all bipartitions
    allsplits = collections.defaultdict(dict)
    for rn in names:
        allt, splits = trees[rn]
        for s, sup in splits.items():
            allsplits[s][rn] = sup
    srows = []
    for s, d in allsplits.items():
        allt = trees[names[0]][0]
        small = s if len(s) <= len(allt) / 2 else allt - s
        stable = len(d) == len(names) and all(v[0] != "NA" and v[0] >= a.stable_sh and v[1] >= a.stable_ufb for v in d.values())
        sp = collections.Counter(x for t in small for x in str(tinfo.loc[t, "species"]).split(";"))
        nloci = int(sum(int(tinfo.loc[t, "n_genes_or_loci"]) for t in small))
        ty = collections.Counter(x.split(":")[0] for t in small for x in str(tinfo.loc[t, "named_types"]).split(";"))
        srows.append(dict(n_tips_smaller_side=len(small), n_genes_or_loci_represented=nloci, n_runs_present=len(d),
                          n_runs=len(names), stable=stable,
                          min_sh=min((v[0] for v in d.values() if v[0] != "NA"), default="NA"),
                          min_ufb=min((v[1] for v in d.values() if v[1] != "NA"), default="NA"),
                          supports=" | ".join(f"{k}:{v[0]}/{v[1]}" for k, v in d.items()),
                          species=";".join(f"{k}:{v}" for k, v in sorted(sp.items())),
                          named_types=";".join(f"{k}:{v}" for k, v in sorted(ty.items())),
                          tips=",".join(sorted(small)), status=a.status))
    sp_df = pd.DataFrame(srows).sort_values(["stable", "n_runs_present", "n_tips_smaller_side"], ascending=[False, False, False])
    for r in sp_df[sp_df.stable & (sp_df.n_tips_smaller_side >= a.min_split_report)].itertuples():
        cs.append(dict(clade_kind="bipartition", clade=f"split_{len(cs):04d}", definition=f"smaller side; {r.n_tips_smaller_side} tips, "
                       f"{r.n_genes_or_loci_represented} genes/loci", allowed_types="NA", n_anchor_tips=r.n_tips_smaller_side,
                       n_runs=len(names), n_runs_recovered=r.n_runs_present, stable=True, verdict="stable",
                       min_sh=r.min_sh, min_ufb=r.min_ufb, min_membership_jaccard=1.0,
                       per_run=r.supports + f" || species {r.species} || types {r.named_types}", status=a.status))
    # placement of flagged tips (multi-domain-protein OAF units, T. solium loci only in other assemblies):
    # sister group = smallest split side (>= 2 tips) containing the tip, per run
    mrows = []
    flagged = [t for t, r in tinfo.iterrows() if "multi_domain_protein" in str(r["flags"])]
    for t in flagged:
        for rn in names:
            allt, splits = trees[rn]
            best = None
            for s_, sup in splits.items():
                for side in (s_, allt - s_):
                    if t in side and len(side) >= 2 and (best is None or len(side) < len(best[0])):
                        best = (side, sup)
            if best is None:
                continue
            sis = best[0] - {t}
            ty = collections.Counter(x.split(":")[0] for u in sis for x in str(tinfo.loc[u, "named_types"]).split(";"))
            spc = collections.Counter(x for u in sis for x in str(tinfo.loc[u, "species"]).split(";"))
            stab = (best[0] in allsplits or (allt - best[0]) in allsplits)
            key = best[0] if best[0] in allsplits else (allt - best[0])
            dd = allsplits.get(key, {})
            st = len(dd) == len(names) and all(v[0] != "NA" and v[0] >= a.stable_sh and v[1] >= a.stable_ufb for v in dd.values())
            mrows.append(dict(tip_id=t, flags=tinfo.loc[t, "flags"], members=tinfo.loc[t, "member_units"],
                              run=rn, sister_n_tips=len(sis), sister_named_types=";".join(f"{k}:{v}" for k, v in sorted(ty.items())),
                              sister_species=";".join(f"{k}:{v}" for k, v in sorted(spc.items())),
                              sister_tips=",".join(sorted(sis))[:400], sh=best[1][0], ufb=best[1][1],
                              split_in_n_runs=len(dd), split_stable=st, status=a.status))
    P = a.results_prefix
    tips.assign(status=a.status).to_csv(f"{P}tips.tsv", sep="\t", index=False, na_rep="NA")
    runs_df.to_csv(f"{P}runs.tsv", sep="\t", index=False, na_rep="NA")
    rf.to_csv(f"{P}rf.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(cs).to_csv(f"{P}clade_stability.tsv", sep="\t", index=False, na_rep="NA")
    sp_df.to_csv(f"{P}splits.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(mrows).to_csv(f"{P}flagged_tip_placement.tsv", sep="\t", index=False, na_rep="NA")
    if a.promote:
        for rn in names:
            shutil.copy(T / f"{rn}.treefile", f"{P}{rn}.treefile")
            if (T / f"{rn}.contree").exists():
                shutil.copy(T / f"{rn}.contree", f"{P}{rn}.contree")
        for ra in sorted(set(rn.split(".")[0] for rn in names)):
            shutil.copy(outdir / "alignments" / f"{ra}.afa", f"{P}{ra}.afa")
    print(runs_df.drop(columns=["status"]).to_string())
    print(rf.to_string())
    print(pd.DataFrame(cs)[["clade_kind", "clade", "n_anchor_tips", "n_runs_recovered", "n_runs", "stable", "per_run"]].head(40).to_string())
    print("stable bipartitions:", int(sp_df.stable.sum()), "of", len(sp_df), "distinct splits")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--units", required=True); ap.add_argument("--meta", required=True)
    ap.add_argument("--ref-clades", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--aligners", default="mafft,muscle,famsa"); ap.add_argument("--trims", default="gappyout,gt50")
    ap.add_argument("--mixture-on", default="mafft:gappyout",
                    help="comma list of <aligner>_<trim> (':' accepted) that also get the mixture model; 'all' or ''")
    ap.add_argument("--mixture-model", default="LG+C20+G4")
    ap.add_argument("--ufboot", type=int, default=1000); ap.add_argument("--alrt", type=int, default=1000)
    ap.add_argument("--threads", type=int, default=1); ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--cluster-id", type=float, default=0.98); ap.add_argument("--cluster-cov", type=float, default=0.90)
    ap.add_argument("--context-thin-id", type=float, default=0.60)
    ap.add_argument("--tsol-primary", default="tsol_wbps")
    ap.add_argument("--stable-sh", type=float, default=80); ap.add_argument("--stable-ufb", type=float, default=95)
    ap.add_argument("--stage", default="all", choices=["all", "derep", "align", "trees", "summary"])
    ap.add_argument("--only-runs", default="", help="comma list of runs (e.g. mafft_gappyout.mfp) for --stage trees")
    ap.add_argument("--status", default="provisional")
    ap.add_argument("--results-prefix", default=str(ROOT / "results/antigen_family/phylogeny_r1_"))
    ap.add_argument("--min-split-report", type=int, default=4, help="stable bipartitions listed in _clade_stability.tsv")
    ap.add_argument("--promote", action="store_true", help="copy treefiles/contrees/alignments of all runs to results")
    a = ap.parse_args()
    a.mixture_on = a.mixture_on.replace(":", "_")
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    json.dump(vars(a), open(out / "params.json", "w"), indent=1)
    seqs = {k: v.replace("*", "") for k, v in fasta(a.units).items()}
    meta = pd.read_csv(a.meta, sep="\t", keep_default_na=False, na_values=[""])
    if a.stage in ("all", "derep") or not (out / "tips.tsv").exists():
        t0 = time.time()
        tips = derep(a, seqs, meta, out)
        tips.to_csv(out / "tips.tsv", sep="\t", index=False)
        print(f"derep: {len(meta)} units -> {len(tips)} tips ({time.time() - t0:.0f} s)")
        print(tips.groupby("role").agg(n_tips=("tip_id", "size"), n_units=("n_units", "sum")).to_string())
    tips = pd.read_csv(out / "tips.tsv", sep="\t", keep_default_na=False)
    if a.stage == "derep":
        return
    if a.stage in ("all", "align") or not (out / "alignment_stats.tsv").exists():
        st = align(a, out); st.to_csv(out / "alignment_stats.tsv", sep="\t", index=False)
        print(st.to_string())
    st = pd.read_csv(out / "alignment_stats.tsv", sep="\t")
    if a.stage == "align":
        return
    runs = run_trees(a, out) if a.stage in ("all", "trees") else []
    if a.stage == "trees":
        return
    runs = sorted(p.name.replace(".iqtree", "") for p in (out / "iqtree").glob("*.iqtree"))  # completed runs only
    summary(a, out, tips, st, runs)


if __name__ == "__main__":
    main()
