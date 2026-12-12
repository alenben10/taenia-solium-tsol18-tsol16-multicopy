#!/usr/bin/env python3
"""R1-13: what every tip of the round-0 FnIII tree represents, and 18-kDa / 16-kDa copy numbers counted
from genome loci (not from de-duplicated tips).

Inputs (read-only): data/antigen_family/phylogeny/fn3_units.faa (348 tips of the round-0 tree),
results/antigen_family/phylogeny_tip_duplicates.tsv (74 collapsed exact-duplicate units),
results/antigen_family/oaf_fn3.treefile + tree_supported_clades.tsv (reference clades),
results/antigen_family/family_loci.tsv, data/antigen_family/loci/all_loci.tsv + locus_proteins.faa,
data/antigen_family/curation/tsol_models.tsv, data/antigen_family/variation/orthogroups.tsv,
annotation GFF3 (gene coordinates), genome FASTA (flank sequences).

Outputs (results/antigen_family/):
  phylogeny_tip_loci.tsv                 one row per round-0 tip
  type18_type16_copies_by_species.tsv    one row per assembly x type (18K, 16K)
  type18_type16_copies_detail.tsv        one row per 18K/16K genome locus (positions, distances, contig ends)
  type18_type16_copy_pairs.tsv           one row per pair of same-type loci in one assembly (protein,
                                         gene-body and gene+flank genomic identity)
Run: nice -n 10 python3 -I workflow/10_antigen_family/41_tip_loci.py   (~1 min, 1 thread)
"""
import collections, importlib.util as _u, itertools, re, sys, tempfile
from pathlib import Path
import pandas as pd

_s = _u.spec_from_file_location("r1lib", Path(__file__).with_name("49_r1_lib.py"))
L = _u.module_from_spec(_s); _s.loader.exec_module(L)

ARRAY_GAP = 50_000      # same-contig loci within this gap = tandem / same array
FLANK = 2_500           # genomic flank added on each side for the gene+flank identity
WIDE = 20_000           # wide window: how far does pairwise identity extend around the gene (HSP containing the gene)
SPX = {"Tsag": "tsag", "Tasi": "tasi", "Tmul": "tmul", "Htae": "htae", "Emul": "emul", "Egra": "egra"}
SPECIES_OF_PREFIX = {"Tsag": "Taenia saginata", "Tasi": "Taenia asiatica", "Tmul": "Taenia multiceps",
                     "Htae": "Hydatigera taeniaeformis", "Emul": "Echinococcus multilocularis",
                     "Egra": "Echinococcus granulosus", "Tsol": "Taenia solium", "Tovi": "Taenia ovis",
                     "Tpis": "Taenia pisiformis", "OUT": "Homo sapiens (outgroup)"}
# round-0 reference clades: (label, anchor tip, n_tips of the supported clade in tree_supported_clades.tsv)
REF_CLADES = [("18K", "Tsol__wbps_L050_TSOL18", 7), ("16K", "Tovi_To16", 7), ("45W_Tso31", "Tovi_45W_d1", 100),
              ("45W_Tso31_d1", "Tovi_45W_d1", 40), ("45W_Tso31_d2", "Tovi_45W_d2", 38),
              ("EG95_type_r0", "Tsol__wbps_L064", 26), ("EG95_sensu_stricto", "Egra__EG95_4", 5),
              ("oncB", "Htae_oncB_cDNA", 11), ("Tsol_only_partial", "Tsol__wbps_L046", 7)]


def unit_source(u):
    """unit name (with '|') -> (kind, prefix, key) ; key = gene id, T. solium locus id, or accession."""
    base = re.sub(r"_d\d+$", "", u)
    if base.startswith("OUT_"):
        return "outgroup", "OUT", base
    if "|" in base:
        pre, rest = base.split("|", 1)
        if pre == "Tsol":
            m = re.match(r"(wbps|mex|hua|pun)_(L\d+)", rest)
            return "tsol_curated", "Tsol", f"tsol_{m.group(1)}:{m.group(2)}"
        return "proteome", pre, rest
    return "published", base.split("_")[0], base


def main():
    RES = L.RES
    tips = [l[1:].strip() for l in open(L.AF / "phylogeny/fn3_units.faa") if l.startswith(">")]
    dup = pd.read_csv(RES / "phylogeny_tip_duplicates.tsv", sep="\t")
    members = collections.OrderedDict((t, [t.replace("__", "|")]) for t in tips)
    for r in dup.itertuples():
        members[r.kept_tip.replace("|", "__")].append(r.duplicate)
    loci = L.loci_table()
    fl = pd.read_csv(RES / "family_loci.tsv", sep="\t", dtype={"contig": str})
    og = pd.read_csv(L.AF / "variation/orthogroups.tsv", sep="\t")
    og_of = dict(zip(og.locus, og.orthogroup)); og_members = og.groupby("orthogroup").locus.apply(list).to_dict()
    gcache, ovcache = {}, {}

    def gene_info(tag, gid):
        if tag not in gcache:
            g = L.genes(tag); gcache[tag] = g.set_index("gene_id")
            ovcache[tag] = L.overlap_map(g, loci[loci.tag == tag])
        r = gcache[tag].loc[gid]
        return r.contig, int(r.start), int(r.end), r.strand, ovcache[tag].get(gid, [])

    # reference clades (round-0 tree)
    sc = pd.read_csv(RES / "tree_supported_clades.tsv", sep="\t")
    clade_of = collections.defaultdict(list); clade_rows = []
    for lab, anchor, n in REF_CLADES:
        m = sc[(sc.n_tips == n) & sc.tips.str.split(",").apply(lambda x: anchor in x)]
        if len(m) != 1:
            print("WARN reference clade not found uniquely:", lab, len(m)); continue
        for t in m.iloc[0].tips.split(","):
            clade_of[t].append(f"{lab}({m.iloc[0].sh_alrt}/{m.iloc[0].ufboot})")

    rows = []
    for tip, units in members.items():
        srcs, genes_, coords, locs, classes, types, sp, tsol_og = [], [], [], [], [], [], set(), []
        for u in units:
            kind, pre, key = unit_source(u)
            sp.add(SPECIES_OF_PREFIX.get(pre, pre))
            srcs.append(kind)
            if kind == "proteome":
                tag = SPX[pre]
                c, s, e, st, lo = gene_info(tag, key)
                g = f"{tag}|{key}"
                if g not in genes_:
                    genes_.append(g); coords.append((tag, c, s, e, st)); locs.extend(lo)
            elif kind == "tsol_curated":
                r = fl[fl.locus == key].iloc[0]
                if key not in genes_:
                    genes_.append(key); coords.append((r.assembly_tag, r.contig, int(r.start), int(r.end), r.strand))
                    locs.append(key)
                    if key in og_of:
                        tsol_og.append(f"{og_of[key]}:{','.join(og_members[og_of[key]])}")
            else:
                if key not in genes_:
                    genes_.append(key)
        locs = list(dict.fromkeys(locs))
        ll = loci.set_index("locus").loc[locs] if locs else None
        # tandem: genes of this tip on the same contig and within ARRAY_GAP of each other
        bycontig = collections.defaultdict(list)
        for tag, c, s, e, st in coords:
            bycontig[(tag, c)].append((s, e))
        tandem = "NA"
        if len(coords) > 1:
            tandem = "no"
            for k, v in bycontig.items():
                v.sort()
                if len(v) > 1 and all(v[i + 1][0] - v[i][1] <= ARRAY_GAP for i in range(len(v) - 1)):
                    tandem = "yes" if len(bycontig) == 1 else "partly"
        rows.append(dict(
            tip=tip, n_units=len(units), n_genes_or_loci=len(genes_),
            species=";".join(sorted(sp)), source_kinds=";".join(sorted(set(srcs))),
            unit_ids=";".join(units), gene_or_locus_ids=";".join(genes_),
            coordinates=";".join(f"{t}:{c}:{s}-{e}:{st}" for t, c, s, e, st in coords) or "NA",
            n_contigs=len(bycontig) if coords else 0, tandem_within_50kb=tandem,
            span_bp=(max(e for *_, e, _ in coords) - min(s for _, _, s, *_ in coords) + 1) if coords and len(bycontig) == 1 else "NA",
            overlapping_genome_loci=";".join(locs) or "NA",
            locus_classes=";".join(f"{x}" for x in ll["class"]) if ll is not None else "NA",
            locus_named_types=";".join(ll.named_type) if ll is not None else "NA",
            tsol_isolate_orthogroups=";".join(tsol_og) or "NA",
            r0_reference_clades=";".join(clade_of.get(tip, [])) or "NA"))
    tl = pd.DataFrame(rows)
    tl.to_csv(RES / "phylogeny_tip_loci.tsv", sep="\t", index=False, na_rep="NA")
    print("tips", len(tl), "units", tl.n_units.sum(), "tips representing >1 gene/locus", (tl.n_genes_or_loci > 1).sum())

    # ---------------- 18K / 16K copies counted from loci -------------------------------------------
    # round 1: 18K / 16K = loci whose FINAL class is OAF (or OAF_oncA_mixed) and whose nearest named type
    # (A1's named_type_call, locus_membership_r1.tsv: phmmer >= 82 bits to a cDNA prototype, 10-bit margin) is 18K / 16K.  The round-0 rule
    # (family_loci subfamily = >= 100 bits to a prototype seed) is reported alongside (n_genome_loci_r0_rule).
    fin = L.loci_table()
    fin["best_core_seed"] = fin.best_core_hit
    fin["n_exons"] = fin.n_exons
    fin["protein_length"] = fin.protein_length.fillna(fin.protein_len)
    fu = pd.read_csv(RES / "family_union_genes.tsv", sep="\t", keep_default_na=False)
    fu = fu[fu.family_class.isin(["OAF_member", "OAF_oncA_mixed"])]
    gnt = pd.DataFrame(dict(tag=fu.tag, gene_id=fu.gene_id, named_type=fu.named_type_call.map(L.named_type_of_call)))
    prot = L.fasta(L.AF / "loci/locus_proteins.faa")
    prot = {k.split()[0]: v.replace("*", "") for k, v in prot.items()}
    det_rows, pair_rows, sum_rows, arr_rows = [], [], [], []
    tagsp = {t: L.ASM[t][0] for t in L.TAENIID}
    for typ, sub in [("18K", "OAF18"), ("16K", "OAF16")]:
        # tree-clade genes (round-0 tree, collapsed duplicates expanded)
        clade_genes = collections.defaultdict(set)
        for r in tl.itertuples():
            if r.r0_reference_clades != "NA" and any(x.startswith(typ + "(") for x in r.r0_reference_clades.split(";")):
                for g in r.gene_or_locus_ids.split(";"):
                    t = g.split("|")[0] if "|" in g else (g.split(":")[0] if ":" in g else "published")
                    clade_genes[t].add(g)
        for tag in L.TAENIID:
            d = fin[(fin.tag == tag) & fin["class"].isin(["OAF", "OAF_oncA_mixed"]) & (fin.named_type == typ)
                    ].sort_values(["contig", "start"]).copy()
            n_r0 = int(((fl.assembly_tag == tag) & (fl.subfamily == sub)).sum())
            clen = L.fai(tag)
            ann = gnt[(gnt.tag == tag) & (gnt.named_type == typ)]
            # loci per array
            arrays = L.cluster_positions(d, ARRAY_GAP) if len(d) else []
            arr_of = {i: k + 1 for k, g in enumerate(arrays) for i in g}
            seqs = {}
            if len(d):
                with tempfile.TemporaryDirectory(dir=L.SYN) as td:
                    for r in d.itertuples():
                        cl = clen[r.contig]
                        for lab, (s, e) in {"body": (r.start, r.end),
                                            "flank": (max(1, r.start - FLANK), min(cl, r.end + FLANK)),
                                            "wide": (max(1, r.start - WIDE), min(cl, r.end + WIDE))}.items():
                            fa = Path(td) / "x.fa"
                            L.faidx(tag, [(r.contig, s, e)], fa)
                            sq = "".join(l.strip() for l in open(fa) if not l.startswith(">")).upper()
                            seqs[(r.locus, lab)] = L.revcomp(sq) if r.strand == "-" else sq
                    for a, b in itertools.combinations(list(d.itertuples()), 2):
                        pr = dict(assembly_tag=tag, species=tagsp[tag], type=typ, locus_a=a.locus, locus_b=b.locus,
                                  same_contig=a.contig == b.contig,
                                  distance_bp=(max(a.start, b.start) - min(a.end, b.end)) if a.contig == b.contig else "NA",
                                  same_strand=a.strand == b.strand,
                                  protein_identity=round(L.prot_identity(prot[a.locus], prot[b.locus]), 4)
                                  if a.locus in prot and b.locus in prot else "NA")
                        for lab in ("body", "flank"):
                            pid, cov = blastn_pair(seqs[(a.locus, lab)], seqs[(b.locus, lab)], td)
                            pr[f"genomic_{lab}_identity"] = pid; pr[f"genomic_{lab}_aligned_fraction"] = cov
                            pr[f"genomic_{lab}_len_a"] = len(seqs[(a.locus, lab)])
                        # wide window: HSP (either strand) that contains the gene body of a; its length = extent
                        # of contiguous similarity around the gene (segmental-duplication / haplotig signal)
                        w = wide_hsp(seqs[(a.locus, "wide")], seqs[(b.locus, "wide")], td,
                                     a.start - max(1, a.start - WIDE) + 1, a.end - max(1, a.start - WIDE) + 1, a.strand)
                        pr.update(w)
                        pair_rows.append(pr)
            for r in d.itertuples():
                cl = clen[r.contig]
                same = d[(d.contig == r.contig) & (d.locus != r.locus)]
                nn = min([max(o.start, r.start) - min(o.end, r.end) for o in same.itertuples()], default=None)
                det_rows.append(dict(assembly_tag=tag, species=tagsp[tag], type=typ, locus=r.locus,
                                     array_index=arr_of[r.Index], contig=r.contig, contig_len=cl, start=r.start,
                                     end=r.end, strand=r.strand, dist_to_contig_start=r.start - 1,
                                     dist_to_contig_end=cl - r.end, contig_edge=r.contig_edge,
                                     completeness=r.completeness, n_exons=r.n_exons, protein_length=r.protein_length,
                                     best_core_seed=r.best_core_seed, best_core_bits=r.best_core_bits,
                                     final_class=d.loc[r.Index, "class"],
                                     named_type_call=r.named_type_call, nearest_named_type_bits=r.nearest_named_type_bits,
                                     architecture=r.architecture,
                                     round0_subfamily=r.subfamily_fl if isinstance(r.subfamily_fl, str) else "NA",
                                     existing_model=r.existing_model if isinstance(r.existing_model, str) else "NA",
                                     nearest_same_type_copy_bp=nn if nn is not None else "NA",
                                     tsol_isolate_orthogroup=og_of.get(r.locus, "NA")))
            if len(d):
                with tempfile.TemporaryDirectory(dir=L.SYN) as td:
                    for k, g in enumerate(arrays):
                        dd = d.loc[g]
                        if len(dd) < 2:
                            continue
                        st = array_structure(tag, dd.contig.iloc[0], int(dd.start.min()), int(dd.end.max()), td)
                        arr_rows.append(dict(assembly_tag=tag, species=tagsp[tag], type=typ, array_index=k + 1,
                                             contig=dd.contig.iloc[0], start=int(dd.start.min()), end=int(dd.end.max()),
                                             n_loci=len(dd), strands="".join(dd.strand), loci=";".join(dd.locus),
                                             spacing_bp=";".join(str(int(x)) for x in dd.start.diff().dropna()), **st))
            pp = [p for p in pair_rows if p["assembly_tag"] == tag and p["type"] == typ]
            pid = [p["protein_identity"] for p in pp if p["protein_identity"] != "NA"]
            fid = [p["genomic_flank_identity"] for p in pp if p["genomic_flank_identity"] != "NA"]
            sizes = [len(g) for g in arrays]
            sum_rows.append(dict(
                assembly_tag=tag, species=tagsp[tag], type=typ,
                n_annotated_genes_final=len(ann),
                annotated_genes_final=";".join(ann.gene_id) or "NA",
                n_genes_in_r0_tree_clade=len(clade_genes.get(tag, set())) if tag != "tsol_wbps" else
                len([g for g in clade_genes.get("tsol_wbps", set())]),
                n_genome_loci=len(d), n_genome_loci_r0_rule=n_r0, n_genome_loci_complete=int(d.completeness.isin(["complete", "complete_alignment"]).sum()),
                n_genome_loci_contig_edge=int(d.contig_edge.astype(str).eq("True").sum()),
                n_contigs=d.contig.nunique(), n_arrays_50kb=len(arrays), largest_array_n_loci=max(sizes, default=0),
                n_loci_with_existing_model=int(d.existing_model.notna().sum()),
                protein_identity_min=min(pid) if pid else "NA", protein_identity_max=max(pid) if pid else "NA",
                genomic_flank_identity_min=min(fid) if fid else "NA", genomic_flank_identity_max=max(fid) if fid else "NA",
                contig_lengths=";".join(str(clen[c]) for c in d.contig.unique()) or "NA",
                loci=";".join(f"{r.locus}@{r.contig}:{r.start}-{r.end}{r.strand}" for r in d.itertuples()) or "NA"))
    pd.DataFrame(sum_rows).to_csv(RES / "type18_type16_copies_by_species.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(det_rows).to_csv(RES / "type18_type16_copies_detail.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(pair_rows).to_csv(RES / "type18_type16_copy_pairs.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(arr_rows).to_csv(RES / "type18_type16_array_structure.tsv", sep="\t", index=False, na_rep="NA")
    print(pd.DataFrame(arr_rows).drop(columns=["species", "loci"]).to_string())
    # OAF genes / loci per species by nearest named type (frozen rule) + oncA-like / mixed / noFnIII counts
    cnt = []
    for tag in L.TAENIID:
        g = gnt[gnt.tag == tag]; lo = fin[fin.tag == tag]
        row = dict(assembly_tag=tag, species=tagsp[tag])
        for t in ["18K", "16K", "45W", "Tso31", "EG95", "oncB", "OAF_divergent"]:
            row[f"genes_{t}"] = int((g.named_type == t).sum()) if len(g) else "NA"
            row[f"loci_{t}"] = int((lo["class"].isin(["OAF", "OAF_oncA_mixed"]) & (lo.named_type == t)).sum())
        for c in ["OAF", "OAF_oncA_mixed", "oncA_like", "noFnIII"]:
            row[f"loci_class_{c}"] = int((lo["class"] == c).sum())
        row["proteome_used_for_genes"] = tag if len(g) else "NA (no annotated proteome classified)"
        cnt.append(row)
    pd.DataFrame(cnt).to_csv(RES / "oaf_named_type_counts_by_species.tsv", sep="\t", index=False, na_rep="NA")
    print(pd.DataFrame(cnt).to_string())
    print(pd.DataFrame(sum_rows)[["assembly_tag", "type", "n_annotated_genes_final", "n_genes_in_r0_tree_clade",
                                  "n_genome_loci", "n_genome_loci_r0_rule", "n_genome_loci_complete", "n_arrays_50kb", "largest_array_n_loci",
                                  "protein_identity_min", "genomic_flank_identity_min"]].to_string())


def wide_hsp(a, b, td, gs, ge, strand):
    """Best blastn HSP of the +/-WIDE window of a against that of b that contains a's gene body
    (window coordinates gs..ge on the genome strand; the window sequence is oriented to the gene)."""
    la = len(a)
    if strand == "-":
        gs, ge = la - ge + 1, la - gs + 1
    pa, pb = Path(td) / "wa.fa", Path(td) / "wb.fa"
    pa.write_text(f">a\n{a}\n"); pb.write_text(f">b\n{b}\n")
    out = __import__("subprocess").run(f"blastn -query {pa} -subject {pb} -dust no -evalue 1e-20 "
                                       f"-outfmt '6 pident length qstart qend sstart send'", shell=True,
                                       capture_output=True, text=True, executable="/bin/bash").stdout
    best = None
    for l in out.strip().split("\n"):
        if not l:
            continue
        x = l.split(); qs, qe = int(x[2]), int(x[3])
        if qs <= gs and qe >= ge and (best is None or int(x[1]) > best[1]):
            best = (float(x[0]), int(x[1]), qs, qe)
    if best is None:
        return dict(wide_hsp_identity="NA", wide_hsp_len=0, wide_hsp_upstream_bp=0, wide_hsp_downstream_bp=0)
    return dict(wide_hsp_identity=round(best[0] / 100, 4), wide_hsp_len=best[1],
                wide_hsp_upstream_bp=gs - best[2], wide_hsp_downstream_bp=best[3] - ge)


def array_structure(tag, contig, start, end, td, pad=10_000):
    """N-gap runs (>= 10 N) inside the array region (+/- pad) and the longest inverted and longest
    direct non-self blastn hit of the region against itself."""
    cl = L.fai(tag)[contig]; s, e = max(1, start - pad), min(cl, end + pad)
    fa = Path(td) / "arr.fa"; L.faidx(tag, [(contig, s, e)], fa)
    sq = "".join(l.strip() for l in open(fa) if not l.startswith(">")).upper()
    gaps = [(s + m.start(), s + m.end() - 1) for m in re.finditer("N{10,}", sq)]
    out = __import__("subprocess").run(f"blastn -query {fa} -subject {fa} -dust no -evalue 1e-50 "
                                       f"-outfmt '6 pident length qstart qend sstart send'", shell=True,
                                       capture_output=True, text=True, executable="/bin/bash").stdout
    inv, dirr = None, None
    for l in out.strip().split("\n"):
        x = l.split()
        if not x:
            continue
        pid, ln, qs, qe, ss, se = float(x[0]), int(x[1]), int(x[2]), int(x[3]), int(x[4]), int(x[5])
        if ss > se:
            if qs < se and (inv is None or ln > inv[1]):
                inv = (pid, ln, s + qs - 1, s + qe - 1, s + se - 1, s + ss - 1)
        elif (qs, qe) != (ss, se) and qs < ss and (dirr is None or ln > dirr[1]):
            dirr = (pid, ln, s + qs - 1, s + qe - 1, s + ss - 1, s + se - 1)
    f = lambda h: "NA" if h is None else f"{h[1]}bp@{h[0]}%:{h[2]}-{h[3]}~{h[4]}-{h[5]}"
    return dict(region=f"{contig}:{s}-{e}", n_gap_runs=len(gaps), gap_runs=";".join(f"{a}-{b}" for a, b in gaps) or "NA",
                longest_inverted_self_hit=f(inv), longest_direct_self_hit=f(dirr))


def blastn_pair(a, b, td):
    """blastn (megablast, no dust) of a vs b; identity of the best HSP and fraction of `a` it covers."""
    pa, pb = Path(td) / "a.fa", Path(td) / "b.fa"
    pa.write_text(f">a\n{a}\n"); pb.write_text(f">b\n{b}\n")
    r = __import__("subprocess").run(f"blastn -query {pa} -subject {pb} -dust no -strand plus -max_hsps 1 "
                                     f"-outfmt '6 pident length qstart qend bitscore'", shell=True, capture_output=True,
                                     text=True, executable="/bin/bash").stdout.split("\n")[0].split()
    if not r:
        return "NA", 0.0
    return round(float(r[0]) / 100, 4), round((int(r[3]) - int(r[2]) + 1) / len(a), 4)


if __name__ == "__main__":
    main()
