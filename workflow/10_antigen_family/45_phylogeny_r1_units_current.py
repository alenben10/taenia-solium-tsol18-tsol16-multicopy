#!/usr/bin/env python3
"""Build the input of 40_phylogeny_r1.py for the CURRENT (round-0) membership, for the end-to-end test.

Units:
  * ingroup   = every unit behind the round-0 tree, INCLUDING the 74 exact duplicates that 12_phylogeny.py
                collapsed (data/antigen_family/phylogeny/fn3_units.faa + results/.../phylogeny_tip_duplicates.tsv);
                the 4 human FN1/TNC units of the round-0 tree become context_generic.
  * context_oncA = FnIII units of the oncA-like proteins (results/antigen_family/proteome_oncA_like.tsv) of the
                taeniid proteomes (tsol_gb excluded: one T. solium assembly) and M. corti: OAF_FN3 HMM envelopes
                (hmmsearch, domain i-Evalue <= 1e-3, >= 50 aa), Pfam fn3 envelopes where OAF_FN3 gives none.
  * context_generic = the 3 best-scoring OAF_FN3 envelopes (>= 50 aa) per species among the generic-FnIII
                background proteins (Pfam fn3 GA proteins of human, pig, S. mansoni, S. mediterranea, M. lignano;
                data/antigen_family/search/rbh_ref.fa 'BG|' entries), i.e. the generic FnIII units closest to the
                family profile, + the 4 round-0 FN1/TNC units.
Metadata (units_meta.tsv): unit_id, gene_id, species, assembly, class, named_type, domain_index, n_domains, role,
  same_locus_group (T. solium isolate orthogroup, variation/orthogroups.tsv), label (vaccine antigen / prototype
  name), ref_tags (';'-separated reference-clade tags; see reference_clades.tsv), r0_tip.
Run: nice -n 10 python3 -I workflow/10_antigen_family/45_phylogeny_r1_units_current.py   (<1 min, 1 thread)
"""
import collections, importlib.util as _u, re
from pathlib import Path
import pandas as pd

_s = _u.spec_from_file_location("r1lib", Path(__file__).with_name("49_r1_lib.py"))
L = _u.module_from_spec(_s); _s.loader.exec_module(L)
OUT = L.AF / "phylogeny_r1/input_current"
PUBTYPE = {"Tovi_To18": "18K", "Tpis_18kDa": "18K", "Tsag_TSA18_cDNA": "18K", "Tovi_To16": "16K",
           "Tovi_45W": "45W", "Tovi_ToW6": "45W", "Tovi_ToW4": "45W", "Tovi_ToW5-7": "45W", "Tsag_TSA9_cDNA": "45W",
           "Egra_EG95_cDNA": "EG95", "Emul_EM95_cDNA": "EG95", "Htae_oncB_cDNA": "oncB"}
LABEL = {"Tovi_To18": "To18", "Tpis_18kDa": "T. pisiformis 18 kDa", "Tsag_TSA18_cDNA": "TSA-18", "Tovi_To16": "To16",
         "Tovi_45W": "45W", "Tovi_ToW6": "45W-6", "Tovi_ToW4": "45W-4", "Tovi_ToW5-7": "45W-5/7", "Tsag_TSA9_cDNA": "TSA-9",
         "Egra_EG95_cDNA": "EG95", "Emul_EM95_cDNA": "EM95", "Htae_oncB_cDNA": "oncB"}
SPX = {"Tsag": "tsag", "Tasi": "tasi", "Tmul": "tmul", "Htae": "htae", "Emul": "emul", "Egra": "egra"}
REF_CLADES = [
    ("18K", "18K;OAF_divergent", "units labelled 18K (>= 100 bits to an 18-kDa prototype seed; published To18/TSA-18/T. pisiformis)"),
    ("16K", "16K;OAF_divergent", "units labelled 16K"),
    ("45W_Tso31", "45W;Tso31;OAF_divergent", "units labelled 45W or Tso31"),
    ("45W_Tso31_d1", "45W;Tso31;OAF_divergent", "first FnIII unit of two-domain 45W/Tso31-labelled proteins"),
    ("45W_Tso31_d2", "45W;Tso31;OAF_divergent", "second FnIII unit of two-domain 45W/Tso31-labelled proteins"),
    ("EG95_label", "EG95;OAF_divergent", "units labelled EG95 (>= 100 bits to an EG95/EM95 prototype seed)"),
    ("EG95_sensu_stricto_r0", "EG95;OAF_divergent", "genes of the round-0 5-tip clade with EG95_4/EG95_5/EM95 (EG95 vaccine genes)"),
    ("EG95_type_r0", "EG95;OAF_divergent", "genes of the round-0 26-unit 'EG95-type' clade (incl. T. solium L064/L076/L077/L122)"),
    ("oncB", "oncB;OAF_divergent", "oncB cDNA + units of the round-0 oncB clade"),
    ("oncA_like", "oncA_like", "all oncA-like context units"),
    ("Tsol_only_partial_r0", "OAF_divergent", "round-0 T. solium-only clade of partial models (wbps L046/L083/L106/L108...)"),
]


def envelopes(domtbl, min_len=50, max_ie=1e-3):
    d = collections.defaultdict(list)
    for l in open(domtbl):
        if l.startswith("#"):
            continue
        x = l.split()
        if float(x[12]) <= max_ie and int(x[20]) - int(x[19]) + 1 >= min_len:
            d[x[0]].append((int(x[19]), int(x[20]), float(x[13])))
    return {k: sorted(v) for k, v in d.items()}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    units = L.fasta(L.AF / "phylogeny/fn3_units.faa")
    dup = pd.read_csv(L.RES / "phylogeny_tip_duplicates.tsv", sep="\t")
    tl = pd.read_csv(L.RES / "phylogeny_tip_loci.tsv", sep="\t").set_index("tip")
    loci = L.loci_table().set_index("locus")
    og = pd.read_csv(L.AF / "variation/orthogroups.tsv", sep="\t"); og_of = dict(zip(og.locus, og.orthogroup))
    seqs, rows = {}, []
    allu = [(k, k) for k in units] + [(r.duplicate.replace("|", "__"), r.kept_tip.replace("|", "__")) for r in dup.itertuples()]
    # domain index / count per source protein
    nd = collections.Counter(re.sub(r"_d\d+$", "", u) for u, _ in allu)
    r0 = {}
    for tip, r in tl.iterrows():
        cl = [re.sub(r"\(.*", "", x) for x in r.r0_reference_clades.split(";")] if isinstance(r.r0_reference_clades, str) else []
        for u in r.unit_ids.split(";"):
            r0[u.replace("|", "__")] = (tip, cl)
    gmaps = {}
    for u, kept in allu:
        s = units[kept]; seqs[u] = s
        base = re.sub(r"_d\d+$", "", u); m = re.search(r"_d(\d+)$", u); di = int(m.group(1)) if m else 0
        tip, cl = r0.get(u, (kept, []))
        meta = dict(unit_id=u, domain_index=di, n_domains=nd[base] if nd[base] > 1 else 1, role="ingroup", label="NA",
                    same_locus_group="NA", r0_tip=tip)
        if base.startswith("OUT_"):
            meta.update(gene_id=base, species="hsap", assembly="hsap", **{"class": "generic_FnIII"},
                        named_type="generic", role="context_generic", label="human FN1/TNC")
        elif "__" in base:
            pre, rest = base.split("__", 1)
            if pre == "Tsol":
                mm = re.match(r"(wbps|mex|hua|pun)_(L\d+)(?:_(.+))?", rest)
                lid = f"tsol_{mm.group(1)}:{mm.group(2)}"
                lr = loci.loc[lid]
                meta.update(gene_id=lid, species="tsol", assembly=f"tsol_{mm.group(1)}", **{"class": lr["class"]},
                            named_type=lr.named_type, same_locus_group=og_of.get(lid, "NA"),
                            label=mm.group(3) if mm.group(3) else "NA")
            else:
                tag = SPX[pre]
                if tag not in gmaps:
                    g = L.genes(tag); gmaps[tag] = L.overlap_map(g, loci.reset_index()[loci.reset_index().tag == tag])
                lo = gmaps[tag].get(rest, [])
                core = [x for x in lo if loci.loc[x, "class"] in ("core", "core_fragment")]
                nts = [loci.loc[x, "named_type"] for x in core]
                named = [t for t in L.TYPE_ORDER if t in nts]
                meta.update(gene_id=f"{tag}|{rest}", species=tag, assembly=tag,
                            **{"class": loci.loc[core[0], "class"] if core else "proteome_member_no_locus"},
                            named_type=named[0] if named else "OAF_divergent")
                if rest.startswith("EG95_"):
                    meta["label"] = rest
        else:
            pub = base
            sp = pub.split("_")[0].lower()
            meta.update(gene_id=pub, species=sp, assembly="published", **{"class": "published"},
                        named_type=PUBTYPE.get(pub, "OAF_divergent"), label=LABEL.get(pub, pub))
        tags = []
        nt = meta["named_type"]
        if nt == "18K": tags.append("18K")
        if nt == "16K": tags.append("16K")
        if nt in ("45W", "Tso31"):
            tags.append("45W_Tso31")
            if meta["n_domains"] >= 2 and di in (1, 2):
                tags.append(f"45W_Tso31_d{di}")
        if nt == "EG95": tags.append("EG95_label")
        if "EG95_sensu_stricto" in cl: tags.append("EG95_sensu_stricto_r0")
        if "EG95_type_r0" in cl: tags.append("EG95_type_r0")
        if nt == "oncB" or "oncB" in cl: tags.append("oncB")
        if "Tsol_only_partial" in cl: tags.append("Tsol_only_partial_r0")
        meta["ref_tags"] = ";".join(tags) or "NA"
        meta["r0_clades"] = ";".join(cl) or "NA"
        rows.append(meta)

    # context: oncA-like units
    W = OUT / "work"; W.mkdir(exist_ok=True)
    onc = pd.read_csv(L.RES / "proteome_oncA_like.tsv", sep="\t")
    onc = onc[onc.tag != "tsol_gb"]
    op = {}
    for tag, d in onc.groupby("tag"):
        fa = L.fasta(L.ROOT / f"data/proteomes/{tag}.longest_isoform.faa")
        for p in d.protein:
            op[p] = fa[p].replace("*", "")
    L.write_fasta(op, W / "oncA_like_proteins.faa")
    bg = {k: v.replace("*", "") for k, v in L.fasta(L.AF / "search/rbh_ref.fa").items() if k.startswith("BG|")}
    L.write_fasta(bg, W / "generic_bg_proteins.faa")
    P = L.AF / "profiles"
    for nm in ["oncA_like_proteins", "generic_bg_proteins"]:
        for h in ["OAF_FN3", "pfam_fn3"]:
            L.sh(f"nice -n 10 hmmsearch --cpu 0 -Z 1000 --domZ 1000 --domE 1e-3 -E 1 --noali -o /dev/null "
                 f"--domtblout {W}/{nm}.{h}.domtbl {P}/{h}.hmm {W}/{nm}.faa")
    eo, ep = envelopes(W / "oncA_like_proteins.OAF_FN3.domtbl"), envelopes(W / "oncA_like_proteins.pfam_fn3.domtbl")
    gm = onc.set_index("protein")
    for p, s in op.items():
        env = eo.get(p) or ep.get(p) or []
        src = "OAF_FN3" if eo.get(p) else "pfam_fn3"
        for i, (a, b, sc) in enumerate(env, 1):
            u = f"{p.split('|')[0].capitalize()}__{gm.loc[p, 'gene_id']}" + (f"_d{i}" if len(env) > 1 else "") + "_oncA"
            seqs[u] = s[a - 1:b]
            rows.append(dict(unit_id=u, gene_id=f"{gm.loc[p, 'tag']}|{gm.loc[p, 'gene_id']}", species="tsol" if gm.loc[p, "tag"].startswith("tsol") else gm.loc[p, "tag"],
                             assembly=gm.loc[p, "tag"], **{"class": "oncA_like"}, named_type="oncA_like",
                             domain_index=i if len(env) > 1 else 0, n_domains=len(env), role="context_oncA", label="NA",
                             same_locus_group="NA", r0_tip="NA", ref_tags="oncA_like", r0_clades="NA",
                             unit_source=src))
    eg = envelopes(W / "generic_bg_proteins.OAF_FN3.domtbl")
    cand = []
    for p, env in eg.items():
        for a, b, sc in env:
            cand.append((p.split("|")[1], sc, p, a, b))
    cand = pd.DataFrame(cand, columns=["sp", "score", "p", "a", "b"]).sort_values(["sp", "score", "p", "a"], ascending=[True, False, True, True])
    for sp, d in cand.groupby("sp"):
        for r in d.head(3).itertuples():
            u = f"GEN_{sp}__{r.p.split('|')[2].replace(':', '')}_{r.a}"
            seqs[u] = bg[r.p][r.a - 1:r.b]
            rows.append(dict(unit_id=u, gene_id=r.p, species=sp, assembly=sp, **{"class": "generic_FnIII"},
                             named_type="generic", domain_index=0, n_domains=1, role="context_generic",
                             label=f"generic FnIII (OAF_FN3 {r.score:.1f} bits)", same_locus_group="NA", r0_tip="NA",
                             ref_tags="NA", r0_clades="NA", unit_source="OAF_FN3"))
    meta = pd.DataFrame(rows)
    meta["unit_source"] = meta.get("unit_source", pd.Series(dtype=str)).fillna("round0_unit")
    L.write_fasta({k: seqs[k] for k in meta.unit_id}, OUT / "units.faa")
    meta.to_csv(OUT / "units_meta.tsv", sep="\t", index=False, na_rep="NA")
    rc = pd.DataFrame(REF_CLADES, columns=["clade", "allowed_types", "definition"])
    rc["exclude_tags"] = rc.clade.map({"45W_Tso31_d1": "45W_Tso31_d2", "45W_Tso31_d2": "45W_Tso31_d1"}).fillna("NA")
    rc.to_csv(OUT / "reference_clades.tsv", sep="\t", index=False)
    print(meta.groupby(["role", "species"]).size().to_string())
    print("units", len(meta))


if __name__ == "__main__":
    main()
