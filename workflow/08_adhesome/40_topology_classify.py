#!/usr/bin/env python
"""Topology, completeness flags, domain-architecture strings, architecture_class and the strict /
permissive adhesome call for every gene with an adhesion-family hit (output of 30_assign_families.py).

RULES (also in workflow/08_adhesome/README.md)
------------------------------------------------
Completeness: starts_with_met = first residue is M. If not, the N-terminus is treated as INCOMPLETE and a
  negative signal-peptide call is reported as 'unknown' (never as 'no').
Signal peptide (SP): DeepSig 1.2.5 (euk) and TMbed 1.0.2 ('S' at the N-terminus). sp_call =
  'yes' if >=1 of the two local tools predicts an SP; n_sp_tools gives agreement (0-2). For T. solium the
  UniProt UP001732900 SignalP annotation (via the tsol_gb crosswalk) is a third, independent cross-check
  (not used for the call). If no local tool predicts an SP and starts_with_met is False -> 'unknown'.
TM segments: TMbed helices (H/h) and beta strands (B/b), counted outside the SP. A single C-terminal
  hydrophobic segment starting within 40 aa of the C-terminus in a PredGPI-positive protein is treated as
  the GPI attachment signal, not as a TM anchor. If TMbed was not run for a protein (hosts), UniProt
  TRANSMEM features are used; otherwise a calibrated Kyte-Doolittle hydropathy fallback
  (19-aa window, mean >= 2.2, first 30 aa ignored) (tm_source column records which).
GPI: PredGPI score >= 0.70 (FPR <= 0.005, 'probable' or 'highly probable') AND sp_call == yes
  (a C-terminal GPI signal without a predicted N-terminal SP is not called).
topology_class: gpi_anchored | secreted (SP, no TM) | type_I_single_pass (SP + 1 TM) |
  other_single_pass (1 TM, no SP) | multi_pass (>=2 TM) | no_sp_no_tm (N-terminus complete) |
  unknown_nterm_incomplete (no SP call possible, no TM).
Side of each residue: TMbed orientation (H = in->out, h = out->in) propagated along the chain; SP-bearing
  proteins start 'outside' after the SP; secreted / GPI proteins are entirely outside.
surface_candidate: 'yes' if >=1 high-confidence adhesion-family domain (or, for an OAF member, the antigen
  region: its antigen-homology alignment, strong or weak, or the protein midpoint if it has none - as in
  workflow/11_integration/03_recompute_adhesome.py) has its midpoint on the extracellular side; 'unknown' for
  unknown_nterm_incomplete proteins without TM;
  otherwise 'no'. (Galectins and other unconventionally secreted proteins are 'no' by construction.)
architecture_class (first matching rule wins):
  1 taeniid_onco_antigen   family taeniid_onco_antigen with evidence oaf_canonical (frozen membership, set by
                           30_assign_families.py; module 11 passes the same evidence as 'antigen_hom_strong') and
                           no catalytic domain
  2 adhesion_gpcr          family adhesion_gpcr (GAIN/GPS) at high confidence AND a 7TM module (Pfam 7tm_2
                           PF00002 or >= 5 TM segments); GAIN/GPS proteins without it (GPS-single-TM proteins,
                           polycystin/REJ, N-terminal fragments) go to receptor_with_adhesion_ectodomain (if TM)
                           or uncertain
  3 receptor_with_adhesion_ectodomain_enzyme  >=1 TM and a catalytic signalling domain (CATALYTIC set), or a
                           tyrosine-phosphatase domain with FnIII/Ig modules even if no TM is predicted
                           (receptor-PTP fragments; kinase + Ig/FnIII without TM is titin/twitchin-like -> rule 4)
  4 intracellular_with_promiscuous_domain  no SP, no TM, all high-confidence families are promiscuous
                           modules (PROMISCUOUS set) AND positive intracellular evidence: an intracellular marker
                           domain (INTRACELLULAR set: kinase, RhoGEF, PH, SH3, myosin, spectrin, CH, EF-hand ...),
                           or an Ig/FnIII-only protein >= 1500 aa (titin/twitchin/obscurin/projectin-like
                           giants), or VWA as the only family (proteasome Rpn10, Sec23/24, integrator ...).
                           Proteins with no SP/TM but no positive intracellular evidence go to 'uncertain'
                           (often N-terminally incomplete or mis-predicted gene models).
  5 junction_cytoplasmic   catenin / vinculin_talin / alpha_catulin
  6 lectin                 galectin / lectin_ctype / selectin
  7 classical_cam          cadherin / protocadherin / integrin / icam / claudin, OR igsf/fn3 protein with
                           TM or GPI anchor and no other receptor signature (Ig/FnIII CAM-like)
  8 ecm_component          collagen / laminin / fibronectin_matrix / aggrecan_link, OR secreted (SP, no TM)
                           with >=2 distinct families among egf/tsp1/vwa/cub/ldla/igsf/fn3
  9 receptor_with_adhesion_ectodomain  other TM proteins with adhesion-type modules (Notch/Delta EGF,
                           LDLR LDLa, CUB receptors, semaphorin/plexin ...)
 10 secreted_with_adhesion_module  SP, no TM, one module family (often proteases: tolloid CUB etc.)
 11 uncertain              anything else (incl. N-terminally incomplete proteins without TM)
in_permissive: >=1 non-legacy adhesion family at ANY evidence level.
in_strict: >=1 high-confidence family (pfam_ga, ipr_other, oaf_canonical) AND architecture_class in
  STRICT_CLASSES = taeniid_onco_antigen, adhesion_gpcr, classical_cam, ecm_component, lectin,
  junction_cytoplasmic.
"""
import re, sys, json
from pathlib import Path
from collections import defaultdict
import pandas as pd

R = Path(__file__).resolve().parents[2]
W = R / "data/interpro/adhesome_work"
TOP = R / "data/topology"
TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
HIGH = {"pfam_ga", "ipr_other", "oaf_canonical"}
ONCO = "taeniid_onco_antigen"
PROMISCUOUS = {"igsf", "fn3", "egf", "vwa", "tsp1", "cub", "ldla", "lectin_ctype", "cadherin"}
CATALYTIC = {"PF00069": "Pkinase", "PF07714": "PK_Tyr_Ser-Thr", "PF00102": "Y_phosphatase",
             "PF00211": "Guanylate_cyc", "PF00782": "DSPc"}
INTRACELLULAR = {"PF00069", "PF07714", "PF00621", "PF00169", "PF00018", "PF07653", "PF14604", "PF00063",
                 "PF00435", "PF00307", "PF00612", "PF00038", "PF00412", "PF00595", "PF04811", "PF04810",
                 "PF02809", "PF00498", "PF00036", "PF13499", "PF00004", "PF00493", "PF00226"}
RECEPTOR_SIG = {"PF00066", "PF06816", "PF07684", "PF00058", "PF01403", "PF01437", "PF01833", "PF00757",
                "PF07686_x"}
STRICT_CLASSES = {"taeniid_onco_antigen", "adhesion_gpcr", "classical_cam", "ecm_component", "lectin",
                  "junction_cytoplasmic"}
FAMTOK = {"fn3": "fn3", "igsf": "Ig"}

def read_fa(p):
    name, seq = None, []
    for line in open(p):
        if line.startswith(">"):
            if name: yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else: seq.append(line.strip())
    if name: yield name, "".join(seq)

def gff_feats(p, feat):
    d = {}
    if not p.exists(): return d
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) > 5 and f[2] == feat:
            d[f[0]] = (int(f[3]), int(f[4]), float(f[5]))
    return d

def tm_segments(lab):
    segs = []
    for m in re.finditer(r"H+|h+|B+|b+", lab):
        segs.append((m.start() + 1, m.end(), m.group()[0]))
    return segs

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9,
          M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
def kd_segments(seq, start_after=0, win=19, thr=2.2, nterm_excl=30):
    """Kyte & Doolittle hydropathy TM scan: 19-residue window mean >= 2.2; overlapping windows merged;
    segments < 17 aa dropped; segments starting within the first 30 residues ignored (uncalled signal
    peptides / signal anchors). Threshold and N-terminal exclusion were calibrated against TMbed on the
    352 T. solium permissive-adhesome proteins (TMbed TM yes/no: 106 TP, 9 FP, 6 FN; the textbook 1.6
    cut-off gave 52 FP) and checked on hosts against UniProt TRANSMEM. Orientation unknown ('?')."""
    v = [KD.get(c, 0.0) for c in seq]
    hit = [False] * len(seq)
    if len(seq) >= win:
        s = sum(v[:win])
        for i in range(len(seq) - win + 1):
            if i: s += v[i + win - 1] - v[i - 1]
            if s / win >= thr:
                for j in range(i, i + win): hit[j] = True
    segs, i = [], 0
    while i < len(seq):
        if hit[i]:
            j = i
            while j < len(seq) and hit[j]: j += 1
            if j - i >= 17 and i + 1 > max(start_after, nterm_excl): segs.append((i + 1, j, "?"))
            i = j
        else: i += 1
    return segs

def parse_uniprot_ranges(s, key):
    return [(int(a), int(b)) for a, b in re.findall(key + r" (\d+)\.\.(\d+)", s or "")]

def topo(sp_call, gpi_call, segs, L):
    ntm = len(segs)
    if gpi_call and ntm == 0: tclass = "gpi_anchored"
    elif ntm == 0 and sp_call == "yes": tclass = "secreted"
    elif ntm == 1 and sp_call == "yes": tclass = "type_I_single_pass"
    elif ntm == 1: tclass = "other_single_pass"
    elif ntm >= 2: tclass = "multi_pass"
    elif sp_call == "unknown": tclass = "unknown_nterm_incomplete"
    else: tclass = "no_sp_no_tm"
    side = ["in"] * (L + 2)
    if tclass in ("secreted", "gpi_anchored"):
        side = ["out"] * (L + 2)
    elif ntm > 0:
        cur = "out" if sp_call == "yes" else None
        first = segs[0][2]
        if cur is None:
            cur = "in" if first == "H" else ("out" if first == "h" else "in")
        pos = 1
        for a, b, o in segs:
            for q in range(pos, a): side[q] = cur
            for q in range(a, b + 1): side[q] = "tm"
            if o == "H": cur = "out"
            elif o == "h": cur = "in"
            else: cur = "out" if cur == "in" else "in"
            pos = b + 1
        for q in range(pos, L + 1): side[q] = cur
    return tclass, side

def surf(adh_mid, side, tclass, L):
    if any(0 < m <= L and side[m] == "out" for m in adh_mid): return "yes"
    if tclass == "unknown_nterm_incomplete": return "unknown"
    return "no"

def arch_class(fe, hi, P, cat, intr, ntm, sp_call, gpi_call, tclass, L):
    hasTM = ntm > 0; anchored = hasTM or gpi_call
    # OAF evidence: oaf_canonical (30_assign_families.py); module 11 passes it as antigen_hom_strong. Literal set
    # here because module 11 / 09 / 14 import this function by AST without the module's other globals.
    if fe.get("taeniid_onco_antigen") in ("oaf_canonical", "antigen_hom_strong") and not cat:
        ac = "taeniid_onco_antigen"
    elif "adhesion_gpcr" in hi and ("PF00002" in P or ntm >= 5):
        ac = "adhesion_gpcr"
    elif "adhesion_gpcr" in hi:   # GAIN/GPS without a 7TM module: GPS-1TM proteins, polycystin/REJ, or fragments
        ac = "receptor_with_adhesion_ectodomain" if hasTM else "uncertain"
    elif (hasTM and cat) or ("Y_phosphatase" in cat and hi & {"fn3", "igsf"}):
        ac = "receptor_with_adhesion_ectodomain_enzyme"
    elif (not hasTM and sp_call != "yes" and not gpi_call and hi and hi <= PROMISCUOUS and
          (intr or (hi <= {"igsf", "fn3"} and L >= 1500) or hi == {"vwa"})):
        ac = "intracellular_with_promiscuous_domain"
    elif hi & {"catenin", "vinculin_talin", "alpha_catulin"}:
        ac = "junction_cytoplasmic"
    elif hi & {"galectin", "lectin_ctype", "selectin"}:
        ac = "lectin"
    elif hi & {"cadherin", "protocadherin", "integrin", "icam", "claudin"} or \
         (anchored and hi & {"igsf", "fn3"} and not (P & RECEPTOR_SIG)):
        ac = "classical_cam"
    elif hi & {"collagen", "laminin", "fibronectin_matrix", "aggrecan_link"} or \
         (tclass == "secreted" and len(hi & {"egf", "tsp1", "vwa", "cub", "ldla", "igsf", "fn3"}) >= 2):
        ac = "ecm_component"
    elif hasTM and hi:
        ac = "receptor_with_adhesion_ectodomain"
    elif tclass == "secreted" and hi:
        ac = "secreted_with_adhesion_module"
    else:
        ac = "uncertain"

    return ac

# ---------- UniProt cross-check tables
up_ts = pd.read_csv(TOP / "uniprot/UP001732900.tsv", sep="\t", dtype=str).fillna("")
up_ts = up_ts.rename(columns={"Entry": "uniprot_acc", "Gene Names (ORF)": "orf", "Signal peptide": "ft_signal",
                              "Transmembrane": "ft_transmem", "Subcellular location [CC]": "cc_subcell",
                              "Sequence": "up_seq", "Protein names": "up_name"})
cw = pd.read_csv(R / "data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv", sep="\t", dtype=str)
hosts_up = {}
for tag, f in (("hsap", "hsap.UP000005640.tsv"), ("sscr", "sscr.UP000008227.tsv")):
    h = pd.read_csv(TOP / "uniprot" / f, sep="\t", dtype=str).fillna("")
    hosts_up[tag] = h.set_index("Entry")

def uni_calls(sig, tm, cc):
    return dict(up_sp="yes" if sig else "no", up_n_tm=len(parse_uniprot_ranges(tm, "TRANSMEM")),
                up_gpi="yes" if "GPI-anchor" in cc else "no",
                up_secreted="yes" if re.search(r"\bSecreted\b", cc) else "no")

fam = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
PREC = dict(zip(fam.family_id, fam.precedence.astype(int)))
ADH_PFAMS = {a for _, r in fam.iterrows() if r.tier != "legacy_not_adhesion" for a in r.pfam_accessions.split(";") if a}
ADH_PFAMS |= {a for x in pd.read_csv(Path(__file__).with_name("family_definition_supplement.tsv"), sep="\t", dtype=str).fillna("").add_pfam_accessions for a in x.split(";") if a}

allrows = []
for tag in TAGS:
    gf = pd.read_csv(W / f"{tag}.gene_families.tsv", sep="\t", dtype=str).fillna("")
    if gf.empty: continue
    doms = pd.read_csv(W / f"{tag}.domains.tsv", sep="\t", dtype={"gene_id": str})
    seqs = {n.split("|")[1]: (n, s) for n, s in read_fa(R / f"data/proteomes/{tag}.longest_isoform.faa")}
    ds = gff_feats(TOP / f"deepsig/{tag}.deepsig.gff3", "Signal peptide")
    gpi = gff_feats(TOP / f"predgpi_out/{tag}.predgpi.gff3", "GPI-anchor")
    tmb = {}
    tp = TOP / f"tmbed/{tag}.tmbed.tsv"
    if tp.exists():
        for line in open(tp):
            f = line.rstrip("\n").split("\t")
            if f[0] != "seq_id": tmb[f[0]] = f[2]
    pf = pd.read_csv(R / f"results/domains/{tag}.pfam.tsv", sep="\t", dtype={"gene_id": str},
                     usecols=["gene_id", "pfam_acc"])
    pfset = pf.groupby("gene_id").pfam_acc.apply(set).to_dict()
    # UniProt per gene
    upg = {}
    if tag in ("tsol_wbps", "tsol_gb"):
        u = up_ts.set_index("orf")
        if tag == "tsol_gb":
            for g in gf.gene_id:
                if g in u.index:
                    r = u.loc[g]; upg[g] = dict(uniprot_acc=r.uniprot_acc, **uni_calls(r.ft_signal, r.ft_transmem, r.cc_subcell))
        else:
            c = cw[cw.tsol_wbps_gene.notna()]
            for g, sub in c.groupby("tsol_wbps_gene"):
                if g not in set(gf.gene_id): continue
                r0 = sub.iloc[0]
                d = dict(tsol_gb_gene=";".join(sub.tsol_gb_gene), crosswalk_status=";".join(sub.status),
                         n_tsol_gb_genes=len(sub))
                if r0.tsol_gb_gene in u.index:
                    r = u.loc[r0.tsol_gb_gene]
                    d.update(uniprot_acc=r.uniprot_acc, **uni_calls(r.ft_signal, r.ft_transmem, r.cc_subcell))
                upg[g] = d
    elif tag in hosts_up:
        hu = hosts_up[tag]
        gm = pd.read_csv(R / f"data/proteomes/{tag}.gene_map.tsv", sep="\t", dtype=str)
        gm = gm[gm.selected == "1"].set_index("gene_id").protein_id.to_dict()
        for g in gf.gene_id:
            acc = gm.get(g)
            if acc in hu.index:
                r = hu.loc[acc]
                if isinstance(r, pd.DataFrame): r = r.iloc[0]
                upg[g] = dict(uniprot_acc=acc, up_tm_ranges=r["Transmembrane"],
                              **uni_calls(r["Signal peptide"], r["Transmembrane"], r["Subcellular location [CC]"]))
    dd = {g: sub for g, sub in doms.groupby("gene_id")}
    for r in gf.itertuples():
        g = r.gene_id; sid, seq = seqs[g]; L = len(seq)
        met = seq[:1] == "M"
        fe = dict(x.split(":") for x in r.family_evidence.split(";"))
        hi = {f for f, e in fe.items() if e in HIGH}
        P = pfset.get(g, set())
        # ---- SP
        sp_ds = sid in ds
        lab = tmb.get(sid)
        sp_tmb = None if lab is None else lab.startswith("S")
        sp_end = 0
        if sp_ds: sp_end = ds[sid][1]
        if sp_tmb: sp_end = max(sp_end, len(lab) - len(lab.lstrip("S")))
        n_sp = int(sp_ds) + int(bool(sp_tmb))
        if n_sp > 0: sp_call = "yes"
        elif not met: sp_call = "unknown"
        else: sp_call = "no"
        # ---- TM
        u = upg.get(g, {})
        if lab is not None:
            segs = [s for s in tm_segments(lab) if s[0] > sp_end]
            tm_source = "TMbed"
        elif "up_tm_ranges" in u:
            segs = [(a, b, "?") for a, b in parse_uniprot_ranges(u["up_tm_ranges"], "TRANSMEM") if a > sp_end]
            tm_source = "UniProt"
        else:
            segs, tm_source = kd_segments(seq, sp_end), "KD_hydropathy_fallback"
        gp = gpi.get(sid)
        gpi_call = bool(gp and gp[2] >= 0.70 and sp_call == "yes")
        if gpi_call and segs and segs[-1][0] >= L - 40:
            segs = segs[:-1]
        ntm = len(segs)
        tclass, side = topo(sp_call, gpi_call, segs, L)
        # ---- adhesion domains + architecture
        D = dd.get(g, pd.DataFrame(columns=["start", "end", "token", "source", "acc"]))
        toks, adh_mid = [], []
        pfam_spans = [(x.start, x.end) for x in D.itertuples() if x.source == "pfam_ga"]
        fam_of_acc = {}
        for x in D.itertuples():
            ov = any(min(x.end, b) - max(x.start, a) > 0.5 * (x.end - x.start) for a, b in pfam_spans)
            if x.source == "pfam_ga":
                toks.append((x.start, x.token))
            elif not ov and not any(abs(t[0] - x.start) < 15 and t[1].rstrip("*?~") == x.token for t in toks):
                mark = "*" if x.source.startswith("ipr_other") else ("~" if x.source.startswith("antigen") else "")
                toks.append((x.start, x.token + mark))
            if x.source.startswith("antigen_hom"):   # antigen region (written by 30 for OAF members only)
                if fe.get(ONCO) == "oaf_canonical":
                    adh_mid.append((x.start + x.end) // 2)
                continue
            high_src = x.source == "pfam_ga" or x.source.startswith("ipr_other")
            if high_src and (x.source != "pfam_ga" or x.acc in ADH_PFAMS):
                adh_mid.append((x.start + x.end) // 2)
        if fe.get(ONCO) == "oaf_canonical" and not any(x.source.startswith("antigen_hom") for x in D.itertuples()):
            adh_mid.append(L // 2 + 1)   # OAF member without antigen-homology coordinates: the protein midpoint
        toks.sort()
        for a, b, o in segs: toks.append((a, "TM"))
        toks.sort()
        arch = []
        for _, t in toks:
            if arch and arch[-1][0] == t: arch[-1][1] += 1
            else: arch.append([t, 1])
        s = ["SP"] if sp_call == "yes" else (["?N"] if sp_call == "unknown" else [])
        s += [t if n == 1 else f"{t}x{n}" for t, n in arch]
        if gpi_call: s.append("GPI")
        architecture = "-".join(s) if s else "none"
        surface = surf(adh_mid, side, tclass, L)
        # conservative variant: SP only if both local tools agree, or one local tool + UniProt SignalP
        cons_sp = "yes" if (n_sp == 2 or (n_sp == 1 and u.get("up_sp") == "yes")) else ("unknown" if not met else "no")
        if cons_sp == sp_call:
            tclass_c, surface_c = tclass, surface
        else:
            gpi_c = bool(gp and gp[2] >= 0.70 and cons_sp == "yes")
            tclass_c, side_c = topo(cons_sp, gpi_c, segs, L)
            surface_c = surf(adh_mid, side_c, tclass_c, L)
        # ---- architecture class
        cat = sorted(CATALYTIC[a] for a in P if a in CATALYTIC)
        intr = bool(P & INTRACELLULAR)
        ac = arch_class(fe, hi, P, cat, intr, ntm, sp_call, gpi_call, tclass, L)
        # uniform comparative variant: DeepSig-only SP + Kyte-Doolittle TM for every gene set
        sp_u = "yes" if sp_ds else ("unknown" if not met else "no")
        sp_end_u = ds[sid][1] if sp_ds else 0
        segs_u = kd_segments(seq, sp_end_u)
        gpi_u = bool(gp and gp[2] >= 0.70 and sp_u == "yes")
        if gpi_u and segs_u and segs_u[-1][0] >= L - 40: segs_u = segs_u[:-1]
        tclass_u, _ = topo(sp_u, gpi_u, segs_u, L)
        ac_u = arch_class(fe, hi, P, cat, intr, len(segs_u), sp_u, gpi_u, tclass_u, L)
        if ac != "uncertain": ureason = ""
        elif not hi: ureason = "low_confidence_evidence_only"
        elif tclass == "unknown_nterm_incomplete": ureason = "nterm_incomplete_no_tm"
        elif tclass == "no_sp_no_tm": ureason = "no_sp_no_tm_without_intracellular_evidence"
        else: ureason = "other"
        strict = bool(hi) and ac in STRICT_CLASSES
        strict_u = bool(hi) and ac_u in STRICT_CLASSES
        row = dict(species_tag=tag, gene_id=g, seq_id=sid, protein_length=L,
                   starts_with_met=int(met), contains_X=int("X" in seq),
                   families=r.families, family_evidence=r.family_evidence, n_families=r.n_families,
                   primary_family=r.primary_family, primary_tier=r.primary_tier,
                   primary_evidence=r.primary_evidence, best_evidence=r.best_evidence,
                   high_conf_families=";".join(sorted(hi, key=PREC.get)), legacy_families=r.legacy_families,
                   architecture=architecture, architecture_class=ac, uncertain_reason=ureason,
                   catalytic_domains=";".join(cat), intracellular_marker=int(intr),
                   sp_deepsig=("yes" if sp_ds else "no"), sp_deepsig_end=(ds[sid][1] if sp_ds else ""),
                   sp_tmbed=("NA" if sp_tmb is None else ("yes" if sp_tmb else "no")),
                   n_sp_tools=n_sp, sp_call=sp_call,
                   tm_source=tm_source, n_tm=ntm,
                   tm_segments=";".join(f"{a}-{b}{o}" for a, b, o in segs),
                   predgpi_score=(gp[2] if gp else ""), predgpi_omega=(gp[0] if gp else ""),
                   gpi_call=("yes" if gpi_call else "no"),
                   topology_class=tclass, surface_candidate=surface,
                   sp_call_conservative=cons_sp, topology_class_conservative=tclass_c,
                   surface_candidate_conservative=surface_c,
                   in_permissive=1, in_strict=int(strict),
                   topology_class_uniform=tclass_u, architecture_class_uniform=ac_u, in_strict_uniform=int(strict_u), ips_available=r.ips_available,
                   family_count_class=r.family_count_class, onco_homology_label=r.onco_homology_label)
        row.update({k: v for k, v in u.items() if k != "up_tm_ranges"})
        allrows.append(row)
    print(tag, len(gf), file=sys.stderr)

out = pd.DataFrame(allrows)
out.to_csv(W / "all_species_adhesome_genes.tsv", sep="\t", index=False)
print(out.groupby("species_tag")[["in_permissive", "in_strict"]].sum().to_string(), file=sys.stderr)
