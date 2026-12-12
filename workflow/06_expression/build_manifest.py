#!/usr/bin/env python3
"""Build manifests/rnaseq_samples.tsv: one row per ENA run of the four T. solium
RNA-seq BioProjects, with curated stage/condition annotation and (when salmon has
run) the empirically inferred library type.

Curation is explicit in CURATION below; every value there was checked against the
GEO SOFT record (data/rnaseq/meta/*.soft) and the linked paper's Methods / Data
availability statement (see link_evidence). Run: python3 -I build_manifest.py ROOT
"""
import csv, json, re, sys
from pathlib import Path

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
FR = ROOT / "manifests/rnaseq_ena_filereport.tsv"
META = ROOT / "data/rnaseq/meta"
SALMON = ROOT / "data/rnaseq/salmon"
OUT = ROOT / "manifests/rnaseq_samples.tsv"

STUDY = {
 "PRJNA733169": dict(study="Sadlowski2021_egg", geo_series="GSE175668",
   paper="Sadlowski H et al. 2021 PLoS Negl Trop Dis 15:e0009787", doi="10.1371/journal.pntd.0009787", pmid="34890398",
   link_evidence="GEO GSE175668 Series_pubmed_id=34890398 and BioProject relation PRJNA733169; paper Data availability cites GSE175668",
   host_source="human stool (eggs shed by tapeworm carrier), Zambia", library_prep="SMART-Seq2 (oligo-dT, non-stranded) on 2 manually disrupted eggs; whole-transcriptome amplification",
   strand_reported="unstranded (SMART-Seq2)"),
 "PRJNA1218421": dict(study="CastanedaCarpio2025_activation", geo_series="GSE288552",
   paper="Castaneda-Carpio D et al. 2025 Sci Data 12:808", doi="10.1038/s41597-025-05141-2", pmid="40382389",
   link_evidence="GEO GSE288552 Series_pubmed_id=40382389 (also 41481770, Maravi et al. 2026 PLoS NTD, RT-qPCR reference genes); paper Methods 'FASTQ data was deposited in GEO (GSE288552)'",
   host_source="pig skeletal muscle (naturally infected, Peru); cultured in vitro in RPMI 37C",
   library_prep="Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts",
   strand_reported="stranded, dUTP-type (expect ISR)"),
 "PRJNA1108604": dict(study="Orrego2024_cysttypes", geo_series="GSE266860",
   paper="Orrego MA et al. 2024 Sci Rep 14:11833", doi="10.1038/s41598-024-61973-9", pmid="38782926",
   link_evidence="GEO GSE266860 Series_pubmed_id=38782926; paper Data availability cites GSE266860",
   host_source="", library_prep="QIAseq FastSelect rRNA HMR depletion (human/mouse/rat rRNA probes) + NEBNext Ultra II RNA (non-directional)",
   strand_reported="unstranded (NEBNext Ultra II non-directional)"),
 "PRJNA328007": dict(study="Wang2021_methylome", geo_series="GSE84086",
   paper="Wang X et al. 2021 Hereditas 158:28", doi="10.1186/s41065-021-00195-9", pmid="34384501",
   link_evidence="GEO GSE84086 Series_pubmed_id=34384501; paper Data availability cites GSE84086",
   host_source="pig (Cysticercus cellulosae; China; host tissue not stated in GEO)", library_prep="not described (Illumina HiSeq 4000 PE)",
   strand_reported="not reported"),
}

def gsm_info():
    info = {}
    for soft in META.glob("GSE*.soft"):
        cur = None
        for l in open(soft, encoding="utf-8", errors="replace"):
            if l.startswith("^SAMPLE"):
                cur = {"gsm": l.split("=")[1].strip(), "ch": []}; info[cur["gsm"]] = cur
            elif cur is None: continue
            elif l.startswith("!Sample_title"): cur["title"] = l.split("=", 1)[1].strip()
            elif l.startswith("!Sample_characteristics_ch1"): cur["ch"].append(l.split("=", 1)[1].strip())
            elif l.startswith("!Sample_molecule_ch1"): cur["molecule"] = l.split("=", 1)[1].strip()
            elif l.startswith("!Sample_source_name_ch1"): cur["source"] = l.split("=", 1)[1].strip()
    return info

def curate(bp, title, g):
    """Return dict(stage_tissue, condition, timepoint, ta, replicate, stage_group, pairing_unit, host, include, flags)."""
    t = title.lower(); rep = re.search(r"(?:rep(?:licate)?\.?|reads)\s*(\d+)", t)
    rep = rep.group(1) if rep else ""
    d = dict(replicate=rep, condition="", timepoint="", taurocholate="", pairing_unit="", flags=[], include="yes")
    if bp == "PRJNA733169":
        if "proglottid" in t:
            d.update(stage_tissue="gravid proglottid (adult, expelled after niclosamide)", stage_group="EXCLUDED_genomic_DNA",
                     host="human (tapeworm carrier), Zambia", include="no")
            d["flags"].append("GEO/SRA: molecule=genomic DNA, library_strategy=OTHER/WGS (MiSeq) - NOT RNA-seq; dropped. No proglottid/adult RNA-seq exists in INSDC")
        else:
            d.update(stage_tissue="egg (contains oncosphere); 2 eggs per library", stage_group="egg", host=STUDY[bp]["host_source"],
                     condition="untreated, native from stool")
            d["flags"].append("ultra-low input (2 eggs) SMART-Seq2 library; egg-shell/embryophore + oncosphere; not a pure oncosphere sample; maturity of stool eggs unknown")
    elif bp == "PRJNA1218421":
        d["host"] = STUDY[bp]["host_source"]
        if "non-cultured" in t:
            d.update(stage_tissue="whole cyst, non-cultured", stage_group="cyst_noncultured", condition="NC", timepoint="0h")
        else:
            ta = "TA+" if "ta+" in t else "TA-"; tp = re.search(r"(6h|24-48h|120h)", t).group(1)
            ev = "evaginated" if "non-evaginated" not in t else "non-evaginated"
            code = {"6h": "PRE", "24-48h": "EV", "120h": "POST"}[tp]
            sg = {"PRE": "cyst_activated_6h_nonevaginated", "EV": "cyst_evaginated_24-48h", "POST": "cyst_evaginated_120h"}[code]
            d.update(stage_tissue=f"whole cyst, cultured, {ev}", stage_group=sg, condition=f"{code}_{ta}", timepoint=tp, taurocholate=ta)
        d["flags"].append("each library pools RNA of 4 cysts; replicate number does not imply shared cyst source across groups")
    elif bp == "PRJNA1108604":
        if "racemose" in t:
            d.update(stage_tissue="racemose (subarachnoid) cyst bladder wall", stage_group="racemose_cyst_bladderwall",
                     host="human (neurosurgical resection, INCN Lima, Peru)", condition="subarachnoid")
        elif "vesicular" in t:
            d.update(stage_tissue="vesicular (parenchymal-type) cyst bladder wall", stage_group="vesicular_cyst_bladderwall",
                     host="pig skeletal muscle (naturally infected, Peru)", condition="vesicular", pairing_unit=f"vesicular_cyst_{rep}")
        elif "scolex" in t:
            d.update(stage_tissue="scolex dissected from vesicular cyst", stage_group="scolex",
                     host="pig skeletal muscle (naturally infected, Peru)", condition="scolex", pairing_unit=f"vesicular_cyst_{rep}")
        if "racemose" not in t:
            d["flags"].append("scolex and vesicular bladder wall were dissected from the same 3 cysts (paper Methods); pairing by replicate number is INFERRED, not stated")
        d["flags"].append("rRNA depletion used human/mouse/rat probes (QIAseq FastSelect HMR): parasite rRNA likely retained -> expect low mRNA mapping")
    elif bp == "PRJNA328007":
        if "rna-seq" in t:
            d.update(stage_tissue="whole cysticercus (Cysticercus cellulosae)", stage_group="cyst_noncultured_china", host=STUDY[bp]["host_source"],
                     condition="non-cultured")
            d["flags"].append("single library (n=1), Chinese isolate; authors mapped to the Chinese T. solium genome; descriptive only")
        else:
            d.update(stage_tissue="whole cysticercus", stage_group="EXCLUDED_bisulfite_seq", host=STUDY[bp]["host_source"], include="no")
            d["flags"].append("Bisulfite-Seq (genomic) - not RNA-seq; dropped")
    return d

# Run-specific QC observations (from results/expression/qc_summary.tsv, sample_pca.tsv and
# results/expression/contamination_checks/); added to the flags column.
RUN_NOTES = {
 "SRR14668032": "QC: 1.4% of fragments on WBPS19 mRNA; ~82% of reads match neither T. solium nor pig/human (random reads BLAST to human gut bacteria: stool origin); ~17% hit T. solium genome outside annotated mRNA; ~3.5k genes detected",
 "SRR14668033": "QC: 1.6% of fragments on WBPS19 mRNA; ~81% of reads match neither T. solium nor pig/human (stool bacteria); ~18% hit T. solium genome outside annotated mRNA; ~3.6k genes detected",
 "SRR28957005": "QC: 12% of reads are human (host tissue); PCA outlier within GSE266860",
 "SRR28957004": "QC: clusters with vesicular r2/r3 rather than racemose r1 in within-study PCA",
 "SRR28957003": "QC: clusters with vesicular r2/r3 rather than racemose r1 in within-study PCA",
 "SRR28957002": "QC: sits between scolex and other vesicular samples in within-study PCA (possible scolex/neck tissue carry-over)",
}

# Revision round 1 (added columns only; existing columns unchanged)
PAIRING_EVIDENCE = ("NOT VERIFIED. Orrego et al. 2024 Methods: 'A total of 6 cyst samples (three subarachnoid and three vesicular "
    "cyst samples) were used ... The vesicular cyst samples were separated into the bladder wall and scolex with a scalpel', so each "
    "scolex has a bladder-wall partner, but neither the paper, its Supplementary Information 1-5 / Supplementary Figures 1-2, GEO "
    "GSE266860 (GSM8255124-29) nor BioSample (SAMN41246357-62) states which scolex library comes from which cyst; "
    "titles are only 'Scolex reads 1-3' / 'Vesicular cysts reads 1-3'. Checked 2026-12-11; see results/expression/de_pairing_evidence.tsv")
REV1_NOTES = {
 "SRR14668032": "rev1: the '~3.5k genes detected' (TPM >= 1) count is superseded by the calibrated egg evidence classes (results/expression/egg_evidence_genes.tsv, SUMMARY.md)",
 "SRR14668033": "rev1: the '~3.6k genes detected' (TPM >= 1) count is superseded by the calibrated egg evidence classes (results/expression/egg_evidence_genes.tsv, SUMMARY.md)",
 "SRR28957005": "rev1: re-quantified with pig+human targets (host_decoy); see results/expression/host_decoy_summary.tsv and de_racemose_sensitivity.tsv",
}

def salmon_libtype(run):
    f = SALMON / run / "lib_format_counts.json"
    if not f.exists(): return "", ""
    j = json.load(open(f))
    cnt = j.get("expected_format", ""), j.get("compatible_fragment_ratio", "")
    counts = {k: v for k, v in j.items() if k in ("SF","SR","U","IU","ISF","ISR","OU","OSF","OSR","MU","MSF","MSR")}
    if not counts:
        counts = {k: v for k, v in j.get("read_files", {}).items()} if isinstance(j.get("read_files"), dict) else {}
    tot = sum(v for v in counts.values() if isinstance(v, (int, float)))
    frac = ";".join(f"{k}={v/tot:.3f}" for k, v in sorted(counts.items(), key=lambda kv: -kv[1]) if tot and v) if tot else ""
    return j.get("expected_format", ""), frac

def main():
    gi = gsm_info()
    rows = list(csv.DictReader(open(FR), delimiter="\t"))
    out = []
    for r in rows:
        bp = r["study_accession"]; S = STUDY[bp]
        gsm = re.search(r"(GSM\d+)", r["experiment_title"]); gsm = gsm.group(1) if gsm else ""
        g = gi.get(gsm, {}); title = g.get("title", r["sample_title"])
        c = curate(bp, title, g)
        if bp == "PRJNA1108604" and not c.get("host"): c["host"] = ""
        rc, bc = int(r["read_count"]), int(r["base_count"])
        layout = r["library_layout"]
        rl = round(bc / rc / (2 if layout == "PAIRED" else 1), 1) if rc else ""
        lt, ltfrac = salmon_libtype(r["run_accession"])
        if lt:
            strand_obs = {"IU": "unstranded", "U": "unstranded", "ISR": "stranded reverse (dUTP)", "ISF": "stranded forward",
                          "SR": "stranded reverse", "SF": "stranded forward"}.get(lt, lt)
        else:
            strand_obs = ""
        out.append({
            "run": r["run_accession"], "experiment": r["experiment_accession"], "sample": r["secondary_sample_accession"],
            "biosample": r["sample_accession"], "bioproject": bp, "sra_study": r["secondary_study_accession"],
            "geo_series": S["geo_series"], "geo_sample": gsm, "sample_title": title, "study": S["study"],
            "paper": S["paper"], "doi": S["doi"], "pmid": S["pmid"], "link_evidence": S["link_evidence"],
            "stage_tissue": c["stage_tissue"], "stage_group": c["stage_group"], "condition": c["condition"],
            "timepoint": c["timepoint"], "taurocholate": c["taurocholate"], "replicate": c["replicate"],
            "pairing_unit": c["pairing_unit"], "host_source": c["host"], "geo_molecule": g.get("molecule", ""),
            "library_strategy": r["library_strategy"], "library_source": r["library_source"],
            "library_layout": layout, "library_prep": S["library_prep"] if c["include"] == "yes" else "genomic DNA library",
            "strandedness_reported": S["strand_reported"] if c["include"] == "yes" else "",
            "salmon_libtype": lt, "salmon_libtype_fractions": ltfrac, "strandedness_observed": strand_obs,
            "platform": r["instrument_platform"], "instrument": r["instrument_model"], "read_length": rl,
            "read_count": rc, "base_count": bc, "fastq_url": r["fastq_ftp"], "fastq_md5": r["fastq_md5"],
            "fastq_bytes": r["fastq_bytes"], "first_public": r["first_public"], "included": c["include"],
            "flags": " | ".join(c["flags"] + ([RUN_NOTES[r["run_accession"]]] if r["run_accession"] in RUN_NOTES else [])),
            "pairing_unit_verified": ("no" if c["pairing_unit"] else ""),
            "pairing_evidence": (PAIRING_EVIDENCE if c["pairing_unit"] else ""),
            "revision_note": REV1_NOTES.get(r["run_accession"], ""),
        })
    out.sort(key=lambda d: (d["study"], d["stage_group"], d["condition"], d["replicate"]))
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
    print(f"wrote {OUT} ({len(out)} runs, {sum(d['included']=='yes' for d in out)} included)")

if __name__ == "__main__":
    main()
