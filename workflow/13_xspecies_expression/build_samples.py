#!/usr/bin/env python3
"""Build manifests/xspecies_samples.tsv: one row per comparator RNA-seq run with archive metadata,
the stage label, the SOURCE of the stage label (archive field + exact text; paper + section/table),
`stage_verified` (archive / paper_only / unverified), replicate structure, isolate and paper.

The curated part (CURATED below) states, per run, the stage assigned and the archive text and paper
evidence it rests on. Every archive string quoted in CURATED is checked against the downloaded
archive records (NCBI SRA XML experiment title / design / library name / sample title / BioSample
attributes); every paper read count quoted is checked against 2 x the archive spot count. A
mismatch aborts the script, so a label can never silently diverge from the archive.
Usage: python3 -I build_samples.py <repo_root>
"""
import csv, sys, xml.etree.ElementTree as ET
from pathlib import Path

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
M = root / "data/xspecies_expression/meta"

PAPERS = {
    "tmul": ("Li W-H et al. 2021 Front Vet Sci 8:677045 (Comparative transcriptome analyses of the developmental stages "
             "of Taenia multiceps); runs also listed in Li W-H et al. 2018 DNA Res 25:499 (genome paper, Data availability)",
             "10.3389/fvets.2021.677045", "34291101"),
    "emul": ("Huang F et al. 2016 PLoS Negl Trop Dis 10:e0004634", "10.1371/journal.pntd.0004634", "27092774"),
    "egra": ("Korhonen PK et al. 2022 Commun Biol 5:199", "10.1038/s42003-022-03125-1", "35241789"),
    "hmic": ("Preza M et al. 2021 Genomics 113:620 (link to PRJNA637398 inferred: same institution (UDELAR), same 3-stage "
             "x 4-replicate design; the BioProject carries no PubMed link; only the abstract was accessible)",
             "10.1016/j.ygeno.2021.01.005", "33485950"),
}
# how the data set is linked to the paper (column paper_link; fix-back C wave 2): 'stated_in_paper' = the paper names the
# BioProject/DRA/run accessions (checked in the full texts under meta/papers); 'inferred' = the paper does not name them
PAPER_LINK = {
    "tmul": ("stated_in_paper", "run accessions SRR5032912-SRR5032918 and PRJNA307624 in Li et al. 2018 DNA Res (PMC6191302, "
             "Data availability); PRJNA307624 in Li et al. 2021 (PMC8287169); paper read counts = 2 x archive spots"),
    "emul": ("stated_in_paper", "DRA003058 in Huang et al. 2016 (PMC4836691); paper read counts = 2 x archive spots"),
    "egra": ("stated_in_paper", "PRJNA754835 and run accessions incl. SRR15522578/SRR15522579 in Korhonen et al. 2022 (PMC8894454)"),
    "hmic": ("inferred", "PRJNA637398 carries no PubMed link and the paper's accession could not be read (abstract only): "
             "link inferred from institution and 3-stage x 4-replicate design"),
}
GENOME = {  # WBPS19 genome assembly isolate/strain (ENA assembly records, meta/ena_assembly_*.tsv)
    "tmul": "GCA_001923025 isolate Gns01 (BioSample SAMN04413755)",
    "emul": "GCA_000469725 strain 'Java' (SAMEA2271939)",
    "egra": "GCA_021556725 isolate EgG1s_protoscolex (SAMN20803542)",
    "hmic": "GCA_000469805 strain Nottingham (SAMEA2272183)",
}
TM_PAPER = "Li et al. 2021, Methods 'Parasite collection' and Table 2 (raw reads = 2 x spots)"
TM_ISO = ("archive: same BioSample as the genome (SAMN04413755, isolate Gns01, attributes dev_stage=adult, tissue=whole "
          "body, i.e. the genome DNA sample); paper: coenuri from naturally infected sheep (slaughterhouse, Gansu) and adults "
          "raised in 2 experimentally infected dogs. Identity with the genome individual not verifiable; same species and region")
TM_REP = ("n = 1 per stage. Adu, Snp, Imp and Grp come from the same adult worms (2 dogs); Onc from gravid segments of those "
          "adults; Pro and Cyst from the same coenuri. Libraries are therefore not independent biological replicates")
EM_PAPER = "Huang et al. 2016, Methods 'Parasite materials' and Table 2 (raw reads = 2 x spots)"
EM_ISO = "Nemuro strain (paper), Japan: Hokkaido (archive); genome strain differs ('Java')"
HM_DESIGN_ONC = "Egg samples were obtained by collected by dissecting gravid segments of adult worms"
HM_ISO = "Nottingham strain (BioSample attribute breed) = genome strain (Nottingham)"
EG_ISO = ("RNA from other material than the genome (genome: protoscoleces of one sheep cyst, NSW, Australia); "
          "oncospheres: eggs from an experimentally infected dog, New Zealand 2003; adult: naturally infected dingo, Australia 2007; "
          "both genotype G1")

# run: (tag, stage, stage_group, oncosphere(yes/no), activation, archive_checks[(field, exact text)], paper_evidence,
#       paper_label, paper_raw_reads or None, verified, replicate, isolate, note)
CURATED = {
 "SRR5032914": ("tmul", "oncosphere", "oncosphere", "yes", "hatched; activation not stated",
    [("experiment_title", "RNA-seq-oncospheres"), ("design", "oncospheres")],
    TM_PAPER + ": '(iii) ... oncospheres (Onc) were hatched according to the procedure described previously (23, 24)'",
    "Onc", 51022862, "archive", TM_REP, TM_ISO,
    "Hatching method cited = Wang et al. 1997 (egg-hatching methods); whether the oncospheres were activated is not stated "
    "in either paper (the brief's 'activated per Li et al. 2018' could not be verified)"),
 "SRR5032916": ("tmul", "protoscolex", "metacestode", "no", "not_applicable",
    [("experiment_title", "RNA-seq-protoscolices"), ("design", "protoscolices")],
    TM_PAPER + ": 'Protoscolices (Pro) were then separated from the cyst wall (cyst) of Coenurus cerebralis'",
    "Pro", 51802274, "archive", TM_REP, TM_ISO, "Coenurus (metacestode) protoscolices"),
 "SRR5032918": ("tmul", "cyst_wall", "metacestode", "no", "not_applicable",
    [("experiment_title", "RNA-seq-cyst wall"), ("design", "cyst wall")],
    TM_PAPER + ": cyst wall (Cyst) of Coenurus cerebralis from naturally infected sheep brain", "Cyst", 47781894,
    "archive", TM_REP, TM_ISO, "Coenurus (metacestode) cyst wall; may contain host tissue"),
 "SRR5032913": ("tmul", "adult_whole", "adult", "no", "not_applicable",
    [("experiment_title", "RNA-seq-Adult"), ("design", "Adult")],
    TM_PAPER + ": 'Adult T. multiceps (Adu) were collected from experimentally infected dogs'", "Adu", 54360816,
    "archive", TM_REP, TM_ISO, "Whole adult worm including gravid proglottids (egg-containing)"),
 "SRR5032912": ("tmul", "adult_scolex_neck", "adult", "no", "not_applicable",
    [("experiment_title", "RNA-seq-scolex-neck proglottids"), ("design", "scolex-neck proglottids")],
    TM_PAPER + ": 'scolex-neck proglottids (Snp) ... were separated from each adult'", "Snp", 56183654,
    "archive", TM_REP, TM_ISO, ""),
 "SRR5032915": ("tmul", "adult_immature_mature_proglottids", "adult", "no", "not_applicable",
    [("experiment_title", "RNA-seq-immature-mature proglottids"), ("design", "immature-mature proglottids")],
    TM_PAPER + ": 'immature-mature proglottids (Imp)'", "Imp", 49695832, "archive", TM_REP, TM_ISO, ""),
 "SRR5032917": ("tmul", "adult_gravid_proglottids", "adult", "no", "not_applicable",
    [("experiment_title", "RNA-seq-gravid proglottids"), ("design", "gravid proglottids")],
    TM_PAPER + ": 'gravid proglottids (Grp)'", "Grp", 54779876, "archive", TM_REP, TM_ISO,
    "Gravid proglottids contain eggs/oncospheres: oncosphere transcripts are expected here as well"),
 "DRR030365": ("emul", "oncosphere_nonactivated", "oncosphere", "yes", "non-activated",
    [("sample_title", "Nonactivated eggs No6"), ("library_name", "Nonactivated eggs 2")],
    EM_PAPER + ": 'Non-activated oncospheres were collected at two times for biological replicates: September 2013 "
    "(sample, Nonc1) and December 2013 (sample, Nonc2)'; eggs treated with 3% sodium hypochlorite 20 min to remove the embryophore",
    "Nonc1", 141966744, "archive",
    "biological replicate of DRR030368 (paper: two collections, Sept and Dec 2013); n = 2 for this stage", EM_ISO,
    "Archive term is 'Nonactivated eggs'; the paper calls them non-activated oncospheres (hypochlorite-treated eggs). "
    "By read count this run is the paper's Nonc1 although its archive library name is 'Nonactivated eggs 2' and it has a "
    "later, separate BioSample (SAMD00054236, label No6)"),
 "DRR030368": ("emul", "oncosphere_nonactivated", "oncosphere", "yes", "non-activated",
    [("sample_title", "Nonactivated eggs"), ("library_name", "Nonactivated eggs 1")],
    EM_PAPER + ": Nonc2 (December 2013 collection)", "Nonc2", 146847812, "archive",
    "biological replicate of DRR030365; n = 2 for this stage", EM_ISO,
    "By read count this is the paper's Nonc2 although the archive library name is 'Nonactivated eggs 1'"),
 "DRR030369": ("emul", "oncosphere_activated", "oncosphere", "yes", "activated in vitro (pancreatin/bile 20 min + 24 h culture)",
    [("sample_title", "Activated eggs"), ("library_name", "Activated eggs")],
    EM_PAPER + ": 'non-activated oncospheres were activated with 1% pancreatin, 1% hog bile extract and 0.2% Na2CO3 ... "
    "38 C for 20 mins, and then cultivated in RPMI 1640 with 10% fetal calf serum at 38 C for 24 h'", "Aonc", 134400788,
    "archive", "n = 1", EM_ISO, "Archive term 'Activated eggs'; paper: activated oncospheres"),
 "DRR030366": ("emul", "metacestode_4wk_in_vivo", "metacestode", "no", "not_applicable",
    [("sample_title", "Four weeks old larvae"), ("library_name", "Four weeks old larvae")],
    EM_PAPER + ": 4Wmet = liver lesions of DBA/2 mice 4 weeks after oral egg infection; Table 2: 132,558,666 raw reads but "
    "only 231,874 clean reads after removal of mouse-mapped reads", "4Wmet", 132558666, "archive", "n = 1", EM_ISO,
    "Almost entirely mouse RNA (paper Table 2: 0.17 % of reads kept after mouse filtering): expect a very low parasite "
    "mapping rate; treat as unreliable"),
 "DRR030367": ("emul", "metacestode_cultured", "metacestode", "no", "not_applicable",
    [("sample_title", "In vitro-cultured small vesicles"), ("library_name", "In vitro-cultured small vesicles")],
    EM_PAPER + ": Cmet = metacestode small vesicles cultivated in vitro, harvested before brood capsule/protoscolex formation",
    "Cmet", 107407454, "archive", "n = 1", EM_ISO, ""),
 "SRR15522578": ("egra", "oncosphere_activated", "oncosphere", "yes", "activated in vitro 20 h",
    [("experiment_title", "Rna-Seq of Echinococcus granulosus: oncosphere"),
     ("biosample:tissue", "oncosphere were in vitro-activated for 20 h")],
    "Korhonen et al. 2022, Methods 'RNA-seq and transcription analysis': 'For adults and activated oncospheres, one sample "
    "each ... total RNAs were isolated from hundreds of individuals'", "oncosphere", None, "archive",
    "n = 1 (pool of hundreds of individuals)", EG_ISO, ""),
 "SRR15522579": ("egra", "adult", "adult", "no", "not_applicable",
    [("experiment_title", "Rna-Seq of Echinococcus granulosus: adult"),
     ("biosample:tissue", "Adult worms of Echinococcus granulosus from a naturally infected dingo")],
    "Korhonen et al. 2022, Methods and Discussion: 'Major transcription of Eg95-1 in activated oncospheres, but not in adult "
    "worms (containing intact eggs)'", "adult", None, "archive", "n = 1 (pool of hundreds of individuals)", EG_ISO,
    "Adult worms contain intact eggs (paper): oncosphere transcripts may be present"),
}
for run, lab in [("SRR11928942", 1), ("SRR11928941", 2), ("SRR11928950", 3), ("SRR11928949", 4)]:
    CURATED[run] = ("hmic", "oncosphere_in_egg", "oncosphere", "yes", "non-activated (eggs incubated overnight at 8 C)",
        [("experiment_title", f"Oncospherea {lab}"), ("biosample:dev_stage", "Oncosphera"), ("design", HM_DESIGN_ONC)],
        "Preza et al. 2021 abstract: 'the main life-stages ... (eggs, cysticercoids, and adults)'", "eggs", None, "archive",
        f"biological replicate {lab} of 4 (BioSample attribute biological_replicate)", HM_ISO,
        "Eggs from gravid segments (trypsin-washed, incubated overnight at 8 C, filtered): oncospheres inside eggs, not hatched")
for run, lab in [("SRR11928946", 1), ("SRR11928945", 2), ("SRR11928944", 3), ("SRR11928943", 4)]:
    CURATED[run] = ("hmic", "cysticercoid", "metacestode", "no", "not_applicable",
        [("experiment_title", f"Cysticercoide {lab}"), ("biosample:dev_stage", "Cysticercoid")],
        "Preza et al. 2021 abstract", "cysticercoids", None, "archive",
        f"biological replicate {lab} of 4", HM_ISO, "From beetles 2-3 months post-infection (design description)")
for run, lab in [("SRR11928952", 1), ("SRR11928951", 2), ("SRR11928948", 3), ("SRR11928947", 4)]:
    CURATED[run] = ("hmic", "adult", "adult", "no", "not_applicable",
        [("experiment_title", f"Adult Sample {lab}"), ("biosample:dev_stage", "Adult")],
        "Preza et al. 2021 abstract", "adults", None, "archive", f"biological replicate {lab} of 4", HM_ISO,
        "Posterior-most segments containing developing eggs removed (design description)")

SPECIES = {"tmul": "Taenia multiceps", "emul": "Echinococcus multilocularis", "egra": "Echinococcus granulosus",
           "hmic": "Hymenolepis microstoma"}


def sra_xml():
    out = {}
    for p in ET.parse(M / "ncbi_sra_experiments.xml").getroot():
        e = p.find("EXPERIMENT"); s = p.find("SAMPLE")
        d = dict(experiment_title=(e.findtext("TITLE") or "").strip(),
                 design=(e.findtext("DESIGN/DESIGN_DESCRIPTION") or "").strip(),
                 library_name=(e.findtext("DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_NAME") or "").strip(),
                 library_strategy=e.findtext("DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_STRATEGY") or "",
                 library_source=e.findtext("DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_SOURCE") or "",
                 library_selection=e.findtext("DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_SELECTION") or "",
                 sample_title=(s.findtext("TITLE") or "").strip() if s is not None else "",
                 experiment=e.get("accession"))
        attrs = {a.findtext("TAG"): (a.findtext("VALUE") or "") for a in s.iter("SAMPLE_ATTRIBUTE")} if s is not None else {}
        for r in p.iter("RUN"):
            out[r.get("accession")] = (d, attrs)
    return out


def main():
    ena = {r["run_accession"]: r for r in csv.DictReader(open(root / "manifests/xspecies_ena_filereport.tsv"), delimiter="\t")}
    H = ("Run,ReleaseDate,LoadDate,spots,bases,spots_with_mates,avgLength,size_MB,AssemblyName,download_path,Experiment,"
         "LibraryName,LibraryStrategy,LibrarySelection,LibrarySource,LibraryLayout,InsertSize,InsertDev,Platform,Model,"
         "SRAStudy,BioProject,Study_Pubmed_id,ProjectID,Sample,BioSample,SampleType,TaxID,ScientificName,SampleName").split(",")
    ncbi = {}
    for row in csv.reader(open(M / "ncbi_runinfo.csv")):
        if row and row[0] != "Run":
            ncbi[row[0]] = dict(zip(H, row))
    xml = sra_xml()
    runs = [l.split()[0:3] for l in open(root / "workflow/13_xspecies_expression/runs.txt") if l.strip() and not l.startswith("#")]
    rows, problems = [], []
    for run, tag, why in runs:
        c = CURATED[run]; assert c[0] == tag, run
        d, attrs = xml[run]; e = ena[run]; n = ncbi[run]
        # archive-text checks
        src = []
        for field, text in c[5]:
            val = attrs.get(field.split(":", 1)[1], "") if field.startswith("biosample:") else d.get(field, "")
            if text not in val:
                problems.append(f"{run}: archive {field} = {val!r} does not contain {text!r}")
            src.append(f"{field}='{val.strip()[:160]}'")
        spots_ena, spots_ncbi = int(e["read_count"]), int(n["spots"])
        if spots_ena != spots_ncbi:
            problems.append(f"{run}: ENA read_count {spots_ena} != NCBI spots {spots_ncbi}")
        if c[8] is not None and c[8] != 2 * spots_ena:
            problems.append(f"{run}: paper raw reads {c[8]} != 2 x spots {2 * spots_ena}")
        if e["scientific_name"] != SPECIES[tag] or n["ScientificName"] != SPECIES[tag]:
            problems.append(f"{run}: organism {e['scientific_name']} / {n['ScientificName']}")
        if e["library_layout"] != "PAIRED" or e["library_strategy"] != "RNA-Seq" or e["library_source"] != "TRANSCRIPTOMIC":
            problems.append(f"{run}: layout/strategy/source {e['library_layout']}/{e['library_strategy']}/{e['library_source']}")
        paper = PAPERS[tag]
        rows.append(dict(
            run=run, species_tag=tag, species=SPECIES[tag], why_included=why,
            bioproject=e["study_accession"], experiment=e["experiment_accession"], biosample=e["sample_accession"],
            experiment_title_archive=d["experiment_title"], sample_title_archive=d["sample_title"],
            library_name_archive=d["library_name"],
            biosample_stage_attributes="; ".join(f"{k}={attrs[k]}" for k in ("dev_stage", "tissue", "biological_replicate",
                                                                             "label", "isolate", "breed", "strain") if k in attrs),
            stage=c[1], stage_group=c[2], is_oncosphere=c[3], activation=c[4],
            stage_label_source_archive=" | ".join(src), stage_label_source_paper=c[6], paper_sample_label=c[7],
            paper_raw_reads=c[8] if c[8] is not None else "", stage_verified=c[9],
            replicate_structure=c[10], rna_isolate=c[11], genome_isolate=GENOME[tag], note=c[12],
            library_layout=e["library_layout"], library_strategy=e["library_strategy"], library_source=e["library_source"],
            library_selection=e["library_selection"], instrument=e["instrument_model"],
            read_length_per_mate=int(round(float(n["avgLength"]) / 2)), spots_ena=spots_ena, spots_ncbi=spots_ncbi,
            bases_ena=e["base_count"], strandedness_stated="not stated (salmon -l A infers it; see qc_summary.tsv)",
            paper=paper[0], paper_doi=paper[1], paper_pmid=paper[2],
            ena_fastq_md5=e["fastq_md5"], ena_fastq_ftp=e["fastq_ftp"]))
    if problems:
        sys.exit("ARCHIVE CHECK FAILED:\n" + "\n".join(problems))
    # n per stage
    from collections import Counter
    cnt = Counter((r["species_tag"], r["stage"]) for r in rows)
    for r in rows:
        r["n_runs_this_stage"] = cnt[(r["species_tag"], r["stage"])]
        r["paper_link"], r["paper_link_evidence"] = PAPER_LINK[r["species_tag"]]
    out = root / "manifests/xspecies_samples.tsv"
    with open(out, "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"{out}: {len(rows)} runs; all archive-text, spot-count and paper read-count checks passed", file=sys.stderr)
    for (t, s), k in sorted(cnt.items()):
        print(f"  {t}\t{s}\tn={k}", file=sys.stderr)


if __name__ == "__main__":
    main()
