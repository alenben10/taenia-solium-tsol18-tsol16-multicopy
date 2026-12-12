#!/usr/bin/env python3
"""01_provenance.py - provenance table of every public Taenia solium genomic-source sequencing run.

Usage:  python -I workflow/12_reads/01_provenance.py [--fetch]
  --fetch  re-query NCBI E-utilities / SDL and ENA portal API and overwrite data/reads/meta/*
           (plain HTTPS GETs/POSTs, default curl user agent, no e-mail/tool/api_key parameters)
Without --fetch the stored raw responses in data/reads/meta/ are parsed.

Inputs (data/reads/meta/):
  sra_esearch_txid6204.xml, sra_runinfo_txid6204.csv (NCBI SRA, txid6204[Organism:noexp])
  sra_full_txid6204.xml (EXPERIMENT_PACKAGE_SET), biosample_genomic_runs.xml, biosample_SAMN03144737.xml
  ena_read_run_taxtree6204.tsv (ENA portal search result=read_run query=tax_tree(6204) fields=all)
  sra_esearch_textsearch.xml + sra_full_textsearch_extra.xml (free-text "Taenia solium" hits not under txid6204)
  datasets_report_GCA_*.json (NCBI Datasets v2 assembly reports), bioproject_*.xml, papers/PMC*.txt
  sdl_<run>_s3.json (SRA Data Locator), ../raw/<run>.extract.json, ../sra/<run>/<run>.verified
Outputs:
  results/read_based/reads_provenance.tsv  (one row per run)
The publication-derived columns (material_per_publication, conflicts) are curated text below, each statement
quoting or paraphrasing a named source; they are not inferred by code.
"""
import csv, json, os, subprocess, sys, xml.etree.ElementTree as ET

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
META = os.path.join(REPO, "data/reads/meta")
OUT = os.path.join(REPO, "results/read_based/reads_provenance.tsv")
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

RUNINFO_HEADER = ("Run,ReleaseDate,LoadDate,spots,bases,spots_with_mates,avgLength,size_MB,AssemblyName,download_path,"
                  "Experiment,LibraryName,LibraryStrategy,LibrarySelection,LibrarySource,LibraryLayout,InsertSize,InsertDev,"
                  "Platform,Model,SRAStudy,BioProject,Study_Pubmed_id,ProjectID,Sample,BioSample,SampleType,TaxID,"
                  "ScientificName,SampleName,g1k_pop_code,source,g1k_analysis_group,Subject_ID,Sex,Disease,Tumor,"
                  "Affection_Status,Analyte_Type,Histological_Type,Body_Site,CenterName,Submission,dbgap_study_accession,"
                  "Consent,RunHash,ReadHash").split(",")


def sh(cmd):
    subprocess.run(cmd, shell=True, check=True)


def fetch():
    os.chdir(META)
    sh(f'curl -s "{E}/esearch.fcgi?db=sra&term=txid6204%5BOrganism:noexp%5D&retmax=2000" -o sra_esearch_txid6204.xml')
    ids = ",".join(x.text for x in ET.parse("sra_esearch_txid6204.xml").getroot().iter("Id"))
    sh(f'curl -s -X POST "{E}/efetch.fcgi" -d "db=sra&rettype=runinfo&retmode=csv&id={ids}" -o sra_runinfo_txid6204.csv')
    sh(f'curl -s -X POST "{E}/efetch.fcgi" -d "db=sra&retmode=xml&id={ids}" -o sra_full_txid6204.xml')
    sh(f'curl -s "{E}/esearch.fcgi?db=sra&term=%22Taenia+solium%22&retmax=2000" -o sra_esearch_textsearch.xml')
    sh('curl -s "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=tax_tree(6204)&fields=all&format=tsv&limit=0" '
       '-o ena_read_run_taxtree6204.tsv')


# ---------------------------------------------------------------- curated publication / conflict text
P2015 = ("PLoS Negl Trop Dis 2015;9(12):e0004316 (PMID 26697878, PMC4689449), BioProject PRJNA183343")
P2023 = "Parasit Vectors 2023;16:349 (PMID 37803424, PMC10559519)"
P2021 = "PLoS Negl Trop Dis 2021;15(12):e0009787 (PMID 34890398, PMC8694474), GEO GSE175668"
TSAI = "Tsai et al. 2013 Nature 496:57-63 (PMID 23485966, PMC3964345)"
HEREDITAS = "Hereditas 2021;158:28 (PMID 34384501, PMC8361615)"

PERU_PAPER = (f"{P2015}: 'Individual cysticerci (cysts) were recovered from a single, naturally infected pig from Huancayo'; "
              "'Portions of the DNA samples from the cysts were all pooled'; Huancayo-cyst DNA: a paired-end library (TruSeq, "
              "100 cycles from both ends; Velvet paired insert 350) AND a mate-pair library (2.4-4 kb fragments, 100 cycles "
              "from both ends; Velvet mate insert 3,500), both on Illumina HiSeq 2000 at RML/NIH. 'One proglottid from Puno "
              "... excised from segments of an adult tapeworm recovered from a single fecal specimen'; Puno-proglottid DNA: "
              "454 GS-FLX+ Titanium shotgun library and an Illumina Genome Analyzer IIe fragment library 'clustered on a "
              "cBot using a single-read flowcell and sequenced 100 cycles' at CDC. Hybrid assembly = Puno 454 reads + "
              "Huancayo Illumina paired-end + Huancayo mate-pair reads.")

CUR = {}
mex_pub = (f"{TSAI}: main text says only 'T. solium isolate (Mexico)' and registers the project as PRJNA16816; "
           "'Illumina and 454 data are released to the European Nucleotide Archive ... under accession numbers ... "
           "PRJNA16816'. Supplementary methods (specimen details): not checked. BioSample SAMN01090682 description: "
           "'Taenia solium cysticerci from a single infected pig from rural Mexico'.")
mex_conf_common = ("Tsai et al. cite PRJNA16816, but NCBI SRA (esearch PRJNA16816) and ENA (filereport PRJNA16816) "
                   "return 0 runs; the runs are under PRJNA170813 (WBPS 'TsM' project). BioSample says cysticerci "
                   "(plural) from one pig: number of cysts pooled is not stated in any record checked. ")
for r, extra in {
    "SRR524725": (f"{P2023} used this run as the Mexican isolate and states 'each sample came from a unique organism' "
                  "(conflicts with BioSample 'cysticerci', plural). SRA nominal insert 560 bp."),
    "SRR522870": "Unpaired GA IIx 74-bp reads of the same BioSample.",
    "SRR522868": ("Library/run alias '454_GS20.sin_pig' (Spanish 'sin' = 'without'): the label suggests pig reads were "
                  "removed before submission; this interpretation is NOT verified by any document. ENA base_count "
                  "1,589,767,757 vs NCBI bases 1,650,670,277 (difference presumably technical/key bases)."),
    "SRR522869": ("Library/run alias 'new454.sin_pig' (Spanish 'sin' = 'without'): label suggests pig reads removed "
                  "before submission; NOT verified. ENA base_count 3,503,877,602 vs NCBI 3,529,645,198."),
}.items():
    CUR[r] = dict(material_per_publication=mex_pub, conflicts=mex_conf_common + extra,
                  assembly_linked="GCA_001870725.1 (MEX_genome_complete.1-6-13; BioSample SAMN01090682; seq tech '454; "
                                  "Illumina GAIIx'); WBPS19 taenia_solium PRJNA170813 (TsM) = the mapping reference")

s1_bs = ("BioSample SAMN01840458 (label 'Taenia 1'): isolate='Puno', geo_loc_name='Peru: Puna region', "
         "specific_host='Homo sapiens', isolation-source='intestines of human who ate infected Sus domesticus', "
         "description='Taenia solium isolated from human in the Huancayo Region of Peru'")
s2_bs = ("BioSample SAMN01840459 (label 'Taenia 2'): isolate='Huancayo', geo_loc_name='Peru: Huancayo region', "
         "lat_lon='12.0667 S 75.2167 W', body_site='Intestines', specific_host='Homo sapiens', isolation-source="
         "'intestines of human who ate infected Sus domesticus', description='Taenia solium isoloated [sic] from human "
         "in the Puna region of Peru'")
peru_asm = ("GCA_002082475.1 (Taenia_v01, Velvet, 'Illumina HiSeq', 17,123 contigs; assembly isolate 'Huancayo'; cites "
            "BioSample SAMN01840458 whose isolate attribute is 'Puno'); GCA_002221735.1 (solium_assembly_v2.54, Velvet, "
            "'454; Illumina HiSeq', 17,271 contigs; BioSample SAMN03144737 = sample group 'combined sample of "
            "SAMN01840458 and SAMN01840459', isolate 'Puno/Huancayo', dev_stage 'proglottid; cysts')")
peru_common = ("Contig counts in the 2015 paper (Huancayo-cyst 18,361; hybrid 7,979 contigs >1,000 nt) differ from the "
               "deposited assemblies (17,123; 17,271). 2015 paper: Huancayo Illumina PE+MP gave '878,340,445 usable "
               "reads'; SRA SRR646564+SRR650708 hold 2 x (128,919,879 + 490,691,146) = 1,239,222,050 reads. Paper: "
               "Puno-proglottid sequencing 'produced a total of 76,625,473 reads'; no Puno Illumina GA IIe single-read "
               "run exists in NCBI SRA or ENA (searched taxid 6204 and PRJNA183343). Paper 'Puno-proglottid genome "
               "assembly' section says 'both the Illumina mate-pair and the 454 GS FLX' reads were assembled, whereas "
               "its sequencing section describes the only mate-pair library as Huancayo-cyst DNA (internal "
               "inconsistency). " + f"{P2023} calls Huancayo 'the southern highland city' and Puno 'the central "
               "highland city'; the 2015 paper calls Huancayo 'a city in the central Andean region'. ")
CUR["SRR646564"] = dict(
    material_per_publication=PERU_PAPER + f" {P2023} does not use this run.",
    assembly_linked=peru_asm,
    conflicts=("SRA experiment title 'Taenia solium Huancayo', run alias 'Taenia 1 Paired End', HiSeq 2000, PAIRED, "
               "nominal insert 350: consistent with the 2015 paper's Huancayo-cyst paired-end library. But its "
               + s1_bs + " -- isolate/geo/host attributes describe Puno and a human-derived adult worm while the "
               "description text says Huancayo; the 2015 paper says the Huancayo material is pig cysticerci (pooled). "
               "The same BioSample is shared with SRR650708 (title 'Puno'). " + peru_common))
CUR["SRR650708"] = dict(
    material_per_publication=PERU_PAPER + (f" {P2023} used SRR650708 as 'Puno' ('sequenced in an Illumina HiSeq 200 "
                                           "[sic] with 104-nucleotide-long paired-end reads and 132x coverage'; mito "
                                           "7,811x) and deposited its mitogenome as OM967033 'Puno'."),
    assembly_linked=peru_asm,
    conflicts=("SRA experiment title 'Taenia solium Puno', run alias 'Taenia 1 Mate', HiSeq 2000, PAIRED, nominal "
               "insert 3500 (i.e. a ~3.5 kb MATE-PAIR library). The 2015 paper describes exactly one HiSeq 2000 "
               "mate-pair library, made from the pooled Huancayo-cyst DNA, and says the Puno proglottid was sequenced "
               "by 454 + GA IIe single-read. Platform and library type therefore match the paper's Huancayo-cyst "
               "mate-pair library, not its Puno material, while the title says Puno. " + s1_bs + ". The 2023 paper "
               "treats this run as Puno. Run metadata alone cannot settle which specimen this is (see host_fraction). "
               "Original submitted files listed by SRA: lane1_NoIndex_L001_R2_001.fastq.gz, lane2_..._R1, lane5_..._R1, "
               "lane6_..._R1 (only one R2 file listed). " + peru_common))
CUR["SRR644531"] = dict(
    material_per_publication=PERU_PAPER + (f" {P2023} used SRR644531 as 'Huancayo' ('Genome Sequencer FLX ... 502 "
                                           "nucleotides and 100x coverage'; mito 42x, partial) and deposited it as "
                                           "KT591612 'Huancayo'."),
    assembly_linked="GCA_002221735.1 (via sample group SAMN03144737, which includes SAMN01840459)",
    conflicts=("SRA experiment title 'Taenia solium Huancayo', run alias 'Taenia 2', 454 GS FLX, SINGLE. The 2015 "
               "paper says 454 sequencing was done only on the Puno proglottid (CDC); the Huancayo cysts were "
               "sequenced only on HiSeq 2000. " + s2_bs + " -- isolate/geo say Huancayo, the description text says "
               "Puna region, host says human. 3,442,122 reads (1.74 Gb) vs paper's 76,625,473 Puno reads. "
               "ENA base_count 1,729,548,508 vs NCBI 1,743,316,996. " + peru_common))
CUR["SRR14668031"] = dict(
    material_per_publication=(f"{P2021}: stool donors in four villages around Chipata, Eastern Province, Zambia, "
                              "treated with niclosamide + PEG purgative; 'proglottids were collected from the sieve. No "
                              "scolex was observed. Whole genomic DNA was isolated from T. solium proglottids' "
                              "(Qiagen PowerSoil Pro); library QiaSeq FX; 'sequenced on a MiSeq ... 2 x 250 bp "
                              "paired-end ... generating a total of 5 Mio reads' (Results: 'a total of 4 million reads', "
                              "genome 8.45x, mtDNA 1,033x; mitogenome deposited as MW718881)."),
    assembly_linked="none (no assembly cites SAMN19369456 or PRJNA733169)",
    conflicts=("BioSample SAMN19369456 'PROG1: Taenia solium proglottid', cell type 'whole proglottid' (singular), "
               "dev stage 'adult', origin 'Zambia', source 'Taenia solium worm excreted after niclosamide treatment'. "
               "SRA library construction text: DNA 'from egg containing Taenia solium proglottids' (plural), "
               "'Illumina's ... DNA Sample Kit (Part# 0801-0303)', 'sequenced on the Illumina HiSeq 2500'; SRA "
               "instrument field = Illumina MiSeq; paper = QiaSeq FX kit on MiSeq 2x250. Library strategy 'OTHER' "
               "(not WGS) because it is deposited in an RNA-seq GEO series. Whether one or several proglottids / "
               "worms / donors contributed is not stated unambiguously."))
for r in ("SRR3745302", "SRR3745303"):
    CUR[r] = dict(
        material_per_publication=(f"{HEREDITAS}: 'Individual cysticerci were isolated from a single, naturally "
                                  "infected Landrace (Inner Mongolia, China)' pig (masseter); whole-genome bisulfite "
                                  "sequencing (BS-seq) of cysticercus DNA."),
        assembly_linked="none",
        conflicts="BioSample gives only tissue 'whole organism'; geography (China) only from the paper.")
for r in ["SRR9409873", "SRR9409874", "SRR9409875"] + [f"SRR94133{i:02d}" for i in range(22, 35)] + ["SRR9415792", "SRR9415793"]:
    CUR[r] = dict(
        material_per_publication=(f"Not described in a paper by run accession. {TSAI} states capillary data for "
                                  "'T. solium, Mexico' are in the NCBI Trace Archive under CENTER NAME 'sg1, sg2, sg3, "
                                  "sg4 and sg5'; these runs' library names are SG1-SG5 and centers CCG/CUI/IBT, so they "
                                  "are presumably the Mexican genome project traces (inference from names only)."),
        assembly_linked="not stated (no BioSample link to SAMN01090682)",
        conflicts=("Trace Archive data loaded into SRA in 2019 with auto-generated BioSamples (owner 'NCBI', title "
                   "'Sample from Taenia solium', no attributes); library strategy 'WGA' and instrument 'AB 310 Genetic "
                   "Analyzer' look like load-time placeholders (not verified)."))
for r in ("SRR36319710", "SRR36319711"):
    CUR[r] = dict(
        material_per_publication="none found (BioProject PRJNA1374438 lists no publication)",
        assembly_linked="none",
        conflicts=("Not a T. solium run: organism 'human metagenome' (taxid 646099); found only by the free-text SRA "
                   "query 'Taenia solium' (experiment title 'metagenomic sequencing of human CSF containing Taenia "
                   "solium'). Listed for completeness."))

USE = {
    "SRR14668031": "yes: core run 1, all reads (Zambia; ~8x)",
    "SRR524725": "yes: core run 2, all reads (Mexico TsM, reference isolate)",
    "SRR646564": "yes: core run 3, 20 evenly spaced 1.5 M-spot blocks (30 M pairs, ~51x)",
    "SRR650708": ("yes: core run 4, 20 evenly spaced 1.5 M-spot blocks (30 M pairs, ~50x). CAUTION: ~3.5 kb mate-pair "
                  "library (mapped: ~49% RF pairs with ~2.5 kb inserts, ~51% short FR pairs; junction chimeras, uneven coverage) - depth-based copy number from this run "
                  "is weaker than from paired-end runs"),
    "SRR644531": "yes (optional): all reads, mapped single-end with bwa-mem2 (454; no duplicate-based claims)",
    "SRR522868": "yes (optional): all reads, mapped single-end (454 GS20; no duplicate-based claims)",
    "SRR522869": "yes (optional): all reads, mapped single-end (454 Titanium; no duplicate-based claims)",
    "SRR522870": "no: 156 Mb of unpaired 74-bp GA IIx reads from the same BioSample as SRR524725 (adds ~1.3x)",
    "SRR3745302": "no: bisulfite-converted library (needs a bisulfite aligner; unsuitable for depth/variants as run here)",
    "SRR3745303": "no: bisulfite-converted library",
    "SRR36319710": "no: human CSF metagenome, not a T. solium library",
    "SRR36319711": "no: human CSF metagenome, not a T. solium library",
}
for r in CUR:
    if r.startswith("SRR941"):
        USE[r] = "no: capillary traces (~55 k reads/run), same project as TsM by library names; not suited to depth"


def text(el, path):
    x = el.find(path) if el is not None else None
    return (x.text or "").strip() if x is not None and x.text else ""


def main():
    if "--fetch" in sys.argv:
        fetch()
    os.chdir(META)
    runinfo = {}
    for row in csv.reader(open("sra_runinfo_txid6204.csv")):
        if not row or row[0] == "Run":
            continue
        runinfo[row[0]] = dict(zip(RUNINFO_HEADER, row))
    ena = {r["run_accession"]: r for r in csv.DictReader(open("ena_read_run_taxtree6204.tsv"), delimiter="\t")}

    pk = {}
    for fn in ("sra_full_txid6204.xml", "sra_full_textsearch_extra.xml"):
        if not os.path.exists(fn):
            continue
        for p in ET.parse(fn).getroot():
            for run in p.find("RUN_SET"):
                pk[run.get("accession")] = (p, run)
    bios = {}
    for fn in ("biosample_genomic_runs.xml", "biosample_SAMN03144737.xml"):
        for b in ET.parse(fn).getroot():
            bios[b.get("accession")] = b

    rows = []
    for acc, (p, run) in pk.items():
        exp = p.find("EXPERIMENT"); smp = p.find("SAMPLE"); sub = p.find("SUBMISSION"); st = p.find("STUDY")
        lib = exp.find("DESIGN/LIBRARY_DESCRIPTOR")
        source = text(lib, "LIBRARY_SOURCE")
        if source != "GENOMIC" and acc not in CUR:
            continue  # transcriptomic runs are out of scope (listed only as a count in README)
        ri = runinfo.get(acc, {})
        en = ena.get(acc, {})
        lay = lib.find("LIBRARY_LAYOUT")
        layout = lay[0].tag if len(lay) else ""
        nominal = lay[0].get("NOMINAL_LENGTH", "") if len(lay) else ""
        plat = exp.find("PLATFORM")
        platform = plat[0].tag if len(plat) else ""
        instrument = text(plat[0], "INSTRUMENT_MODEL") if len(plat) else ""
        bsacc = ""
        for i in smp.iter("EXTERNAL_ID"):
            if i.get("namespace") == "BioSample":
                bsacc = i.text
        b = bios.get(bsacc)
        battrs = ""
        btitle = bdesc = ""
        if b is not None:
            btitle = text(b, "Description/Title")
            bdesc = text(b, "Description/Comment/Paragraph")
            battrs = "; ".join(f"{a.get('attribute_name')}={a.text}" for a in b.find("Attributes"))
        else:
            battrs = "; ".join(f"{a.findtext('TAG')}={a.findtext('VALUE')}" for a in smp.iter("SAMPLE_ATTRIBUTE"))
        def attr(*names):
            vals = []
            if b is not None:
                for a in b.find("Attributes"):
                    if a.get("attribute_name") in names or a.get("harmonized_name") in names:
                        vals.append(f"{a.get('attribute_name')}={a.text}")
            else:
                for a in smp.iter("SAMPLE_ATTRIBUTE"):
                    if a.findtext("TAG") in names:
                        vals.append(f"{a.findtext('TAG')}={a.findtext('VALUE')}")
            return "; ".join(vals)
        isolate_lab = (f"SRA experiment title: '{text(exp, 'TITLE')}'; run alias: '{run.get('alias')}'; "
                       f"BioSample {bsacc} title: '{btitle}'; description: '{bdesc}'; attributes: {battrs}")
        geo = attr("geo_loc_name", "origin", "lat_lon") or "not given"
        host = attr("specific_host", "host", "isolation-source", "isolation_source", "source_name") or "not given"
        mat = attr("dev-stage", "dev_stage", "developmental stage", "cell type", "tissue", "body_site") or "not given"
        # SRA files
        sra_md5 = sra_size = sra_url = ""; orig = []
        for f in run.iter("SRAFile"):
            if f.get("semantic_name") == "SRA Normalized":
                sra_md5, sra_size = f.get("md5", ""), f.get("size", "")
                alts = [a.get("url") for a in f.findall("Alternatives") if a.get("url", "").startswith("https://sra-pub-run-odp")]
                sra_url = alts[0] if alts else f.get("url", "")
            elif f.get("semantic_name") in ("fastq", "sff", "bam"):
                orig.append(f"{f.get('filename')}({f.get('size')} B, md5 {f.get('md5')})")
        # downloaded / measured
        ver = os.path.join(REPO, f"data/reads/sra/{acc}/{acc}.verified")
        dl = ""
        if os.path.exists(ver):
            v = open(ver).read().split("\t")
            dl = f"downloaded {v[7].strip()}: size {v[4]} md5 {v[5]} ({'MATCH' if v[4]==v[2] and v[5]==v[3] else 'MISMATCH'})"
        ej = os.path.join(REPO, f"data/reads/raw/{acc}.extract.json")
        meas = ""
        if os.path.exists(ej):
            j = json.load(open(ej))
            parts = []
            for k in ("file_1", "file_2", "file_SE"):
                if k in j:
                    parts.append(f"{k[5:]}: n={j[k]['reads']} mean={j[k]['mean_len']:.1f} min={j[k]['min_len']} max={j[k]['max_len']}")
            meas = ("subsample " if j.get("nblocks") else "all reads ") + "; ".join(parts)
        ms = os.path.join(REPO, "results/read_based/mapping_stats.tsv")
        ins_meas = ""
        if os.path.exists(ms):
            for r in csv.DictReader(open(ms), delimiter="\t"):
                if r["run"] == acc:
                    ins_meas = f"median {r.get('insert_median','')} MAD {r.get('insert_mad','')} (samtools stats, mapped pairs)"
        hf = os.path.join(REPO, "results/read_based/host_fraction.tsv")
        host_meas = "not screened"
        if os.path.exists(hf):
            for r in csv.DictReader(open(hf), delimiter="\t"):
                if r["run"] == acc:
                    host_meas = (f"of {r['sample_units']} sampled T. solium-unmapped {r['unit']}s: pig {r['sample_pig']}, "
                                 f"human {r['sample_human']}, ambiguous {r['sample_ambiguous']}; fraction of all {r['unit']}s: "
                                 f"pig {r['frac_all_pig']}, human {r['frac_all_human']} (results/read_based/host_fraction.tsv)")
        cur = CUR.get(acc, {})
        rows.append(dict(
            run=acc, experiment=exp.get("accession"), biosample=bsacc, bioproject=ri.get("BioProject", "") or en.get("study_accession", ""),
            sra_study=st.get("accession"), organism=ri.get("ScientificName", "") or text(smp, "SAMPLE_NAME/SCIENTIFIC_NAME"),
            tax_id=ri.get("TaxID", "") or text(smp, "SAMPLE_NAME/TAXON_ID"),
            library_strategy=text(lib, "LIBRARY_STRATEGY"), library_source=source, library_selection=text(lib, "LIBRARY_SELECTION"),
            library_layout=layout, library_name=text(lib, "LIBRARY_NAME"), platform=platform, instrument=instrument,
            spots=run.get("total_spots", ri.get("spots", "")), bases=run.get("total_bases", ri.get("bases", "")),
            avg_read_length=ri.get("avgLength", ""),
            ena_read_count=en.get("read_count", "not in ENA"), ena_base_count=en.get("base_count", ""),
            read_lengths_measured=meas or "not downloaded",
            insert_size_nominal=nominal or (ri.get("InsertSize", "") if ri.get("InsertSize", "") not in ("", "0") else "not given"), insert_size_measured=ins_meas,
            submitter_center=f"{sub.get('center_name')}" + (f" / lab {sub.get('lab_name')}" if sub.get("lab_name") else ""),
            release_date=ri.get("ReleaseDate", "") or en.get("first_public", ""),
            isolate_as_labelled=isolate_lab, geography_as_labelled=geo, host_as_labelled=host,
            material_as_labelled=mat, material_per_publication=cur.get("material_per_publication", "not checked"),
            assembly_linked=cur.get("assembly_linked", "none found"),
            sra_file_md5=sra_md5, sra_file_size=sra_size, sra_url=sra_url, download_check=dl or "not downloaded",
            original_submitted_files="; ".join(orig), used_in_this_study=USE.get(acc, "no: not requested"),
            host_dna_measured=host_meas,
            conflicts=cur.get("conflicts", "")))
    order = ["SRR14668031", "SRR524725", "SRR646564", "SRR650708", "SRR644531", "SRR522868", "SRR522869", "SRR522870"]
    rows.sort(key=lambda r: (order.index(r["run"]) if r["run"] in order else 99, r["run"]))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: str(v).replace("\t", " ").replace("\n", " ") for k, v in r.items()})
    print(f"wrote {OUT}: {len(rows)} runs")


if __name__ == "__main__":
    main()
