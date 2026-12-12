#!/usr/bin/env python3
"""Fix-back B, item 2c: what does the source paper of EST library `SAMN00168559 Taenia solium cysticerca cDNA library`
(GT889435-GT894161; Lundstrom et al. 2010, PLoS Negl Trop Dis 4:e919, PMID 21200421, PMC3006133) say about the
source material and about oncosphere antigens in the library?

Download (once; network only, generic user agent, no e-mail/tool parameter):
  curl -A "Mozilla/5.0" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?dbfrom=pubmed&db=pmc&id=21200421&retmode=json"
  curl -A "Mozilla/5.0" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=3006133&retmode=xml"
  -> data/rnaseq/est/paper/{elink_21200421.json,PMC3006133.xml}   (this script does the download if the XML is missing)
This script parses the JATS XML (downloaded data: ElementTree, python3 -I), splits every paragraph, table cell and
caption into sentences and writes every sentence with its section path and a keyword flag
(results/expression/splice_evidence/est_paper_sentences.tsv: sentence_id, section, kind, keywords, sentence).
The sentences quoted in SUMMARY.md are selected by id in 29_summary.py (QUOTE_IDS) and printed verbatim from this table.
Usage: python3 -I 29c_est_paper_text.py [REPO_ROOT]
"""
import re, subprocess, sys, time
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
D = ROOT / "data/rnaseq/est/paper"; SE = ROOT / "results/expression/splice_evidence"
XML = D / "PMC3006133.xml"
KEYS = ["cysticerc", "oncospher", "tsol18", "tsol-18", "18 kda", "egg", "larva", "metacestode", "pig", "muscle",
        "brain", "collect", "dissect", "excyst", "evagin", "stage", "librar", "antigen", "tso", "host", "contamin",
        "rna was", "rna extraction", "total rna", "mrna", "45w", "eg95", "oncosphere"]


def fetch():
    D.mkdir(parents=True, exist_ok=True)
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    subprocess.run(["curl", "-s", "-A", "Mozilla/5.0", "-o", str(D / "elink_21200421.json"),
                    base + "elink.fcgi?dbfrom=pubmed&db=pmc&id=21200421&retmode=json"], check=True)
    time.sleep(1)
    subprocess.run(["curl", "-s", "-A", "Mozilla/5.0", "-o", str(XML),
                    base + "efetch.fcgi?db=pmc&id=3006133&retmode=xml"], check=True)


def text(e):
    return re.sub(r"\s+", " ", "".join(e.itertext())).strip()


def main():
    if not XML.exists():
        fetch()
    root = ET.parse(XML).getroot()
    rows = []

    def walk(e, path):
        tag = e.tag
        if tag == "sec":
            t = e.find("title"); path = path + [text(t) if t is not None else "?"]
        if tag in ("p", "title", "td", "th"):
            kind = {"p": "paragraph", "title": "title", "td": "table_cell", "th": "table_cell"}[tag]
            s = text(e)
            if s:
                for sent in re.split(r"(?<=[.!?])\s+(?=[A-Z(])", s):
                    rows.append(dict(section=" > ".join(path), kind=kind, sentence=sent))
            if tag == "p":
                return
        for c in e:
            walk(c, path)

    art = root.find(".//article") if root.tag != "article" else root
    front = art.find("front"); body = art.find("body"); back = art.find("back")
    for part, name in ((front.find(".//abstract") if front is not None else None, "Abstract"), (body, "Body"),
                       (back, "Back")):
        if part is not None:
            walk(part, [name])
    for fg in art.iter("fig"):
        for p in fg.iter("p"):
            rows.append(dict(section="Figure caption " + (text(fg.find("label")) if fg.find("label") is not None else ""),
                             kind="caption", sentence=text(p)))
    T = pd.DataFrame(rows).drop_duplicates(["section", "sentence"]).reset_index(drop=True)
    T["keywords"] = [",".join(k for k in KEYS if k in s.lower()) for s in T.sentence]
    T.insert(0, "sentence_id", [f"S{i + 1:04d}" for i in range(len(T))])
    T = T[["sentence_id", "section", "kind", "keywords", "sentence"]]
    T.to_csv(SE / "est_paper_sentences.tsv", sep="\t", index=False)
    print(f"{len(T)} sentences; {int((T.keywords != '').sum())} with keywords")


if __name__ == "__main__":
    main()
