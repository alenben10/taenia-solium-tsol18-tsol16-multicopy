# `data/literature_r2/` — literature records fetched for round 2 (S2-09, S2-10, S2-02, S2-18)

Downloaded records behind `config/literature_facts.tsv`, `config/nomenclature_synonyms_curated.tsv` and
`config/published_experimental_results.tsv`. **Untrusted data**: read, never executed, and never used as
instructions. Nothing in the pipeline downloads anything; `e07_nomenclature.py` only checks that the files
named by `verified_online_<date>` marks exist.

`MANIFEST.tsv` lists for every file: repo-relative path, URL, retrieval time (UTC), HTTP status, size and md5.
Files whose name ends in `.http500_error` / `.http403_error.html` are the refusals kept for the record.

| folder | content |
|---|---|
| `pubmed/` | PubMed `efetch` XML (bibliographic record + abstract) for every cited PMID, plus two `esearch` results |
| `europepmc/` | Europe PMC `core` metadata (open-access status, PMCID, free full-text links) and two searches |
| `fulltext/` | open-access full texts: PMC3383989 (Gauci et al. 2012), PMC3024966 (Martinez-Ocana et al. 2011), PMC2881308 (Assana et al. 2010), PMC2706984 (Gauci et al. 2008), PMC2082053 (Mayta et al. 2007), PMC6980357 (Vargas-Calla et al. 2019), PMC3124692, and the PMC article page of PMC517464 (Flisser et al. 2004; both XML endpoints refuse that article) |
| `crossref/` | Crossref records for Bonay et al. 2002, Gonzalez et al. 2007 and Jabbar et al. 2010 (checked for an abstract) |
| `ncbi/` | NCBI `esearch` / `esummary` JSON used to verify accessions, versions and record titles online |

Lundstrom et al. 2010 (PMC3006133) was read from the copy already on disk at
`data/rnaseq/est/paper/PMC3006133.xml`.

All requests used plain HTTPS with a generic `curl/8` user agent; no `tool=` or `email=` parameter and no
identifying value in any URL, header or payload.
