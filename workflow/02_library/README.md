# 02_library — adhesion protein reference library

Rebuilds, reproducibly and from scratch, the protein reference library that the
*T. solium* genomes are searched against. It replaces the 2024 keyword library
(about 1.07 M UniProtKB proteins chosen by 25 name keywords; the queries and release
were never recorded). The results of the current build are in
[`manifests/library_summary.md`](../../manifests/library_summary.md).

## Run

```bash
# from the repository root; needs python >= 3.9 (stdlib only), network access, MMseqs2
workflow/02_library/run_all.sh            # resumes: verified downloads are not repeated
workflow/02_library/run_all.sh --fresh    # wipes data/library + manifests/library_* first
# options via env: PYTHON=python3 MMSEQS=$ADHESOME_TOOL_MMSEQS THREADS=16 WORKERS=4
```

These are the same steps, one by one:

```bash
python3 -I workflow/02_library/01_check_signatures.py   # check Pfam/InterPro IDs against the InterPro API
python3 -I workflow/02_library/02_count_queries.py      # count-only queries, B restriction decision, partition
python3 -I workflow/02_library/03_download.py --workers 4
python3 -I workflow/02_library/04_assemble.py           # metadata, families, self set, identical-sequence merge
python3 -I workflow/02_library/05_cluster.py --threads 16 --mmseqs $ADHESOME_TOOL_MMSEQS
python3 -I workflow/02_library/06_summary.py
python3 -I workflow/02_library/07_validate.py           # invariants; non-zero exit on failure
```

No step is manual. If UniProt publishes a new release mid-build, every script aborts
(the release is pinned in `data/library/uniprot_release.json` at the first response).
Start again with `--fresh`.

## Inputs (curated, version-controlled)

| file | content |
|---|---|
| `config/adhesion_families.tsv` | 31 families: tier, Pfam/InterPro signatures, corrected name query, 2024 keyword, corrected regex, rationale, reference, precedence, `b_route` (see `config/adhesion_families.README.md`) |
| `workflow/02_library/legacy_keywords_2024.tsv` | the 25 keywords from 2024 with their Table 2 sizes, the verbatim and corrected queries, the new family, and a status (kept / fixed / merged / split / narrowed / retired / retained_not_adhesion) |
| `workflow/02_library/positive_controls.tsv` | 37 route-C controls: 22 *T. solium* oncosphere antigens and 15 taeniid orthologues, each with its expected taxid (checked) and a domain note |

## Library definition

* **A, name route (continuity with 2024):** the union of the corrected `name_query` values, run over all of UniProtKB.
* **B, domain route:** every UniProtKB entry that carries a Pfam signature of a family with `b_route=yes`
  (`xref:pfam-PFxxxxx`). Families in the `legacy_not_adhesion` tier (PH domain, vimentin/IF, dystrophin/spectrin)
  have Pfams that are used **only for labelling, never for selection**. Without that rule, PH alone would add about 280 k
  intracellular proteins. Rule: if |A ∪ B| > 3,000,000, restrict B (never A) to Swiss-Prot ∪ reference proteomes.
  At this release |A ∪ B| ≈ 2.03 M, so **B is not restricted**. The restriction would barely matter anyway: about 98 % of
  UniProtKB 2026_04 is now in reference proteomes.
* **C, controls:** `positive_controls.tsv`.
* **Main library** = A ∪ B ∪ C minus taxid 6204. **Self set** = (A ∪ B) ∩ taxid 6204, plus the *T. solium* controls.
  It is written separately and is searched only as a positive control.

## Downloads and provenance

Every REST call goes into `manifests/library_queries.tsv`. Each row holds the exact URL, the UTC time, the
`X-UniProt-Release` header, the HTTP status, the expected count (`x-total-results` of a `size=0` search sent just before
**and** just after the download), the received count, the output file and its sha256. Downloads are streamed with
`compressed=true` and retried. A download is accepted only if received == expected before == expected after; otherwise it is
logged as `REJECTED` and repeated. After three failed stream attempts, the last attempt uses cursor pagination.

* Per-query accession lists: `data/library/queries/{A_<family>,B_<PFxxxxx>,C_controls}.acc.txt.gz`
* Full records (TSV including the sequence), downloaded as a taxonomic partition of A ∪ B whose part counts must sum to
  |A ∪ B|: `data/library/records/P_<part>.tsv.gz`, plus `C_controls.tsv.gz`. Step 3 then checks that the accession set
  of the record files equals the union of the per-query lists (`manifests/library_download_check.json`).

## Family labels and the primary-family rule

Each accession carries **all** of the following labels (`;`-joined):

* `families_domain`: families whose Pfam **or** InterPro accessions (from `config`) occur in the entry's cross-references.
  InterPro is used in addition to Pfam because some families have no specific Pfam (selectin IPR002396, catenins,
  α-catulin IPR030045), and because the taeniid FnIII antigens carry IPR003961 (FnIII, from SMART/PROSITE) but no Pfam fn3.
* `families_name`: corrected `legacy_regex` applied (case-insensitively) to the full UniProt "Protein names" string.
* `families_legacy2024`: the **original 2024 rule**, i.e. `\b<keyword lower>\b` (and `\badhesions?\b` for "Adhesion"),
  applied to a lower-cased reconstruction of the UniProt FASTA header (`sp|ACC|NAME RecName OS=.. OX=.. GN=.. PE=.. SV=..`).
  This lets the old and new tables be related.

`primary_family` is one additive label, chosen by this rule:

1. Route-C controls → `taeniid_onco_antigen`.
2. Otherwise, rank every candidate family by the key (is `legacy_not_adhesion` tier, evidence = domain before name,
   `precedence` from config) and take the smallest. Put plainly: adhesion-tier evidence beats non-adhesion legacy
   evidence, domain evidence beats name evidence, and within that the config `precedence` order applies. That order puts
   specific signatures (protocadherin, cadherin, integrin, selectin, aGPCR, ICAM, claudin, laminin, fibronectin, link,
   galectin, C-type lectin, prokaryotic adhesins, collagen, catenins/vinculin) before promiscuous modules (TSR, CUB, LDLa, vWA, Ig,
   FnIII, EGF) and before the name-only families (`cam_named`, `lectin_other`).
3. If there is no candidate → `unassigned`. This happens only when UniProt's tokenised name search matched but the regex did not.

`primary_basis` records whether the primary label came from a control, a domain or a name.

**Caveat:** Ig, FnIII, EGF, vWA, C-type lectin, CUB, LDLa and TSR domains are promiscuous. Having one of these domains
does not mean a protein functions in adhesion.

## Redundancy reduction (`05_cluster.py`)

1. Deduplicate by accession (step 4).
2. Merge identical sequences (sha1). The representative is chosen in this order: control, then Platyhelminthes, then
   Swiss-Prot, then has a domain label, then accession. All merged accessions are kept in `library_nr100_groups.tsv.gz`.
3. Cluster hierarchically, UniRef-style (nr100 → 90 → 70 → 50 %), with `mmseqs cluster` (cascaded clustering, which
   includes a linclust pre-step) using `--min-seq-id L -c 0.8 --cov-mode 0 --cluster-reassign 1`.
   **Why cov-mode 0 (≥ 80 % of both sequences):** adhesion proteins are long and modular, and TrEMBL holds many
   fragments. Bidirectional coverage means a representative spans the same domain architecture as its members:
   a fragment cannot stand in for a full-length multi-domain protein, and a full-length protein does not swallow
   fragments. This costs some reduction compared with `--cov-mode 1`.
   Because the clustering is hierarchical, a 50 % member is guaranteed ≥ 50 % identity only to its 70 % representative's
   chain (as in UniRef50).
4. **Protected sequences** are every Platyhelminthes sequence and every route-C control (an identical-sequence group is
   protected if any member is). They are taken out before clustering and added back as singleton representatives at
   **all** levels: 90 % as well as the 70 % and 50 % the design asked for. So the closest flatworm homologue is always in
   the library, and a protected sequence never absorbs and is never absorbed.
5. Plain MMseqs2 sequence DBs (`mmseqs createdb`) are built for the 90/70/50 representative sets and for the self set.
   Padded/GPU DBs are built elsewhere.

## Outputs

| path | content |
|---|---|
| `data/library/library_metadata.tsv.gz` | one row per main-library accession (columns below) |
| `data/library/library_main.fasta.gz` | all main-library accessions |
| `data/library/library_nr100.fasta.gz`, `library_nr100_groups.tsv.gz` | unique sequences; rep → identical members |
| `data/library/clusters/library_c{90,70,50}.fasta.gz` | representatives |
| `data/library/clusters/library_c{L}_members.tsv.gz` | rep_accession, rep_protected, cluster_n_unique_seqs, cluster_n_accessions, member_accession, member_nr100_rep (one row per accession) |
| `data/library/mmseqs/library_c{90,70,50}`, `data/library/mmseqs/self_set` | MMseqs2 sequence DBs |
| `data/library/self_set.fasta`, `self_set_metadata.tsv` | *T. solium* self set (same columns as the metadata) |
| `data/library/uniprot_release.json`, `plan.json` | pinned release; queries and decisions from step 2 |
| `manifests/library_queries.tsv` | every REST query (URL, time, release, status, expected/received, file, sha256) |
| `manifests/library_counts.tsv` | every count query |
| `manifests/library_signature_check.tsv`, `library_signature_versions.json` | InterPro API check of every signature; InterPro/Pfam versions |
| `manifests/library_download_check.json`, `library_assemble_stats.json`, `library_cluster_stats.json`, `library_mmseqs.log` | step checks and logs |
| `manifests/library_family_table.tsv`, `library_composition.tsv`, `library_legacy_comparison.tsv`, `library_summary.md` | reports |
| `manifests/library_validation.txt` | invariant checks (step 7) |

Metadata columns: `accession, entry_name, reviewed, protein_name, length, organism_name, taxid, taxon_group,
pfam, interpro, families_domain, families_name, families_legacy2024, tiers, primary_family, primary_tier,
primary_basis, routes (A/B/C), selection_queries (query ids that returned the entry), is_control, ft_signal,
has_signal_peptide, cc_subcellular_location, sequence_sha1, fasta_header_2024style`.

`taxon_group` is derived from the UniProt `lineage_ids` field. The first matching rule wins: Bacteria (2), Archaea (2157),
Viruses (10239), Fungi (4751), Viridiplantae (33090), Chordata–Mammalia (40674), Chordata–other (7711), Arthropoda (6656),
Nematoda (6231), Platyhelminthes–Cestoda (6199), Platyhelminthes–other (6157), other Metazoa (33208),
other non-metazoan eukaryote (2759), else unclassified/other.
