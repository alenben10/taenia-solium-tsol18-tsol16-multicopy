# workflow/08_adhesome/outgroups — outgroup proteomes, clan-complete Pfam subset, Pfam-only counts (R1-22, light)

Purpose: give the 'depleted in parasitic flatworms' statements a polarity. Five more gene sets — three
non-flatworm lophotrochozoans, a monogenean and a second trematode — are annotated with exactly the Pfam GA rule
of the core sets, and Pfam-only counts of the adhesion families (plus the architectures, lectin domains and
host-interface panel families) are produced for all 20 gene sets, with a calibration showing how far a Pfam-only
count is from the pipeline count, and a 20-set species tree. Agent B applies the call rules; this layer only
delivers the data.

## Gene sets

| tag | species | source | release | genes (final) | compleasm C / F / M (%) |
|---|---|---|---|---|---|
| mgig | *Magallana (Crassostrea) gigas* | UniProt reference proteome UP000005408 (canonical one-protein-per-gene FASTA + gene2acc, exactly as the hosts) | UniProt 2026_04 | 30,270 | 95.4 / 3.0 / 1.6 |
| lgig | *Lottia gigantea* | UniProt UP000030746 | 2026_04 | 23,656 | 88.2 / 8.9 / 2.8 |
| ctel | *Capitella teleta* | UniProt UP000014760 | 2026_04 | 31,824 | 89.9 / 8.0 / 2.1 |
| gsal | *Gyrodactylus salaris* (Monogenea) | WormBase ParaSite PRJNA244375 | WBPS19 | 15,411 | 48.7 / 20.2 / 31.1 |
| fhep | *Fasciola hepatica* (Trematoda) | WormBase ParaSite PRJEB58756 (chosen, below) | WBPS19 | 15,986 | 73.2 / 14.7 / 12.1 |

(`results/adhesome/outgroups/outgroup_completeness.tsv`; for comparison S. mansoni 83.5, T. solium 69.1.)

All three UniProt proteomes are still reference proteomes in 2026_04 (the release current on 2026-12-12; same as the
hosts). *M. gigas*: 58,048 entries in total = 30,272 canonical + 27,602 additional isoforms; the canonical FASTA is
already one protein per gene (30,272 genes). URLs, sizes, md5 (checked against the publisher's RELEASE.metalink /
WBPS19 CHECKSUMS) and sha256: `manifests/outgroup_manifest.tsv`, `manifests/outgroup_fetch_log.tsv`.

**F. hepatica BioProject.** WBPS19 has two: PRJEB58756 (573 annotated sequences, N50 131.5 Mb, 16,865 genes) and
PRJNA179522 (23,604 sequences, N50 161 kb, 11,217 genes). Rule fixed in advance: higher compleasm complete % of the
one-protein-per-gene set (tie within 1 point -> higher N50, the core-set rule of `workflow/01_data/choose_bioprojects.py`).
PRJEB58756 contains 879 gene models (5.2 % of genes, 21.8 % of residues) in which one residue makes > 50 % of the
protein (poly-Asp etc., up to 97,333 aa) — translated repeats, not genes — which made compleasm's unthresholded
hmmsearch ~50x slower (projected > 6 h at 1 thread). The rule was therefore applied AFTER a low-complexity artefact
filter (below), decided while compleasm was running and before any completeness value was seen. Result
(`manifests/outgroup_bioproject_choice.tsv`): PRJEB58756 C = 73.2 % (F 14.7, M 12.1) vs PRJNA179522 C = 62.8 %
(F 19.5, M 17.7) -> **PRJEB58756**. *Clonorchis sinensis* (PRJNA386618) was not needed.

**G. salaris** is fragmented as expected (Hahn et al. 2014): compleasm C = 48.7 %, F = 20.2 %, M = 31.1 %; its
counts are lower bounds and should be read with `per_10k_complete_adj`.

## Building the gene sets (`01_build_proteomes.py`)

`workflow/01_data/build_proteomes.py` is imported and its `build()` used unchanged (same GFF3 gene<-transcript<-
protein linking, UniProt gene2acc mapping, longest protein without internal stop per gene, headers
`tag|gene|protein`); only the output directory is redirected (core files untouched). **One difference from the core
sets:** proteins whose most frequent residue exceeds 50 % of the length are removed from the five outgroups (fhep
879, ctel 33, lgig 15, gsal 3, mgig 2; mostly short 'uncharacterized' proteins; listed in `<tag>.flagged.tsv`,
`selected = 0` in `<tag>.gene_map.tsv`; unfiltered sets kept as `<tag>.longest_isoform.unfiltered.faa`). The core 15
sets were NOT rebuilt: they contain 0–20 such proteins each (`data/outgroups/lowcomplexity_screen_all_sets.tsv`).
Genuine low-complexity proteins (e.g. Asp-rich mollusc shell-matrix proteins) may be among those removed; they carry
few Pfam domains, so Pfam family counts are essentially unaffected.

## Clan-complete Pfam subset (`10_`, `11_`, `12_`)

Full Pfam-A on ~140k extra proteins was not affordable at one thread. T = every Pfam accession used by any count of
this layer or the panel (adhesion config + module-08 supplement, panel, 7tm_2 + GAIN/GPS families, lectin domains),
closed under clan membership and `#=GF NE` nesting (iterated) -> **7,889 of 53,275 Pfam-A families**
(`results/adhesome/outgroups/clansubset_families.tsv`). The HMMs are copied byte-for-byte from `data/pfam/Pfam-A.hmm`;
the search uses pyhmmer `hmmsearch`, `bit_cutoffs="gathering"`, Z = domZ = 53,275 (same E-value scale as the full
scan) and the clan resolution imported from `workflow/05_domains/pfam_scan.py` (`load_clans`, `resolve`, `write_tsv`).
Why it is exact: inclusion depends only on each HMM's own GA bit scores, and resolution drops a domain only for an
overlapping better domain of the SAME clan; with whole clans in T, nothing outside T can change a row of a family in T.

**Proof on real data** (`clansubset_vs_full_check.tsv`): tsol_wbps, smed and hsap, subset vs the existing full
tables restricted to T, compared row by row on (seq_id, pfam_acc, env_from, env_to) and every other column as
written — see the table for the numbers (expected and observed: 0 missing, 0 extra, 0 value mismatches, also for the
raw GA tables and for per-family gene sets).

Observation for the lead (round 1; FIXED on 2026-12-12 in `workflow/05_domains/pfam_scan.py`): `#=GF NE` lines in
`Pfam-A.hmm.dat` give the nested family's NAME, but `pfam_scan.load_clans()` stored that name and `resolve()` compares
it with ACCESSIONS, so the nested-family exemption never fired in the existing full tables. `load_clans()` now
translates NE names to accessions; the stored Pfam tables were NOT regenerated (effect of the fix:
`results/domains/nested_exemption_fix_effect.tsv`: +120 domain rows over 20 gene sets, none in the adhesion or panel
families; note in `workflow/05_domains/README.md`). The subset scan imports the same functions at run time, so it
reproduced the stored tables exactly with the code of that time and applies the exemption when re-run; T itself is
closed with names translated to accessions.

## Pfam-only counts (`20_pfam_only_counts.py`)

`results/adhesome/outgroups/pfam_only_family_counts.tsv`, long: family_id, family_label, row_type
(config_family | architecture | lectin_domain | panel), species_tag, clade, definition = pfam_ga, count_mode =
multilabel, n_genes, proteome_genes, per_10k_genes, busco_C, per_10k_complete_adj, pfam_accessions_used (+
domain_source). Rule: >= 1 clan-resolved GA domain of any of the family's Pfam accessions (config + documented
supplement); architectures `adhesion_gpcr_7tm2_gps` (7tm_2 PF00002 AND a GAIN/GPS family: PF01825, PF16489, PF18619,
PF22259, PF22261, PF26574, PF26588, PF42329, in one protein) and `7tm_2_any`. Families without a Pfam accession
(OAF, selectin, alpha-catulin, catenin, cam_named, lectin_other) are listed with the reason in
`families_not_countable_by_pfam.tsv`; claudin IS countable (PF00822 PMP22_Claudin, PF13903 Claudin_2).

**Pfam-only counts are not pipeline counts.** `pfam_only_vs_pipeline_counts.tsv` gives, for the 15 core sets, the
Pfam-only count beside the canonical pipeline permissive and strict counts
(`results/integrated/family_counts_by_species_canonical.tsv`, multilabel) and beside the number of permissive genes
whose evidence for that family is pfam_ga (should equal the Pfam-only count up to the 8 genes removed in the canonical
recount). The pipeline adds InterPro, sub-GA and antigen-homology evidence; the outgroup numbers may only be compared
with Pfam-only numbers of the core sets, never with pipeline counts.

## Species tree (`species_tree_20taxa.nwk`)

19 species tips (the 20th gene set, tsol_gb, is a second annotation of the T. solium genome, not a taxon). Topology
only (no branch lengths), internal nodes named:
`((hsap,sscr)Mammalia,(((mgig,lgig)Mollusca,ctel)Mollusca_Annelida,(mlig,(smed,(gsal,((sman,fhep)Trematoda,(mcor,(hmic,(...Taeniidae...)))Cestoda)Trematoda_Cestoda)Neodermata)smed_Neodermata)Platyhelminthes)Spiralia)root;`
Justification: hosts (deuterostomes) root the tree. Within Spiralia, phylogenomic analyses place Platyhelminthes in
Rouphozoa, outside a clade that contains molluscs and annelids (Struck et al. 2014 Mol Biol Evol 31:1833; Laumer et
al. 2015 Curr Biol 25:2000), so (Mollusca, Annelida) is the sister of Platyhelminthes in a 3-lineage sample; the two
molluscs (oyster, limpet) form a clade. Within flatworms, Macrostomorpha (M. lignano) branches before a clade of
Tricladida (S. mediterranea) and Neodermata (Egger et al. 2015 Curr Biol 25:1347; Laumer et al. 2015 eLife
4:e05503). Neodermata: Egger et al. 2015 recovered Cestoda + Trematoda with Monogenea outside and explicitly rejected
Cercomeromorphae; the classical morphological alternative ((Monogenea, Cestoda), Trematoda) is not settled and is
given as `species_tree_20taxa_alt_cercomeromorphae.nwk`. The two digeneans (S. mansoni, F. hepatica) form Trematoda.
The cestode part is exactly `results/orthology/species_tree_inferred.nwk` (topology). Genome papers: Zhang et al.
2012 Nature 490:49 (oyster); Simakov et al. 2013 Nature 493:526 (Lottia, Capitella); Hahn et al. 2014 Genome Biol
Evol 6:1105 (G. salaris); Cwiklinski et al. 2015 Genome Biol 16:71 (F. hepatica). All PMIDs checked against PubMed
(`results/host_interface/reference_check.tsv`).

## Commands

```bash
bash workflow/08_adhesome/outgroups/run_all.sh          # whole layer, 1 thread, nice 10, idempotent
python -m pytest -q -p no:cacheprovider workflow/08_adhesome/outgroups/tests
```
Steps: `00_fetch_outgroups.py` (network; wraps `workflow/01_data/fetch.py`, log -> `manifests/outgroup_fetch_log.tsv`),
`01_build_proteomes.py`, `02_run_compleasm.sh` (compleasm 0.2.10 protein mode, metazoa_odb12, the lineage files of
`data/interpro/compleasm_lib` used read-only via a private library dir with symlinks — compleasm rewrites
`file_versions.tsv.hash` in its library dir — and an explicit `--hmmsearch_execute_path`: started from the repository
root compleasm otherwise picks up the HMMER 2 `hmmsearch` inside `data/interpro/interproscan-5.78-109.0/` and fails),
`03_finalize.py` (F. hepatica choice, `manifests/outgroup_manifest.tsv`, `outgroup_completeness.tsv`),
`10_clansubset_families.py`, `11_clansubset_scan.py`, `12_clansubset_check.py`, `20_pfam_only_counts.py`.

Runtimes (1 thread, shared machine, load 25–45): downloads ~2 min (0.12 GB); builds 10 s; compleasm 1.2–3.5 min per
set (`data/outgroups/compleasm/runtimes.tsv`); subset scan 3.5–12 min per gene set (7,889 HMMs; ~70 min for all 8) (`results/domains/pfam_clansubset.run.json`);
counts ~1 min.

## Outputs

`data/outgroups/` (raw downloads, gene sets, compleasm, subset HMM), `results/domains/<tag>.pfam.clansubset[.raw].tsv`
+ `results/domains/pfam_clansubset.run.json` (outgroups), `results/adhesome/outgroups/` (`clansubset_families.tsv`,
`clansubset_validation/`, `clansubset_vs_full_check.tsv`, `clansubset_vs_full_mismatches.tsv`,
`outgroup_completeness.tsv` [columns of results/adhesome/proteome_completeness.tsv + set, compleasm_run],
`pfam_only_family_counts.tsv`, `families_not_countable_by_pfam.tsv`, `pfam_only_vs_pipeline_counts.tsv`,
`species_tree_20taxa*.nwk`, `pfam_only_counts.run.json`), `manifests/outgroup_*.tsv`.

## Versions
pyhmmer 0.12.3 (HMMER 3.4), Pfam-A 39.0, compleasm 0.2.10 + metazoa_odb12 (2026-05-22), UniProt 2026_04, WBPS19,
Python 3.11 (env `adhesome`).

## Limitations
* Pfam-only (GA) counts miss divergent domains and InterPro-only family members; they bound, not reproduce, the
  pipeline counts (calibration table).
* No topology for the outgroups (DeepSig/PredGPI not run: 1–18 min per proteome on 8 threads), so no strict counts.
* Gene-set quality differs (G. salaris fragmented; F. hepatica artefact filter; M. lignano redundant).
* One gene set per lineage; Dollo/parsimony reconstruction on this tree is agent B's.
