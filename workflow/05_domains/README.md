# workflow/05_domains — Pfam-A domain annotation

Annotates every one-protein-per-gene proteome listed in `workflow/01_data/proteomes.tsv`
with Pfam-A (release recorded in `results/domains/pfam_scan.run.json`).

## Re-run

```bash
# prerequisites: workflow/01_data/run_all.sh has produced data/proteomes/*.longest_isoform.faa
# and data/pfam/{Pfam-A.hmm.gz,Pfam-A.hmm.dat.gz,Pfam-A.clans.tsv.gz,Pfam.version.gz}
PREFIX=$(conda env list | awk '$1=="adhesome"{print $NF}')
"$PREFIX/bin/python" -I workflow/05_domains/pfam_scan.py --cpus 24            # all species
"$PREFIX/bin/python" -I workflow/05_domains/pfam_scan.py --only tsol_wbps --force  # one species
```

Then (after the main scan) the optional sensitivity tier:

```bash
"$PREFIX/bin/python" -I workflow/05_domains/subga_scan.py --cpus 24   # i-Evalue <= 0.01, below GA
```

Species whose outputs exist and whose proteome md5 and Pfam release match those recorded in the
run JSON are skipped unless `--force` is given. `Pfam-A.hmm.gz` is decompressed once to
`data/pfam/Pfam-A.hmm` (re-done automatically if the .gz md5 changes).

## Method

* `pyhmmer.hmmer.hmmsearch` (HMMER 3.4 engine) of all Pfam-A HMMs against each proteome,
  `bit_cutoffs="gathering"` = HMMER `--cut_ga` (sequence GA1 and domain GA2 bit-score
  thresholds). Only domains passing both are reported.
* `Z = domZ = number of Pfam-A models`, i.e. E-values are on the hmmscan scale and do not
  depend on proteome size or batch composition. Inclusion depends only on GA bit scores,
  so hits are identical to `hmmscan --cut_ga`/`pfam_scan.pl`.
* Clan-overlap resolution (pfam_scan.pl logic): in each protein, domains are ranked by
  i-Evalue (ties: bit score); a domain is dropped if its envelope overlaps an
  already-kept domain from the same Pfam clan, unless the two families are declared
  nested (`#=GF NE` in `Pfam-A.hmm.dat`). Families without a clan are not resolved.

## Outputs (`results/domains/`)

| file | content |
|---|---|
| `<tag>.pfam.raw.tsv` | every GA-passing domain |
| `<tag>.pfam.tsv` | clan-resolved domains (use this) |
| `<tag>.pfam.subGA_adhesion.tsv` | hits of the selected adhesion families with i-Evalue <= 0.01 that FAIL the GA thresholds (lower-confidence tier; never merged into the GA tables) |
| `pfam_family_counts.tsv` | genes per species carrying selected adhesion-related families |
| `pfam_scan.run.json` | Pfam release, n models, pyhmmer version, Z, per-species counts and runtimes |

Columns: species_tag, seq_id (`tag|gene|protein`), gene_id, protein_id, protein_length,
pfam_acc, pfam_acc_version, pfam_name, pfam_description, clan_acc, clan_name, i_evalue,
c_evalue, domain_score, domain_bias, seq_score, seq_evalue, env_from, env_to, ali_from,
ali_to, hmm_from, hmm_to, hmm_len, ga_seq, ga_dom (1-based inclusive coordinates).

## Known caveat: GA thresholds vs. literature annotations

The TSOL18 oncosphere antigen `TsM_000390400` (151 aa) is described as fibronectin
type III-containing, but in Pfam 39.0 its fn3 (PF00041.29) match scores 17.8 bits
(env 28-114, hmm 9-77/90, i-Evalue 9e-3 on the Z = 53,275 scale), below the fn3
gathering threshold of 25.0 bits. It is therefore absent from the GA tables and present
in `tsol_wbps.pfam.subGA_adhesion.tsv`. Downstream analyses that rely on Pfam GA alone
will miss such divergent fn3 domains; use the sub-GA tier (explicitly labelled) or
profile/structure-based evidence for them.

## 2026-12-12 (revision round 1): nested-family exemption fixed in code, stored tables NOT regenerated

* **Bug.** `load_clans()` stored the family *ID* given in each `#=GF NE` line of `Pfam-A.hmm.dat` (e.g.
  `2-Hacid_dh_C`) while `resolve()` compares *accessions*, so the nested-family exemption described above never
  fired: a nested family overlapping its same-clan partner was dropped like any other same-clan overlap.
* **Fix.** `load_clans()` now translates NE IDs to accessions through the `#=GF ID` / `#=GF AC` lines of the same
  file (fallback: name column of `Pfam-A.clans.tsv.gz`). Signatures and return types of `load_clans()` and
  `resolve()` are unchanged (they are imported at run time by `workflow/07_run/locus_domains.py`,
  `workflow/04_loci_next/locus_domains.py` and `workflow/08_adhesome/outgroups/11_clansubset_scan.py`).
  Test: `workflow/05_domains/tests/test_pfam_nested.py`.
* **Measured effect** (`python -I workflow/05_domains/nested_fix_effect.py` ->
  `results/domains/nested_exemption_fix_effect.tsv`; stored raw tables re-resolved with the old and the fixed
  rule). Pfam 39.0 declares 149 nested pairs; only 10 are same-clan pairs (the only ones the exemption can
  affect): cNMP_binding/POPDC1-3, HemolysinCabind/Peptidase_M10_C, 2-Hacid_dh/2-Hacid_dh_C, KOW/Ribosomal_L26,
  AdoHcyase_NAD/AdoHcyase, SecA_PP_bind/SecA_DEAD, Metalloenzyme/iPGM_core, GSH_synthase/GSH_synth_ATP,
  End_beta_barrel/End_beta_propel, DUF4139/CarbopepD_reg_2; none of them is a family of
  `config/adhesion_families.tsv`, `config/host_interface_families.tsv` or of the clan-subset seed set.
  The fixed rule adds 120 domain rows over the 20 gene sets (2-21 per set; T. solium WBPS 4 rows in 3 genes,
  TsM_000647200, TsM_000850800, TsM_001246000) and removes none; all added rows are 2-Hacid_dh(_C),
  GSH_synthase/GSH_synth_ATP, KOW, AdoHcyase(_NAD). 10 further differences (5 swaps of two domains with equal
  rounded i-Evalue, e.g. Ig_3/I-set in ctel) are artefacts of re-reading the 3-digit E-values of the raw tables,
  not effects of the fix. No adhesion-family count, panel count, `pfam_family_counts.tsv` value, locus
  `adhesome_set`, or Pfam-derived number of `results/orthology/tsol_gene_annotation_genomewide.tsv` changes
  (only `pfam_architecture` / `pfam_accessions` / `n_pfam_domains` of the 3 T. solium genes above would gain
  the nested partner; none of them is in an adhesome, panel or egg table).
* **Not regenerated:** `results/domains/*.pfam.tsv`, `*.pfam.clansubset.tsv` and
  `results/adhesome/outgroups/clansubset_validation/*` are inputs of the running production post-processing and
  of finished modules; they stay as written (pre-fix rule). Regenerate them at the next full re-run
  (`pfam_scan.py --force`, then `08_adhesome/outgroups/11_clansubset_scan.py --force` and the subset check `12_`,
  which compare like with like only when both sides use the same rule).
* **Pending production genomes.** `workflow/07_run/locus_domains.py` imports this file, so the locus Pfam scans of
  tsol_mex / tsol_hua / tsol_pun run after the fix use the exemption, the WBPS locus scan did not. Relative to
  the WBPS run they can only gain rows of those 10 non-adhesion pairs; a removal is possible in principle only for
  a later domain of the same clan that overlaps the newly kept member, and the only adhesion / TE families in the
  8 clans concerned are FG-GAP (with End_beta_barrel/End_beta_propel, which occur in no gene set and no WBPS
  locus) and Transposase_23 (clan of KOW/Ribosomal_L26; 0 rows anywhere). `adhesome_set` therefore cannot differ
  because of the fix.
