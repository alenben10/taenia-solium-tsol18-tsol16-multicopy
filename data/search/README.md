# data/search — translated-search results (large; git-ignored except this file)

One directory per dataset, written by `workflow/03_search/run_translated_search.sh`:

```
data/search/<dataset_id>/
  run.params, run.params.sha256   result-affecting parameters + input checksums (a re-run with other values is refused)
  run.paths                       genome / target-DB paths used (read by reextract.sh)
  db/query*                       contig DB (nucleotide)                     [kept]
  db/orfs*                        ORFs, translated (table 1), with headers   [kept]
  aln/pass1_orf*                  pass-1 ORF-level alignments                [kept]
  aln/pass1_stats/chunk_*.tsv     per-ORF prefilter/accepted statistics      [kept]
  aln/pass1_saturated.keys        ORFs re-searched uncapped                  [kept]
  aln/pass2_orf*, aln/pass2_stats uncapped re-search of those ORFs           [kept]
  aln/final_orf*                  merged ORF-level alignments                [kept]
  result/aln*                     contig-coordinate alignment resultDB (-a)  [kept; any column can be re-extracted]
  <dataset>.hits.tsv.gz (+.sha256)        25 columns, header line
  <dataset>.alnseq.tsv.gz (+.sha256)      query,target,qstart,qend,tstart,tend,qaln,taln
  <dataset>.saturation.tsv                dataset-level cap/saturation statistics (for the paper)
  <dataset>.orf_saturation.tsv.gz         per-ORF pass-1 statistics
  MANIFEST.tsv                            sha256 + size of the outputs
  logs/search.log, timing.tsv, versions.txt, nvidia-smi.txt
  steps/*.ok, .done
```

Target databases (GPU padded, `--mask 0`) are built with `workflow/03_search/build_target_db.sh`, e.g. under
`data/search/targetdb/`.
