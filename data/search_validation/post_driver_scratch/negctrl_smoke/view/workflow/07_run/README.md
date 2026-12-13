# 07_run — production run of the genome-wide translated search and locus calling

| file | purpose |
|---|---|
| `run_all_genomes.sh` | detached driver: for each assembly (WBPS → Mexico → Huancayo → Puno/Huancayo) mito contigs → search vs production library → search vs self set → `hsp_to_loci.py` → `annotate_loci.py` (WBPS GFF3 / GenBank GFF) |
| `run_completeness.sh`, `summarize_completeness.py` | compleasm (metazoa_odb12 + metazoa_odb10) on the four assemblies + seqkit stats → `results/assembly_qc/completeness.tsv` |
| `locus_domains.py`, `postprocess_domains.sh` | Pfam-A scan of the translated loci → `data/loci/<ds>/<ds>.locus_domains.tsv` (family_domain_status) |
| `validate_loci.py` | critical validation of a finished dataset (WBPS): counts per filter, families/tiers, flags, positive controls, Pfam concordance, novel loci, bacterial best hits, `high_confidence` flag → `results/loci/` |

No extra conda environment was needed (everything runs in `adhesome`; mmseqs = `/home/berg/bin/mmseqs`,
commit `ae60ef6964f3de689139bcfe290d9fad18f70b06`).

## Production library: c50 (decision from the pilot)

Pilot = 5.1 Mb slice of the WBPS genome (15 contigs, 101,689 ORFs; the slice used for the 03_search
validation), 12 threads, `nice -n 10`, GPU shared with two GROMACS runs and other agents' jobs.
Measured (`logs/timing.tsv` of the pilot runs):

| library | seqs / residues | pass-1 prefilter (GPU) | pass-1 align (CPU) | pass-1 total | saturated ORFs | pass 2 | total | alignments | ORFs with hit |
|---|---|---|---|---|---|---|---|---|---|
| c70 | 627,922 / 396 M | 569 s | 977 s (400 M aln, 0.41 M/s) | 1,577 s | 121 | 223 s (+385,242 aln; max 38,183 hits/ORF) | 1,820 s | 570,720 | 1,203 |
| c50 | 444,769 / 269 M | 539 s | ~1,030 s (load avg rose to ~70) | 1,629 s | 119 | 205 s (+204,574 aln; max 25,899 hits/ORF) | 1,847 s | 365,383 | 1,206 |
| self set | 318 / 0.24 M | — | — | 118 s | 0 (uncapped) | — | 118 s | 1,867 | 648 |

Projection for the WBPS genome (2,488,792 ORFs = 24.5 × the slice): **c70 ≈ 12.4 h** (pass 1 10.7 h +
pass 2 1.5 h + self 0.8 h) > 8 h → by the pre-set rule (c70 only if ≤ 8 h) the production library is
**c50**. Note: c50 is *not* materially faster (≈ 12.5–13 h): with the GPU ungapped prefilter every ORF
fills its K = 4000 list regardless of library size, so pass-1 cost ≈ n_ORFs × K alignments and is
almost independent of the library; c50 gives 36 % fewer HSPs, 30 % cheaper pass 2 and less disk. On
the slice, c50 and c70 give the same loci (180/183 clean loci reciprocally overlapping; family
agreement 172/182, disagreements only on loci whose best hit is a non-adhesion protein, e.g. Ras,
PKA, SMAD). The only real lever on run time would be a smaller pass-1 cap K (validated as anchor-loss
free down to K = 300 with the two-pass rule) or more threads — neither was changed.

Pass 2 behaved as on the proxy: 119–121 saturated ORFs per 5.1 Mb (proxy Swiss-Prot: 40; the README
had anticipated ~3×), mostly collagen (Gly-X-Y), Ig/titin-like and EGF-repeat ORFs; ORFs not re-searched
reached at most 548 hits and prefilter rank 1,898 < 0.5·K.

## Start / check / stop / resume

```bash
cd /media/berg/ba5636bc-c880-4dcb-99bf-7ff8711e8633/taenia-solium-adhesome-v2
# start (or resume) — detached, survives logout
nohup setsid nice -n 10 bash workflow/07_run/run_all_genomes.sh > data/search/driver.nohup.out 2>&1 < /dev/null &

# progress
cat data/search/driver.status                  # time, driver PID, dataset, current step
tail data/search/driver.log                    # one line per finished step / dataset
ls data/search/*.done                          # finished datasets
D=tsol_wbps_c50                                # current search (see driver.status)
grep -E 'pass1:|pass 1:|pass2:' data/search/$D/logs/search.log
ls data/search/$D/steps/ | grep -c 'pass1_chunk'   # finished pass-1 chunks (of 25-27 per genome)
tail -3 data/search/$D/logs/timing.tsv
ps -o pid,etime,ni,cmd -g "$(cat data/search/driver.pid)"   # alive?

# stop cleanly (kills the whole process group: driver + mmseqs; nothing else)
kill -TERM -- -"$(cat data/search/driver.pid)"

# resume = start again (same command). Finished datasets are skipped, an interrupted search
# resumes at the first unfinished chunk (at most one ~27-min chunk is redone), loci/annotation
# steps are redone from scratch (minutes). A second driver refuses to start while one runs (flock).
```

Outputs: `data/search/<ds>_c50/`, `data/search/<ds>_self/` (layout: `data/search/README.md`),
`data/search/<ds>.mito_contigs.{tsv,txt}`, `data/loci/<ds>/` (`<ds>.loci.tsv`, `.loci_annotated.tsv`,
`.genes_hit.tsv`, `.chains.tsv`, `.qc.tsv`, …), markers `data/search/<ds>.done`, per-step markers and
timings in `data/search/driver_state/<ds>/`.

## Measured on the first genome and expected time

WBPS (2,488,792 ORFs): main search 34,483 s (pass 1 33,276 s = 13.4 s per 1,000 ORFs, 25 chunks of
21–26 min; 1,516 saturated ORFs, pass 2 1,109 s), self search 2,857 s, hsp_to_loci 112 s, annotate
< 1 min → **10.4 h** (2026-12-11 15:51 → 2026-12-12 02:15). Kept disk 2.6 GB (+0.8 GB alnseq/hits).

Expected (*inferred*, same load): Mexico 2.64 M ORFs ≈ 11.0 h (→ ~13:15 on 12-12), Huancayo
2.32 M ≈ 9.7 h (→ ~23:00), Puno 2.36 M ≈ 9.9 h (→ **~09:00 on 2026-12-13**). Total ≈ 41 h.

## After the driver: Pfam check of the loci + validation

The WBPS validation showed that the family label of a locus (inherited from its best library proteins)
is usually wrong when those proteins are multidomain/chimeric (results/loci/wbps_validation.md §4).
For every finished dataset run:

```bash
nice -n 10 bash workflow/07_run/postprocess_domains.sh      # locus_domains.py: Pfam-A (GA) on translated loci, 6 CPUs, ~1.5 min/genome
nice -n 10 python workflow/07_run/validate_loci.py --dataset tsol_wbps --lib-tag c50 --outdir results/loci --prefix wbps
```

`validate_loci.py` writes `data/loci/<ds>/<ds>.loci_final.tsv` with the documented flags
`high_confidence`, `hc_fail_reasons`, `te_domain`, `family_domain_status`, `adhesome_set` (definitions in
its docstring); its gene-model/Pfam/control parts are specific to the WBPS genome.
