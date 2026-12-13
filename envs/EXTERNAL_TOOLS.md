# Tools and reference data outside the conda lock files (review point R3-03)

Verification: `bash envs/install_external_tools.sh --check` (default; downloads nothing; set `tool_mmseqs` first —
with env `adhesome` active, PATH finds the conda CPU build of the same release and the check reports MISMATCH). Exact install commands:
`bash envs/install_external_tools.sh --print-commands`. Locations are path keys of `config/paths.yml`
(`tool_mmseqs`, `interproscan_dir`, `predgpi_dir`, `prott5_cache`, `data_root`). All of these are used as external
programs or data; none of them is redistributed in the repository or the deposit (docs/DEPOSIT_PLAN.md).

State of the study machine, checked 2026-12-12 ~03:50 (local), all items `ok`:

| item | exact version | source URL | commit / revision | checksum (computed locally unless stated) | licence | used by |
|---|---|---|---|---|---|---|
| **MMseqs2-GPU** | release `20-ae60e`, commit `ae60ef6964f3de689139bcfe290d9fad18f70b06` (`mmseqs version`), precompiled CUDA-13 build | https://github.com/soedinglab/MMseqs2/releases/download/20-ae60e/mmseqs-linux-gpu-cuda13.tar.gz (**inferred**, see note) | `ae60ef69…` | binary `bin/mmseqs` sha256 `6de66f151f92e2bd7daad07fc3f0a35eec0c58b1f82f8cfc0780d0dadd8bf406` (209,693,424 B; = `manifests/search_code_manifest.tsv`, = `logs/versions.txt` of the production run). Tarball sha256 `42a6db20f9f7218346ed566b584c500c4da69f18edfc0184d0cdcc357d289352` = GitHub release digest (upstream; tarball not kept locally, **not verified locally**) | MIT (`LICENSE.md` of the build) | 03_search, 07_run (production search) |
| GPU/driver of the run | NVIDIA GeForce RTX 5090, driver 595.112.07, CUDA 13.2 (`nvidia-smi`) | — | — | — | — | 03/07 (and TMbed in 08) |
| **InterProScan** | 5.78-109.0 (InterPro 109.0 member data bundled) | http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.78-109.0/interproscan-5.78-109.0-64-bit.tar.gz | — | md5 `3bb9a0794e9d69a0418a5298cdb04445` (EBI `.md5` file, `data/interpro/dist/`; the 7,037,746,512-byte tarball was md5-checked at install, `workflow/08_adhesome/00_install_interproscan.sh`; re-hash with `--hash-large`) | Apache-2.0 (InterProScan); member databases under their own terms (not redistributed) | 08_adhesome |
| **PredGPI** | git `35ac13788771aaf06b7174852476baea9321ae36` (2021-10-22, "fix") | https://github.com/BolognaBiocomp/predgpi.git | `35ac1378…` (`git -C data/topology/predgpi rev-parse HEAD`) | the commit hash | GPL-3 (licence header of the source) — never redistributed (git-ignored nested clone) | 08_adhesome (12_run_predgpi.sh) |
| **ProtT5 encoder** for TMbed | HuggingFace `Rostlab/prot_t5_xl_half_uniref50-enc` | https://huggingface.co/Rostlab/prot_t5_xl_half_uniref50-enc | `refs/main` = `94a6abc029ae13029317b140b7424e012bf8dfbf` (= current `sha` of the HF API, last modified 2023-01-31); `refs/pr/1` = `d53b8ce63df74def1726cc2ca4582fb0f3f42a9d` (safetensors auto-conversion that `transformers` 4.57 downloads and loads) | LFS sha256: `pytorch_model.bin` `7f51ba885541c7dc569d46b796af57cc7a2ba7945107dced4f19d1b5ec091157` (2,416,373,051 B); `model.safetensors` `50e3e39b8ce0fa9f0cb6e07f0d9a94db415d05187c7127d9fc8c4e30c88e94bc` (2,416,307,488 B) — blob names in the cache; recomputed only with `--hash-large` | not stated on the model card (HF API `license`: none); **not verified tonight** | 08_adhesome (13_run_tmbed.py, `HF_HOME=data/topology/hf_cache`) |
| TMbed | 1.0.2 = git tag `v1.0.2`, commit `e87e5dd49738766ad3952fe043c25996827c056d` (pip VCS install in env `adhesome-tmbed`) | https://github.com/BernhoferM/TMbed.git | `e87e5dd4…` (`direct_url.json`) | the commit hash | Apache-2.0 (`License-Expression` of the installed package) | 08_adhesome |
| **Pfam** | 39.0 (2026-09, 53,275 families) | https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0/ | — | md5 `Pfam-A.hmm.gz` `743b20dde4c846dfd67ef30913a4c7b3`, `Pfam-A.hmm.dat.gz` `13c095351722642b3c51b56d7ecf9a0a`, `Pfam-A.clans.tsv.gz` `cad135055940e034bdf5adc9a78c82ad` (recomputed = EBI `md5_checksums`) | CC0 | 05_domains, 07_run (locus domains), 08, 14 |
| BUSCO/OrthoDB lineages (compleasm 0.2.10) | `metazoa_odb12` 2026-05-22, `eukaryota_odb12` 2026-05-22, `metazoa_odb10` 2024-01-08 | https://busco-data.ezlab.org/v5/data/lineages/ (compleasm download) | file dates | md5 `47e9ee7ecece9fc9fd39e0da6d5e855b`, `08fb6d94a1699643c257653b77e05af5`, `3372747bddabccabfdc291fcd4114899` (recomputed = `file_versions.tsv`) | OrthoDB/BUSCO data terms (CC BY 4.0 per OrthoDB; **not verified tonight**) | 07_run (run_completeness.sh), 08 (11_run_compleasm.sh) |

**Note on the MMseqs2 source.** No download command or log was kept on the machine. The installation is
`~/software/mmseqs-gpu-cuda13/` (home directory of the study account) (precompiled layout: `bin/ examples/ matrices/ util/ README.md LICENSE.md
userguide.pdf`, file times 2026-11-22 22:18–22:19 −05:00), linked from `~/bin/mmseqs`. The commit
`ae60ef6…` is that of GitHub release `20-ae60e` (published 2026-11-23 06:39 UTC, i.e. 3 h after the file times in the
archive), whose assets include `mmseqs-linux-gpu-cuda13.tar.gz`, matching the directory name. The URL above is
therefore an inference; to verify, download that asset (83 MB), check its published sha256 and compare
`bin/mmseqs` with sha256 `6de66f15…` (commands: `--print-commands`, step 1). Not done tonight (no large downloads).

Not ours (present on the machine, not used by the study): dorado, GROMACS (`gmx`), other conda envs.
No FCS-GX database is needed: `workflow/01_data/fcs_clean.py` applies NCBI's published FCS reports.
CAFE 5.1.0 is in a conda env (`adhesome-ortho`, locked in `envs/`), not an external binary.
