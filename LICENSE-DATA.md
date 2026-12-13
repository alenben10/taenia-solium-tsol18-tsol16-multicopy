# LICENSE-DATA (DRAFT - PROPOSAL FOR THE OWNER, NOT IN FORCE)

> **This file does not license anything yet.** It is a proposal written for review point S3-12 / S3-24. The
> repository owner chooses the licence of the data products (TODO(owner)); until then the data products of this study
> have no stated licence. The code is under the MIT licence ([`LICENSE`](LICENSE)); third-party data keep their own
> terms ([`docs/DATA_LICENCES.md`](docs/DATA_LICENCES.md)).

## Scope (what a data licence would cover)

The data products of this study: the files listed in `manifests/deposit_manifest.tsv` (planned Zenodo records Z1-Z4,
`docs/DEPOSIT_PLAN.md`) and the result tables under `results/` and `config/frozen/` - the UniProt-derived reference
library, translated-search tables and loci, FCS-cleaned assemblies and one-protein-per-gene proteomes, read alignments
of the family loci and variant calls, gene models, quantifications, structure models and the integrated tables. Not
covered: the code (MIT, `LICENSE`) and third-party files as distributed by their providers.

## Recommendation: Creative Commons Attribution 4.0 International (CC BY 4.0)

Reasons (each traceable to `docs/DATA_LICENCES.md`):

1. **The largest third-party component is already CC BY 4.0.** The reference library is derived from UniProtKB
   2026_04, whose release files state CC BY 4.0. Releasing the deposit under the same licence keeps one set of terms
   and carries the attribution chain (UniProt release and accessions) unchanged; a licence more restrictive than
   CC BY 4.0 on the UniProt-derived part would not be compatible.
2. **Compatible with the other recorded input terms.** Pfam is CC0 1.0 (no constraint). The INSDC, SRA, WormBase
   ParaSite, InterPro member-database and AlphaFold DB terms are not recorded in the repository and must be confirmed
   by the owner before upload (`docs/DATA_LICENCES.md`, section 2).
3. **Attribution is what a reader of this study needs** (which library release, which runs, which code version);
   CC BY 4.0 requires it without restricting reuse.
4. It is a licence Zenodo offers for data records.

Alternative considered: **CC0 1.0** for the study's own tables (maximal reuse, no attribution requirement). Not
recommended as the single licence because the UniProt-derived library carries an attribution requirement; a split
(CC0 for own tables, CC BY 4.0 for the library record) is possible but needs a per-record statement.

## Proposed text (to be adopted or replaced by the owner)

    Data products of "taenia-solium-adhesome v2" (records TODO(owner): DOIs), copyright TODO(owner): holders and year,
    are licensed under the Creative Commons Attribution 4.0 International licence (CC BY 4.0,
    https://creativecommons.org/licenses/by/4.0/). Third-party data contained in or derived into these products
    remain subject to their providers' terms; in particular, the reference library is derived from UniProtKB release
    2026_04 (CC BY 4.0; attribution: TODO(owner): UniProt citation). See docs/DATA_LICENCES.md.
