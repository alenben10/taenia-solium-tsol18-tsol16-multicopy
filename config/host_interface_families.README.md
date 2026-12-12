# config/host_interface_families.tsv — host-interface comparator panel

A separate, explicitly defined panel of taeniid/cestode host-interface families and adhesion/junction context
families (revision round 1: R2-03, R2-04, R1-37). It is **context for the adhesion census, not a second adhesome**:
nothing here is merged into adhesome counts, and `config/adhesion_families.tsv` is unchanged. Counted in all 20
gene sets by `workflow/14_host_interface/` (see its README) with the same uniform Pfam GA rule.

## Columns

| column | meaning |
|---|---|
| family_id, family_label | identifier / label |
| panel_group | `host_interface` (named host-interface families), `adhesion_candidate_not_in_config` (R2-04: fasciclin, glypican, syndecan, CD36), `junction_context` (R1-37), `moonlighting_context` (reviewer 2's table) |
| definition_type | `pfam` (>= 1 domain of the listed Pfam accessions) or `pfam_architecture` (all clauses in one protein). `profile_hmm` is allowed by the schema but not used: GP50 turned out to have a Pfam family |
| pfam_accessions | every Pfam accession the rule uses (all are in the clan-complete subset T used for the outgroups) |
| interpro_accessions | the InterPro entries integrating those Pfam families (InterPro API, 2026-12-12); informational, NOT used for membership |
| profile_source | empty (no custom profiles) |
| threshold_rule | the rule in words; always Pfam-A 39.0 gathering thresholds (GA), clan-resolved as in `workflow/05_domains/pfam_scan.py` |
| named_by | reviewer point(s) asking for the family |
| rationale | why the family is in the panel and what the count does / does not mean |
| key_reference | literature with PMID; every PMID is checked against PubMed by `workflow/14_host_interface/01_verify_references.py` (`results/host_interface/reference_check.tsv`) |
| membership_expression | machine-readable rule (added column): CNF over Pfam accessions, e.g. `PF00754 AND (PF02210 OR PF00054)` |

## Inclusion principle

A family is included when (i) a reviewer named it or it is needed to interpret a census result (claudins ->
junction context) AND (ii) a domain signature identifies it without using protein names AND (iii) a citation we
could verify supports the stated role. No keyword / name-based definition is used.

## Considered and excluded (round 1)

* **Paramyosin** — the only Pfam signature, Myosin_tail_1 (PF01576), is shared by all myosin II heavy chains; a
  'tail without motor domain' rule would also catch fragmented myosin gene models. Would need a profile or
  orthogroup definition; not done in round 1.
* **Septate-junction proteins other than neurexin IV/Caspr** — contactin and neuroglian are Ig/FnIII proteins not
  separable from other IgCAMs by Pfam; coracle (FERM), gliotactin (cholinesterase-like), the Ly6 proteins
  (boudin, crooked, ...) and Na/K-ATPase are not specific to septate junctions. The SJ claudins of insects
  (sinuous, megatrachea, kune-kune) are in the config `claudin` family (PMP22_Claudin).
* **CAP/SCP-TAPS, serpins, astacins (M12), leucine aminopeptidase** — plausible invasion/immunomodulation
  families in helminths, but we could not verify a citation for a taeniid host-interface role; left out to keep
  the panel short and defensible.
* **Integrin alpha** (named in the oncosphere proteome) — already an adhesion-config family.

## Caveats carried by specific rows

* `gp50` (PF18997/DUF5727) and `taeniidae_antigen_8kDa` (PF05596) are Pfam models built from cestode sequences;
  in UniProt 2026_04 both occur only in Cestoda (228 and 305 entries, 0 outside taxonomy 6199). Their cestode
  restriction is therefore partly a property of how the models were made (ascertainment circularity, as for the
  OAF). `results/host_interface/taeniid_seeded_family_calibration.tsv` reports how far below GA the best
  non-cestode protein scores.
* `trypsin_s1` contains Ag5 but is the whole S1 repertoire (very large in vertebrates).
* `kunitz` and `papain_c1` include non-secreted / ECM / lysosomal members; the per-gene topology columns of
  `results/host_interface/panel_tsol_genes.tsv` and the `signature_secreted_or_membrane` counts separate them.
