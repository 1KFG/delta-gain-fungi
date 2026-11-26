# Parked steps: iron regulators and sidg_fsc_acetyltransferase (`siderophore_iron`)

Written by `curation_scripts/metal_siderophore/build.py` on 2026-11-26 from `plan.py`. Do not edit by hand.

The 4 entries here are **not** steps of `pathways/siderophore_iron.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): parked. The entries are kept, not deleted, and they are not searched. The owner will revisit them in a later iteration.

Why each entry is parked, and what would unpark it:
- `sre_gata_repressor`: the GATA zinc finger is about 35 residues and is shared by all GATA factors, so placement may not resolve the step. Unpark: a test on a small genome set that shows the SreA / Fep1 references form a clade free of the nitrogen and light GATA decoys.
- `hapx`: short conserved regions and long disordered regions; only 6 reviewed entries carry PF10297 and 2 of them are decoys. Unpark: the same clade test with Hap4, Yap7 and Yap1 as decoys.
- `aft`: 3 references, all Saccharomycetes, no decoy. Unpark: a decoy or outgroup for PF08731, or an owner decision to accept the family as the step.
- `sidg_fsc_acetyltransferase` (parked by owner decision, 2026-11-26, after step 2): one reference (SidG of Aspergillus fumigatus) and no decoy scores against its HMM (the 2 bacterial GNAT decoys have no hit at E <= 10, so the single-reference floor rule gives no value). Unpark: closer fungal N-acetyltransferase decoys that score against the step HMM, then re-run step 2.

The parked enterobactin entries are in the sibling folder `parked_enterobactin/`.

Content: one FASTA file per entry, `decoys/` where decoys were curated, and `provenance.tsv` (15 references and 11 decoys for 4 entries).
`uniprot_checked` (machine rule of the build script, no paper read) is true for 14 of 15 references and 11 of 11 decoys; `verified` (paper read) is false for all.

| Entry | Kind | Accession | Organism | Gene | Length |
|---|---|---|---|---|---|
| `sidg_fsc_acetyltransferase` | reference | Q4WF30 | Aspergillus fumigatus | sidG | 235 |
| `sidg_fsc_acetyltransferase` | decoy | P13857 | Escherichia coli | rimL | 179 |
| `sidg_fsc_acetyltransferase` | decoy | P0A948 | Escherichia coli | rimJ | 194 |
| `sre_gata_repressor` | reference | Q4WV91 | Aspergillus fumigatus | sreA | 546 |
| `sre_gata_repressor` | reference | G5EB20 | Aspergillus nidulans | sreA | 549 |
| `sre_gata_repressor` | reference | Q1K8E7 | Neurospora crassa | sre | 587 |
| `sre_gata_repressor` | reference | P40349 | Mycosarcoma maydis | URBS1 | 1084 |
| `sre_gata_repressor` | reference | Q10134 | Schizosaccharomyces pombe | fep1 | 564 |
| `sre_gata_repressor` | reference | Q5AP95 | Candida albicans | SFU1 | 517 |
| `sre_gata_repressor` | reference | B4XXY3 | Ajellomyces capsulatus | SRE1 | 630 |
| `sre_gata_repressor` | decoy | P17429 | Aspergillus nidulans | areA | 876 |
| `sre_gata_repressor` | decoy | P19212 | Neurospora crassa | nit-2 | 1036 |
| `sre_gata_repressor` | decoy | Q01371 | Neurospora crassa | wc-1 | 1167 |
| `sre_gata_repressor` | decoy | P78714 | Neurospora crassa | wc-2 | 530 |
| `sre_gata_repressor` | decoy | P42944 | Saccharomyces cerevisiae | GZF3 | 551 |
| `sre_gata_repressor` | decoy | P18494 | Saccharomyces cerevisiae | GLN3 | 730 |
| `hapx` | reference | Q4WER3 | Aspergillus fumigatus | hapX | 491 |
| `hapx` | reference | D4AQY2 | Trichophyton mentagrophytes | hapX | 474 |
| `hapx` | reference | G2X4E0 | Verticillium dahliae | HAPX | 704 |
| `hapx` | reference | O14318 | Schizosaccharomyces pombe | php4 | 295 |
| `hapx` | decoy | P14064 | Saccharomyces cerevisiae | HAP4 | 554 |
| `hapx` | decoy | Q08182 | Saccharomyces cerevisiae | YAP7 | 245 |
| `hapx` | decoy | P19880 | Saccharomyces cerevisiae | YAP1 | 650 |
| `aft` | reference | P22149 | Saccharomyces cerevisiae | AFT1 | 690 |
| `aft` | reference | Q08957 | Saccharomyces cerevisiae | AFT2 | 416 |
| `aft` | reference | Q59Z29 | Candida albicans | AFT2 | 798 |
