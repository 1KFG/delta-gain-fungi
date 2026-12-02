# Parked steps: Golgi calcium / manganese transporters (`manganese_nickel_cobalt`)

Written by `curation_scripts/metal_siderophore/build.py` on 2026-11-26 from `plan.py`. Do not edit by hand.

The 2 entries here are **not** steps of `pathways/manganese_nickel_cobalt.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): parked. The entries are kept, not deleted, and they are not searched. The owner will revisit them in a later iteration.

Why each entry is parked, and what would unpark it:
- `pmr1_p2a_atpase`: the main substrate in the UniProt records is calcium; 2 of 4 references are annotation only. Unpark: gene-level evidence that the fungal protein handles manganese as a main role, for more than one species.
- `gdt1`: calcium and manganese; the two Schizosaccharomyces pombe references are annotation only; no decoy. Unpark: as for pmr1_p2a_atpase.

Content: one FASTA file per entry, `decoys/` where decoys were curated, and `provenance.tsv` (7 references and 4 decoys for 2 entries).
`uniprot_checked` (machine rule of the build script, no paper read) is true for 3 of 7 references and 4 of 4 decoys; `verified` (paper read) is false for all.

| Entry | Kind | Accession | Organism | Gene | Length |
|---|---|---|---|---|---|
| `pmr1_p2a_atpase` | reference | P13586 | Saccharomyces cerevisiae | PMR1 | 950 |
| `pmr1_p2a_atpase` | reference | O59868 | Schizosaccharomyces pombe | pmr1 | 899 |
| `pmr1_p2a_atpase` | reference | O43108 | Yarrowia lipolytica | PMR1 | 928 |
| `pmr1_p2a_atpase` | reference | Q4WHC8 | Aspergillus fumigatus | pmrA | 1061 |
| `pmr1_p2a_atpase` | decoy | P38929 | Saccharomyces cerevisiae | PMC1 | 1173 |
| `pmr1_p2a_atpase` | decoy | P38995 | Saccharomyces cerevisiae | CCC2 | 1004 |
| `pmr1_p2a_atpase` | decoy | P05030 | Saccharomyces cerevisiae | PMA1 | 918 |
| `pmr1_p2a_atpase` | decoy | P13587 | Saccharomyces cerevisiae | ENA1 | 1091 |
| `gdt1` | reference | P38301 | Saccharomyces cerevisiae | GDT1 | 280 |
| `gdt1` | reference | Q10320 | Schizosaccharomyces pombe | SPAC17G8.08c | 287 |
| `gdt1` | reference | Q9P7Q0 | Schizosaccharomyces pombe | SPAC186.05c | 262 |
