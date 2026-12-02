# Parked steps: mitochondrial copper chaperones and copper-fist regulators (`copper`)

Written by `curation_scripts/metal_siderophore/build.py` on 2026-11-26 from `plan.py`. Do not edit by hand.

The 3 entries here are **not** steps of `pathways/copper.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): parked. The entries are kept, not deleted, and they are not searched. The owner will revisit them in a later iteration.

Why each entry is parked, and what would unpark it:
- `cox17`: expected in almost every aerobic fungus, so little composition signal; 69 to 76 residues; no decoy. Unpark: a decision to use it as a control for the recovery of short genes.
- `sco1`: expected in almost every aerobic fungus; no decoy. Unpark: as for cox17, or a decoy from the thioredoxin-like fold.
- `copper_fist_tf`: the copper-fist domain is about 40 residues; two functional types (copper-starvation and copper-excess activators) are one family. Unpark: a clade test that separates the references from the Haa1 decoys.

Content: one FASTA file per entry, `decoys/` where decoys were curated, and `provenance.tsv` (16 references and 2 decoys for 3 entries).
`uniprot_checked` (machine rule of the build script, no paper read) is true for 11 of 16 references and 2 of 2 decoys; `verified` (paper read) is false for all.

| Entry | Kind | Accession | Organism | Gene | Length |
|---|---|---|---|---|---|
| `cox17` | reference | Q12287 | Saccharomyces cerevisiae | COX17 | 69 |
| `cox17` | reference | Q9P7Z7 | Schizosaccharomyces pombe | cox17 | 70 |
| `cox17` | reference | Q4WWZ9 | Aspergillus fumigatus | cox17 | 76 |
| `sco1` | reference | P23833 | Saccharomyces cerevisiae | SCO1 | 295 |
| `sco1` | reference | P38072 | Saccharomyces cerevisiae | SCO2 | 301 |
| `sco1` | reference | O42899 | Schizosaccharomyces pombe | sco1 | 263 |
| `copper_fist_tf` | reference | P35192 | Saccharomyces cerevisiae | MAC1 | 417 |
| `copper_fist_tf` | reference | P15315 | Saccharomyces cerevisiae | CUP2 | 225 |
| `copper_fist_tf` | reference | Q09728 | Schizosaccharomyces pombe | cuf1 | 411 |
| `copper_fist_tf` | reference | Q5AFK0 | Candida albicans | MAC1 | 431 |
| `copper_fist_tf` | reference | P41772 | Candida glabrata | AMT1 | 265 |
| `copper_fist_tf` | reference | J9VT33 | Cryptococcus neoformans | CUF1 | 1048 |
| `copper_fist_tf` | reference | Q4WN33 | Aspergillus fumigatus | aceA | 667 |
| `copper_fist_tf` | reference | Q4WIN8 | Aspergillus fumigatus | cufA | 258 |
| `copper_fist_tf` | reference | Q92258 | Podospora anserina | grisea | 597 |
| `copper_fist_tf` | reference | P45815 | Yarrowia lipolytica | CRF1 | 411 |
| `copper_fist_tf` | decoy | Q12753 | Saccharomyces cerevisiae | HAA1 | 694 |
| `copper_fist_tf` | decoy | Q6FKR3 | Candida glabrata | HAA1 | 877 |
