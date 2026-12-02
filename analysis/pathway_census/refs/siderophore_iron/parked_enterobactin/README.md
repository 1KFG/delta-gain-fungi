# Parked steps: enterobactin (catecholate) biosynthesis of bacterial origin (`siderophore_iron`)

Written by `curation_scripts/metal_siderophore/build.py` on 2026-11-26 from `plan.py`. Do not edit by hand.

The 5 entries here are **not** steps of `pathways/siderophore_iron.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): these five steps are parked. They are kept, not deleted, and they are not searched.
Reason: every reference is an Escherichia coli protein. A search with bacterial references alone cannot tell a transferred yeast gene from bacterial contamination of an assembly.

They wait for yeast sequences. Needed before they can return to the YAML:
1. The full text of PMID 30799038 (the operon transfer into budding yeasts) and of PMID 38415839 (Enb1 and the Wickerhamiella / Starmerella clade). Only the abstracts were read. The abstract of PMID 30799038 does not list the genes of the yeast operon; Europe PMC returned no full text on 2026-11-26.
2. Sequence accessions of the ent proteins of the Wickerhamiella / Starmerella yeasts. Three UniProt searches on 2026-11-26 returned no such entry.

UNVERIFIED: which of the five Escherichia coli enzymes the yeasts carry. The five steps are the enterobactin enzymes of the UniProt Escherichia coli entries, not a gene list from the paper.

Content: one FASTA file per entry, `decoys/` where decoys were curated, and `provenance.tsv` (5 references and 11 decoys for 5 entries).
`uniprot_checked` (machine rule of the build script, no paper read) is true for 5 of 5 references and 11 of 11 decoys; `verified` (paper read) is false for all.

| Entry | Kind | Accession | Organism | Gene | Length |
|---|---|---|---|---|---|
| `entc_isochorismate_synthase` | reference | P0AEJ2 | Escherichia coli | entC | 391 |
| `entc_isochorismate_synthase` | decoy | P38051 | Escherichia coli | menF | 431 |
| `entc_isochorismate_synthase` | decoy | P00899 | Saccharomyces cerevisiae | TRP2 | 507 |
| `entc_isochorismate_synthase` | decoy | P37254 | Saccharomyces cerevisiae | ABZ1 | 787 |
| `entb_isochorismatase` | reference | P0ADI4 | Escherichia coli | entB | 285 |
| `entb_isochorismatase` | decoy | P53184 | Saccharomyces cerevisiae | PNC1 | 216 |
| `enta_dehydrogenase` | reference | P15047 | Escherichia coli | entA | 248 |
| `enta_dehydrogenase` | decoy | P0AEK2 | Escherichia coli | fabG | 244 |
| `ente_dhb_amp_ligase` | reference | P10378 | Escherichia coli | entE | 536 |
| `ente_dhb_amp_ligase` | decoy | Q4WR83 | Aspergillus fumigatus | sidI | 590 |
| `ente_dhb_amp_ligase` | decoy | Q01574 | Saccharomyces cerevisiae | ACS1 | 713 |
| `ente_dhb_amp_ligase` | decoy | Q42524 | Arabidopsis thaliana | 4CL1 | 561 |
| `entf_nrps` | reference | P11454 | Escherichia coli | entF | 1293 |
| `entf_nrps` | decoy | Q4WF53 | Aspergillus fumigatus | NRPS4 | 2083 |
| `entf_nrps` | decoy | P07702 | Saccharomyces cerevisiae | LYS2 | 1392 |
| `entf_nrps` | decoy | Q4WMJ7 | Aspergillus fumigatus | gliP | 2135 |
