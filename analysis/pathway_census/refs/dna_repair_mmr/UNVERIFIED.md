# Unverified items: pathway `dna_repair_mmr`

- Source: `pathways/dna_repair_mmr.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 21 total, 0 verified, 21 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| msh2 | P25847 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 1334021 |
| msh2 | O74773 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 9858548 |
| msh2 | O13396 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| msh6 | Q03834 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 16702432 |
| msh6 | O74502 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11333218 |
| msh3 | P25336 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8805366 |
| msh3 | P26359 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11333218 |
| msh3 | Q7SD11 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| msh3 | P0CO92 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| msh3 | Q4P6I8 | Mycosarcoma maydis | 17080091 |
| msh1 | P25846 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 7961998 |
| msh1 | O13921 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11859360 |
| mlh1 | P38920 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 2617054 |
| mlh1 | Q9P7W6 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11859360 |
| pms1 | P14242 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 2617054 |
| pms1 | P54280 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 9258673 |
| mlh2 | Q07980 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 10679328 |
| mlh3 | Q12083 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 23316435 |
| mlh3 | Q9UHC1 | Homo sapiens | 10615123 |
| exo1 | P39875 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 12531018 |
| exo1 | P53695 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 1737756 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- msh2 (optional=true)
- msh6 (optional=true)
- msh3 (optional=true)
- msh1 (optional=true)
- mlh1 (optional=true)
- pms1 (optional=true)
- mlh2 (optional=true)
- mlh3 (optional=true)
- exo1 (optional=true)

## UniProt-checked (machine rule), generated 2026-11-26

`verified` (a person read the paper) is false for every reference and decoy of this pathway. `uniprot_checked` (the machine rule of `curation_scripts/dna_repair/build.py`) is true for 14 of 21 references and for 38 of 38 decoy rows.

References with uniprot_checked: false, and why:

| step | accession | gene | organism | level | reason |
|---|---|---|---|---|---|
| msh2 | O13396 | msh-2 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| msh3 | Q7SD11 | msh-3 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| msh3 | P0CO92 | MSH3 | Cryptococcus deneoformans | C | annotation only (no experimental GO code in the evidence set) |
| msh3 | Q4P6I8 | MSH3 | Mycosarcoma maydis | C | annotation only (no experimental GO code in the evidence set) |
| msh1 | O13921 | msh1 | Schizosaccharomyces pombe | C | annotation only (no experimental GO code in the evidence set) |
| mlh1 | Q9P7W6 | mlh1 | Schizosaccharomyces pombe | C | annotation only (no experimental GO code in the evidence set) |
| mlh3 | Q9UHC1 | MLH3 | Homo sapiens | C | annotation only (no experimental GO code in the evidence set) |

## Steps to look at first

- Steps with no fungal reference (probe steps): none
- Single-reference steps: mlh2
- Steps with fungal references and none at level A or B: none
- Steps with no decoy: none
- Steps flagged 'family present' or poorly conserved (placement = family): none

## Limits of this file

- `uniprot_checked: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy, so no entry is `verified`.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
