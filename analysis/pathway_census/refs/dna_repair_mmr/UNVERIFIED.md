# Unverified items: pathway `dna_repair_mmr`

- Source: `pathways/dna_repair_mmr.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 21 total, 14 verified, 7 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| msh2 | O13396 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| msh3 | Q7SD11 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| msh3 | P0CO92 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| msh3 | Q4P6I8 | Mycosarcoma maydis | 17080091 |
| msh1 | O13921 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11859360 |
| mlh1 | Q9P7W6 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11859360 |
| mlh3 | Q9UHC1 | Homo sapiens | 10615123 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

None.

## Why each ref has verified: false (generated 2026-11-26)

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

- `verified: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
