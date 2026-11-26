# Unverified items: pathway `dna_repair_ber`

- Source: `pathways/dna_repair_ber.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 30 total, 23 verified, 7 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| nth | C8VC05 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 16372000 |
| mpg | P29372 | Homo sapiens | 1924375 |
| mpg | Q8SQI1 | Encephalitozoon cuniculi (strain GB-M1) | 11719806 |
| apn1 | P50525 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 14704348 |
| rad27 | A7UW97 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rad27 | P0CS60 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| rad27 | Q4P1V1 | Mycosarcoma maydis | 17080091 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- mpg (optional=true)

## Why each ref has verified: false (generated 2026-11-26)

| step | accession | gene | organism | level | reason |
|---|---|---|---|---|---|
| nth | C8VC05 | nth1 | Aspergillus nidulans | C | annotation only (no experimental GO code in the evidence set) |
| mpg | P29372 | MPG | Homo sapiens | C | annotation only (no experimental GO code in the evidence set) |
| mpg | Q8SQI1 | ECU05_1590 | Encephalitozoon cuniculi | C | annotation only (no experimental GO code in the evidence set) |
| apn1 | P50525 | apn1 | Schizosaccharomyces pombe | C | annotation only (no experimental GO code in the evidence set) |
| rad27 | A7UW97 | dnr-8 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| rad27 | P0CS60 | FEN1 | Cryptococcus deneoformans | C | annotation only (no experimental GO code in the evidence set) |
| rad27 | Q4P1V1 | FEN1 | Mycosarcoma maydis | C | annotation only (no experimental GO code in the evidence set) |

## Steps to look at first

- Steps with no fungal reference (probe steps): none
- Single-reference steps: none
- Steps with fungal references and none at level A or B: mpg
- Steps with no decoy: mpg
- Steps flagged 'family present' or poorly conserved (placement = family): none

## Limits of this file

- `verified: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
