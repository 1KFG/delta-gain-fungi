# Unverified items: pathway `dna_repair_ber`

- Source: `pathways/dna_repair_ber.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 30 total, 0 verified, 30 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| ung1 | P12887 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 2644266 |
| ung1 | O74834 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 12810074 |
| thp1 | O59825 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 18789404 |
| thp1 | Q13569 | Homo sapiens | 11889051 |
| ogg1 | P53397 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8643552 |
| ogg1 | O15527 | Homo sapiens | 14706345 |
| nth | P31378 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9020769 |
| nth | Q08214 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9020769 |
| nth | Q09907 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 8811082 |
| nth | C8VC05 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 16372000 |
| myh | Q10159 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 24559510 |
| myh | Q9UIF7 | Homo sapiens | 20848659 |
| mag1 | P22134 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 18472311 |
| mag1 | Q92383 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 15722486 |
| mag1 | O94468 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 23245849 |
| mpg | P29372 | Homo sapiens | 1924375 |
| mpg | Q8SQI1 | Encephalitozoon cuniculi (strain GB-M1) | 11719806 |
| apn1 | P22936 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 12767225 |
| apn1 | P50525 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 14704348 |
| apn2 | P38207 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 10806210 |
| apn2 | P87175 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 24559510 |
| tdp1 | P38319 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 10521354 |
| tdp1 | Q9NUW8 | Homo sapiens | 15811850 |
| rad27 | P26793 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 11825897 |
| rad27 | P39750 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 10908351 |
| rad27 | A7UW97 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rad27 | P0CS60 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| rad27 | Q4P1V1 | Mycosarcoma maydis | 17080091 |
| cdc9 | P04819 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 1445910 |
| cdc9 | P12000 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 469945 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- ung1 (optional=true)
- thp1 (optional=true)
- ogg1 (optional=true)
- nth (optional=true)
- myh (optional=true)
- mag1 (optional=true)
- mpg (optional=true)
- apn1 (optional=true)
- apn2 (optional=true)
- tdp1 (optional=true)
- rad27 (optional=true)
- cdc9 (optional=true)

## UniProt-checked (machine rule), generated 2026-11-26

`verified` (a person read the paper) is false for every reference and decoy of this pathway. `uniprot_checked` (the machine rule of `curation_scripts/dna_repair/build.py`) is true for 23 of 30 references and for 35 of 35 decoy rows.

References with uniprot_checked: false, and why:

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

- `uniprot_checked: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy, so no entry is `verified`.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
