# Unverified items: pathway `dna_repair_tls`

- Source: `pathways/dna_repair_tls.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 24 total, 0 verified, 24 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| rev1 | P12689 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8751446 |
| rev1 | O94623 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 20453833 |
| rev3 | P14284 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8658138 |
| rev3 | Q9P6L6 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 20453833 |
| rev3 | Q1K906 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rev7 | P38927 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 11313481 |
| rev7 | Q0E7J8 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11859360 |
| rad30 | Q04049 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 10601233 |
| rad30 | O42917 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 20404181 |
| polk | O74944 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 12514100 |
| polk | Q9UBT6 | Homo sapiens | 11024016 |
| rad6 | P06104 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 23390378 |
| rad6 | P23566 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 2184030 |
| rad6 | P52493 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 8753651 |
| rad6 | Q96UP5 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 16372000 |
| rad6 | P0CS16 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| rad18 | P10862 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 7926769 |
| rad18 | O74747 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11523791 |
| rad18 | P33288 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 8097557 |
| rad18 | Q02398 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 3523224 |
| rad5 | P32849 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 33436623 |
| rad5 | P36607 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 8709952 |
| rad5 | Q7S1P9 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rad5 | P0CQ66 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- rev1 (optional=true)
- rev3 (optional=true)
- rev7 (optional=true)
- rad30 (optional=true)
- polk (optional=true)
- rad6 (optional=true)
- rad18 (optional=true)
- rad5 (optional=true)

## UniProt-checked (machine rule), generated 2026-11-26

`verified` (a person read the paper) is false for every reference and decoy of this pathway. `uniprot_checked` (the machine rule of `curation_scripts/dna_repair/build.py`) is true for 15 of 24 references and for 20 of 20 decoy rows.

References with uniprot_checked: false, and why:

| step | accession | gene | organism | level | reason |
|---|---|---|---|---|---|
| rev3 | Q1K906 | upr-1 | Neurospora crassa | C | unreviewed entry; annotation only (no experimental GO code in the evidence set) |
| rev7 | Q0E7J8 | rev7 | Schizosaccharomyces pombe | C | annotation only (no experimental GO code in the evidence set) |
| rad6 | P23566 | rhp6 | Schizosaccharomyces pombe | C | annotation only (no experimental GO code in the evidence set) |
| rad6 | P52493 | mus-8 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| rad6 | Q96UP5 | uvsJ | Aspergillus nidulans | C | annotation only (no experimental GO code in the evidence set) |
| rad6 | P0CS16 | UBC2 | Cryptococcus deneoformans | C | annotation only (no experimental GO code in the evidence set) |
| rad18 | P33288 | uvs-2 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| rad5 | Q7S1P9 | mus-41 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| rad5 | P0CQ66 | RAD5 | Cryptococcus deneoformans | C | annotation only (no experimental GO code in the evidence set) |

## Steps to look at first

- Steps with no fungal reference (probe steps): none
- Single-reference steps: none
- Steps with fungal references and none at level A or B: none
- Steps with no decoy: none
- Steps flagged 'family present' or poorly conserved (placement = family): none

## Limits of this file

- `uniprot_checked: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy, so no entry is `verified`.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
