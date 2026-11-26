# Unverified items: pathway `dna_repair_ner`

- Source: `pathways/dna_repair_ner.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 28 total, 0 verified, 28 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| rad4 | P14736 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9813069 |
| rad4 | Q06665 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 15916602 |
| rad4 | Q10445 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 12807767 |
| rad4 | P87235 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 12807767 |
| rad23 | P32628 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9813069 |
| rad23 | O74803 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 10652237 |
| rad14 | P28519 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 23925126 |
| rad14 | O59753 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11408483 |
| rad3 | P06839 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8132553 |
| rad3 | P26659 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 1534406 |
| rad25 | Q00578 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8202161 |
| rad25 | O13768 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11859360 |
| rad2 | P07276 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8247134 |
| rad2 | P28706 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 8709952 |
| rad1 | P06777 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8253764 |
| rad1 | P36617 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 25203555 |
| rad1 | Q7RW07 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rad10 | P06838 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 1741062 |
| rad10 | Q06182 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11057444 |
| rad10 | Q7S6F7 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rad7 | P06779 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 15177043 |
| rad7 | O74999 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 10446227 |
| rad16 | P31244 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 15177043 |
| rad16 | P79051 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 8879272 |
| rad26 | P40352 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 32690696 |
| rad26 | Q9UR24 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 10480889 |
| rad28 | Q12021 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8830695 |
| rad28 | Q9USR0 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 18794354 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- rad4 (optional=true)
- rad23 (optional=true)
- rad14 (optional=true)
- rad3 (optional=true)
- rad25 (optional=true)
- rad2 (optional=true)
- rad1 (optional=true)
- rad10 (optional=true)
- rad7 (optional=true)
- rad16 (optional=true)
- rad26 (optional=true)
- rad28 (optional=true)

## UniProt-checked (machine rule), generated 2026-11-26

`verified` (a person read the paper) is false for every reference and decoy of this pathway. `uniprot_checked` (the machine rule of `curation_scripts/dna_repair/build.py`) is true for 25 of 28 references and for 27 of 27 decoy rows.

References with uniprot_checked: false, and why:

| step | accession | gene | organism | level | reason |
|---|---|---|---|---|---|
| rad25 | O13768 | ptr8 | Schizosaccharomyces pombe | C | annotation only (no experimental GO code in the evidence set) |
| rad1 | Q7RW07 | mus-38 | Neurospora crassa | C | unreviewed entry; annotation only (no experimental GO code in the evidence set) |
| rad10 | Q7S6F7 | mus-44 | Neurospora crassa | C | unreviewed entry; annotation only (no experimental GO code in the evidence set) |

## Steps to look at first

- Steps with no fungal reference (probe steps): none
- Single-reference steps: none
- Steps with fungal references and none at level A or B: none
- Steps with no decoy: rad14, rad10
- Steps flagged 'family present' or poorly conserved (placement = family): rad7, rad28

## Limits of this file

- `uniprot_checked: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy, so no entry is `verified`.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
