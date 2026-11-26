# Unverified items: pathway `dna_repair_tls`

- Source: `pathways/dna_repair_tls.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 24 total, 15 verified, 9 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| rev3 | Q1K906 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rev7 | Q0E7J8 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11859360 |
| rad6 | P23566 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 2184030 |
| rad6 | P52493 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 8753651 |
| rad6 | Q96UP5 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 16372000 |
| rad6 | P0CS16 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| rad18 | P33288 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 8097557 |
| rad5 | Q7S1P9 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rad5 | P0CQ66 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

None.

## Why each ref has verified: false (generated 2026-11-26)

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

- `verified: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
