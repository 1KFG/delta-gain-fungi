# Unverified items: pathway `dna_repair_ner`

- Source: `pathways/dna_repair_ner.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 28 total, 25 verified, 3 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| rad25 | O13768 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11859360 |
| rad1 | Q7RW07 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| rad10 | Q7S6F7 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

None.

## Why each ref has verified: false (generated 2026-11-26)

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

- `verified: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
