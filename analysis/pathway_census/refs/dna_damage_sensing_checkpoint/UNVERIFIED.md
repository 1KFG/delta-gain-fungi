# Unverified items: pathway `dna_damage_sensing_checkpoint`

- Source: `pathways/dna_damage_sensing_checkpoint.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 49 total, 35 verified, 14 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| clamp_rad1 | P14746 | Mycosarcoma maydis | 2602156 |
| mec1 | A7UVV8 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| mec1 | Q9UVP2 | Aspergillus nidulans | 10747054 |
| ddc2 | Q9UV54 | Aspergillus nidulans | 10564263 |
| tel1 | Q7RZT9 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| tel1 | Q5BHE2 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 16372000 |
| tel1 | P0CP60 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| rad53 | Q7SEK0 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |
| chk1 | P0C198 | Mycosarcoma maydis | 17080091 |
| rfx1 | P48743 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9169871 |
| rfx1 | P48383 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 7862141 |
| rfx1 | Q59V88 | Candida albicans (strain SC5314 / ATCC MYA-2876) | 15123810 |
| parp | G5EB68 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 16372000 |
| parp | Q7S7M3 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12712197 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- rfx1 (optional=true)

## Why each ref has verified: false (generated 2026-11-26)

| step | accession | gene | organism | level | reason |
|---|---|---|---|---|---|
| clamp_rad1 | P14746 | REC1 | Mycosarcoma maydis | C | annotation only (no experimental GO code in the evidence set) |
| mec1 | A7UVV8 | mus-9 | Neurospora crassa | C | unreviewed entry; annotation only (no experimental GO code in the evidence set) |
| mec1 | Q9UVP2 | uvsB | Aspergillus nidulans | C | unreviewed entry; annotation only (no experimental GO code in the evidence set) |
| ddc2 | Q9UV54 | uvsD | Aspergillus nidulans | D | unreviewed entry; none (no GO term of the evidence set on the entry) |
| tel1 | Q7RZT9 | mus-21 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| tel1 | Q5BHE2 | tel1 | Aspergillus nidulans | C | annotation only (no experimental GO code in the evidence set) |
| tel1 | P0CP60 | TEL1 | Cryptococcus deneoformans | C | annotation only (no experimental GO code in the evidence set) |
| rad53 | Q7SEK0 | prd-4 | Neurospora crassa | C | unreviewed entry; annotation only (no experimental GO code in the evidence set) |
| chk1 | P0C198 | CHK1 | Mycosarcoma maydis | C | annotation only (no experimental GO code in the evidence set) |
| rfx1 | P48743 | RFX1 | Saccharomyces cerevisiae | D | none (no GO term of the evidence set on the entry) |
| rfx1 | P48383 | sak1 | Schizosaccharomyces pombe | D | none (no GO term of the evidence set on the entry) |
| rfx1 | Q59V88 | RFX1 | Candida albicans | D | none (no GO term of the evidence set on the entry) |
| parp | G5EB68 | ANIA_03129 | Aspergillus nidulans | C | unreviewed entry; annotation only (no experimental GO code in the evidence set) |
| parp | Q7S7M3 | parp | Neurospora crassa | C | unreviewed entry; annotation only (no experimental GO code in the evidence set) |

## Steps to look at first

- Steps with no fungal reference (probe steps): ddb2
- Single-reference steps: dun1, ddb2
- Steps with fungal references and none at level A or B: rfx1, parp
- Steps with no decoy: ddc2, mrc1, rfx1, tof1, csm3
- Steps flagged 'family present' or poorly conserved (placement = family): clamp_rad9, clamp_rad1, clamp_hus1, dpb11, ddc2, rad9, mrc1, rfx1, csm3, ddb2

## Limits of this file

- `verified: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
