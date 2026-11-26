# Unverified items: pathway `dna_repair_nhej`

- Source: `pathways/dna_repair_nhej.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 20 total, 0 verified, 20 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| ku70 | P32807 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 11016833 |
| ku70 | O94395 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11226171 |
| ku70 | Q7SA95 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 15299145 |
| ku70 | Q5AVC7 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 16372000 |
| ku70 | P0CO50 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| ku80 | Q04437 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 11016833 |
| ku80 | Q9HGM8 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 12424244 |
| ku80 | Q7RX73 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 15299145 |
| ku80 | Q5B4H8 | Aspergillus nidulans (strain FGSC A4 / ATCC 38163 / CBS 112.46 / NRRL 194 / M139) | 16372000 |
| dnl4 | Q08387 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9242411 |
| dnl4 | O74833 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 24847916 |
| dnl4 | Q7SB49 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 17003123 |
| dnl4 | P0CN08 | Cryptococcus deneoformans (strain JEC21 / ATCC MYA-565) | 15653466 |
| dnl4 | A8N936 | Coprinopsis cinerea (strain Okayama-7 / 130 / ATCC MYA-4618 / FGSC 9003) | 20547848 |
| lif1 | P53150 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 15342630 |
| lif1 | Q92361 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 24847916 |
| nej1 | Q06148 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 21149442 |
| nej1 | Q9P7J2 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 17151234 |
| pol4 | P25615 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8265341 |
| pol4 | Q09693 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 16120966 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- ku70 (optional=true)
- ku80 (optional=true)
- dnl4 (optional=true)
- lif1 (optional=true)
- nej1 (optional=true)
- pol4 (optional=true)

## UniProt-checked (machine rule), generated 2026-11-26

`verified` (a person read the paper) is false for every reference and decoy of this pathway. `uniprot_checked` (the machine rule of `curation_scripts/dna_repair/build.py`) is true for 12 of 20 references and for 15 of 15 decoy rows.

References with uniprot_checked: false, and why:

| step | accession | gene | organism | level | reason |
|---|---|---|---|---|---|
| ku70 | Q7SA95 | mus-51 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| ku70 | Q5AVC7 | ku70 | Aspergillus nidulans | C | annotation only (no experimental GO code in the evidence set) |
| ku70 | P0CO50 | KU70 | Cryptococcus deneoformans | C | annotation only (no experimental GO code in the evidence set) |
| ku80 | Q7RX73 | mus-52 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| ku80 | Q5B4H8 | ku80 | Aspergillus nidulans | C | annotation only (no experimental GO code in the evidence set) |
| dnl4 | Q7SB49 | mus-53 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| dnl4 | P0CN08 | LIG4 | Cryptococcus deneoformans | C | annotation only (no experimental GO code in the evidence set) |
| dnl4 | A8N936 | LIG4 | Coprinopsis cinerea | C | annotation only (no experimental GO code in the evidence set) |

## Steps to look at first

- Steps with no fungal reference (probe steps): none
- Single-reference steps: none
- Steps with fungal references and none at level A or B: none
- Steps with no decoy: none
- Steps flagged 'family present' or poorly conserved (placement = family): lif1, nej1

## Limits of this file

- `uniprot_checked: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy, so no entry is `verified`.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
