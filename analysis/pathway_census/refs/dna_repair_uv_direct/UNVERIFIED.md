# Unverified items: pathway `dna_repair_uv_direct`

- Source: `pathways/dna_repair_uv_direct.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 21 total, 11 verified, 10 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| cpd_photolyase | P27526 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 1833725 |
| cpd_photolyase | J4KQS2 | Beauveria bassiana (strain ARSEF 2860) | 22761991 |
| cpd_photolyase | E9EYW7 | Metarhizium robertsii (strain ARSEF 23 / ATCC MYA-3075) | 21253567 |
| photolyase_64 | E9F0S1 | Metarhizium robertsii (strain ARSEF 23 / ATCC MYA-3075) | 21253567 |
| photolyase_64 | J4WK53 | Beauveria bassiana (strain ARSEF 2860) | 22761991 |
| cry_dash | Q7SI68 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12655011 |
| cry_dash | Q4I1Q6 | Gibberella zeae (strain ATCC MYA-4620 / CBS 123657 / FGSC 9075 / NRRL 31084 / PH-1) | 17823352 |
| uve1 | Q01408 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 7774597 |
| mgt1 | Q5A0Y8 | Candida albicans (strain SC5314 / ATCC MYA-2876) | 15123810 |
| mgt1 | P16455 | Homo sapiens | 2405387 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

None.

## Why each ref has verified: false (generated 2026-11-26)

| step | accession | gene | organism | level | reason |
|---|---|---|---|---|---|
| cpd_photolyase | P27526 | phr | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| cpd_photolyase | J4KQS2 | PHR1 | Beauveria bassiana | C | annotation only (no experimental GO code in the evidence set) |
| cpd_photolyase | E9EYW7 | PHR1 | Metarhizium robertsii | C | annotation only (no experimental GO code in the evidence set) |
| photolyase_64 | E9F0S1 | PHR2 | Metarhizium robertsii | C | annotation only (no experimental GO code in the evidence set) |
| photolyase_64 | J4WK53 | PHR2 | Beauveria bassiana | C | annotation only (no experimental GO code in the evidence set) |
| cry_dash | Q7SI68 | cry | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| cry_dash | Q4I1Q6 | FGSG_08852 | Gibberella zeae | C | annotation only (no experimental GO code in the evidence set) |
| uve1 | Q01408 | mus-18 | Neurospora crassa | C | annotation only (no experimental GO code in the evidence set) |
| mgt1 | Q5A0Y8 | MGT1 | Candida albicans | C | annotation only (no experimental GO code in the evidence set) |
| mgt1 | P16455 | MGMT | Homo sapiens | C | annotation only (no experimental GO code in the evidence set) |

## Steps to look at first

- Steps with no fungal reference (probe steps): alkb
- Single-reference steps: none
- Steps with fungal references and none at level A or B: photolyase_64, cry_dash
- Steps with no decoy: none
- Steps flagged 'family present' or poorly conserved (placement = family): none

## Limits of this file

- `verified: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
