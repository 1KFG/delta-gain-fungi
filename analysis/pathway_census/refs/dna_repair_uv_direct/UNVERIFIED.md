# Unverified items: pathway `dna_repair_uv_direct`

- Source: `pathways/dna_repair_uv_direct.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 21 total, 0 verified, 21 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| cpd_photolyase | P05066 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 2911265 |
| cpd_photolyase | P27526 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 1833725 |
| cpd_photolyase | J4KQS2 | Beauveria bassiana (strain ARSEF 2860) | 22761991 |
| cpd_photolyase | E9EYW7 | Metarhizium robertsii (strain ARSEF 23 / ATCC MYA-3075) | 21253567 |
| photolyase_64 | E9F0S1 | Metarhizium robertsii (strain ARSEF 23 / ATCC MYA-3075) | 21253567 |
| photolyase_64 | J4WK53 | Beauveria bassiana (strain ARSEF 2860) | 22761991 |
| photolyase_64 | O48652 | Arabidopsis thaliana | 9421527 |
| cry_dash | Q7SI68 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 12655011 |
| cry_dash | Q4I1Q6 | Gibberella zeae (strain ATCC MYA-4620 / CBS 123657 / FGSC 9075 / NRRL 31084 / PH-1) | 17823352 |
| cry_dash | Q84KJ5 | Arabidopsis thaliana | 19074258 |
| uve1 | Q10988 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 10801329 |
| uve1 | Q01408 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | 7774597 |
| mgt1 | P26188 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 2065659 |
| mgt1 | Q5A0Y8 | Candida albicans (strain SC5314 / ATCC MYA-2876) | 15123810 |
| mgt1 | P16455 | Homo sapiens | 2405387 |
| mgt1 | P0AFH0 | Escherichia coli (strain K12) | 2685744 |
| atl1 | Q9UTN9 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 16679453 |
| atl1 | P0AFP2 | Escherichia coli (strain K12) | 16027108 |
| alkb | P05050 | Escherichia coli (strain K12) | 10950872 |
| alkb | Q6NS38 | Homo sapiens | 18432238 |
| alkb | Q96Q83 | Homo sapiens | 20714506 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- cpd_photolyase (optional=true)
- photolyase_64 (optional=true)
- cry_dash (optional=true)
- uve1 (optional=true)
- mgt1 (optional=true)
- atl1 (optional=true)
- alkb (optional=true)

## UniProt-checked (machine rule), generated 2026-11-26

`verified` (a person read the paper) is false for every reference and decoy of this pathway. `uniprot_checked` (the machine rule of `curation_scripts/dna_repair/build.py`) is true for 11 of 21 references and for 25 of 25 decoy rows.

References with uniprot_checked: false, and why:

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

- `uniprot_checked: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy, so no entry is `verified`.
- The CURATOR NOTE text in the YAML is unverified general knowledge.
- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.
- No sequence was aligned, no HMM was built, no search was run.
