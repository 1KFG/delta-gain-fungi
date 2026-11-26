# Unverified items: pathway `zinc`

- Source: `pathways/zinc.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 12 total, 10 verified, 2 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| pra1_zincophore | P79017 | Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293) | - |
| zng1 | O74310 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |

## Refs missing an accession or a PMID

- pra1_zincophore: accession=P79017, pmid=-
- zng1: accession=O74310, pmid=-

## Steps with no verified ref

None.

## Reasons (written by build.py, 2026-11-26)

- **P79017** (pra1_zincophore; AFUA_4G09580, Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **O74310** (zng1; zng1, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).

## Decoys with verified: false

None.

## Not verified for every row of this pathway

- No abstract was read to set a `verified` flag. The flag rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. No HMM was built and no search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
