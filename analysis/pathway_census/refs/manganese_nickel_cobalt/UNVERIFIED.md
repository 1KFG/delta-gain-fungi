# Unverified items: pathway `manganese_nickel_cobalt`

- Source: `pathways/manganese_nickel_cobalt.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 13 total, 9 verified, 4 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| pmr1_p2a_atpase | P13586 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | - |
| pmr1_p2a_atpase | O43108 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| gdt1 | Q10320 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| gdt1 | Q9P7Q0 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |

## Refs missing an accession or a PMID

- pmr1_p2a_atpase: accession=P13586, pmid=-
- pmr1_p2a_atpase: accession=O43108, pmid=-
- gdt1: accession=Q10320, pmid=-
- gdt1: accession=Q9P7Q0, pmid=-

## Steps with no verified ref

None.

## Reasons (written by build.py, 2026-11-26)

- **P13586** (pmr1_p2a_atpase; PMR1, Saccharomyces cerevisiae (strain ATCC 204508 / S288c)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **O43108** (pmr1_p2a_atpase; PMR1, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q10320** (gdt1; SPAC17G8.08c, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q9P7Q0** (gdt1; SPAC186.05c, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).

## Decoys with verified: false

None.

## Not verified for every row of this pathway

- No abstract was read to set a `verified` flag. The flag rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. No HMM was built and no search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
