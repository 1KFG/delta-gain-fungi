# Unverified items: pathway `heavy_metal_detox`

- Source: `pathways/heavy_metal_detox.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 15 total, 0 verified, 15 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| phytochelatin_synthase | Q10075 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 10368185 |
| phytochelatin_synthase | Q9S7Z3 | Arabidopsis thaliana | 17253989 |
| phytochelatin_synthase | A5JYS0 | Caenorhabditis elegans | 11313333 |
| phytochelatin_synthase | Q9SWW5 | Triticum aestivum | 10369673 |
| hmt1_abcb | Q02592 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| hmt1_abcb | G5EFD4 | Caenorhabditis elegans | 15840570 |
| ycf1_abcc | P39109 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8626454 |
| ycf1_abcc | P14772 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 10790694 |
| ycf1_abcc | Q10185 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 16849797 |
| ycf1_abcc | Q9P7V2 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 16849797 |
| pca1_cd_atpase | P38360 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 10743563 |
| arr2_arsenate_reductase | Q06597 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9234670 |
| acr3_arsenite_efflux | Q06598 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9374482 |
| acr3_arsenite_efflux | Q8NQC8 | Corynebacterium glutamicum (strain ATCC 13032 / DSM 20300 / JCM 1318 / BCRC 11384 / CCUG 27702 / LMG 3730 / NBRC 12168 / NCIMB 10025 / NRRL B-2784 / 534) | 19494117 |
| acr3_arsenite_efflux | A6TP80 | Alkaliphilus metalliredigens (strain QYMF) | 19494117 |

## Refs missing an accession or a PMID

- hmt1_abcb: accession=Q02592, pmid=-

## Steps with no verified ref

- phytochelatin_synthase (optional=true)
- hmt1_abcb (optional=true)
- ycf1_abcc (optional=true)
- pca1_cd_atpase (optional=true)
- arr2_arsenate_reductase (optional=true)
- acr3_arsenite_efflux (optional=true)

## References with uniprot_checked: false (machine rule not met; written by build.py, 2026-11-26)

- **Q02592** (hmt1_abcb; hmt1, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).

## Decoys with uniprot_checked: false

- **Q75QK1** (phytochelatin_synthase): unreviewed entry.

## The two flags

- `uniprot_checked: true` (machine rule, no paper read): 14 of 15 references; 11 of 12 decoys.
- `verified: true` (abstract read by the curation agent, 2026-11-26): 0 of 15 references; 0 decoys.
- The listing at the top of this file counts `verified` only, so it lists nearly every reference. That is the intended reading: a person has not read the papers.

## Not verified for every row of this pathway

- No abstract was read to set a `uniprot_checked` flag. It rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. Step HMMs and step 2 scores were made 2026-11-26 (results/, git-ignored); no genome search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
