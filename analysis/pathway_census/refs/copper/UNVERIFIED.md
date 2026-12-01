# Unverified items: pathway `copper`

- Source: `pathways/copper.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 21 total, 0 verified, 21 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| ctr_transporter | P49573 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 7929270 |
| ctr_transporter | Q06686 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | - |
| ctr_transporter | P38865 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 15494390 |
| ctr_transporter | O94722 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| ctr_transporter | Q9P7F9 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 11274192 |
| ctr_transporter | Q4WHY8 | Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293) | 25281782 |
| ctr_transporter | Q59NP1 | Candida albicans (strain SC5314 / ATCC MYA-2876) | 12777486 |
| ctr_transporter | J9VLN4 | Cryptococcus neoformans (strain H99 / ATCC 208821 / CBS 10515 / FGSC 9487) | 23033470 |
| ctr_transporter | J9VX37 | Cryptococcus neoformans (strain H99 / ATCC 208821 / CBS 10515 / FGSC 9487) | 21819456 |
| cu_atpase_p1b | P38995 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 7708696 |
| cu_atpase_p1b | O59666 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| cu_atpase_p1b | Q4WQF3 | Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293) | 24123270 |
| cu_atpase_p1b | Q4WYE4 | Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293) | 28467895 |
| atx1 | P38636 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 7731983 |
| atx1 | O74735 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| atx1 | Q4WTL5 | Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293) | 34468270 |
| ccs1 | P40202 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 9295278 |
| ccs1 | Q10357 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 15107426 |
| ccs1 | Q6FU61 | Candida glabrata (strain ATCC 2001 / BCRC 20586 / JCM 3761 / NBRC 0622 / NRRL Y-65 / CBS 138) | - |
| ccs1 | Q6BZU2 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| ccs1 | Q4X1K0 | Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293) | 34468270 |

## Refs missing an accession or a PMID

- ctr_transporter: accession=Q06686, pmid=-
- ctr_transporter: accession=O94722, pmid=-
- cu_atpase_p1b: accession=O59666, pmid=-
- atx1: accession=O74735, pmid=-
- ccs1: accession=Q6FU61, pmid=-
- ccs1: accession=Q6BZU2, pmid=-

## Steps with no verified ref

- ctr_transporter (optional=true)
- cu_atpase_p1b (optional=true)
- atx1 (optional=true)
- ccs1 (optional=true)

## References with uniprot_checked: false (machine rule not met; written by build.py, 2026-11-26)

- **Q06686** (ctr_transporter; CTR3, Saccharomyces cerevisiae (strain ATCC 204508 / S288c)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **O94722** (ctr_transporter; ctr4, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **O59666** (cu_atpase_p1b; ccc2, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **O74735** (atx1; atx1, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q6FU61** (ccs1; CCS1, Candida glabrata (strain ATCC 2001 / BCRC 20586 / JCM 3761 / NBRC 0622 / NRRL Y-65 / CBS 138)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q6BZU2** (ccs1; CCS1, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).

## Decoys with uniprot_checked: false

None.

## The two flags

- `uniprot_checked: true` (machine rule, no paper read): 15 of 21 references; 8 of 8 decoys.
- `verified: true` (abstract read by the curation agent, 2026-11-26): 0 of 21 references; 0 decoys.
- The listing at the top of this file counts `verified` only, so it lists nearly every reference. That is the intended reading: a person has not read the papers.

## Not verified for every row of this pathway

- No abstract was read to set a `uniprot_checked` flag. It rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. Step HMMs and step 2 scores were made 2026-11-26 (results/, git-ignored); no genome search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
