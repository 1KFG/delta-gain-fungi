# Unverified items: pathway `zinc`

- Source: `pathways/zinc.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 12 total, 0 verified, 12 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| zip_zrt_uptake | P32804 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8637895 |
| zip_zrt_uptake | Q12436 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 8798516 |
| zip_zrt_uptake | O94639 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 18637840 |
| zip_zrt_uptake | A0A1D8PMR6 | Candida albicans (strain SC5314 / ATCC MYA-2876) | 22761575 |
| cdf_zrc1 | P20107 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 11263974 |
| cdf_zrc1 | P32798 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 10856230 |
| cdf_zrc1 | O13918 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 18637840 |
| pra1_zincophore | P87020 | Candida albicans (strain SC5314 / ATCC MYA-2876) | 9440517 |
| pra1_zincophore | P79017 | Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293) | - |
| zng1 | P53729 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 35584675 |
| zng1 | O74310 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| zng1 | Q8VEH6 | Mus musculus | 35584702 |

## Refs missing an accession or a PMID

- pra1_zincophore: accession=P79017, pmid=-
- zng1: accession=O74310, pmid=-

## Steps with no verified ref

- zip_zrt_uptake (optional=true)
- cdf_zrc1 (optional=true)
- pra1_zincophore (optional=true)
- zng1 (optional=true)

## References with uniprot_checked: false (machine rule not met; written by build.py, 2026-11-26)

- **P79017** (pra1_zincophore; AFUA_4G09580, Aspergillus fumigatus (strain ATCC MYA-4609 / CBS 101355 / FGSC A1100 / Af293)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **O74310** (zng1; zng1, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).

## Decoys with uniprot_checked: false

None.

## The two flags

- `uniprot_checked: true` (machine rule, no paper read): 10 of 12 references; 9 of 9 decoys.
- `verified: true` (abstract read by the curation agent, 2026-11-26): 0 of 12 references; 0 decoys.
- The listing at the top of this file counts `verified` only, so it lists nearly every reference. That is the intended reading: a person has not read the papers.

## Not verified for every row of this pathway

- No abstract was read to set a `uniprot_checked` flag. It rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. Step HMMs and step 2 scores were made 2026-11-26 (results/, git-ignored); no genome search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
