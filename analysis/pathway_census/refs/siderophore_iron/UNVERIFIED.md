# Unverified items: pathway `siderophore_iron`

- Source: `pathways/siderophore_iron.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 94 total, 81 verified, 13 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| orn_n5_monooxygenase | Q9P7T0 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| nrps_ferrichrome_type | O43103 | Mycosarcoma maydis | - |
| ferric_reductase | Q04800 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| ferroxidase_fet3 | P43561 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | - |
| ferroxidase_fet3 | P78591 | Candida albicans | - |
| iron_permease_ftr1 | P40088 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | - |
| iron_permease_ftr1 | K7ND00 | Epichloe festucae (strain E2368) | - |
| fet4_low_affinity | P40988 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | - |
| vit_ccc1 | Q9P6J2 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| vit_ccc1 | D4B5N6 | Trichophyton mentagrophytes (strain ATCC MYA-4681 / CBS 112371) | - |
| ferritin | A0A068SE08 | Lichtheimia corymbifera JMRC:FSU:9682 | - |
| ferritin | A0AAD5EBB0 | Umbelopsis ramanniana AG | - |
| sre_gata_repressor | P40349 | Mycosarcoma maydis | - |

## Refs missing an accession or a PMID

- orn_n5_monooxygenase: accession=Q9P7T0, pmid=-
- nrps_ferrichrome_type: accession=O43103, pmid=-
- ferric_reductase: accession=Q04800, pmid=-
- ferroxidase_fet3: accession=P43561, pmid=-
- ferroxidase_fet3: accession=P78591, pmid=-
- iron_permease_ftr1: accession=P40088, pmid=-
- iron_permease_ftr1: accession=K7ND00, pmid=-
- fet4_low_affinity: accession=P40988, pmid=-
- vit_ccc1: accession=Q9P6J2, pmid=-
- vit_ccc1: accession=D4B5N6, pmid=-
- ferritin: accession=A0A068SE08, pmid=-
- ferritin: accession=A0AAD5EBB0, pmid=-
- sre_gata_repressor: accession=P40349, pmid=-

## Steps with no verified ref

None.

## Reasons (written by build.py, 2026-11-26)

- **Q9P7T0** (orn_n5_monooxygenase; sib2, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **O43103** (nrps_ferrichrome_type; SID2, Mycosarcoma maydis): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q04800** (ferric_reductase; frp1, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P43561** (ferroxidase_fet3; FET5, Saccharomyces cerevisiae (strain ATCC 204508 / S288c)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P78591** (ferroxidase_fet3; FET3, Candida albicans): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P40088** (iron_permease_ftr1; FTR1, Saccharomyces cerevisiae (strain ATCC 204508 / S288c)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **K7ND00** (iron_permease_ftr1; ftrA, Epichloe festucae (strain E2368)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P40988** (fet4_low_affinity; FET4, Saccharomyces cerevisiae (strain ATCC 204508 / S288c)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q9P6J2** (vit_ccc1; pcl1, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **D4B5N6** (vit_ccc1; cccA, Trichophyton mentagrophytes (strain ATCC MYA-4681 / CBS 112371)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **A0A068SE08** (ferritin; LCOR_11038.1, Lichtheimia corymbifera JMRC:FSU:9682): unreviewed entry.
- **A0AAD5EBB0** (ferritin; K450DRAFT_238793, Umbelopsis ramanniana AG): unreviewed entry.
- **P40349** (sre_gata_repressor; URBS1, Mycosarcoma maydis): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).

## Decoys with verified: false

None.

## Not verified for every row of this pathway

- No abstract was read to set a `verified` flag. The flag rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. No HMM was built and no search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
