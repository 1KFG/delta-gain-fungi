# Unverified items: pathway `metallothionein`

- Source: `pathways/metallothionein.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 11 total, 0 verified, 11 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| mt_type8 | P02807 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | - |
| mt_type8 | P04358 | Agaricus bisporus | - |
| mt_type8 | Q00369 | Colletotrichum gloeosporioides | - |
| mt_type8 | Q99334 | Colletotrichum gloeosporioides | - |
| mt_type8 | P84865 | Neonectria lugdunensis | 15939401 |
| mt_type11_yarrowia | P41927 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| mt_type11_yarrowia | P41928 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| mt_type11_yarrowia | Q9HFD0 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| mt_type11_yarrowia | Q9HFC9 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| mt_cmt_cryptococcus | J9VXB3 | Cryptococcus neoformans (strain H99 / ATCC 208821 / CBS 10515 / FGSC 9487) | 23498952 |
| mt_cmt_cryptococcus | J9VL95 | Cryptococcus neoformans (strain H99 / ATCC 208821 / CBS 10515 / FGSC 9487) | 23498952 |

## Refs missing an accession or a PMID

- mt_type8: accession=P02807, pmid=-
- mt_type8: accession=P04358, pmid=-
- mt_type8: accession=Q00369, pmid=-
- mt_type8: accession=Q99334, pmid=-
- mt_type11_yarrowia: accession=P41927, pmid=-
- mt_type11_yarrowia: accession=P41928, pmid=-
- mt_type11_yarrowia: accession=Q9HFD0, pmid=-
- mt_type11_yarrowia: accession=Q9HFC9, pmid=-

## Steps with no verified ref

- mt_type8 (optional=true)
- mt_type11_yarrowia (optional=true)
- mt_cmt_cryptococcus (optional=true)

## References with uniprot_checked: false (machine rule not met; written by build.py, 2026-11-26)

- **P02807** (mt_type8; cmt, Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P04358** (mt_type8; P04358_metallothionein_Abisp, Agaricus bisporus): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q00369** (mt_type8; CAP5, Colletotrichum gloeosporioides): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q99334** (mt_type8; CAP3, Colletotrichum gloeosporioides): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P41927** (mt_type11_yarrowia; MTP1, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P41928** (mt_type11_yarrowia; MTP2, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q9HFD0** (mt_type11_yarrowia; MTP3, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q9HFC9** (mt_type11_yarrowia; MTP4, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).

## Decoys with uniprot_checked: false

None.

## The two flags

- `uniprot_checked: true` (machine rule, no paper read): 3 of 11 references; 0 of 0 decoys.
- `verified: true` (abstract read by the curation agent, 2026-11-26): 0 of 11 references; 0 decoys.
- The listing at the top of this file counts `verified` only, so it lists nearly every reference. That is the intended reading: a person has not read the papers.

## Not verified for every row of this pathway

- No abstract was read to set a `uniprot_checked` flag. It rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. Step HMMs and step 2 scores were made 2026-11-26 (results/, git-ignored); no genome search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
