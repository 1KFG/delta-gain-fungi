# Unverified items: pathway `metallothionein`

- Source: `pathways/metallothionein.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 17 total, 5 verified, 12 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| mt_type8 | P02807 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | - |
| mt_type8 | P04358 | Agaricus bisporus | - |
| mt_type8 | Q00369 | Colletotrichum gloeosporioides | - |
| mt_type8 | Q99334 | Colletotrichum gloeosporioides | - |
| mt_type9_cgla_mt1 | P15113 | Candida glabrata (strain ATCC 2001 / BCRC 20586 / JCM 3761 / NBRC 0622 / NRRL Y-65 / CBS 138) | - |
| mt_type10_cgla_mt2 | P15114 | Candida glabrata (strain ATCC 2001 / BCRC 20586 / JCM 3761 / NBRC 0622 / NRRL Y-65 / CBS 138) | - |
| mt_type11_yarrowia | P41927 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| mt_type11_yarrowia | P41928 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| mt_type11_yarrowia | Q9HFD0 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| mt_type11_yarrowia | Q9HFC9 | Yarrowia lipolytica (strain CLIB 122 / E 150) | - |
| mt_type12_cup1 | P0CX80 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | - |
| mt_type13_crs5 | P41902 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | - |

## Refs missing an accession or a PMID

- mt_type8: accession=P02807, pmid=-
- mt_type8: accession=P04358, pmid=-
- mt_type8: accession=Q00369, pmid=-
- mt_type8: accession=Q99334, pmid=-
- mt_type9_cgla_mt1: accession=P15113, pmid=-
- mt_type10_cgla_mt2: accession=P15114, pmid=-
- mt_type11_yarrowia: accession=P41927, pmid=-
- mt_type11_yarrowia: accession=P41928, pmid=-
- mt_type11_yarrowia: accession=Q9HFD0, pmid=-
- mt_type11_yarrowia: accession=Q9HFC9, pmid=-
- mt_type12_cup1: accession=P0CX80, pmid=-
- mt_type13_crs5: accession=P41902, pmid=-

## Steps with no verified ref

- mt_type9_cgla_mt1 (optional=true)
- mt_type10_cgla_mt2 (optional=true)
- mt_type11_yarrowia (optional=true)
- mt_type12_cup1 (optional=true)
- mt_type13_crs5 (optional=true)

## Reasons (written by build.py, 2026-11-26)

- **P02807** (mt_type8; cmt, Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P04358** (mt_type8; P04358_metallothionein_Abisp, Agaricus bisporus): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q00369** (mt_type8; CAP5, Colletotrichum gloeosporioides): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q99334** (mt_type8; CAP3, Colletotrichum gloeosporioides): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P15113** (mt_type9_cgla_mt1; MT-I, Candida glabrata (strain ATCC 2001 / BCRC 20586 / JCM 3761 / NBRC 0622 / NRRL Y-65 / CBS 138)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P15114** (mt_type10_cgla_mt2; MT-II, Candida glabrata (strain ATCC 2001 / BCRC 20586 / JCM 3761 / NBRC 0622 / NRRL Y-65 / CBS 138)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P41927** (mt_type11_yarrowia; MTP1, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P41928** (mt_type11_yarrowia; MTP2, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q9HFD0** (mt_type11_yarrowia; MTP3, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q9HFC9** (mt_type11_yarrowia; MTP4, Yarrowia lipolytica (strain CLIB 122 / E 150)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P0CX80** (mt_type12_cup1; CUP1-1, Saccharomyces cerevisiae (strain ATCC 204508 / S288c)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **P41902** (mt_type13_crs5; CRS5, Saccharomyces cerevisiae (strain ATCC 204508 / S288c)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).

## Decoys with verified: false

None.

## Not verified for every row of this pathway

- No abstract was read to set a `verified` flag. The flag rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. No HMM was built and no search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
