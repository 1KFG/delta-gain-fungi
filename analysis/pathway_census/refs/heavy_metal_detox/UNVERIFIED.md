# Unverified items: pathway `heavy_metal_detox`

- Source: `pathways/heavy_metal_detox.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 18 total, 16 verified, 2 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| hmt1_abcb | Q02592 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | - |
| chromate_transporter_chr | Q7S816 | Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987) | - |

## Refs missing an accession or a PMID

- hmt1_abcb: accession=Q02592, pmid=-
- chromate_transporter_chr: accession=Q7S816, pmid=-

## Steps with no verified ref

None.

## Reasons (written by build.py, 2026-11-26)

- **Q02592** (hmt1_abcb; hmt1, Schizosaccharomyces pombe (strain 972 / ATCC 24843)): no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only).
- **Q7S816** (chromate_transporter_chr; NCU01055, Neurospora crassa (strain ATCC 24698 / 74-OR23-1A / CBS 708.71 / DSM 1257 / FGSC 987)): unreviewed entry.

## Decoys with verified: false

- **Q75QK1** (phytochelatin_synthase): unreviewed entry.

## Not verified for every row of this pathway

- No abstract was read to set a `verified` flag. The flag rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. No HMM was built and no search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
