# Unverified items: pathway `manganese_nickel_cobalt`

- Source: `pathways/manganese_nickel_cobalt.yaml`
- Pathway-level `verified`: **false**
- `validate()` errors: 0
- Refs: 6 total, 0 verified, 6 unverified.

## Refs with verified: false

| step | accession | species | pmid |
|---|---|---|---|
| nramp_smf | P38925 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 12923174 |
| nramp_smf | P38778 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 12923174 |
| nramp_smf | Q12078 | Saccharomyces cerevisiae (strain ATCC 204508 / S288c) | 10930410 |
| nramp_smf | Q10177 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 14723709 |
| nicot_nic1 | O74869 | Schizosaccharomyces pombe (strain 972 / ATCC 24843) | 10748059 |
| nicot_nic1 | J9VKM7 | Cryptococcus neoformans (strain H99 / ATCC 208821 / CBS 10515 / FGSC 9487) | 23653445 |

## Refs missing an accession or a PMID

None.

## Steps with no verified ref

- nramp_smf (optional=true)
- nicot_nic1 (optional=true)

## References with uniprot_checked: false (machine rule not met; written by build.py, 2026-11-26)

None.

## Decoys with uniprot_checked: false

None.

## The two flags

- `uniprot_checked: true` (machine rule, no paper read): 6 of 6 references; 1 of 1 decoys.
- `verified: true` (abstract read by the curation agent, 2026-11-26): 0 of 6 references; 0 decoys.
- The listing at the top of this file counts `verified` only, so it lists nearly every reference. That is the intended reading: a person has not read the papers.

## Not verified for every row of this pathway

- No abstract was read to set a `uniprot_checked` flag. It rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.
- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).
- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. Step HMMs and step 2 scores were made 2026-11-26 (results/, git-ignored); no genome search was run.
- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.
