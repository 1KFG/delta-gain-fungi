---
title: "Check for non-Ascomycota references for SOD, CCS1 and P1B steps"
subtitle: "Owner decision 4a of 2026-11-27. Result: no reference can be added under the machine rule. PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = from a UniProt response of 2026-11-27 (rest.uniprot.org); UNVERIFIED = not checked. PROVISIONAL.
- Rule (owner): reviewed UniProt entries of Basidiomycota (taxonomy 5204), Mucoromycota (1913637) or Chytridiomycota (4761) with an experimental evidence code (ECO:0000269) on the function, catalytic activity or phenotype text, in the `uniprot_checked` sense. `verified` stays false. No agent-read abstract counts.
- **No new reference was added. No step HMM, step 2 score or `min_score` changed. No search was re-run.** There is nothing to keep side by side.
- The search is limited to the three phyla named by the owner and to the families of the steps (Pfam PF00080 for SOD, PF00122 plus an ATPase name for P1B, CCS names and the genes CCS1 and LYS7). Entries that carry no Pfam cross-reference or a different name were not searched (UNVERIFIED).
:::

## Result (MEASURED)

| Family | Basidiomycota | Mucoromycota | Chytridiomycota |
|---|---|---|---|
| Cu/Zn SOD (PF00080) | 2 reviewed: J9VLJ9 (C. neoformans SOD1; has ECO:0000269; **already a reference of `sod_cuzn`**), Q9C0N4 (C. gattii SOD1; evidence ECO:0000250 only = by similarity, does not qualify) | 0 reviewed | 0 reviewed |
| P1B-type ATPase (PF00122, ATPase names) | 1 reviewed: J9VQQ3 (C. neoformans PMC1, a calcium-transporting P2-type ATPase; not a P1B ATPase) | 0 | 0 |
| CCS (names, CCS1, LYS7) | 0 | 0 | 0 |
| `sod_cu_only` (PF00080) | no qualifying entry (the same two SODs; neither is a Cu-only SOD by name) | 0 | 0 |

So the only qualifying reviewed non-Ascomycota entry is J9VLJ9, which is in the reference set already. The Mucoromycota and Chytridiomycota picks of the ROS candidate table are unreviewed (REPORTED) and cannot be references.

## The five unverified ROS SOD picks against the `sod_cuzn` floor (MEASURED, `sod_joint/extra_picks/hmm_choice.tsv`)

The floor of `sod_cuzn` is 242.7 (lowest leave-one-out score). Scores on the `sod_cuzn` HMM: A0A0C9MSW7 (Mucoromycota) 212.1; A0A0L0HHV4 (Chytridiomycota) 145.2; A0A067M5C9 (Basidiomycota) 197.6; A0A0B7NQ85 (Mucoromycota) 155.8; A0A0L0HUG3 (Chytridiomycota) 148.5. All 5 are below the floor (5 of 5; gaps of 30.6 to 97.5 bits). None is a candidate. The floor did not change, so the result is the same as in the SOD note.

## Options for the owner (PROPOSED; not done)

1. Lower the `sod_cuzn` floor: the floor is set by the lowest leave-one-out score of the six Ascomycota and Cryptococcus references. A floor of about 145 would admit all five picks but needs a decoy check (the `sod_cu_only` references score 31 to 42 on this HMM, so the margin exists). Not tested.
2. Allow unreviewed entries as references. The rule of 2026-11-26 forbids it.
3. Add J9VQQ3 as a decoy of the P1B steps (a P2-type ATPase from a basidiomycete). It would have to pass the alignability screen, which the three yeast P2 decoys failed (coverage 0.12 to 0.35).
