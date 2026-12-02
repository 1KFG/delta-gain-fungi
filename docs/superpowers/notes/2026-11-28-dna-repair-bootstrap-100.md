---
title: "DNA repair placement: 100 NNI replicates for the four trees with label-changing steps"
subtitle: "PROVISIONAL. 50 replicates added with new seeds. The 80% rule is unchanged. No label changes."
date: 2026-11-28
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. MEASURED = read from a file named here. UNVERIFIED = not checked.
- Only 4 of the 18 trees got more replicates: `snf2` (rdh54), `sf2hel` (fancm), `chek` (chek1), `mgmt_atl` (atl, mgmt). The other 14 trees keep 50 replicates.
- Method is the same as in the rebuild note: `raxml-ng --bootstrap --opt-topology nni`, LG+G4, alignment `ref_set.trim.afa`. The new replicates use seeds 2001 to 2010 (10 tasks of 5 replicates). The first 50 used seeds 1001 to 1010. The first 50 are not changed.
- The label rule is not changed: `target` needs the target in at least 80% of the replicate trees. The other rules are not changed.
- A bootstrap frequency is the fraction of replicate trees where the rule gives a target. It is not a probability that the label is correct. With 100 trees the binomial standard error near 0.75 is about 0.04 (calculated, not measured).
:::

## 1. Step to tree (MEASURED, `step_labels.PROVISIONAL.tsv` column `tree`)

| Step | Tree |
|---|---|
| rdh54 | snf2 |
| fancm | sf2hel |
| chek1 | chek |
| atl, mgmt | mgmt_atl |

## 2. What was run (MEASURED)

- Script: `curation_scripts/dna_repair_placement/dr_boot_more.sh` (40 SLURM tasks, partition intel, 1 CPU, 4 GB each; SLURM job ids 32538436 to 32538439).
- Output: `results/step5/dna_repair_v3/<tree>/bootstrap_nni_b2/`. The 100 trees are joined in `bootstrap_nni100/all.bootstraps` by `dr_stab100.sh`. That script also runs `raxml-ng --support` (FBP, TBE) and the stability tool.
- Sum of the task times of the 40 new tasks: 16,839 s (4.7 h of 1 CPU). The tasks waited for a long time on `AssocGrpCpuLimit`.
- Summary: `dr_summary.py` (new variables `DR_BS_MAP`, `DR_OUT_SUFFIX`; defaults unchanged) gives `b100_step_calls.PROVISIONAL.tsv`. `dr_bootstrap100_compare.py` gives `bootstrap100_vs_50.PROVISIONAL.tsv` and `step_labels.b100.PROVISIONAL.tsv`. For the 14 trees not rerun, the new summary file matches the old one in the columns I compared (columns 1-14 and 18-20: no difference).

## 3. Old (50) against new (100), per step (MEASURED, `bootstrap100_vs_50.PROVISIONAL.tsv`)

"Added 50" = replicates 51 to 100 alone.

| Tree | Step | Target in 50 trees (old) | Added 50 | Target in 100 trees (new) | Label old | Label new |
|---|---|---|---|---|---|---|
| snf2 | csb | 50/50 (1.00) | 50/50 | 100/100 (1.00) | target | target |
| snf2 | rad16_ggr | 50/50 (1.00) | 47/50 | 97/100 (0.97) | target | target |
| snf2 | rad5 | 48/50 (0.96) | 48/50 | 96/100 (0.96) | target | target |
| snf2 | rad54 | 50/50 (1.00) | 50/50 | 100/100 (1.00) | target | target |
| snf2 | **rdh54** | 32/50 (0.64) | 28/50 | **60/100 (0.60)** | family present | family present |
| sf2hel | blm | 50/50 (1.00) | 50/50 | 100/100 (1.00) | target | target |
| sf2hel | **fancm** | 38/50 (0.76) | 36/50 | **74/100 (0.74)** | family present | family present |
| sf2hel | xpb | 50/50 (1.00) | 50/50 | 100/100 (1.00) | target | target |
| sf2hel | xpd | 50/50 (1.00) | 50/50 | 100/100 (1.00) | target | target |
| chek | **chek1** | 38/50 (0.76) | 38/50 | **76/100 (0.76)** | family present | family present |
| chek | chek2 | 25/50 (0.50) | 27/50 | 52/100 (0.52) | family present (no clade in the best tree) | family present |
| chek | dun1 | 50/50 (1.00) | 50/50 | 100/100 (1.00) | target (flag) | target (flag) |
| mgmt_atl | atl | 50/50 (1.00) | 50/50 | 100/100 (1.00) | target | target |
| mgmt_atl | mgmt | 50/50 (1.00) | 50/50 | 100/100 (1.00) | target | target |

Reading:

- No label changes. rdh54, fancm and chek1 stay "family present": all three are below 0.80 with 100 replicates (0.60, 0.74, 0.76).
- atl and mgmt: target in 100 of 100 trees, as in 50 of 50. They stay "target". The stability measure does not test the overlap rule (D) or the 90% rule; those use the best tree and the placements, which did not change.
- The label for chek2 comes from "no target in the best tree" and not from the frequency.
- dun1 keeps its flag (median Jaccard below 0.5).
- The two measures differ: for rdh54 the target leaf set equals the best-tree target in 37 of 100 trees (the label rule uses the first measure).
- UNVERIFIED: whether more replicates (for example 1,000) would move fancm (0.74) or chek1 (0.76) across 0.80. The values of the second batch alone (0.72, 0.76) are close to the first (0.76, 0.76). I did not test this.

## 4. Decoys of `alkb` (owner decision b)

The two viral decoys Q5UQK2 (uncharacterized mimivirus protein R406) and B1PS76 (RdRp-helicase polyprotein of Lolium latent virus) stay in the decoy set. They are of doubtful value (UNVERIFIED). No check of their alignment quality or of their AlkB-type function was made. The same remark is in `2026-11-28-dna-repair-18-steps-uniprot-decoys.md`.

## 5. 14 steps without usable decoys (owner decision c)

The 14 steps of the UniProt decoy note keep "family present". The reason in `step_labels.b100.PROVISIONAL.tsv` is "no usable decoys under the accepted rule (>=10 bits, >=0.5 HMM coverage, min 2)". Steps: apex2, endo4, tdp1, uvde, rad18, rad1, rad17, rpa1, topbp1, xpc, rad23, rad7_ggr, mre11, rad50. The old file `step_labels.PROVISIONAL.tsv` is kept unchanged.

Seven more steps in the file are "HMM hit only; no tree" from the 27-step work (mpg, rev7, rev3, rfx, timeless, tipin, xpa). I did not change their reason text, because they are not among the 14.

## 6. Not done here

- The other 14 trees have 50 replicates.
- No replicates beyond 100; no change of any rule.
- No check of the effect of the second batch on TBE values of the target edges (the files `support_bootstrap_nni100.*` exist; I did not tabulate them).
