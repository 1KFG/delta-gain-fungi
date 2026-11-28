---
title: "DNA repair placement of the 27 single-family steps with curated decoys"
subtitle: "PROVISIONAL. 2 of 27 steps have enough alignable decoys and got a tree. 25 steps are labelled family present by HMM hit only."
date: 2026-11-27
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Labels: MEASURED = read from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked.
- Owner decision of 2026-11-27: use curated decoys as labelled bounding leaves where enough alignable decoys exist; group steps by overlapping Pfam domains; steps without enough decoys get "family present" by HMM hit only.
- "Enough" is PROPOSED here as at least 2 alignable decoys. An alignable decoy has a best domain of at least 10 bits on the step HMM that covers at least 0.5 of the HMM (union of domains, `filter_decoys_for_tree.py --coverage-mode union`). A kept decoy is cut to the domain. The best-single-domain mode keeps 5 decoys of 4 steps (rad6 4, rev7 1); the union mode adds polx 2 and rev3 1.
- Extraction reads the protein file the search used (`2026-11-27-dna-repair-extraction-fix-before-after.md`). The first try of these trees used the seqdb extraction and was discarded (record: `results/step5/dna_repair_oldextract_newtrees/`).
- A target is a tree region. It is not an ortholog set.
:::

## 1. Grouping (stated before the run)

Pfam ids shared by the references of two of the 27 steps (`step_design.tsv`, `pfam_common`): one id only, PF00533 (BRCT) in `topbp1` and `parp`. The `parp` HMM covers the PARP catalytic domain, not the BRCT domains, so the two steps are not alignable on one tree. **No two of the 27 steps share an alignable domain, so no joint tree was built.** Each tree has one step. The sibling steps already placed (for example `rev1` BRCT, `lig4` BRCT) were not added.

## 2. Decoy screen of all 27 steps (MEASURED, `dna_repair2/decoy_screen.union_mode.PROVISIONAL.tsv`, `steps27_treatment.PROVISIONAL.tsv`)

| Step | Rows | Genomes with a row | Decoys listed | Alignable | Treatment |
|---|---|---|---|---|---|
| rad6 | 22,714 | 21,876 (93.6%) | 4 | 4 | decoy tree |
| polx | 37,443 | 19,964 (85.4%) | 4 | 2 | decoy tree |
| rev7 | 43,722 | 22,695 (97.1%) | 1 | 1 | family present (1 of 1 alignable, need 2) |
| rev3 | 21,621 | 21,130 (90.4%) | 3 | 1 | family present (1 of 3 alignable, need 2) |
| apex2 | 22,122 | 21,423 (91.6%) | 4 | 0 | family present |
| endo4 | 20,726 | 20,206 (86.4%) | 2 | 0 | family present |
| tdp1 | 27,735 | 20,120 (86.1%) | 1 | 0 | family present |
| alkb | 11,516 | 11,044 (47.2%) | 5 | 0 | family present |
| uvde | 14,990 | 14,314 (61.2%) | 2 | 0 | family present |
| rad18 | 15,350 | 15,022 (64.3%) | 1 | 0 | family present |
| rad1 | 23,473 | 22,644 (96.9%) | 2 | 0 | family present |
| rad17 | 22,697 | 21,932 (93.8%) | 4 | 0 | family present |
| rpa1 | 20,102 | 19,525 (83.5%) | 2 | 0 | family present |
| topbp1 | 21,845 | 20,853 (89.2%) | 3 | 0 | family present |
| parp | 14,370 | 12,874 (55.1%) | 1 | 0 | family present |
| ddb1 | 14,442 | 13,804 (59.1%) | 3 | 0 | family present |
| xpc | 40,100 | 22,893 (97.9%) | 1 | 0 | family present |
| rad23 | 22,487 | 21,850 (93.5%) | 2 | 0 | family present |
| rad7_ggr | 17,400 | 16,915 (72.4%) | 2 | 0 | family present |
| csa | 43,210 | 20,834 (89.1%) | 2 | 0 | family present |
| mre11 | 22,179 | 21,618 (92.5%) | 2 | 0 | family present |
| rad50 | 22,064 | 21,577 (92.3%) | 4 | 0 | family present |
| mpg | 23 | 18 (0.1%) | 0 | 0 | family present (no curated decoy) |
| rfx | 20,509 | 19,875 (85.0%) | 0 | 0 | family present (no curated decoy) |
| timeless | 22,931 | 22,211 (95.0%) | 0 | 0 | family present (no curated decoy) |
| tipin | 22,442 | 21,743 (93.0%) | 0 | 0 | family present (no curated decoy) |
| xpa | 22,723 | 22,112 (94.6%) | 0 | 0 | family present (no curated decoy) |

The per-decoy scores and HMM coverages of every step are in `results/step5/dna_repair2/decoys_<step>/screen.tsv`. For example `rev3`: P15436 (DNA polymerase delta catalytic subunit) scores 327.7 with best-domain coverage 0.471, so the best-domain mode drops it; the union mode keeps it. The other two `rev3` decoys score 67.4 (coverage 0.199) or have no hit. Of the 25 steps without a tree, 5 have no listed decoy, 2 (`rev7`, `rev3`) have 1 alignable decoy, and 18 have listed decoys of which none is alignable (best domain below 0.5 of the HMM, below 10 bits, or no hit at E 1000).

The 25 steps stay "family present" by HMM hit only. Their HMM rows are not a count of orthologs (step 4 note). 5 of them have no curated decoy at all.

## 3. Trees (MEASURED)

Same method as the 18 joint trees (cap 300, step-stratified, gappy 0.9, raxml-ng LG+G4 `pars{2}`, 50 NNI bootstrap replicates, epa-ng, `upo_place assign`, `assign_steps`). The decoys are the only labelled leaves besides the step references. Decoy scope: every decoy bounds the target.

| Item | rad6 (pilot) | polx |
|---|---|---|
| Rows, domains extracted, failures | 22,714, 22,714, 0 | 37,443, 37,443, 0 |
| Clusters at 0.5 identity | 2 | 922 |
| Leaves | 11 = 5 references + 4 decoys + 2 representatives | 304 = 2 references + 2 decoys + 300 representatives |
| Trim | 175 columns | 400 columns |
| Decoys used | P15731 (UBC4), P52490 (UBC13), P14682 (CDC34), P21734 (UBC1), all *S. cerevisiae* E2 enzymes; reason in `provenance.tsv`: other UBC-family E2 enzymes (UniProt names) | P06746 (human DNA polymerase beta), P04053 (terminal deoxynucleotidyltransferase); reason (from the protein names, UNVERIFIED): other family X polymerases; best-domain coverage 0.542 and 0.521 |
| Extraction | 22 min 39 s (4 CPUs, 20 jobs at once) | 21 min 43 s |
| Prepare job | 14 s | 16 min 33 s |
| Placement | 1 min 11 s (8 CPUs) | not run (no clade) |

**rad6 result (MEASURED).** The references are isolated. The target has 7 leaves of 11 (5 references, 2 representatives); the other side is the 4 decoys. All 22,714 rows (100%) are placed in the target, in 21,876 genomes (93.6% of 23,376). The target is exclusive by definition (one step). The target exists in 50 of 50 NNI trees; the leaf set is identical in 50 of 50; FBP 100, TBE 1.00 on the target edge. Label: **target**. Usable: yes, with a limit. The domains of the 22,714 proteins form only 2 clusters at 0.5 identity, so the tree holds 2 representatives. The result says that the rad6-HMM hits are closer to the Rad6 references than to the four UBC decoys. It does not separate subfamilies inside the hits. The first run, with domains from seqdb, gave 74 clusters and a 79-leaf target (record folder); the difference comes from the wrong sequences.

**polx result (MEASURED).** The references are not isolated: the smallest side that holds the two references also holds the decoys P04053 and P06746 (smallest side 252 of 304 leaves; `clade_report.json`). The rule gives no target. The job exit code is 3 (a result, not a failure). Label: **family present**. Usable: no. Stability and placement were not run. Reading (UNVERIFIED): the polX references and the two decoys do not form separate clades on a 400-column alignment.

## 4. Per-step report for the 27 steps

| Step | Treatment | Decoys used (ids) | Target leaves | Share of rows in target | Exclusive share | Stability (NNI) | Usable |
|---|---|---|---|---|---|---|---|
| rad6 | tree with 4 decoys | P15731, P52490, P14682, P21734 (other UBC E2s) | 7 of 11 | 22,714 of 22,714 (100%) | 100% (single step) | 50/50, Jaccard 1.00, TBE 1.00 | yes, weak sampling (2 clusters) |
| polx | tree with 2 decoys | P06746, P04053 (other family X polymerases) | none (no clade) | n/a | n/a | n/a | no |
| rev7 | HMM hit only | none (1 alignable decoy P40958, need 2) | n/a | n/a | n/a | n/a | no |
| rev3 | HMM hit only | none (1 alignable decoy P15436, need 2) | n/a | n/a | n/a | n/a | no |
| 23 other steps | HMM hit only | none (0 alignable or none listed) | n/a | n/a | n/a | n/a | no |

The 23 other steps: apex2, endo4, tdp1, alkb, uvde, rad18, rad1, rad17, rpa1, topbp1, parp, ddb1, xpc, rad23, rad7_ggr, csa, mre11, rad50, mpg, rfx, timeless, tipin, xpa. The 5 with no listed decoy are mpg, rfx, timeless, tipin and xpa.

## 5. Open owner decisions

1. Whether 2 alignable decoys is the right minimum. With 1 decoy `rev7` and `rev3` would get a tree whose target is bounded at one leaf only (PROPOSED not to).
2. Whether to relax the alignability rule (coverage 0.5 of the HMM) for steps whose decoys cover less than 0.5 of the HMM (for example `rev3` P15436, coverage 0.471). A lower threshold gives a tree with a weaker alignment.
3. Whether the 25 steps get decoys from other sources (UniProt family fetch as in the ROS and metal runs). That needs a new reference search, which the owner excluded for now.

## 6. Failures

- The first `rad6` and `polx` trees used the seqdb extraction. They were stopped and moved to `results/step5/dna_repair_oldextract_newtrees/` before the extraction fix, and rebuilt.
- `polx`: the prepare job exit code 3 (no clade). Not a job error.

## 7. Update 2026-11-28

The 18 steps with listed decoys but none alignable were searched for new UniProt decoys: see `2026-11-28-dna-repair-18-steps-uniprot-decoys.md`. Result: 4 more trees (alkb, parp, ddb1, csa), no usable target. All 18 steps stay "family present". The rad6 and polx results above are unchanged.
