---
title: "Rules for the companion PKS KS+KS_C tree (written before any tree)"
subtitle: "Root rule, outgroup selection, cut, target and stability rules (PROVISIONAL)"
date: 2026-11-29
---

::: {.callout-important}
## Status

- Owner decision 2026-11-29: build the companion KS+KS_C tree (option 1 of `2026-11-29-pks-outgroup-proposal.md`). The full-length 0.8 tree stays as a record.
- This file is committed before any alignment, tree or placement of the KS+KS_C set exists. Commit 1 holds the rules. Commit 2 adds the outgroup selection (UniProt result), still before any tree.
- All results are PROVISIONAL (`pathways/melanin_dhn.yaml` has `verified: false`).
- Labels: MEASURED = read from a file or tool output. PROPOSED = a choice made here. UNVERIFIED = not checked.
:::

## 1. Outgroup rule

- The outgroup is fungal highly reducing PKS (HR-PKS): LovB Q0C8M3 (local sequence, `pks_joint/inputs/screen_input.faa`) plus at most 5 more reviewed (Swiss-Prot) fungal HR-PKS.
- UniProt query (PROPOSED, fixed before it is run; the REST search `https://rest.uniprot.org/uniprotkb/search`, `format=tsv`):

```
(reviewed:true) AND (taxonomy_id:4751) AND (xref:pfam-PF00109) AND (fragment:false) AND (protein_name:"highly reducing polyketide synthase")
```

  Taxonomy 4751 is Fungi. The query was first run once on 2026-11-29 to test the connection. That run gave 96 hits (header `x-total-results`, UniProt release 2026_04, 04-November-2026). The query string was not changed after that run. The full list is saved in the result files (commit 2).
- Order (PROPOSED, deterministic): UniProt annotation score, highest first; ties by accession in ASCII order. Q0C8M3 is removed from the list if present (it is the first outgroup already).
- Take the first 5 of the ordered list that pass the KS check below.
- KS check, with the margin stated first (PROPOSED): run `hmmsearch` (HMMER 3.4, E-value 1e-5) with Pfam 34.0 PF00109.28 (KS) and PF02801.24 (KS_C) from `/bigdata/stajichlab/cassande/seagrass/AMF/Pfam-A.34.0.hmm`. A candidate fails if it has no KS hit, or no KS_C hit after the KS hit, or a best KS bit score below **167.3 bits**. 167.3 = 217.3 minus 50. The value 217.3 is the lowest KS score of the four NR-PKS references (P79068, Q9Y7A7, Q4WZA8, A2QUI2; proposal section 3, MEASURED). The margin of 50 bits is a choice. It is not derived from data. A failing candidate is skipped and the next one in the order is taken. Every skip is listed with its score.
- Known limit: the first 5 by this rule can be close paralogs or from one genus. The rule does not add a diversity filter. This is stated as a limit and is not corrected.

## 2. Root rule

- A tree has a supported root when the HR-PKS leaves (LovB plus the selected ones) form one clade in the best unrooted tree AND in at least 80% of the NNI bootstrap trees (at least 80 of 100). "Form one clade" means: one bipartition side of the tree holds exactly the HR-PKS leaves and no other leaf.
- Otherwise the result is "no root supported". The tree stays unrooted, and the target boundary is reported on the unrooted tree.
- If the root is supported, the tree is drawn rooted on the HR-PKS side. The target sets do not change with the root: the target rule below uses bipartition sides, which do not depend on a root.
- The result is reported for the best tree and for the bootstrap frequency. The count is not tuned after the fact.

## 3. Target definition (same as the full-length tree)

- Code rule (read from `bin/step5_joint.py`, `define_joint_targets`, and `bin/step5_single_ref_clades.py`, `largest_free_side`): the target of a step is the **largest** tree side that holds all references of the step and no decoy of the step (decoy scope per step), no outgroup, no named leaf and no reference of another step.
- Note on a wording difference (MEASURED from code): the instruction for this task says "smallest clade holding the references". The code uses the largest side bounded by labelled leaves. The smallest side holding the references is only reported as a second number (`smallest_side_with_refs_size` in `clade_report.json`). This work uses the code rule so that the two trees can be compared. This is an owner point if the wording was meant.
- Outgroup leaves bound the target like decoys. They are added to the excluded set by the existing code.
- Decoy scope per step (owner decision 2026-11-24): the decoy files `refs/melanin_dhn/decoys/<step>.faa`.

## 4. Stability rule and label (same as for the other trees)

A step is `target` when all three hold:

1. The target holds at most 90% of the tree leaves.
2. The target of the best tree exists with the identical leaf set in at least 80% of the bootstrap trees. The exact-same-leaf-set count is used (`n_exact_same_target`). The count of trees with any target is also reported.
3. At least 50% of the step's proteins (rows with a score for the step in `pks_scores.tsv`) hit no other step of the tree (`n_steps_hit` equal to 1).

Otherwise the label is `family present`. A flag `unstable_leaf_set` is added when the median Jaccard index of the replicate targets with the best-tree target is below 0.5. The label stays. The script of the same rule on other trees is `curation_scripts/ros_metal_placement/label_rule.py` in the `wt_rm_place` worktree (read only).

## 5. Cut, sampling and placement (fixed here, for traceability)

- Cut region (PROPOSED): from the first PF00109 KS envelope start to the last PF02801 KS_C envelope end of the protein (hmmsearch with `-E 1e-5 --domE 1e-5`), plus a flank of 20 residues on each side (the value `PAD_DEFAULT = 20` of the full-length cut), clamped to the protein ends. If a protein has more than one KS hit, the number of such proteins is reported and the cut length is checked. No protein is dropped for this reason before the check is reported.
- Leaves: the 532 representatives of the 0.8 joint tree (`pks_joint_id0.8/rep_ids.txt`), the 4 references, 5 decoys, 18 named leaves of the full-length 0.8 tree, plus the outgroups. No new clustering is run. The clusters were made on the full-length domains at identity 0.8, coverage 0.8. The draw did not act (`reps_summary.json`: `capped` false, 532 of 532 selected), so the draw does not depend on the cut.
- Alignment: mafft `--auto`, clipkit `smart-gap` (same as the other trees). Tree: raxml-ng 2.0.4, LG+G4, `--tree pars{2}`, seed 1 (same as the full-length run). Bootstrap: 100 NNI replicates (`--opt-topology nni`).
- Placement: all 9,374 candidate domains cut the same way, epa-ng 0.3.8 with `--filter-acc-lwr 0.999 --filter-max 10000`. The protein sequences come from the search protein files named in `results/search/melanin_myco_full/searched.chunk*.tsv` (column `proteins_path`), not from `seqdb`.

## 6. Outgroup selection result (added in commit 2, before any tree; MEASURED)

- Query run on 2026-11-29 (UniProt release 2026_04, 04-November-2026): 96 hits (`x-total-results`; 96 sequences in the FASTA). The query string is the one in section 1, unchanged. Q0C8M3 is not among the 96.
- hmmsearch (HMMER 3.4, `-E 1e-5 --domE 1e-5`, Pfam 34.0 PF00109.28 and PF02801.24) on the 96 sequences plus LovB. All 97 have a KS hit and a KS_C hit after it. LovB: best KS score 250.0, KS_C 104.7, cut 8 to 396 (before the flank).
- The first 5 of the ordered list (annotation score descending, then accession) all pass the KS check (the lowest KS score among them is 201.8, against the limit 167.3). No candidate was skipped. Taken:

| Rank | Accession | Annotation score | Organism | Length | Best KS score | Best KS_C score |
|---|---|---|---|---|---|---|
| 1 | A0A1R3RGK0 | 5.0 | Aspergillus carbonarius (otaA) | 2541 | 204.5 | 121.1 |
| 2 | A2R6H1 | 5.0 | Aspergillus niger (otaA) | 2550 | 201.8 | 116.3 |
| 3 | A0A017SEX7 | 4.0 | Aspergillus ruber (fogA) | 2403 | 210.6 | 118.2 |
| 4 | A0A098D8A0 | 4.0 | Fusarium graminearum (ZEA2) | 2352 | 243.3 | 123.0 |
| 5 | A0A0A2JW91 | 4.0 | Penicillium expansum (cnsI) | 2363 | 253.6 | 97.8 |

- Reason: they are the first 5 under the stated order. Ranks 1 and 2 are the same gene in two Aspergillus species (otaA). So the outgroup is not 6 independent lineages. This limit was stated in section 1.
- Files: `results/step5/melanin_dhn/pks_ks/outgroup/` (`uniprot_hits.tsv`, `outgroup_selection.tsv`, `outgroup_ids.txt`, `og_domtbl.txt`). Scripts: `analysis/pathway_census/curation_scripts/melanin_pks_ks/`.
