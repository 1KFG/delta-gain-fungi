---
title: "Companion PKS KS+KS_C tree: results"
subtitle: "KS+KS_C tree with a fungal HR-PKS outgroup against the full-length 0.8 tree (PROVISIONAL)"
date: 2026-11-29
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL (`pathways/melanin_dhn.yaml` has `verified: false`). Labels: MEASURED = read from a file or tool output in `analysis/pathway_census/results/step5/melanin_dhn/pks_ks/`. UNVERIFIED = not checked.
- The rules were committed before any tree: `2026-11-29-pks-ks-tree-rules.md` (commit 9797747 for the rules, 97cf944 for the outgroup selection).
- Bootstrap is NNI-only (100 replicates), as for the full-length tree. NNI trees are less optimised than standard trees. The effect on each frequency is UNVERIFIED.
- The tree has one best tree and one outgroup set (6 sequences, two of them the same gene, otaA, in two species). The root result may change with another outgroup set. Not tested.
- The target is a tree region bounded by labelled leaves. It is not an ortholog set.
- `reports/*/REPORT.md` was not edited.
:::

## 1. What was built

| Item | Value (MEASURED) |
|---|---|
| Cut | PF00109 KS first envelope start to PF02801 KS_C last envelope end, plus 20 residues each side. hmmsearch HMMER 3.4, `-E 1e-5 --domE 1e-5`, Pfam 34.0 |
| Cut length | 198 to 471 residues, median 420 (9,378 proteins cut, all candidates, labelled leaves and outgroups). 6 proteins have 2 KS hits (cut 234 to 471 residues); none is longer than 600 |
| Proteins with no KS hit | 29 of the 9,374 candidate proteins (all have `thn_synthase` as best step). They cannot be cut or placed on the KS tree. 6 of them are among the 532 representatives |
| Leaves | 559 = 526 representatives (532 minus 6 with no KS hit) + 4 references + 5 decoys + 18 named leaves + 6 outgroups. The full-length tree has 559 leaves too (532 representatives, no outgroup) |
| Representatives | the 532 of the 0.8 tree (`rep_ids.txt`); no new clustering. The draw did not act (`capped` false), so it does not depend on the cut |
| Outgroups | LovB Q0C8M3, A0A1R3RGK0, A2R6H1, A0A017SEX7, A0A098D8A0, A0A0A2JW91 (query in the rules note; 96 hits; none skipped) |
| Alignment | mafft 7.505 `--auto`; clipkit 1.3.0 `smart-gap`: 497 columns kept, 109 trimmed (17.987%), 493 patterns. The full-length tree has 4,118 columns |
| Tree | raxml-ng 2.0.4, LG+G4, `--tree pars{2}`, seed 1, 2 workers x 2 threads (as the full-length run). Log-likelihood -114,791.53, alpha 0.615 |
| Bootstrap | 100 NNI replicates (`--opt-topology nni`), 4 array tasks x 25 replicates, 1 thread each |
| Placement | all 9,345 cut candidate domains, epa-ng 0.3.8 `--filter-acc-lwr 0.999 --filter-max 10000`; sequences from the search protein files (`searched.chunk*.tsv`, search `melanin_myco_full`), 0 of 9,374 missing; assign by `slurm/step5_place_joint.sbatch` (same script as the full-length run) |

Times (MEASURED): protein fetch 29 min (reads 8,374 gzip files); hmmsearch of 9,407 sequences 55 s; mafft plus clipkit 15 s; raxml-ng ML tree 2,714 s (job 32584391, 45 min 41 s elapsed in total); bootstrap 1,040, 1,055, 1,062 and 1,108 s per task of 25 replicates (about 42 to 44 s per replicate; job 32586359, 17 to 18 min elapsed); placement job 32586397, 3 min 35 s (epa-ng 30 s). The full-length tree needed 25,358 s for the ML tree and 337 to 588 s per NNI replicate (2 threads).

## 2. Root rule (the rule of the rules note, section 2)

| Measure | Result (MEASURED) |
|---|---|
| HR-PKS leaves form one clade in the best unrooted tree | yes (one side holds exactly the 6 outgroup leaves) |
| HR-PKS leaves form one clade in the NNI bootstrap trees | 100 of 100 |
| Outcome | **root supported** by the rule (best tree and 100% of 100 trees; rule needs at least 80%) |

Reading limits. (a) The result rests on 6 HR-PKS leaves, two of them the same gene. (b) The test checks that the HR-PKS leaves are together. It does not test that the NR-PKS clades are monophyletic against them, or that a long branch did not attract the HR-PKS (the proposal's risk b). (c) FAS and bacterial PKS outgroups (option 2 of the proposal) were not run. The root is used as a boundary only: the target sets use bipartition sides and do not depend on the root.

## 3. Per step: KS+KS_C tree against the full-length 0.8 tree

Label rule of the rules note section 4. "Best-target in bootstrap" is the count of trees whose target has the identical leaf set as the best-tree target. Exclusive share = share of the step's protein rows that hit no other step (`n_steps_hit` 1).

| Step | Tree | Leaves | Target leaves | Share of leaves | Rows in target | Genomes in target | Best target in bootstrap | Any target in bootstrap | Median Jaccard | Exclusive share | Label |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| thn_synthase | full | 559 | 240 | 0.429 | 3,163 | 3,124 | 88/100 | 100/100 | 1.00 | 0.076 | family present |
| thn_synthase | KS | 559 | 234 | 0.419 | 3,136 | 3,098 | 53/100 | 100/100 | 1.00 | 0.075 | family present |
| hexaketide_pks | full | 559 | 56 | 0.100 | 609 | 600 | 99/100 | 100/100 | 1.00 | 0.035 | family present |
| hexaketide_pks | KS | 559 | 56 | 0.100 | 609 | 600 | 70/100 | 100/100 | 1.00 | 0.035 | family present |
| heptaketide_pks | full | 559 | 22 | 0.039 | 2,123 | 2,091 | 81/100 | 100/100 | 1.00 | 0.062 | family present |
| heptaketide_pks | KS | 559 | 22 | 0.039 | 2,123 | 2,091 | 40/100 | 100/100 | 0.92 | 0.062 | family present |

**Reading trap 1: the label comes from the exclusive share, not from the tree.** All six rows are `family present` because the exclusive share is 0.035 to 0.076, far below 0.5. This is the same on the full-length tree. The cause is the HMM hit pattern (most proteins hit two or three of the PKS HMMs; `melanin/REPORT.md` section 4.2: 8,044 proteins hit two HMMs, 336 hit all three). The tree does not change it. So the rule, applied as written, gives no `target` label for any PKS step on either tree. How the report words the PKS steps (placed call by the per-step decoy rule) is not changed by this note. This is an owner point (section 6).

**Reading trap 2: the KS tree is less stable on the exact-leaf-set count.** The best-tree target stays in 53, 70 and 40 of 100 trees (full-length: 88, 99, 81). Criterion 2 (at least 80) would fail for all three steps on the KS tree and holds for all three on the full-length tree. In every bootstrap tree a target exists (100 of 100) and the median Jaccard is 0.92 to 1.00, so the target moves by a few leaves between trees. The KS tree has 497 columns against 4,118, which is a likely cause. This is not tested.

## 4. Change against the full-length tree

| Step | Genomes: full | Genomes: KS | Gained in KS | Lost in KS | Rows gained | Rows lost | Target leaves shared | Full only | KS only |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| thn_synthase | 3,124 | 3,098 | 0 | 26 | 0 | 27 | 234 | 6 | 0 |
| hexaketide_pks | 600 | 600 | 0 | 0 | 0 | 0 | 56 | 0 | 0 |
| heptaketide_pks | 2,091 | 2,091 | 0 | 0 | 0 | 0 | 22 | 0 | 0 |

- Genomes are counted by the locustag of the protein id (no alias mapping); the counts equal the genome counts of both `calls_per_step.tsv` files.
- The only difference in `thn_synthase` is the 29 proteins with no KS hit: 27 of them are in the full-length target, and 6 representatives are not in the KS tree. The 6 target leaves present only in the full-length tree are exactly 6 of those proteins (checked). So the loss of 26 genomes and 27 rows is a loss of proteins that have no KS hit, not a change of tree topology. These are proteins whose Pfam KS match is below E 1e-5; whether they are truncated or divergent PKS is UNVERIFIED.
- The `hexaketide_pks` and `heptaketide_pks` target leaf sets and call tables are identical to the full-length tree (rows and genomes). The `assigned` row sets are identical for these two steps (rows gained 0, lost 0).
- Anchors (4 references, 5 decoys, 18 named leaves): 0 of 27 labelled leaves change membership of any step target (`compare.anchors.tsv`). References stay in their own step target. wA (Q03149) is inside the heptaketide target on both trees (per-step decoy rule: wA is not a boundary for that step).
- wA question (MEASURED): the smallest side that holds both heptaketide references has 7 leaves and does not hold wA in the best KS tree. Across the 100 NNI trees it excludes wA in 53 (full-length tree: 2 of 100; the best full-length tree holds wA). So the wA placement is less fixed to the Alb1/AlbA group on the KS tree than on the full-length tree in this measure. It is still not resolved by 53 of 100.
- The smallest side holding the references of `thn_synthase` and `hexaketide_pks` is the reference leaf alone (one reference each), so the "smallest clade" rule would not define a region. The code rule (largest side) was used (rules note section 3).

## 5. Problems met

- The first query test of UniProt used a field list that returned an empty annotation column in a truncated display only; the saved file is complete (96 rows).
- The existing stability script `bin/step5_bootstrap.py stability` passes no outgroups to the target rule. A new script `curation_scripts/melanin_pks_ks/ks_stability.py` applies the same rule with the outgroups as boundary leaves. The existing script was not changed.
- The first `hmmfetch -f` on the Pfam file exceeded 120 s (no index) and ran in the background; the result is complete.
- The wording "smallest clade holding the references" in the task differs from the code (largest side). The code was used; see the rules note.
- Candidate folders were copied without the 29 proteins (`cand/`), so that the place script's count checks (candidate proteins equal placements, joint candidate rows equal domains) hold. The full-length run is untouched.

## 6. Unverified items and owner decisions

Unverified:

- Whether 100 NNI replicates give frequencies close to standard-bootstrap frequencies on this tree (not run; a standard replicate was not timed here).
- Whether a different HR-PKS set (or FAS and bacterial PKS outgroups, option 2) gives the same root.
- Whether the HR-PKS group is the true sister of the NR-PKS (literature position not verified, see the proposal).
- The nature of the 29 proteins with no KS hit.
- Support values FBP and TBE on the KS tree were not computed.
- Rooted-tree order of the three target clades was not analysed.

Owner decisions raised:

1. Which tree the melanin report uses. Measured: the KS tree gives the same target leaves, rows and genomes for the hexaketide and heptaketide steps, 26 fewer genomes for `thn_synthase` (29 proteins with no KS hit), a supported root, and lower bootstrap stability of the target leaf set (40 to 70 of 100 against 81 to 99). The full-length tree has no root. A choice by wanted answer is not made here. A possible option: keep the full-length tree as the headline and report the KS tree as a root check.
2. How to treat criterion 3 (exclusive share at least 50%). It fails for all three PKS steps on both trees (0.035 to 0.076), so the rule gives `family present` for all of them. Decide whether the rule applies to the PKS steps as written.
3. Whether to run option 2 (FAS2 and EryA1 outgroups) as a root sensitivity run, and whether to add a standard-bootstrap run for the KS tree (about 42 s per NNI replicate suggests a standard run is possible; not measured).
4. The wording of the target rule (largest side with the code, or "smallest clade").

## 7. Not done here

- No edit of any report. No push, no merge.
- No FAS, bacterial PKS or other outgroup set. No standard bootstrap. No FBP/TBE support. No rooted-order analysis. No test of the 29 proteins with no KS hit.
- Files: `results/step5/melanin_dhn/pks_ks/` (tree, alignment logs, `clade_*`, `assigned.*`, `bootstrap_report/ks_stability.json`, `bootstrap_report/compare.*.tsv`, `ks_coords.tsv`). Scripts: `analysis/pathway_census/curation_scripts/melanin_pks_ks/`.
