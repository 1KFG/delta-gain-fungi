---
title: "DNA repair and DNA damage sensing census, steps 1 and 2: step HMMs, reference and decoy scores, proposed min_score"
subtitle: "PROVISIONAL. 91 active steps in 8 pathway files, 245 references, 255 decoy rows. 85 steps have a rule min_score; 6 steps have none. No genome search was run."
date: 2026-11-26
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. The 8 pathway files have `verified: false`. Every HMM and table carries the `.PROVISIONAL` tag. No reference has `verified: true` (0 of 245). `uniprot_checked` (167 of 245) is a machine rule, not verification.
- Nothing here searched BFD. The genome search waits for the owner's sign-off on this note.
- Scores are bit scores of the best domain of each target. They show how each HMM separates the 245 references and 255 decoy rows. They do not show how it separates real BFD proteins.
- **The leave-one-out (LOO) test is weak for this set.** 53 of 91 steps have references from 2 species, almost always *S. cerevisiae* and *S. pombe*. For such a step each LOO model is built from one sequence, and the LOO minimum is the score of one yeast protein on a single-sequence model of the other yeast. 65 of 91 steps have Ascomycota references only.
- **6 steps have no `min_score`** (`ctip`, `xlf`, `xrcc4`, `clspn`, `hus1`, `brca2`). For 5 more steps a floor exists but one or two held-out references were not found (`nbs1`, `atrip`, `rad9`, `tp53bp1`, `alkb`). Section 6.
- 11 steps have no decoy. 15 more have decoys that do not hit their HMM. For these 26 the separation from non-targets is untested.
- The tool `bin/score_refs_decoys.py` counts a reference of one step that is also a decoy of another step as a decoy of its own step. 44 of 91 steps are affected. **For the 4 single-reference steps this changes the rule value itself** (section 3). This note excludes these pairs. No tool was changed.
- One reference is cut: Eso1 of *S. pombe* in `polh`, residues 1-567 (PROPOSED, section 2).
- Labels: MEASURED is read from a file named in the text. PROPOSED is a choice or a value. UNVERIFIED is not checked.
- Nothing is decided here. No override and no `--scale` was used. Owner decisions are in section 9, with a recommendation each.
:::

## 0. Owner decisions of 2026-11-26 (after this note was first written)

The owner accepted all seven recommendations of section 9 and signed off the floors as PROVISIONAL. The source is the coordinator's message to this session on 2026-11-26. Sections 1 to 12 below are the record of the run on 91 steps and are not rewritten; this section says what changed.

| # | Decision | Applied as |
|---|---|---|
| 1 | Single-reference floors with the own reference excluded: `mlh2` 71.2, `fbh1` 20.5, `rad59` 31.3, `dun1` 155.1 | Already in the rule table. No change. |
| 2 | Park `ctip`, `xlf`, `xrcc4`, `clspn`, `hus1` | Parked through `catalogue.py` and `build.py`: `refs/<id>/parked/` with a README (why, what unparks); removed from the YAML steps and routes. |
| 3 | Park `brca2` | Parked, same way. |
| 4 | Park `rad9`, `atrip`, `tp53bp1`, `nbs1`; keep `alkb` | Parked, same way. `alkb` stays active with floor 74.6. |
| 5 | Very low floors are searched at the rule value and **reported as search hits only** | No value changed. The steps are listed below; the search summary and the step 4 note carry the label. |
| 6 | Tool fixes are LATER | Not done. Open items: (a) `bin/score_refs_decoys.py` should skip a decoy whose accession is an own reference of the step, with a test; (b) it should catch a per-step failure and report it in `step_scores`, with a test. |
| 7 | Eso1 cut 1-567 | Accepted as PROPOSED. No change. |

State after these decisions (MEASURED from the regenerated files):

- **81 active steps** in 8 pathway files (BER 12, NER 12, UV/direct 7, MMR 9, HR 15, NHEJ 4, TLS 8, sensing 14), 223 references (0 `verified`, 148 `uniprot_checked`), 245 decoy rows. `validate` gives 0 errors for the 8 files. Step ids are unique across the 8 files (81 of 81).
- **11 parked steps**: the 10 above and `ddb2` (parked earlier). HR: `nbs1`, `ctip`, `brca2`. NHEJ: `xrcc4`, `xlf`. Sensing: `rad9`, `hus1`, `atrip`, `tp53bp1`, `clspn`, `ddb2`.
- **Combined rule table: 81 rows, one row per active step.** That is 85 minus the 4 parked steps that had a floor (`rad9`, `atrip`, `tp53bp1`, `nbs1`); the other 6 parked steps had none. File `analysis/pathway_census/results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv`, sha256 `34d508ccc42f02af629991f7a5fd3606c06d973dd3817684d0081269bc6676f3`. Each of the 81 rows is identical to its row in the 85-row table of section 10 (checked). The 85-row table is kept as `min_scores.combined.85_before_parking.PROVISIONAL.tsv` (sha256 `9a454d39...` as in section 10).
- Step 2 was **not rerun** after the parking. The HMMs of the active steps are built from unchanged references, so their scores do not change. `step2_summary.py` now writes active steps only and drops target rows of parked steps: the summary has 81 rows (sha256 `5d57ddc1ac6ec9f7ecd8ee457ec67dd4bc028040e7f09d1077514fe95ecb11b3`); no value of a remaining row changed against the 91-row table (checked). The sibling table has 304 rows (sha256 `52d8f2d038dbed1d858db433875540381cd40298b3526bc2b548269b61a79cfa`). The 91-row versions are kept with `91_before_parking` in the file name.
- Counts for the 81 active steps: 15 with a decoy or other-step reference at or above the floor and 17 with a thin margin (the same steps as in section 4; none of them was parked); 6 with no decoy (`mpg`, `ercc1`, `xpa`, `rfx`, `timeless`, `tipin`); 10 with decoys that have no hit; 45 with references from 2 species; 56 with Ascomycota references only; 4 single-reference steps.

**"Search hit only" steps (decision 5).** A hit of these steps at the rule floor is reported as a search hit, not as a step call. PROPOSED list, by the rule "floor below 50 bits": `rad55` 16.1, `rad1` 18.3, `fbh1` 20.5, `rev7` 22.5, `polx` 25.0, `tdp1` 30.2, `topbp1` 31.3, `rad59` 31.3, `tipin` 37.0, `csa` 46.6, `alka` 47.4, `rad17` 49.8 (12 steps). The owner's recommendation row named 10 of these; `fbh1` and `rad59` are added here because their single-reference floors are in the same range. The 50-bit line is the curator's choice and has no measured basis.

## 1. What was run (MEASURED)

| Item | Value |
|---|---|
| Branch, worktree | `pathway-census-dnarepair`, `DeltaGain_Fungi_wt_dnarepair`. Definitions at commit `345c711` (family step ids, Eso1 cut). |
| Step 1 | `bin/build_step_hmms.py --provisional`, 8 runs on the login node (mafft 7.505, hmmer 3.4): 91 HMMs in `results/hmms/<id>/`, 230 s in total (15.6 to 51.6 s per pathway). |
| Step 2 | `slurm/score_refs_decoys.sbatch`, 8 jobs 32483709 to 32483716, partition `short`, 2 CPUs each (16 CPUs at once). 7 COMPLETED (23 s to 3 min 11 s). Job 32483713 (`dna_repair_hr`) FAILED on `brca2` (section 6). Rerun 32483732 without `brca2`: COMPLETED, 59 s. |
| Temporary files | Each job ran through `slurm/scratch_tmp_wrapper.sbatch` (new, 20 lines). It sets `TMPDIR` to the node-local `$SCRATCH` and runs the unchanged sbatch script. Variables were exported in the shell and passed with `--export=ALL`. |
| Rule table | `bin/make_min_scores.py` (no option) on `step_scores.artefact_excluded.PROVISIONAL.tsv` of each pathway (section 3): 85 steps. |
| Add-on | `slurm/target_scores_at_min.sbatch`: jobs 32483747 to 32483754, and 32483786 to 32483788 for the three pathways whose single-reference floors changed. Diagnostics with a dummy floor of 0 for the steps with no floor: jobs 32483759 to 32483761. |
| Union run | `bin/target_scores_at_min.py` with all 91 HMMs on the references and decoys of all 8 pathways (job 32483789, 25 s). Step ids are unique across the 8 files, so the union needs no tool change. It gives the scores of sibling references that sit in another pathway file. |
| Tables | `results/step2/<id>/` (`step_scores`, `leave_one_out`, `targets_at_or_above_min`, `min_scores`, `target_scores_at_min`, `RUN.md`), `results/step2/dna_repair_step2_summary.PROVISIONAL.tsv` (91 rows), `results/step2/dna_repair_all/` (`sibling_cross_scores`, union table, `RUN.md`), `results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv` (85 rows). |
| Copied unchanged | `bin/target_scores_at_min.py`, `tests/test_target_scores_at_min.py` and `slurm/target_scores_at_min.sbatch` from the ROS worktree. They were not on this branch. `cmp` shows them byte-identical to the melanin copies (the two Python files) and the metal copy (the sbatch file). `bin/score_refs_decoys.py`, `bin/make_min_scores.py` and `bin/build_step_hmms.py` on this branch are byte-identical to the ROS branch. |
| New code | `curation_scripts/dna_repair/step2_summary.py` (adapted from the ROS script for 8 pathways), `step2_single_ref_floor.py`, `pfam_domains.py`, `slurm/scratch_tmp_wrapper.sbatch`. No file under `bin/` or `pathway_census/` was changed. |
| Tests | Full suite in `analysis/pathway_census`: 897 passed, 3 skipped (179 s). Before this work on the branch: 894 passed, 2 skipped. The 4 new tests are those of `target_scores_at_min`: 3 pass, and 1 is skipped in the plain run with the reason "hmmer not available" (hmmer is not on the default PATH of this session). With `module load hmmer/3.4 mafft/7.505` the file gives 4 passed. |

Targets: every reference and every decoy row of the pathway file of the step. `target_scores_at_min` re-runs each step HMM on them and flags each target that is not an own reference and scores at or above the rule `min_score`. A target without a hit at E <= 10 has no row.

## 2. The Eso1 cut for `polh` (PROPOSED)

The *S. pombe* reference of `polh` is Eso1 (O42917, 872 residues), a fusion of DNA polymerase eta and an Eco1-type acetyltransferase. `hmmscan --cut_ga` (hmmer 3.4) against the offline Pfam 38.2 (`/srv/projects/db/pfam/2026-01-27-Pfam38.2`, module `db-pfam/38.2`) gave these envelopes (`curation_scripts/dna_repair/polh_pfam_domains.tsv`, made by `pfam_domains.py`):

| Protein | Pfam | Envelope | Domain score | Part |
|---|---|---|---|---|
| O42917 Eso1 | IMS PF00817 | 32-254 | 112.0 | polymerase |
| | POLH-Rev1_HhH PF21704 | 276-331 | 35.8 | polymerase |
| | zf_UBZ PF18439 | 536-567 | 42.2 | polymerase |
| | zf-C2H2_3 PF13878 | 643-679 | 45.8 | acetyltransferase |
| | Acetyltransf_13 PF13880 | 794-861 | 80.4 | acetyltransferase |
| Q04049 Rad30 (*S. cerevisiae*, 632 residues) | IMS PF00817 | 29-276 | 124.7 | polymerase |
| | IMS_C PF11799 | 392-514 | 25.6 | polymerase |

The cut is residues **1-567**: it ends at the last residue of the last polymerase-part envelope. The assignment of each Pfam family to a part is the curator's reading of the family names. The true boundary lies between 567 and 643 and was not measured. `refs/dna_repair_tls/polh.faa` holds the cut record, `refs/dna_repair_tls/full_length/polh.faa` the full sequences, the YAML has `region: [1, 567]`, and the provenance `region` column has `1-567`.

Result with the cut (section 5): own scores 1071.3 and 1101.8; LOO minimum 105.2; the decoy Eco1 of *S. cerevisiae* has no hit; best decoy 31.5. The cut record does not pull in the acetyltransferase decoy. No comparison with the uncut reference was run.

## 3. Reading trap: references listed as decoys of other steps

`bin/score_refs_decoys.py` skips a target only when it is a reference of the same step. A protein that is a reference of step A and a decoy of step B is scored on the HMM of A as a decoy. In this set 83 of 173 decoy proteins are references of another step, by design: paralogs are each other's decoys.

MEASURED (`step2_summary.py`, column `own_refs_listed_as_decoy`): **44 of 91 steps are affected.** The tool column `max_decoy_score` is then the score of an own reference. Examples: `msh6` 2479.7 (tool) against 272.8 (excluded); `atr` 3557.0 against 264.4; `ogg1` 767.9 against 17.5; `rad51` 711.2 against 380.0. The column `n_decoys_at_or_above` of `step_scores` also counts these pairs. Do not use it.

**Effect on `min_score`: the 4 single-reference steps.** The owner rule for a step with one reference is the highest decoy score. For `mlh2`, `fbh1`, `rad59` and `dun1` the single reference is a decoy of a sibling step, so the tool column gives the reference's own score as the "highest decoy score". A floor at the own score would keep only a protein that scores as high as the reference itself.

| Step | Tool `max_decoy_score` (own reference) | Highest decoy score with the own reference excluded | Proposed floor |
|---|---|---|---|
| `mlh2` | 1661.9 (Q07980, MLH2) | 71.2 (P38920, MLH1 of *S. cerevisiae*) | 71.2 |
| `fbh1` | 2133.2 (Q9USU3, fbh1) | 20.5 (Q10213, srs2 of *S. pombe*) | 20.5 |
| `rad59` | 568.2 (Q12223, RAD59) | 31.3 (O42905, rti1 of *S. pombe*) | 31.3 |
| `dun1` | 1238.7 (P39009, DUN1) | 155.1 (P27466, CMK1 of *S. cerevisiae*) | 155.1 |

How this was applied: `curation_scripts/dna_repair/step2_single_ref_floor.py` writes `step_scores.artefact_excluded.PROVISIONAL.tsv`. It is the tool table with the column `max_decoy_score` of these 4 rows replaced by the value in the third column, and without the rows that have no rule value. `bin/make_min_scores.py` was then run with no option. This is the owner's rule with the instruction to exclude the artefact pairs. It is not an override. The rule tables from the unchanged tool columns are kept as `min_scores.tool_values.PROVISIONAL.tsv` in the three pathway folders. The owner should confirm this reading (section 9, row 1).

For the 81 steps with two or more references the rule uses the LOO minimum, so the artefact does not change their `min_score`.

The 44 steps and the own references that the tool counted as decoys:

| Pathway | Step: own references listed as decoys of other steps |
|---|---|
| BER | `alka`: P22134. `mutyh`: Q10159. `nthl1`: P31378, Q09907. `ogg1`: P53397. `tdg`: O59825. `ung`: P12887 |
| NER | `csb`: P40352. `xpd`: P06839 |
| UV/direct | `atl`: P0AFP2, Q9UTN9. `cpd_photolyase`: P05066, P27526. `cry_dash`: Q7SI68, Q84KJ5. `mgmt`: P0AFH0, P16455, P26188. `photolyase_64`: E9F0S1, J4WK53 |
| MMR | `mlh1`: P38920. `mlh2`: Q07980. `mlh3`: Q12083. `msh1`: P25846. `msh2`: P25847. `msh3`: P25336. `msh6`: Q03834. `pms2`: P14242 |
| HR | `dmc1`: O42634, P25453. `fbh1`: Q9USU3. `rad51`: P25454, P36601, Q99133. `rad52`: P06778, P36592. `rad54`: P32863, P41410. `rad55`: P38953. `rad57`: P25301. `rad59`: Q12223. `rdh54`: P38086, Q09772. `srs2`: P12954, Q10213 |
| NHEJ | `ku70`: O94395, P32807. `ku80`: Q04437, Q9HGM8. `xlf`: Q06148, Q9P7J2. `xrcc4`: P53150, Q92361 |
| TLS | `polh`: Q04049. `polk`: O74944, Q9UBT6. `rad5`: P32849. `rev1`: P12689 |
| Sensing | `atm`: O74630, P38110. `atr`: P38111, Q02099. `chek2`: P22216, Q09170. `dun1`: P39009. `tp53bp1`: P87074 |

## 4. Counts (MEASURED, `dna_repair_step2_summary.PROVISIONAL.tsv`)

| Item | Steps |
|---|---|
| Steps | 91 |
| With a `min_score` | 85: 81 by the lowest LOO score, 4 by the highest decoy score (single reference) |
| Without a `min_score` | 6: `ctip`, `xlf`, `xrcc4`, `clspn`, `hus1` (no held-out reference found), `brca2` (tool failure) |
| LOO tests | 239 held-out references in 86 steps. 222 have a LOO score; 17 were not found (no hit at E <= 10). `brca2` (2 references) is not counted: the tool did not run on it. |
| Steps where every held-out reference is found | 76 of 86 |
| Steps where no held-out reference is found | 5: `ctip`, `xlf`, `xrcc4`, `clspn`, `hus1` (2 of 2 each) |
| Steps where some held-out references are not found | 5: `nbs1` (2 of 3), `atrip` (2 of 3), `rad9` (1 of 2), `tp53bp1` (1 of 2), `alkb` (1 of 3). The floor is the score of the found ones only. |
| Steps where a decoy or an other-step reference scores at or above `min_score` (own-reference pairs excluded) | 15: `alka`, `cry_dash`, `exo1`, `mlh2`, `mlh3`, `msh3`, `fbh1`, `rad52`, `rad55`, `rad59`, `rdh54`, `polx`, `rev7`, `chek2`, `dun1` |
| Thin margin: best decoy at least 0.85 times `min_score` | 17: the 15 above except `msh3` (its case is an other-step reference), plus 3 with the decoy below the floor: `ung` (256.3 against 277.7), `tdg` (83.7 against 92.4), `mutyh` (214.1 against 251.2) |
| Steps with no decoy | 11: `mpg`, `ercc1`, `xpa`, `brca2`, `ctip`, `nbs1`, `atrip`, `clspn`, `rfx`, `timeless`, `tipin` |
| Steps with decoys that have no hit at E <= 10 (own-reference pairs excluded) | 15: `endo4`, `tdp1`, `xpb`, `xpf`, `uvde`, `mre11`, `mus81`, `xlf`, `xrcc4`, `ddb1`, `hus1`, `rad1`, `rad9`, `rpa1`, `tp53bp1` |
| Single-reference steps (one species) | 4: `mlh2`, `fbh1`, `rad59`, `dun1` |
| Steps with references from 2 species | 53 of 91 |
| Steps with references from one phylum (Ascomycota) | 65 of 91 |
| Steps with a Basidiomycota reference | 12: `fen1`, `msh3`, `brca2`, `mre11`, `rad51`, `ku70`, `lig4`, `rad5`, `rad6`, `atm`, `chek1`, `rad1` |
| Steps with a non-fungal reference | 15: `mpg`, `mutyh`, `ogg1`, `tdg`, `tdp1`, `alkb`, `atl`, `cry_dash`, `mgmt`, `photolyase_64`, `mlh3`, `brca2`, `polk`, `ddb1`, `parp`. `alkb` has non-fungal references only. |
| Other phyla | `mpg`: one Microsporidia reference |

Phylum and species come from the `lineage` and `species` columns of `refs/<id>/provenance.tsv` (UniProt lineage).

## 5. Sign-off table, per step

Columns. **Refs (spp.)**: references (species). **Own ref range**: score of the own references on the full HMM; they trained the HMM, so these are high by construction. **LOO min**: lowest score of a held-out reference on an HMM built without it; "n/a" for a single reference. **Max decoy**: highest decoy score, own-reference pairs of section 3 excluded; "no hit" means decoys exist and none has a hit at E <= 10; "no decoy" means the step has no decoy row. **min_score**: the rule value. **Above floor**: every decoy (D) or other-step reference (R) at or above `min_score`, as accession:score.

### `dna_repair_ber`

| Step | Refs (spp.) | Own ref range | LOO min | Max decoy | min_score | Above floor |
|---|---|---|---|---|---|---|
| `alka` | 3 (2) | 301.3 to 397.1 | 47.4 | 51.5 | 47.4 | D P04395:51.5 |
| `apex2` | 2 (2) | 1004.2 to 1028.7 | 120.6 | 37.4 | 120.6 | none |
| `endo4` | 2 (2) | 701.8 to 751.4 | 316.7 | no hit | 316.7 | none |
| `fen1` | 5 (5) | 697.1 to 719.9 | 488.7 | 99.8 | 488.7 | none |
| `lig1` | 2 (2) | 1541.2 to 1582.9 | 727.0 | 194.5 | 727.0 | none |
| `mpg` | 2 (2) | 422.5 to 640.1 | 180.1 | no decoy | 180.1 | none |
| `mutyh` | 2 (2) | 920.7 to 1106.3 | 251.2 | 214.1 | 251.2 | none (decoy within 15% below) |
| `nthl1` | 4 (3) | 445.2 to 630.8 | 202.4 | 89.7 | 202.4 | none |
| `ogg1` | 2 (2) | 664.4 to 767.9 | 173.3 | 17.5 | 173.3 | none |
| `tdg` | 2 (2) | 590.8 to 827.2 | 92.4 | 83.7 | 92.4 | none (decoy within 15% below) |
| `tdp1` | 2 (2) | 1035.1 to 1186.3 | 30.2 | no hit | 30.2 | none |
| `ung` | 2 (2) | 621.5 to 745.5 | 277.7 | 256.3 | 277.7 | none (decoy within 15% below) |

### `dna_repair_ner`

| Step | Refs (spp.) | Own ref range | LOO min | Max decoy | min_score | Above floor |
|---|---|---|---|---|---|---|
| `csa` | 2 (2) | 577.3 to 1011.5 | 46.6 | 31.8 | 46.6 | none |
| `csb` | 2 (2) | 1996.1 to 2232.4 | 868.6 | 272.2 | 868.6 | none |
| `ercc1` | 3 (3) | 315.0 to 521.4 | 78.8 | no decoy | 78.8 | none |
| `rad16_ggr` | 2 (2) | 1672.5 to 1832.3 | 935.9 | 157.9 | 935.9 | none |
| `rad23` | 2 (2) | 685.3 to 779.9 | 158.7 | 45.3 | 158.7 | none |
| `rad7_ggr` | 2 (2) | 1058.9 to 1078.0 | 160.3 | 27.0 | 160.3 | none |
| `xpa` | 2 (2) | 479.9 to 767.8 | 159.7 | no decoy | 159.7 | none |
| `xpb` | 2 (2) | 1752.6 to 1885.4 | 1280.8 | no hit | 1280.8 | none |
| `xpc` | 4 (2) | 857.7 to 943.9 | 98.5 | 12.2 | 98.5 | none |
| `xpd` | 2 (2) | 1706.8 to 1727.5 | 1275.9 | 130.6 | 1275.9 | none |
| `xpf` | 3 (3) | 1548.8 to 1713.3 | 396.5 | no hit | 396.5 | none |
| `xpg` | 2 (2) | 2010.6 to 2159.7 | 248.8 | 65.8 | 248.8 | none |

### `dna_repair_uv_direct`

| Step | Refs (spp.) | Own ref range | LOO min | Max decoy | min_score | Above floor |
|---|---|---|---|---|---|---|
| `alkb` | 3 (2) | 240.9 to 464.4 | 74.6 (1 of 3 not found) | 21.6 | 74.6 | none |
| `atl` | 2 (2) | 221.3 to 250.8 | 63.9 | 48.3 | 63.9 | none |
| `cpd_photolyase` | 4 (4) | 897.5 to 1151.8 | 390.4 | 186.5 | 390.4 | none |
| `cry_dash` | 3 (3) | 724.9 to 1299.1 | 123.7 | 128.7 | 123.7 | D P27526:128.7; R J4KQS2:137.7, E9EYW7:128.2 |
| `mgmt` | 4 (4) | 217.3 to 250.7 | 78.1 | 50.2 | 78.1 | none |
| `photolyase_64` | 3 (3) | 611.1 to 1282.1 | 276.3 | 116.7 | 276.3 | none |
| `uvde` | 2 (2) | 1178.1 to 1376.5 | 354.2 | no hit | 354.2 | none |

### `dna_repair_mmr`

| Step | Refs (spp.) | Own ref range | LOO min | Max decoy | min_score | Above floor |
|---|---|---|---|---|---|---|
| `exo1` | 2 (2) | 1055.3 to 1430.7 | 264.9 | 487.9 | 264.9 | D Q12086:487.9 |
| `mlh1` | 2 (2) | 1278.3 to 1548.6 | 337.9 | 142.0 | 337.9 | none |
| `mlh2` | 1 (1) | 1661.9 | n/a | 71.2 | 71.2 | D P38920:71.2 (it sets the floor) |
| `mlh3` | 2 (2) | 1316.1 to 3158.7 | 83.5 | 108.0 | 83.5 | D P38920:108.0; R P54280:116.5, Q9P7W6:104.6 |
| `msh1` | 2 (2) | 1845.0 to 1906.1 | 517.6 | 214.3 | 517.6 | none |
| `msh2` | 3 (3) | 1664.4 to 1755.0 | 581.8 | 285.7 | 581.8 | none |
| `msh3` | 5 (5) | 989.0 to 1726.6 | 533.9 | 453.5 | 533.9 | R O74502:543.5 |
| `msh6` | 2 (2) | 2479.7 to 2521.2 | 890.8 | 272.8 | 890.8 | none |
| `pms2` | 2 (2) | 1470.0 to 1760.0 | 205.5 | 170.0 | 205.5 | none |

### `dna_repair_hr`

| Step | Refs (spp.) | Own ref range | LOO min | Max decoy | min_score | Above floor |
|---|---|---|---|---|---|---|
| `blm` | 4 (4) | 1734.2 to 2236.6 | 733.4 | 477.9 | 733.4 | none |
| `brca2` | 2 (2) | tool failed | tool failed | no decoy | **undefined** | n/a |
| `ctip` | 2 (2) | 484.0 to 665.2 | none found (2 of 2) | no decoy | **undefined** | n/a |
| `dmc1` | 2 (2) | 706.9 to 707.1 | 455.0 | 372.1 | 455.0 | none |
| `fancm` | 5 (4) | 1202.0 to 1552.1 | 457.7 | 62.1 | 457.7 | none |
| `fbh1` | 1 (1) | 2133.2 | n/a | 20.5 | 20.5 | D Q10213:20.5 (it sets the floor) |
| `mre11` | 5 (5) | 1037.8 to 1221.7 | 612.1 | no hit | 612.1 | none |
| `mus81` | 4 (4) | 488.2 to 1000.1 | 299.9 | no hit | 299.9 | none |
| `nbs1` | 3 (3) | 613.9 to 1340.8 | 33.9 (2 of 3 not found) | no decoy | 33.9 | none |
| `rad50` | 3 (3) | 1986.4 to 2203.7 | 689.1 | 11.2 | 689.1 | none |
| `rad51` | 5 (5) | 691.4 to 711.2 | 605.6 | 380.0 | 605.6 | none |
| `rad52` | 5 (5) | 357.6 to 837.6 | 242.4 | 292.0 | 242.4 | D O42905:292.0 |
| `rad54` | 3 (3) | 1607.9 to 1667.4 | 929.3 | 489.8 | 929.3 | none |
| `rad55` | 2 (2) | 578.9 to 791.5 | 16.1 | 18.6 | 16.1 | D P0A7G6:18.6 |
| `rad57` | 2 (2) | 565.7 to 939.7 | 128.3 | 85.9 | 128.3 | none |
| `rad59` | 1 (1) | 568.2 | n/a | 31.3 | 31.3 | D O42905:31.3 (it sets the floor); R Q9HGI2:40.2, Q8NK72:34.4, Q96UP6:32.6 |
| `rdh54` | 2 (2) | 1524.7 to 1942.9 | 366.5 | 496.9 | 366.5 | D P41410:496.9, P32863:482.6; R Q7RVS3:484.6 |
| `srs2` | 2 (2) | 1162.6 to 2379.9 | 223.7 | 181.2 | 223.7 | none |

### `dna_repair_nhej`

| Step | Refs (spp.) | Own ref range | LOO min | Max decoy | min_score | Above floor |
|---|---|---|---|---|---|---|
| `ku70` | 5 (5) | 697.1 to 1047.3 | 165.5 | 43.5 | 165.5 | none |
| `ku80` | 4 (4) | 800.1 to 1162.5 | 100.2 | 39.0 | 100.2 | none |
| `lig4` | 5 (5) | 1201.1 to 1471.5 | 482.7 | 228.4 | 482.7 | none |
| `polx` | 2 (2) | 697.6 to 1122.8 | 25.0 | 101.6 | 25.0 | D P06746:101.6, P04053:99.5, Q9NP87:95.4 |
| `xlf` | 2 (2) | 355.2 to 523.3 | none found (2 of 2) | no hit | **undefined** | n/a |
| `xrcc4` | 2 (2) | 311.4 to 842.1 | none found (2 of 2) | no hit | **undefined** | n/a |

### `dna_repair_tls`

| Step | Refs (spp.) | Own ref range | LOO min | Max decoy | min_score | Above floor |
|---|---|---|---|---|---|---|
| `polh` | 2 (2) | 1071.3 to 1101.8 | 105.2 | 31.5 | 105.2 | none |
| `polk` | 2 (2) | 499.3 to 1844.7 | 157.4 | 19.4 | 157.4 | none |
| `rad18` | 4 (4) | 518.0 to 727.8 | 212.4 | 19.5 | 212.4 | none |
| `rad5` | 4 (4) | 1702.1 to 1799.9 | 668.2 | 356.0 | 668.2 | none |
| `rad6` | 5 (5) | 308.1 to 329.8 | 275.1 | 135.3 | 275.1 | none |
| `rev1` | 2 (2) | 1804.4 to 1897.3 | 226.7 | 89.9 | 226.7 | none |
| `rev3` | 3 (3) | 1891.6 to 2930.9 | 958.3 | 327.7 | 958.3 | none |
| `rev7` | 2 (2) | 378.6 to 455.9 | 22.5 | 50.5 | 22.5 | D P40958:50.5 |

### `dna_damage_sensing_checkpoint`

| Step | Refs (spp.) | Own ref range | LOO min | Max decoy | min_score | Above floor |
|---|---|---|---|---|---|---|
| `atm` | 5 (5) | 1901.1 to 4093.5 | 627.9 | 298.8 | 627.9 | none |
| `atr` | 4 (4) | 3345.5 to 3746.3 | 887.7 | 264.4 | 887.7 | none |
| `atrip` | 3 (3) | 924.6 to 1037.6 | 17.0 (2 of 3 not found) | no decoy | 17.0 | none |
| `chek1` | 3 (3) | 791.4 to 875.9 | 251.9 | 184.9 | 251.9 | none |
| `chek2` | 3 (3) | 761.0 to 937.4 | 220.5 | 333.5 | 220.5 | D P39009:333.5, Q10292:279.6, P06782:251.8, P27466:235.9, P24719:220.9 |
| `clspn` | 2 (2) | 1727.6 to 1997.3 | none found (2 of 2) | no decoy | **undefined** | n/a |
| `ddb1` | 2 (2) | 1991.6 to 2232.4 | 206.0 | no hit | 206.0 | none |
| `dun1` | 1 (1) | 1238.7 | n/a | 155.1 | 155.1 | D P27466:155.1 (it sets the floor); R Q7SEK0:268.4 |
| `hus1` | 2 (2) | 414.4 to 998.7 | none found (2 of 2) | no hit | **undefined** | n/a |
| `parp` | 3 (3) | 1047.5 to 1190.0 | 368.5 | 25.8 | 368.5 | none |
| `rad1` | 3 (3) | 430.8 to 542.1 | 18.3 | no hit | 18.3 | none |
| `rad17` | 2 (2) | 610.6 to 1139.5 | 49.8 | 19.8 | 49.8 | none |
| `rad9` | 2 (2) | 674.2 to 1262.1 | 9.7 (1 of 2 not found) | no hit | 9.7 | none |
| `rfx` | 3 (3) | 1076.5 to 1347.6 | 140.2 | no decoy | 140.2 | none |
| `rpa1` | 2 (2) | 1208.4 to 1246.4 | 428.9 | no hit | 428.9 | none |
| `timeless` | 2 (2) | 1684.4 to 2477.2 | 123.1 | no decoy | 123.1 | none |
| `tipin` | 2 (2) | 306.8 to 663.7 | 37.0 | no decoy | 37.0 | none |
| `topbp1` | 2 (2) | 1216.0 to 1491.7 | 31.3 | 16.5 | 31.3 | none |
| `tp53bp1` | 2 (2) | 531.9 to 2737.6 | 24.2 (1 of 2 not found) | no hit | 24.2 | none |

Names of the targets above a floor (from the provenance files): P04395 alkA (*E. coli*); Q12086 DIN7 (*S. cerevisiae*); P38920 MLH1, P54280 pms1 (*S. pombe*), Q9P7W6 mlh1 (*S. pombe*); O74502 msh6 (*S. pombe*); Q10213 srs2 (*S. pombe*); O42905 rti1 (*S. pombe*); P0A7G6 recA (*E. coli*); Q9HGI2, Q8NK72, Q96UP6 Rad52 of *N. crassa*, *Pyricularia oryzae*, *A. nidulans*; P41410, P32863, Q7RVS3 Rad54 of *S. pombe*, *S. cerevisiae*, *N. crassa*; P06746 POLB, P04053 DNTT, Q9NP87 POLM (human); P40958 MAD2; P39009 DUN1; Q10292 mek1 (*S. pombe*); P06782 SNF1; P27466 CMK1; P24719 MEK1; Q7SEK0 prd-4 (*N. crassa*); P27526 phr (*N. crassa*); J4KQS2, E9EYW7 PHR1 of *Beauveria bassiana* and *Metarhizium robertsii*.

Observations (MEASURED unless marked):

- **Floors far below the own references.** 33 of 85 floors are below 20% of the lowest own score. The lowest ratios: `fbh1` 20.5 of 2133.2 (1%), `rad9` 9.7 of 674.2 (1%), `atrip` 17.0 of 924.6 (2%), `tdp1` 30.2 of 1035.1 (3%), `rad55` 16.1 of 578.9 (3%), `topbp1` 31.3 of 1216.0 (3%), `polx` 25.0 of 697.6 (4%), `mlh2` 71.2 of 1661.9 (4%), `rad1` 18.3 of 430.8 (4%). A search at such a floor will return many proteins that are not the target.
- **Very low LOO scores mean the two yeast references barely find each other.** With two references, the LOO score is the score of one on a single-sequence model of the other. Below about 30 bits (`rad9` 9.7, `rad55` 16.1, `atrip` 17.0, `rad1` 18.3, `rev7` 22.5, `tp53bp1` 24.2, `polx` 25.0, `tdp1` 30.2) the hit is to a short part of the protein. These steps were marked `family` or flagged as poorly conserved in the candidate-set note, except `tdp1`, `polx` and `rev7`.
- **`polx` and `rev7`: a decoy scores 2 to 4 times the floor.** `polx` floor 25.0; human POLB 101.6, DNTT 99.5, POLM 95.4. `rev7` floor 22.5; MAD2 50.5. The two yeast references of each step are further from each other than from the decoys on a single-sequence model.
- **`tdp1` floor 30.2**: the *S. cerevisiae* and human references find each other at 30.2 and 49.6. The SPO14 decoy has no hit.
- **Good separation** (best decoy below half of the floor and the decoy has a hit): for example `fen1` 99.8 against 488.7, `lig1` 194.5 against 727.0, `lig4` 228.4 against 482.7, `rad51` 380.0 against 605.6 (ratio 0.63, the closest paralog case that still separates), `msh2`, `msh6`, `msh1`, `atr`, `atm`, `blm`, `rad54`, `rad5`, `rev3`, `xpd`, `csb`, `rad16_ggr`, `cpd_photolyase`, `photolyase_64`, `parp`.
- **`polh` with the cut**: floor 105.2, best decoy 31.5, Eco1 no hit.

## 6. Where the tools stop (MEASURED)

**`bin/score_refs_decoys.py` fails on `brca2`.** Job 32483713: `CalledProcessError`, `mafft --auto --quiet brca2.loo0.faa` returned exit status 1. The leave-one-out for the held-out Brh2 leaves one sequence, human BRCA2 (3,418 residues). mafft 7.505 on the login node gives "Only 1 sequence found. At least 2 sequences should be input!" and exit 1 for this file, and exit 0 for the single Brh2 sequence (1,075 residues). So the single-sequence path of the tool works for the other two-reference steps and fails for this one. The cause of the difference (sequence length is the visible difference) is UNVERIFIED. Because the tool has no option to skip a step, the whole `dna_repair_hr` job failed. The rerun used the same command on a copy of the references without `brca2`. So `brca2` has no row in `step_scores` and no `min_score`.

Side check for `brca2`, not a tool output (`results/step2/dna_repair_hr/diag_undefined/brca2_side_check.txt`): on the full step HMM the references score 7763.1 (human) and 430.0 (Brh2). With `hmmbuild` directly on the single remaining sequence (no mafft), the held-out human BRCA2 scores 129.3 and the held-out Brh2 scores 124.2. No floor is proposed from this.

**`bin/make_min_scores.py` stops** on the unchanged tool tables at `ctip` (`dna_repair_hr`), `xlf` (`dna_repair_nhej`) and `clspn` (`dna_damage_sensing_checkpoint`), each with `ValueError: step <id>: no value for rule basis 'lowest leave-one-out score'`. The tool stops at the first such step, so `xrcc4` and `hus1` are hidden behind `xlf` and `clspn`. The full list of steps with no rule value is: `ctip`, `xlf`, `xrcc4`, `clspn`, `hus1`. For each, both held-out references have no hit at E <= 10 on the model built from the other reference. The 5 other pathway files pass with no stop.

Diagnostics with a dummy floor of 0 (jobs 32483759 to 32483761): for `ctip`, `clspn`, `hus1` and `brca2`, no decoy and no reference of another step of the file has a hit on the step HMM (0 rows). For `xlf` and `xrcc4` the only hits are the two references of each step, listed as decoys of the other step (4 rows, all artefact pairs). So for these 6 steps the full HMM scores its own references (311.4 to 1997.3) and nothing else in the target set. There is no separation test and no data for a floor.

**Steps with a floor from a partial LOO.** `make_min_scores.py` takes the lowest LOO score among the held-out references that were found. It does not stop when others were not found:

| Step | Held-out references not found | Floor comes from |
|---|---|---|
| `nbs1` | P33301 (XRS2), O43070 (nbs1 of *S. pombe*) | G0SAV1 (*Thermochaetoides thermophila*) 33.9 |
| `atrip` | Q04377 (LCD1), P36632 (rad26 of *S. pombe*) | Q9UV54 (uvsD, unreviewed) 17.0 |
| `rad9` | P26306 (rad9 of *S. pombe*) | Q08949 (DDC1) 9.7 |
| `tp53bp1` | P14737 (RAD9 of *S. cerevisiae*) | P87074 (crb2) 24.2 |
| `alkb` | P05050 (alkB of *E. coli*) | Q6NS38 (human ALKBH2) 74.6 |

For these 5 the floor does not guarantee that every reference is found by a model that has not seen it. For `alkb` the model built from the two human references does not find the *E. coli* protein.

## 7. Paralog families: cross-scores between sibling HMMs and references (MEASURED, `sibling_cross_scores.PROVISIONAL.tsv`, 322 rows)

For each group, each reference of a sibling step was scored on the HMM of the step (union run, so siblings in other pathway files are included). "Floor" is the rule `min_score` of that HMM. A sibling reference at or above the floor means the score alone does not separate the two steps, so the step needs tree placement. Sibling references are not held out of anything: the HMM never saw them.

| Group | HMM (floor) | Sibling references: score range | At or above floor |
|---|---|---|---|
| RecA family | `rad51` (605.6) | `dmc1` 369.0 to 380.0; `rad57` 74.5 to 76.2; `rad55` no hit | 0 of 6 |
| | `dmc1` (455.0) | `rad51` 363.9 to 372.1; `rad57` 50.5 to 76.3; `rad55` 16.9 and no hit | 0 of 9 |
| | `rad55` (16.1) | `rad51` no hit (5); `dmc1` 11.3 and no hit; `rad57` 10.9 and no hit | 0 of 9 |
| | `rad57` (128.3) | `rad51` 79.6 to 86.7; `dmc1` 74.1 to 75.0; `rad55` no hit | 0 of 9 |
| MutS | `msh1` (517.6) | `msh2` 198.1 to 214.3; `msh3` 152.3 to 235.0; `msh6` 164.2 to 189.7 | 0 of 10 |
| | `msh2` (581.8) | `msh1` 221.8 to 237.0; `msh3` 200.5 to 269.9; `msh6` 244.7 to 285.7 | 0 of 9 |
| | `msh3` (533.9) | `msh1` 233.9 to 312.5; `msh2` 341.7 to 390.4; `msh6` 453.5 and **543.5** | **1 of 7** (O74502, msh6 of *S. pombe*) |
| | `msh6` (890.8) | `msh1` 158.0 to 190.9; `msh2` 268.1 to 297.6; `msh3` 272.8 to 379.9 | 0 of 10 |
| MutL | `mlh1` (337.9) | `pms2` 142.0 to 181.4; `mlh2` 85.7; `mlh3` 84.6 to 102.9 | 0 of 5 |
| | `pms2` (205.5) | `mlh1` 145.0 to 170.0; `mlh2` 89.9; `mlh3` 81.3 to 85.7 | 0 of 5 |
| | `mlh2` (71.2) | `mlh1` 54.4 and **71.2**; `pms2` 66.3 to 68.5; `mlh3` 31.4 and no hit | **1 of 6** (the decoy that sets the floor) |
| | `mlh3` (83.5) | `mlh1` **104.6, 108.0**; `pms2` 82.2 and **116.5**; `mlh2` 47.6 | **3 of 5** |
| Y-family polymerases | `rev1` (226.7) | `polh` no hit; `polk` 89.9 and no hit | 0 of 4 |
| | `polh` (105.2) | `rev1` no hit; `polk` 26.4 to 31.5 | 0 of 4 |
| | `polk` (157.4) | `rev1` 69.5 and no hit; `polh` 19.4 to 41.7 | 0 of 4 |
| Rev set (not paralogs) | `rev1`, `rev3`, `rev7` | no hit in any direction | 0 of 14 |
| Photolyase and cryptochrome | `cpd_photolyase` (390.4) | `photolyase_64` 108.1 to 144.8; `cry_dash` 115.0 to 137.4 | 0 of 6 |
| | `photolyase_64` (276.3) | `cpd_photolyase` 76.7 to 128.9; `cry_dash` 79.4 to 116.7 | 0 of 7 |
| | `cry_dash` (123.7) | `cpd_photolyase` 109.0, **128.2, 128.7, 137.7**; `photolyase_64` 77.6 to 121.1 | **3 of 7** |
| SNF2 relatives | `rad16_ggr` (935.9) | `rad5` 155.4 to 175.5; `csb`, `rad54`, `rdh54` 69.9 to 95.8 | 0 of 11 |
| | `csb` (868.6) | `rad54` 267.8 to 292.7; `rdh54` 220.3 to 251.7; `rad16_ggr`, `rad5` 72.2 to 83.7 | 0 of 11 |
| | `rad54` (929.3) | `rdh54` 419.2 to 489.8; `csb` 281.7 to 316.8; `rad16_ggr`, `rad5` 73.0 to 111.2 | 0 of 10 |
| | `rdh54` (366.5) | `rad54` **482.6, 484.6, 496.9**; `csb` 263.7 to 266.3; `rad16_ggr`, `rad5` 86.4 to 108.6 | **3 of 11** |
| | `rad5` (668.2) | `rad16_ggr` 220.6 to 226.6; `csb`, `rad54`, `rdh54` 99.6 to 124.3 | 0 of 9 |
| PIKK kinases | `atr` (887.7) | `atm` 247.7 to 302.3 | 0 of 5 |
| | `atm` (627.9) | `atr` 278.0 to 298.8 | 0 of 4 |
| Checkpoint kinases | `chek2` (220.5) | `dun1` **333.5**; `chek1` 140.2 to 173.9 | **1 of 4** |
| | `dun1` (155.1) | `chek2` 128.6 to **268.4**; `chek1` 73.1 to 84.6 | **1 of 6** (Q7SEK0, prd-4) |
| | `chek1` (251.9) | `chek2` 159.1 to 185.3; `dun1` 153.2 | 0 of 4 |
| HhH-GPD glycosylases | `ogg1` (173.3), `nthl1` (202.4), `mutyh` (251.2), `alka` (47.4) | highest sibling score 41.3 (`mutyh` reference on `nthl1`); most pairs no hit | 0 of 33 |
| Uracil glycosylases | `ung` (277.7), `tdg` (92.4) | no hit in either direction | 0 of 4 |
| Rad2/XPG nucleases | `fen1` (488.7) | `xpg` 83.5 to 99.8; `exo1` 83.0 to 83.5 | 0 of 4 |
| | `xpg` (248.8) | `fen1` 59.7 to 73.8; `exo1` 49.5 to 54.4 | 0 of 7 |
| | `exo1` (264.9) | `fen1` 67.2 to 92.1; `xpg` 51.5 to 56.5 | 0 of 7 |
| ATP-dependent ligases | `lig1` (727.0) | `lig4` 106.9 to 137.6 | 0 of 5 |
| | `lig4` (482.7) | `lig1` 195.8 to 204.4 | 0 of 2 |
| ERCC4 nucleases | `xpf` (396.5), `mus81` (299.9) | highest 10.4; 6 of 7 no hit | 0 of 7 |
| Rad52 family | `rad52` (242.4) | `rad59` 47.1 | 0 of 1 |
| | `rad59` (31.3) | `rad52` 27.4 to **40.2** | **3 of 5** |
| UvrD helicases | `srs2` (223.7) | `fbh1` 20.2 | 0 of 1 |
| | `fbh1` (20.5) | `srs2` 13.4 and **20.5** | **1 of 2** (the decoy that sets the floor) |
| Ku | `ku70` (165.5) | `ku80` 33.4 to 43.5 | 0 of 4 |
| | `ku80` (100.2) | `ku70` 39.0 to 53.1; 2 no hit | 0 of 5 |
| Alkyltransferase fold | `mgmt` (78.1) | `atl` 47.2 to 50.2 | 0 of 2 |
| | `atl` (63.9) | `mgmt` 21.2 to 48.3 | 0 of 4 |
| 9-1-1 clamp | `rad9` (9.7), `rad1` (18.3) | no hit in any direction | 0 of 9 |
| | `hus1`, and `xrcc4` and `xlf` | no `min_score` for these HMMs | not scored against a floor |

Reading:

- **Steps that need placement by this test (a sibling reference at or above the floor):** `mlh3` (3 of 5 sibling references), `mlh2` (1), `msh3` (1), `cry_dash` (3 of 7), `rdh54` (3 of 11), `chek2` (1 of 4), `dun1` (1 of 6), `rad59` (3 of 5), `fbh1` (1 of 2). For `mlh2`, `fbh1`, `rad59` and `dun1` this is by construction: the floor is the best decoy.
- **Separable by score on these references:** the RecA family, MutS except the one `msh6` reference on `msh3`, `mlh1` and `pms2`, the Y-family polymerases, `cpd_photolyase` and `photolyase_64`, the SNF2 steps except `rdh54`, `atr` and `atm`, `chek1`, the glycosylases, the Rad2/XPG nucleases, the ligases, XPF and Mus81, Ku, `mgmt` and `atl`.
- **Smallest gaps among the separable ones:** `rad51` floor 605.6 against Dmc1 380.0 (ratio 0.63) and `dmc1` floor 455.0 against Rad51 372.1 (0.82). `rad57` 128.3 against Rad51 86.7 (0.68). `msh3` floor 533.9 against the other msh6 reference 453.5 (0.85). `mgmt` 78.1 against Atl 50.2 (0.64); `atl` 63.9 against Mgmt 48.3 (0.76).
- **This changes one statement of the candidate-set note.** That note proposed joint trees for 17 families from shared Pfam ids. By score on the references, most of these families separate. The score test does not replace the tree: each step has 1 to 5 references, most from two yeasts, and a paralog from another phylum can score differently. It says where the tree is needed first.
- `rad55`: no sibling reaches its floor of 16.1, but *E. coli* RecA (18.6) does, and the floor itself is too low to be useful (section 5).

## 8. Negative results

- 6 steps have no `min_score`: `ctip`, `xlf`, `xrcc4`, `clspn`, `hus1`, `brca2`. Their HMMs score nothing but their own references in the target set.
- 17 of 239 held-out references were not found by a LOO model. 10 steps are affected.
- `bin/score_refs_decoys.py` cannot run on `brca2`. One step stopped the job of a whole pathway file.
- The tool counts own references as decoys in 44 of 91 steps, and for the 4 single-reference steps the rule value from the tool column is the reference's own score.
- 15 steps have a decoy or an other-step reference at or above the floor. For `polx`, `rev7`, `exo1`, `dun1`, `chek2`, `mlh3` and `rdh54` the best non-target scores 1.4 to 4.1 times the floor.
- 26 steps have no decoy test (11 with no decoy, 15 with decoys that do not hit).
- 33 of 85 floors are below 20% of the lowest own reference score.
- The LOO for a two-species step is a single-sequence model. 53 steps are of this kind.
- No test compared the cut Eso1 reference with the uncut one.

## 9. Proposed owner decisions

Nothing here is applied. Recommendations are PROPOSED.

| # | Item | Numbers | Options | Recommendation |
|---|---|---|---|---|
| 1 | Single-reference floors with the own reference excluded | `mlh2` 71.2 (tool 1661.9), `fbh1` 20.5 (2133.2), `rad59` 31.3 (568.2), `dun1` 155.1 (1238.7) | A: accept the excluded values (in the combined table now). B: use the tool values (floor = own score). C: leave the 4 steps out of the first search. | A, as the reading of "exclude the artefact pairs". The 4 steps then need placement: for each, the best decoy is at the floor, and `rad59` and `dun1` also have sibling references above it. |
| 2 | 5 steps with no LOO hit | `ctip`, `xlf`, `xrcc4`, `clspn`, `hus1`: 2 of 2 held-out references not found; own scores 311.4 to 1997.3; nothing else in the target set hits | A: park them (as `ddb2`). B: add references from other fungi and re-run. C: owner sets a floor. | A for `clspn`, `ctip`, `xlf`, `xrcc4`; B for `hus1` if the 9-1-1 clamp is wanted complete. I have no data for a floor value, so I propose none. All 5 were marked `family` in the candidate-set note. |
| 3 | `brca2` | tool failure; side check: own 7763.1 and 430.0; hand LOO 124.2 and 129.3; no decoy | A: park. B: fix the tool (single-sequence input without mafft, with a test) and re-run. C: replace the human reference by its DNA-binding domain region. | B in a later change, with C considered: the 3,418-residue human protein dominates the model. Until then `brca2` is not in the combined table. |
| 4 | Floors from a partial LOO | `nbs1` 33.9 (2 of 3 not found), `atrip` 17.0 (2 of 3), `rad9` 9.7 (1 of 2), `tp53bp1` 24.2 (1 of 2), `alkb` 74.6 (1 of 3) | A: keep the rule values. B: treat as undefined and park. | B for `rad9` (9.7), `atrip` (17.0), `tp53bp1` (24.2) and `nbs1` (33.9): the floors are near the noise level of a search over 23,000 proteomes. A for `alkb` (probe step; the floor 74.6 is from the two human references). |
| 5 | Very low floors with every reference found | `rad55` 16.1, `rad1` 18.3, `rev7` 22.5, `polx` 25.0, `tdp1` 30.2, `topbp1` 31.3, `tipin` 37.0, `csa` 46.6, `alka` 47.4, `rad17` 49.8 | A: search at the rule value and filter later. B: add references before the search. C: park the weakest. | A for the first search, with the result reported as "search hits", not as step calls. The owner's rule sets the value; a higher cutoff is recovered by filtering on score. B for `polx` and `rev7`, where decoys score 2 to 4 times the floor. |
| 6 | Steps where a non-target is at or above the floor | 15 steps (section 4). Ratios of best non-target to floor: `polx` 4.1, `rev7` 2.2, `exo1` 1.8, `dun1` 1.7, `chek2` 1.5, `rdh54` 1.4, `mlh3` 1.4, `rad59` 1.3, `rad52` 1.2, `rad55` 1.2, `alka` 1.1, `cry_dash` 1.1, `msh3` 1.02, `mlh2` and `fbh1` 1.0 (the decoy that sets the floor) | Keep the rule values and rely on placement. | Keep. Mark these 15 as "placement needed". For `exo1` the non-target is DIN7, a close paralog of Exo1 in *S. cerevisiae* by its UniProt family; whether Din7-type genes should count for `exo1` is a curation question: UNVERIFIED. |
| 7 | Which paralog steps need a tree first | By sibling score: `mlh3`, `mlh2`, `msh3`, `cry_dash`, `rdh54`, `chek2`, `dun1`, `rad59`, `fbh1`. By decoy score: `polx`, `rev7`, `exo1`, `rad52`, `rad55`, `alka` | A: trees for these 15 first, score-only calls for the rest. B: trees for all 65 steps marked `tree`. | A for the first pass, B before any report. The score test uses yeast references only. |
| 8 | Reference-as-decoy pairs counted by `score_refs_decoys.py` | 44 steps; 4 `min_score` values change | A: leave the tool, use the corrected columns. B: change the tool to skip a decoy whose accession is an own reference, with a test. | B in a later change. The same defect is in the ROS note (row 5) and the metal note. Here it changes rule values, which it did not there. |
| 9 | `score_refs_decoys.py` has no way to skip a step | one step (`brca2`) failed a 17-step job | A: leave. B: catch the build error per step and report it in `step_scores`. | B in a later change, with a test. |
| 10 | The Eso1 cut | residues 1-567 of 872; boundary between 567 and 643 not measured | A: accept as PROPOSED. B: cut at another point. C: drop Eso1 (then `polh` is a single-reference step). | A. |
| 11 | Narrow references | 65 of 91 steps Ascomycota only; 53 steps with 2 species | A: search as is. B: add reviewed or unreviewed references from Pezizomycotina and Basidiomycota first. | A for the first search, and read no absence outside the yeasts as a loss. B before any gain/loss analysis. |
| 12 | Sign-off to run the genome search | 85 steps in `results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv` | Run after the owner signs off, with or without the steps of rows 1, 4 and 5. | Decide rows 1, 2, 3 and 4 first. I did not run any search. |

## 10. Combined `min_scores` table (PROVISIONAL)

File: `analysis/pathway_census/results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv` (85 rows; git-ignored; force-added). Columns: `step, min_score, basis, n_refs, rule_min_score`. `rule_min_score` equals `min_score` in every row. 81 rows have the basis "lowest leave-one-out score" and 4 the basis "highest decoy score (single reference, floor)" with the own reference excluded (section 3). It does not contain `ctip`, `xlf`, `xrcc4`, `clspn`, `hus1`, `brca2`.

sha256: `9a454d399617d0cb917915534f9def3536a4fb76290fa89168ffa5c8b25bd91e`

The summary table `results/step2/dna_repair_step2_summary.PROVISIONAL.tsv` (91 rows) has sha256 `262e5db84ee2a706de1f4fece6d7e6f07873fc86d691f884f91080790c959e70`. The sibling table `results/step2/dna_repair_all/sibling_cross_scores.PROVISIONAL.tsv` (322 rows) has sha256 `e41413a2a88221edd4bb63636adb7f8e7b3714cb13402871c814cc863203839b`.

This table must not be used for a search before the owner decides rows 1 to 4 of section 9.

## 11. Not done here

- No genome search, no chunking, no step 3 or step 4.
- No tree and no placement. No joint tree.
- No override, no `--scale`, no lowered cutoff. No change to `make_min_scores.py`, `score_refs_decoys.py`, `build_step_hmms.py` or `target_scores_at_min.py`.
- No new decoy and no new reference. The only reference change is the Eso1 cut.
- No test of the HMMs against proteins outside the reference and decoy sets.
- No per-domain HMM. Each step HMM is built from full-length references (Eso1 cut excepted), although the candidate-set note proposes domain cuts for several steps.
- No check why mafft accepts one single sequence and refuses another.
- No comparison of `polh` with and without the cut.
- The owner questions Q5, Q6 and Q9 of the candidate-set note are still open. No step was added.

## 12. Files

- Code: `bin/target_scores_at_min.py`, `tests/test_target_scores_at_min.py`, `slurm/target_scores_at_min.sbatch` (copied unchanged from the ROS worktree); `slurm/scratch_tmp_wrapper.sbatch`, `curation_scripts/dna_repair/step2_summary.py`, `step2_single_ref_floor.py`, `pfam_domains.py`, `polh_pfam_domains.tsv` (new).
- Results (git-ignored; small tables force-added): `results/step2/<id>/` for the 8 ids (tables and `RUN.md`), `results/step2/dna_repair_all/` (`sibling_cross_scores`, union table, `RUN.md`), `results/step2/dna_repair_step2_summary.PROVISIONAL.tsv`, `results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv`.
- Not committed: HMMs (`results/hmms/<id>/`, 56 MB), the union copies (`results/step2/dna_repair_all/union_refs/`, `union_hmms/`), `results/step2/dna_repair_hr/refs_without_brca2/`, job logs (`results/step2/logs/`).
