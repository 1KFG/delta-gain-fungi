# Gain and loss of the placed metal and siderophore steps (6 modelled of 7 placed)

Date: 2026-11-29. MEASURED unless marked PROPOSED or UNVERIFIED. Calls PROVISIONAL (pathway files `verified: false`). Branch `pathway-census-ros-metal-placement`, worktree `DeltaGain_Fungi_wt_rm_place`. Same method as `results/gainloss/ros/RUN.md` (read it for the command lines; only the set name and `steps.config.tsv` change). No BUSCO filter. No Pagel run. Software versions and the reproduction check: see `results/gainloss/ros/RUN.md` (castor 1.8.5, ape 5.8.1; the earlier runs list 1.7.10 and 5.7.1).

## Steps
Placed steps with label `target` (rows "carried forward" of `results/step5/ros_metal/step_labels.tsv`): ccs1 (`sod2_joint`), pca1_cd_atpase (`p1b2_joint`), nrps_fusarinine_type, nrps_coprinoferrin_type (`nrps2_joint`), laccase_abr2, mco_abr1, laccase_diphenol (`mco2_joint`). Present among 1,650 genus representatives with data (`calls_all_steps.summary.tsv`): 1,092; 849; 336; 107; 7; 66; 1. (mco_abr1 was 84 before the Fet3 ruling of 2026-11-29.)
**Not modelled:** laccase_diphenol (1 present representative; rule: at least 5 present tips). It is in `calls_all_steps.tsv` and `steps.config.all.tsv`. `steps.config.tsv` has the six modelled steps. Present tips in the 1,609 tips with data: 1,086; 845; 334; 107; 7; 66 (`summary_steps.tsv`).
The MCO steps are melanin-pathway step ids. They are in this set because the MCO tree (`mco2_joint`) was built in the ROS/metal placement run with `ferroxidase_fet3`. Owner to confirm the topic assignment. `ccs1` belongs to the `copper` pathway (SOD chaperone) and is in this set by pathway; it is on the SOD tree.

## Update 2026-11-29 (owner ruling): Fet3 dual-hit proteins removed from `mco_abr1`
The 254 assigned `mco_abr1` proteins that also have a `ferroxidase_fet3` candidate row are removed from the `mco_abr1` call (owner: Fet3 hits near ABR1 are not MCO-ABR1 type). `bin/ros_metal_calls.py` does this by default; option `--keep-fet3-dual` restores the old rule. Record file: `results/calls_ros_metal/mco_abr1_fet3_dual_removed.tsv` (254 proteins). Filtered source table: `results/calls_ros_metal/mco_abr1_no_fet3dual.assigned.tsv.zst` (1,661 assigned rows of 1,915). `steps.config*.tsv` of this set point to it. Genomes with an `mco_abr1` call: 1,895 to 1,645 (of 23,376). Present tips: 84 to 66.
Everything for the set was rerun with the same method: `make_calls_table.py` (all-steps and six-step configs), `drop_phylum_calls.py`, `run_gainloss_roots.R` (10,000 permutations, local, 55 s), `gainloss_events_by_clade.py`, `gainloss_root_compare.py`, then the **full** prevalence-matched null (4 tasks of 500 = 2,000 replicates for all six steps, one q-value family) and `summarise_null_models.R`, `summarise_gainloss_set.py`. Checks against the earlier files in git: calls of the five other steps are identical (only `mco_abr1` changed: 18 tips); gains, losses, uncertain branches and present tips of the five other steps are identical; the log-likelihood of 7 of 20 non-mco rows moved by 0.00004 to 0.0086 (optimiser noise; counts did not move). Number of tests unchanged (60 pair-by-type tests; 120 rows in `co_events.tsv` for two roots), so the BH correction has the same size. Tree-blind permutation q changed for one non-mco pair (ccs1 x pca1_cd_atpase co-gain, 0.197 to 0.237) because BH ranks changed.
The null was rerun in full because replicate draws are random: the five other steps' null p-values moved in 5 of 40 non-mco all-edge tests (largest change 0.009; every q stays 1.0). The observed counts of those tests did not change.
Null run: local, 4 tasks of 500 replicates in the session job (4 CPUs, partition `intel` allocation), `slurm/gainloss_null_local.sh metals <task>`, 7,521 to 7,740 s per task (15.0 to 15.5 s per replicate; the SLURM run of the first version took 9.5 to 9.8 s). The old SLURM logs `gl_null5_32580389_*.log` in `metals_null/` belong to the first version of the null and were not deleted (deletions in shared storage are not mine to make).
New `mco_abr1` result (Blastocladiomycota root): ARD (delta AIC -158.9; ER 432.9, ARD 274.0), 1 gain, 45 losses, 106 uncertain (main run before: 1, 44, 116). ER: 27 gains, 8 losses, 13 uncertain. Chytridiomycota root: ARD 1, 45, 118. Parsimony gains 28 to 31.
Matched null for `mco_abr1`: present tips 64.9 (95% 60 to 72) against 66 observed; null gains 3.16, losses 31.0 (observed 1 and 45).
Co-events: 0 of 60 tests with q below 0.05 (smallest p 0.046, ccs1 x pca1_cd_atpase co-gain; all q 1.0); 0 of 60 internal-edge tests. The tree-blind permutation test has 3 tests below 0.05 (same 3 pairs as before; the q of nrps_fusarinine_type x mco_abr1 changed from 0.037 to 0.0099).
The sensitivity folder `../metals_sens_mco_abr1_no_fet3/` is superseded by this main run (same gain, loss and uncertain counts); it is kept as a record.

## Jobs (first version of the run, before the update above)
| job | what | elapsed |
|---|---|---|
| local (session job) | ASR, events, 10,000 permutations (`gl_runr_local.log`) | 52 s (the SLURM job 32576703 for this set was cancelled while pending, `AssocGrpCpuLimit`) |
| 32580389 (4 tasks) | null, prevalence-matched, 500 replicates per task, partition `intel`, 1 CPU, `--time=03:00:00` | 01:19:44 to 01:21:45 per task (9.5 to 9.8 s per replicate), all COMPLETED |

Null command: `slurm/gainloss_null_models.sbatch` with `GL_PRIMARY=$G/metals NULL_OUT=$G/metals_null NULL_NREP=500 NULL_TOL=0.1`, `--array=1-4`. No `--force_er` was needed: no step has a gain rate of 0 and a lower AIC for ARD that blocks matching, and the probe (`bin/probe_matched_null.R`, `metals_null/probe_matched.log`) found a matched draw for every step (4 to 4,297 draws).

## Results in one place (from `summary_steps.tsv`, `summary_pairs.tsv`, `null_summary.tsv`)
- ARD has the lower AIC for 5 steps (delta AIC -17.5 to -239.7); ER for laccase_abr2 (ARD worse by 2.0).
- Gains / losses / uncertain: ccs1 1 / 96 / 26; pca1_cd_atpase 44 / 96 / 197; nrps_fusarinine_type 0 / 107 / 130; nrps_coprinoferrin_type 0 / 32 / 93; laccase_abr2 4 / 0 / 0 (7 present tips); mco_abr1 1 / 45 / 106 (after the 2026-11-29 Fet3 ruling; 1 / 44 / 116 before).
- Matched null: 0 of 60 co-gain and co-loss tests with q below 0.05 (smallest p 0.046 after the 2026-11-29 rerun; 0.040 before). The tree-blind permutation test has 3 tests below 0.05.

## Earlier sensitivity: Fet3 dual-hit proteins removed from mco_abr1 (`../metals_sens_mco_abr1_no_fet3/`; now the main run)
`bin/sens_mco_abr1_no_fet3.py` removes the 254 assigned `mco_abr1` proteins that also have a `ferroxidase_fet3` candidate row. Result: 1,645 genomes keep a call (of 1,895); 66 of the 84 present tips remain. One-step run (`run_gainloss_roots.R`, 100 permutations): ARD, 1 gain, 45 losses, 106 uncertain (main run: 1, 44, 116). No null and no co-event test.

## Deviations and failures
- First submission of the roots job to partition `intel` stayed pending (job 32576703); I cancelled it and ran the same R call locally.
- Only the prevalence-matched null was run (not the as-specified null). Pagel was not run.
