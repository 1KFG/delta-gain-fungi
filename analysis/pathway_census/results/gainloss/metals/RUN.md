# Gain and loss of the placed metal and siderophore steps (6 modelled of 7 placed)

Date: 2026-11-29. MEASURED unless marked PROPOSED or UNVERIFIED. Calls PROVISIONAL (pathway files `verified: false`). Branch `pathway-census-ros-metal-placement`, worktree `DeltaGain_Fungi_wt_rm_place`. Same method as `results/gainloss/ros/RUN.md` (read it for the command lines; only the set name and `steps.config.tsv` change). No BUSCO filter. No Pagel run. Software versions and the reproduction check: see `results/gainloss/ros/RUN.md` (castor 1.8.5, ape 5.8.1; the earlier runs list 1.7.10 and 5.7.1).

## Steps
Placed steps with label `target` (rows "carried forward" of `results/step5/ros_metal/step_labels.tsv`): ccs1 (`sod2_joint`), pca1_cd_atpase (`p1b2_joint`), nrps_fusarinine_type, nrps_coprinoferrin_type (`nrps2_joint`), laccase_abr2, mco_abr1, laccase_diphenol (`mco2_joint`). Present among 1,650 genus representatives with data (`calls_all_steps.summary.tsv`): 1,092; 849; 336; 107; 7; 84; 1.
**Not modelled:** laccase_diphenol (1 present representative; rule: at least 5 present tips). It is in `calls_all_steps.tsv` and `steps.config.all.tsv`. `steps.config.tsv` has the six modelled steps. Present tips in the 1,609 tips with data: 1,086; 845; 334; 107; 7; 84 (`summary_steps.tsv`).
The MCO steps are melanin-pathway step ids. They are in this set because the MCO tree (`mco2_joint`) was built in the ROS/metal placement run with `ferroxidase_fet3`. Owner to confirm the topic assignment. `ccs1` belongs to the `copper` pathway (SOD chaperone) and is in this set by pathway; it is on the SOD tree.

## Jobs
| job | what | elapsed |
|---|---|---|
| local (session job) | ASR, events, 10,000 permutations (`gl_runr_local.log`) | 52 s (the SLURM job 32576703 for this set was cancelled while pending, `AssocGrpCpuLimit`) |
| 32580389 (4 tasks) | null, prevalence-matched, 500 replicates per task, partition `intel`, 1 CPU, `--time=03:00:00` | 01:19:44 to 01:21:45 per task (9.5 to 9.8 s per replicate), all COMPLETED |

Null command: `slurm/gainloss_null_models.sbatch` with `GL_PRIMARY=$G/metals NULL_OUT=$G/metals_null NULL_NREP=500 NULL_TOL=0.1`, `--array=1-4`. No `--force_er` was needed: no step has a gain rate of 0 and a lower AIC for ARD that blocks matching, and the probe (`bin/probe_matched_null.R`, `metals_null/probe_matched.log`) found a matched draw for every step (4 to 4,297 draws).

## Results in one place (from `summary_steps.tsv`, `summary_pairs.tsv`, `null_summary.tsv`)
- ARD has the lower AIC for 5 steps (delta AIC -17.5 to -239.7); ER for laccase_abr2 (ARD worse by 2.0).
- Gains / losses / uncertain: ccs1 1 / 96 / 26; pca1_cd_atpase 44 / 96 / 197; nrps_fusarinine_type 0 / 107 / 130; nrps_coprinoferrin_type 0 / 32 / 93; laccase_abr2 4 / 0 / 0 (7 present tips); mco_abr1 1 / 44 / 116.
- Matched null: 0 of 60 co-gain and co-loss tests with q below 0.05 (smallest p 0.040). The tree-blind permutation test has 3 tests below 0.05.

## Sensitivity: Fet3 dual-hit proteins removed from mco_abr1 (`../metals_sens_mco_abr1_no_fet3/`)
`bin/sens_mco_abr1_no_fet3.py` removes the 254 assigned `mco_abr1` proteins that also have a `ferroxidase_fet3` candidate row. Result: 1,645 genomes keep a call (of 1,895); 66 of the 84 present tips remain. One-step run (`run_gainloss_roots.R`, 100 permutations): ARD, 1 gain, 45 losses, 106 uncertain (main run: 1, 44, 116). No null and no co-event test.

## Deviations and failures
- First submission of the roots job to partition `intel` stayed pending (job 32576703); I cancelled it and ran the same R call locally.
- Only the prevalence-matched null was run (not the as-specified null). Pagel was not run.
