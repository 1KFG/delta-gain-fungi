# Gain and loss of the placed ROS steps (sod_cuzn, sod_cu_only, nox_a, nox_b)

Date: 2026-11-29. MEASURED unless marked PROPOSED or UNVERIFIED. Calls PROVISIONAL (pathway `antioxidant_ros` verified: false). Branch `pathway-census-ros-metal-placement`, worktree `DeltaGain_Fungi_wt_rm_place`. Same method as `results/gainloss/mycosporine/RUN.md` in the branch `pathway-census-gainloss-melanin-myco` (read only), except for the points under "Deviations". No BUSCO filter. No Pagel run.

## Steps (`steps.config.tsv`; all four are modelled)
Placed steps with label `target` in `results/step5/ros_metal/step_labels.tsv` (rows "carried forward"): sod_cuzn (`results/calls_ros_metal/sod_cuzn_floor140.assigned.tsv.zst`: `sod2_joint` plus the 1,070 rows of `sod2_floor_rest`, floor 140), sod_cu_only (`sod2_joint`), nox_a and nox_b (`nox07_joint`). Present tips (1,609 with data): 1,381; 1,026; 745; 619 (`summary_steps.tsv`).

## Commands
```
# env: module unload R; module load R/4.2.0 ; Python /usr/bin/python3.12 ; cd analysis/pathway_census ; G=results/gainloss
B=/bigdata/stajichlab/shared/projects/BFD
/usr/bin/python3.12 bin/ros_metal_calls.py --root $PWD --taxonomy $B/Fungi_BFD_runs/tables/species.parquet --out-dir results/calls_ros_metal
/usr/bin/python3.12 bin/make_calls_table.py --reps $B/BFD_dashboard/atlas_data/phylo/genus_representatives.tsv --taxonomy $B/Fungi_BFD_runs/tables/species.parquet \
   --search-dir results/search/ros_metal_full --config $G/ros/steps.config.tsv --root $PWD --prefix-aliases prefix_aliases.ros_metal.tsv --out $G/ros/calls_pre_drop.tsv
/usr/bin/python3.12 bin/drop_phylum_calls.py --calls $G/ros/calls_pre_drop.tsv --phylum Microsporidia --out $G/ros/calls.tsv --dropped-list $G/ros/dropped_tips.txt
Rscript bin/prune_tree_tips.R <phyling FastTree support treefile> $G/ros/dropped_tips.txt $G/tree.noMicrosporidia.nwk   # 1,643 -> 1,613 tips; cmp: identical to the carotenoid/melanin file
export PC_ROOT=$PWD GL_TREE=$PWD/$G/tree.noMicrosporidia.nwk GL_ROOTS=Blastocladiomycota,Chytridiomycota GL_NPERM=10000 GL_OUT=$PWD/$G/ros
sbatch --export=ALL -p intel --constraint="" --time=01:00:00 slurm/gainloss_run_roots.sbatch                 # job 32576702
# null (local, 4 tasks of 500, 1 CPU each, in the session job; SLURM jobs stayed pending earlier):
FORCE_ER=sod_cuzn slurm/gainloss_null_local.sh ros <task 1..4>      # = run_null_sim_models.R --nrep 500 --root stationary --match_tol 0.1 --force_er sod_cuzn
Rscript bin/summarise_null_models.R $G/ros $G/ros_null
/usr/bin/python3.12 bin/summarise_gainloss_set.py --set-dir $G/ros --null-dir $G/ros_null
/usr/bin/python3.12 bin/gainloss_events_by_clade.py --set-dir $G/ros ; /usr/bin/python3.12 bin/gainloss_root_compare.py --set-dir $G/ros
```
The genus representatives are the rows of `BFD_dashboard/atlas_data/phylo/genus_representatives.tsv` (sha256 b8ea50d3b12b8f2c559007c4373fcb458c77aee8f054a74cbb3d916209a3febe). The same file as the earlier runs; the selection rule inside it was not re-derived.

## Versions
R 4.2.0 (module R/4.2.0); castor 1.8.5; ape 5.8.1 (printed with packageVersion in this session). The earlier gain/loss runs list castor 1.7.10 and ape 5.7.1. The installed versions differ; the effect on the counts was not tested (UNVERIFIED). Python 3.12.

## Jobs
| job | what | elapsed |
|---|---|---|
| 32576702 | ASR, events, 10,000 permutations (partition `intel`, 2 CPUs) | 00:00:39, COMPLETED |
| local, 4 tasks | null, prevalence-matched (window 10%), 500 replicates per task | 3,882 s, 4,017 s, 4,702 s, 5,146 s (7.8 to 10.3 s per replicate, 4 tasks sharing 4 CPUs) |

Each null task took 65 to 86 min, in line with the 1 to 1.5 h guideline for the upper end.

## Deviations and failures
- **First null run failed.** All four tasks stopped with "no simulated vector within the prevalence window after 2e+06 draws". Cause: `sod_cuzn` has an ARD gain rate of 0 (boundary); the stationary root is then "absent" and the simulation cannot reach 1,381 present tips. I deleted those four logs when restarting. Fix: option `--force_er` (new, default off) in `bin/run_null_sim_models.R` and `fit_params_by_aic`; `sod_cuzn` is simulated and refitted under ER (AIC 860.5 against 848.2 for ARD). `sim_params.tsv` lists the model per step. The observed analysis still uses the model with the lower AIC (ARD).
- Only the prevalence-matched null was run (not the as-specified stationary null). Pagel was not run.


## Reproduction check of the environment (MEASURED, this session)
Because castor and ape differ from the versions of the melanin/mycosporine runs, `bin/run_gainloss_roots.R` was run on the committed mycosporine `calls.tsv` of the branch `pathway-census-gainloss-melanin-myco` (Blastocladiomycota root, 100 permutations, scratch output) and compared with that run's `gainloss_counts.tsv`. Present tips, ER gains and losses, and ARD gains are equal. ARD differs in two cells: ddgs uncertain 113 (new) against 111 (old); omt losses 153 against 152 and uncertain 91 against 93. So counts can move by 1 to 2 branches with the installed versions. The same check was not run for the carotenoid files.
