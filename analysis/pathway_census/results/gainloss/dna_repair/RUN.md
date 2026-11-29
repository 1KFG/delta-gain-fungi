# Gain and loss of the placed DNA repair steps (45 modelled steps in 8 modules)

Date: 2026-11-29. MEASURED unless marked PROPOSED or UNVERIFIED. Calls PROVISIONAL (8 pathway files `verified: false`). Branch `pathway-census-dnarepair`.
Same method as `results/gainloss/mycosporine/RUN.md` and the melanin runs (read only, branch `pathway-census-gainloss-melanin-myco`): same tree (`tree.noMicrosporidia.nwk`, `cmp` identical to the melanin worktree file; 1,643 to 1,613 tips; `dropped_tips.txt` identical), Blastocladiomycota root (6 tips) with Chytridiomycota (36 tips) as second root, Mk models ER and ARD (castor), model with the lower AIC, 0.8 rule, 10,000 permutations, tree-aware simulation null N = 2,000 (variants `stationary` and prevalence-matched, window 10%). No BUSCO filter. No Pagel test (not run).

## Steps and modules (PROPOSED grouping)
Steps: label `target` in `results/step5/dna_repair_v3/step_labels.b100.PROVISIONAL.tsv` (46). Module = the pathway file (`pathways/dna_*.yaml`, `id`) that lists the step; each of the 81 steps is in exactly one file. `step_module_target.tsv` lists step, module, tree, source. `rad6` source is `results/step5/dna_repair/rad6` (not in `dna_repair_v3`). Module sizes (target steps / modelled): mmr 9/9, ber 8/8, ner 7/7, hr 7/6, tls 5/5, uv_direct 5/5, dna_damage_sensing_checkpoint 3/3, nhej 2/2. Not modelled: `blm` (2 present, 1,618 absent among tips with data; rule: at least 5 present and 5 absent; `steps_modelled_check.tsv`).
Genus representatives: `BFD_dashboard/atlas_data/phylo/genus_representatives.tsv` (1,654 genomes, 1,654 genera, one genome per genus). Same file as all earlier runs. The rule that chose the genome per genus is not documented where I looked (UNVERIFIED).

## Commands (cwd analysis/pathway_census; env: PC_ROOT=$PWD; R/4.2.0; /usr/bin/python3.12)
```
bash curation_scripts/dna_repair_gainloss/dr_gl_setup.sh      # config, make_calls_table.py (--prefix-aliases results/manifests/prefix_aliases.6rows.tsv), drop_phylum_calls.py, prune_tree_tips.R, dr_gl_filter_steps.py
export GL_TREE=$PWD/results/gainloss/dna_repair/tree.noMicrosporidia.nwk GL_ROOTS=Blastocladiomycota,Chytridiomycota GL_NPERM=10000 GL_OUT=$PWD/results/gainloss/dna_repair/<module>
sbatch --export=ALL -p intel --constraint="" --time=01:00:00 slurm/gainloss_run_roots.sbatch          # one job per module
export GL_PRIMARY=<module dir> NULL_OUT=<module>_null NULL_NREP=<500|1000|2000>
NULL_TOL=0   sbatch --export=ALL -p intel --constraint="" --time=03:00:00 --array=1-N slurm/gainloss_null_models.sbatch
NULL_TOL=0.1 sbatch --export=ALL -p intel --constraint="" --time=03:00:00 --array=1-N slurm/gainloss_null_models.sbatch
Rscript bin/summarise_null_models.R <module dir> <module>_null ; python3.12 bin/summarise_gainloss_set.py --set-dir <module dir> --null-dir <module>_null
python3.12 curation_scripts/dna_repair_gainloss/dr_calls.py --root $PWD --out-dir results/gainloss/dna_repair/calls_all_genomes --taxonomy .../Fungi_BFD_runs/tables/species.parquet
python3.12 curation_scripts/dna_repair_gainloss/dr_report_tables.py --root $PWD
```
Null tasks: N = 2,000 per variant, split as mmr, ber, ner 4 x 500; hr, tls, uv_direct 2 x 1,000; sensing, nhej 1 x 2,000 (`null_submit.tsv`). Versions: castor 1.7.10, phytools 1.2.0, ape 5.7.1, phangorn 2.10.0 (R 4.2.0).

## Jobs (partition intel, 1 or 2 CPUs per job, 4 GB (null) or 8 GB (ASR); all COMPLETED unless marked)
- ASR, events, permutations: 8 jobs (32576880 to 32576887), 20 s to 1 min 44 s each.
- Null, stationary: 20 tasks, 13 min 55 s to 1 h 00 min 30 s per task.
- Null, prevalence-matched: 20 tasks (17 with the stationary root, 3 with the asr root; see Failures), 1 h 04 min to 1 h 52 min per task.
- **Failures:** the matched null of `nhej` (job 32577991) and `tls` (32577997, 2 tasks) stopped after 8 min with "no simulated vector within the prevalence window after 2e+06 draws". Cause (MEASURED in `sim_params.tsv`): the best model of `ku70` and `polk` is ARD with a gain rate of 3.4e-09 and 0, so a stationary root has no present tips. Rerun with `NULL_ROOT=asr` (root state drawn from the reconstructed root probability, 1.0 for both): jobs 32579755 (1 task, 1 h 10 min) and 32579756 (2 tasks, 1 h 31 min). Variant name `asr_match0.1`. The stationary variant of these two modules ran and is a poor null for `ku70` and `polk`.
- No other job failed.

## Problems to read before using the numbers
- **`xpg`: degenerate Mk fit.** ER and ARD rates are 4.7e6 to 3.3e8 (ER AIC 2232.5, ARD 497.4, delta -1735.2). The ASR is not credible and the simulation null for `xpg` is tree-blind (null gains 0.14). Its 4 significant pairs in `ner` (`rad16_ggr`, `xpb`, `ercc1`, `xpf` with `xpg`) are not interpreted.
- `dmc1`: gain count 27 in `gainloss_counts.tsv` but 22 tip + 6 internal = 28 in the edge table. Cause not checked (UNVERIFIED). All other steps agree.
- Chytridiomycota root: gains, losses or uncertain differ from the Blastocladiomycota root in 25 of 45 steps (gains in 13 steps, losses in 8; totals 823 vs 826 gains and 3,355 vs 3,354 losses).
