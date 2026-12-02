# Four-step gain/loss re-run on the current (epa-ng 0.999/10000) placement files, without ggpp_synthase

Date: 2026-11-29. Branch `pathway-census-pigment-replace`. MEASURED unless marked UNVERIFIED. All calls PROVISIONAL.

## Why
Owner decision 2026-11-29: `ggpp_synthase` is read as "family present" (its placement target is unstable on every tree tested). The gain/loss analysis must not use it. This run repeats the four-step run `carotenoid_noMicro_blasto` (wt_realdata, 2026-11-22) for `phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase` and `cart`, with the placement files of the epa-ng 0.999/10000 re-placement of 2026-11-28.

## Result (short)
Gains, losses, uncertain branches, model choice (ARD better than ER by AIC for all four steps), co-event counts, permutation p and q are identical to the earlier four-step run. `co_events.tsv`, `edge_events_primary.tsv`, `threshold_sensitivity.tsv`, `calls.tsv`, `dropped_tips.txt`, `tree.noMicrosporidia.nwk` and `tree.rooted.primary.nwk` are byte-identical to the old files (`cmp`). In `gainloss_counts.tsv` all count columns are equal in 16 of 16 rows; fitted rates, log-likelihoods and AIC differ in the sixth digit or later (largest relative difference 1.2e-4). Details: `compare_vs_4steps.counts_compare.tsv`. The note `docs/superpowers/notes/2026-11-29-carotenoid-gainloss-rerun.md` has the comparison and the replacement wording for REPORT sections 1, 6g and 6h.

## Inputs
- Placement files (worktree `wt_pigment`, `analysis/pathway_census/results/step5/epa999/carotenoid/<tree>/assigned.PROVISIONAL.tsv`; epa-ng `--filter-acc-lwr 0.999 --filter-max 10000`, job 32539065 in `results/step5/epa999/jobs.txt`): `phytoene_synthase_v2`, `phytoene_desaturase`, `lycopene_cyclase_v2`, `cart` (config `steps.config.tsv`; same trees as the old run).
- Old files (read only): `wt_realdata/analysis/pathway_census/results/step5/carotenoid/<tree>/assigned.PROVISIONAL.tsv` (epa-ng default 0.99, 7 placements). Comparison per step: `compare_vs_4steps.assigned_compare.tsv`. For all four steps: 0 label differences, 0 rows or genomes in one file only. Support values differ in 2,227 rows (phytoene_synthase_v2, of 10,863), 979 (phytoene_desaturase, of 9,784), 1,659 (lycopene_cyclase_v2, of 9,530) and 280 (cart, of 5,533); largest difference 0.329.
- Search status: `results/search/carotenoid_full/searched.chunk0000{0..5}.tsv` (copied from `wt_realdata`, not committed). Genus representatives: `BFD_dashboard/atlas_data/phylo/genus_representatives.tsv`. Taxonomy: `Fungi_BFD_runs/tables/species.parquet`. Tree: `BFD_dashboard/atlas_data/phylo/results/protein/buildtree/fungi_odb10/fasttree/protein-atlas_genus_reps-taxa_1654.fungi_odb10.fasttree.support.treefile`.
- sha256 (this folder): calls.tsv 5b3640f7490af3dc3ddcb5a69760e61c74d0a5f3e00ac76de88ac4b123b7f06b; tree.noMicrosporidia.nwk f6c4a699c1dee42cf7815d00002951e314d5a5c49c76fa6029a546fc89758492; steps.config.tsv 8249ce8c965066bf0d927a2a57e6f709eacfca05590dffd544b8bf0da3e229b2.
- sha256 (placement files): phytoene_synthase_v2 d353dce93a7b8c4c7ce4678f6bd68aaaebe28c3cdc383a0a9d534373673074d3; phytoene_desaturase 9828b8636290b5fbc194b2cc3610d6fe59a29f285eaabb93545c5669967b1c0d; lycopene_cyclase_v2 c5a34b7a27771a19f741f76ce4ee536d6eba9e423640b076b93d37b3a3b6093c; cart 4fb7ced5f05795779bc29e80fe23e1446795420692d10c858bffe8736786925a.
- The source tree file has sha256 cfef37ca5fd69a195b8c051acd4e1a57bb61faa48521b4a2870166e9d900eaf7 (mtime 2026-11-12). After pruning the 30 Microsporidia tips the result equals the old `tree.noMicrosporidia.nwk` byte for byte.

## Commands (run from `analysis/pathway_census`; Python 3.12 `/usr/bin/python3.12`; R 4.2.0 inside SLURM jobs)
```
B=/bigdata/stajichlab/shared/projects/BFD
O=results/gainloss/carotenoid_noMicro_blasto_4steps_v2
/usr/bin/python3.12 bin/make_calls_table.py --reps $B/BFD_dashboard/atlas_data/phylo/genus_representatives.tsv \
   --taxonomy $B/Fungi_BFD_runs/tables/species.parquet --search-dir results/search/carotenoid_full \
   --config $O/steps.config.tsv --root $PWD --out $O/calls_all.tsv        # no --prefix-aliases, as in the old run
/usr/bin/python3.12 bin/drop_phylum_calls.py --calls $O/calls_all.tsv --phylum Microsporidia --out $O/calls.tsv --dropped-list $O/dropped_tips.txt
Rscript bin/prune_tree_tips.R <support treefile> $O/dropped_tips.txt $O/tree.noMicrosporidia.nwk
# gain/loss (job 32576623, partition intel, 2 CPUs; the .sbatch default partition and constraint were overridden):
PC_ROOT=$PWD GL_TREE=$PWD/$O/tree.noMicrosporidia.nwk GL_OUT=$PWD/$O GL_ROOTS=Blastocladiomycota,Chytridiomycota GL_NPERM=10000 \
   sbatch -p intel --constraint= --cpus-per-task=2 slurm/gainloss_run_roots.sbatch
# simulation null, prevalence-matched (job 32576777, array 1-8%2, 1 CPU per task, intel, seed 20261122 + 1000 x task, 250 replicates per task):
PC_ROOT=$PWD GL_PRIMARY=$PWD/$O NULL_OUT=$PWD/$O/null NULL_NREP=250 NULL_TOL=0.1 sbatch -p intel --constraint= --array=1-8%2 slurm/gainloss_null.sbatch
Rscript bin/summarise_null.R $O $O/null
/usr/bin/python3.12 bin/compare_4steps_v2.py --old-assigned-root <wt_realdata pathway_census> --new-assigned-root $PWD \
   --old-gl <wt_realdata>/results/gainloss/carotenoid_noMicro_blasto --new-gl $O --out-prefix $O/compare_vs_4steps
```
Roots: `GL_ROOTS=Blastocladiomycota,Chytridiomycota` (first = primary), as the old run (root tips: Opisthosporidia 3, Blastocladiomycota 6, Chytridiomycota 36; the output has the two roots). The old run's root list was inferred from its output, not recorded in its RUN.md (UNVERIFIED that the command line was the same; the root column of `gainloss_counts.tsv` has the same two roots).
Seeds: the permutation test uses seed `1000 + k` for pair k (in `run_gainloss_roots.R`); the simulation null uses `20261122 + 1000 x task` (default of `run_null_sim.R`).
Versions (job 32576809, `versions.log`): R 4.2.0; ape 5.7.1; castor 1.7.10; phytools 1.2.0; phangorn 2.10.0 (same as the old run).

## Calls table check (MEASURED)
With the OLD assigned files in the config, the same two commands give a `calls.tsv` that is byte-identical to the old `carotenoid_noMicro_blasto/calls.tsv` (with or without `--prefix-aliases`). With the new files the result is also byte-identical. Present / absent counts among the 1,654 representatives: phytoene_synthase 743 / 907, phytoene_desaturase 693 / 957, lycopene_cyclase 688 / 962, cart 217 / 1,433 (4 NA each); among the 1,609 tips with data: 737 / 872, 687 / 922, 683 / 926, 217 / 1,392.

## Counts (ARD, Blastocladiomycota root, 0.8 rule; gains tip/internal, losses tip/internal from `edge_events_primary.tsv`)
| step | present / absent | gains | losses | uncertain | gains tip / int | losses tip / int | AIC ER minus ARD |
|---|---|---|---|---|---|---|---|
| phytoene_synthase | 737 / 872 | 13 | 85 | 77 | 11 / 2 | 65 / 20 | 53.1 |
| phytoene_desaturase | 687 / 922 | 13 | 117 | 64 | 9 / 4 | 94 / 23 | 106.9 |
| lycopene_cyclase | 683 / 926 | 15 | 103 | 75 | 13 / 2 | 82 / 21 | 92.2 |
| cart | 217 / 1,392 | 5 | 39 | 17 | 4 / 1 | 34 / 5 | 154.0 |

Co-events (observed branches; q = BH over 24 tests): co-gain synthase x desaturase 9, synthase x cyclase 9, desaturase x cyclase 8; co-loss 62, 68, 69; `cart` pairs co-loss 3, 6, 3 and co-gain 0.

## Simulation null (prevalence-matched, N = 2,000; 8 tasks of 250; 4.5 to 4.9 s per replicate; `null/`)
Same settings as `carotenoid_noMicro_blasto_null` (ARD for all four steps, stationary root, present-tip count within 10% of observed, base seed 20261122). Result (`null/null_summary.tsv`, `null/null_step_diagnostics.tsv`): the observed counts equal the old ones in all 24 rows (6 pairs, gain and loss, all and internal edges). The p value equals the old four-step null p in 20 of 24 rows; the 4 other rows differ by at most 0.0020 (for example synthase x cart co-loss 0.4303 against 0.4323; desaturase x lycopene_cyclase internal co-gain 0.03748 against 0.03698). Null means differ in the third digit or later (for example core co-loss 8.64, 8.21 and 9.65 against 8.65, 8.22 and 9.63). The core co-loss and co-gain p stay at the floor 0.0005 (all edges), and internal co-loss p 0.0005. No conclusion changes. The cause of the small differences is UNVERIFIED (the fitted ARD rates differ in the sixth digit or later). The as-specified (unmatched) variant was queued as job 32576778 and cancelled before it started, because the account CPU limit let only 2 tasks run at one time; it was not re-run. `null/summarise.log` is the summary job 32582558.

## Not done
- Pagel, the as-specified null variant, BUSCO and ASTRAL runs, figures: not repeated or redrawn.
- The four carotenoid steps were not re-searched and their domains not cut again from the current protein files (UNVERIFIED effect).
