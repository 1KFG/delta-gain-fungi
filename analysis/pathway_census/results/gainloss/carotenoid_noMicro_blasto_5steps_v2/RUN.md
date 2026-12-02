# Five-step carotenoid gain/loss re-run on the current placement files (ggpp_synthase returns)

Date: 2026-11-30. Branch `pathway-census-pigment-replace`. MEASURED unless marked UNVERIFIED. All calls PROVISIONAL.

## Why
Owner ruling 2026-11-29: `ggpp_synthase` is "target" again (old tree: target 50.7% of the leaves, target region in 100 of 100 bootstrap trees, median Jaccard 0.70) and returns to the gain/loss analysis. This run repeats `carotenoid_noMicro_blasto_5steps` (wt_realdata, 2026-11-23) with the current placement files. Pagel was dropped by the owner (2026-11-30) and was not run. The as-specified (unmatched) null was not run; only the prevalence-matched null (the main reading) was run.

## Result (short)
- Tree, dropped tips and rooted tree: byte-identical to the 5-step run. Calls: 2 of 1,654 tips differ, both `ggpp_synthase` absent to present (F4132733 *Albifimbria*, Sordariomycetes; F7CA19EC *Grifola*, Agaricomycetes).
- The four carotenoid steps: all integer columns equal in 16 of 16 root/step/model rows. Fitted rates differ in the third digit or later (largest relative difference 0.73%, Chytridiomycota root; cause UNVERIFIED).
- `ggpp_synthase`: present 1,542 and absent 67 (was 1,540 and 69); 0 gains; 58 losses (was 60; 55 tip and 3 internal edges); 0 uncertain; ER better by 0.5 AIC (was 0.4); loss rate 0.158 (ARD and ER).
- Co-events (all 80 root/pair/type rows): observed counts equal in 77; the three that differ: desaturase and `ggpp_synthase` co-loss 4 to 3 (both roots) and desaturase and cyclase co-loss 69 to 70 (Chytridiomycota root only; cause UNVERIFIED). Core pairs under the primary root: co-gain 9, 9, 8; co-loss 62, 68, 69 (unchanged). `ggpp_synthase` co-loss: synthase 4 (p 0.071, q 0.254), desaturase 3 (p 0.355, q 0.785), cyclase 3 (p 0.284, q 0.758), `cart` 0 (p 1, q 1) (permutation; BH over the original 40 tests).
- Matched null (N = 2,000; `null_summary.tsv`, `null_step_diagnostics.tsv`, `compare_vs_5steps.null_compare.tsv`): observed counts equal the old 5-step null in 79 of 80 rows (the exception is desaturase and `ggpp_synthase` co-loss, 4 to 3); the p value differs in 11 of 80 rows. `ggpp_synthase`: present-tip mean 1,470 against 1,542 observed (the window allows at most 1,609), gains 2.5 and losses 51 in the null against 0 and 58 observed. Co-loss with `ggpp_synthase` (null mean; p): synthase 3.33; 0.414, desaturase 3.85; 0.705, cyclase 3.58; 0.663, `cart` 1.60; 1. Core pairs: co-loss p 0.0005 (floor) for all three (null means 8.76, 8.17, 9.69; internal 1.15, 1.09, 1.30). The changed numbers are in `docs/superpowers/notes/2026-11-29-carotenoid-gainloss-restore.md`.

## Inputs
- Placement files (`analysis/pathway_census`): the four of `results/step5/epa999/carotenoid/<tree>/assigned.PROVISIONAL.tsv` (`phytoene_synthase_v2`, `phytoene_desaturase`, `lycopene_cyclase_v2`, `cart`; epa-ng 0.999/10000) and `results/step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv` (old tree, 21,958 genomes with an assigned protein, epa-ng 0.999/10000). Config: `steps.config.tsv`.
- sha256: calls.tsv c6e6fc15686303db172ba3d43f404e99d5c520e32cac8ecd204975e8115a43c9; tree.noMicrosporidia.nwk f6c4a699c1dee42cf7815d00002951e314d5a5c49c76fa6029a546fc89758492; steps.config.tsv 7ae651ec95a8233644518aace265ed66ad914e38239188c4302368a78f5e2615; ggpp oldtree assigned 14c6ee17470e493822d78bac5c27e4675cd71f4b0ee321167060780ac3f66a6a; phytoene_synthase_v2 d353dce93a7b8c4c7ce4678f6bd68aaaebe28c3cdc383a0a9d534373673074d3; phytoene_desaturase 9828b8636290b5fbc194b2cc3610d6fe59a29f285eaabb93545c5669967b1c0d; lycopene_cyclase_v2 c5a34b7a27771a19f741f76ce4ee536d6eba9e423640b076b93d37b3a3b6093c; cart 4fb7ced5f05795779bc29e80fe23e1446795420692d10c858bffe8736786925a.
- Search status `results/search/carotenoid_full/searched.chunk*.tsv` (not committed); genus representatives and taxonomy as in `carotenoid_noMicro_blasto_4steps_v2/RUN.md`.
- Check: with the OLD ggpp file (wt_realdata) in the config, the two calls commands give a `calls.tsv` byte-identical to the old 5-step `calls.tsv` (`cmp`).
- Genome ids: 31 genome ids are new in the new ggpp file and 6 old ids are missing (6 locustags differ between `carotenoid_full` and `ggpp_floor150_v2`). None of the 6 missing ids is a genus representative (no representative call changed from present to absent). See the note.

## Commands (from `analysis/pathway_census`; Python 3.12; R 4.2.0 in SLURM)
```
B=/bigdata/stajichlab/shared/projects/BFD
O=results/gainloss/carotenoid_noMicro_blasto_5steps_v2
/usr/bin/python3.12 bin/make_calls_table.py --reps $B/BFD_dashboard/atlas_data/phylo/genus_representatives.tsv \
   --taxonomy $B/Fungi_BFD_runs/tables/species.parquet --search-dir results/search/carotenoid_full \
   --config $O/steps.config.tsv --root $PWD --out $O/calls_all.tsv
/usr/bin/python3.12 bin/drop_phylum_calls.py --calls $O/calls_all.tsv --phylum Microsporidia --out $O/calls.tsv --dropped-list $O/dropped_tips.txt
cp results/gainloss/carotenoid_noMicro_blasto_4steps_v2/tree.noMicrosporidia.nwk $O/   # identical to the 5-step run's tree (cmp)
# gain/loss: job 32599023 (intel, 2 CPUs, 54 s)
PC_ROOT=$PWD GL_TREE=$PWD/$O/tree.noMicrosporidia.nwk GL_OUT=$PWD/$O GL_ROOTS=Blastocladiomycota,Chytridiomycota GL_NPERM=10000 \
   sbatch -p intel --constraint= --cpus-per-task=2 slurm/gainloss_run_roots.sbatch
# model-aware prevalence-matched null: job 32599028, array 1-8%2 (1 CPU, intel), 250 replicates per task, seed 20261122 + 1000 x task (default of run_null_sim_models.R), N = 2,000
PC_ROOT=$PWD GL_PRIMARY=$PWD/$O NULL_OUT=$PWD/${O}_null NULL_NREP=250 NULL_TOL=0.1 sbatch -p intel --constraint= --array=1-8%2 slurm/gainloss_null_models.sbatch
# summary: job 32600086
Rscript bin/summarise_null_models.R $O ${O}_null
# ggpp absence tables and node calls: job 32599112
Rscript bin/ggpp_absence_analysis.R $O ggpp_synthase $O
/usr/bin/python3.12 bin/ggpp_genome_absence.py --taxonomy $B/Fungi_BFD_runs/tables/species.parquet --search-dir results/search/ggpp_floor150_v2 --assigned results/step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv --out $O/ggpp_synthase_absent_by_class_all_genomes.tsv
/usr/bin/python3.12 bin/placed_vs_hits_by_class.py ... --out-dir $O/placed_vs_hits_new     # rule_hits column is 0 here (candidate files of carotenoid_full not in this worktree): ignore it
/usr/bin/python3.12 bin/compare_5steps_v2.py --old <wt_realdata>/results/gainloss/carotenoid_noMicro_blasto_5steps --new $O --old-null <wt_realdata>/..._5steps_null --new-null ${O}_null --out-prefix $O/compare_vs_5steps
```
The two memory requests of the queued jobs 32599028 and 32599112 were lowered with `scontrol update ... MinMemoryNode` (4G to 2G and 1G) while pending, because the account memory limit held them. Runtimes: null tasks 22.8 to 26.8 min (5.4 to 6.4 s per replicate); draws per accepted replicate: 32.8 (synthase), 55.1 (desaturase), 42.0 (cyclase), 146.1 (cart), 3.6 (ggpp_synthase).
Seeds: the permutation test uses `1000 + k` for pair k; the null uses 20261122 + 1000 x task.
Versions: R 4.2.0; ape 5.7.1; castor 1.7.10; phytools 1.2.0; phangorn 2.10.0 (`versions.log`).

## Not done
Pagel (dropped by the owner); the as-specified null; figures 9, 10, 11, 13 and 13b were not redrawn; the four carotenoid steps were not re-searched or re-cut.
