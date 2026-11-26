# Metal step 2 run (2026-11-26, PROVISIONAL)

- Step 1: `bin/build_step_hmms.py --provisional` (login node, mafft 7.505, hmmer 3.4): 36 HMMs in `results/hmms/<id>/`.
- Step 2 (`slurm/score_refs_decoys.sbatch`, partition short): 32482955 siderophore_iron (4 CPUs), 32482956 copper, 32482957 zinc, 32482958 manganese_nickel_cobalt, 32482959 heavy_metal_detox, 32482960 metallothionein (2 CPUs each). All COMPLETED.
- `make_min_scores.py` per pathway; `siderophore_iron` from `step_scores.floor_defined.PROVISIONAL.tsv` because `sidg_fsc_acetyltransferase` has no decoy score (the tool stops on it).
- Add-on `slurm/target_scores_at_min.sbatch`: 32482979 to 32482984, all COMPLETED.
- Joined: `metal_step2_summary.PROVISIONAL.tsv` (36 rows, `curation_scripts/metal_siderophore/step2_summary.py`), `../step3/metal/min_scores.combined.PROVISIONAL.tsv` (35 rows).
- sha256 of the combined min_scores: b01445e212bdfa8822e91b1f858e8cb95b0e835ad2bd1b4ea64792ec510819c6
- sha256 of the summary: 5c48268bf082912a1158c4c2dbc8d8f5dfaa919bc87f35587eb4693de15bbdc2
- No override was set. No genome search was run. Note: `docs/superpowers/notes/2026-11-26-metal-step2.md`.
