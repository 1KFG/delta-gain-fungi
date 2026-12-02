# dna_repair_nhej step 1 and 2 run (2026-11-26, PROVISIONAL)

- Step 1: `bin/build_step_hmms.py --provisional` (login node, mafft 7.505, hmmer 3.4, 15.6 s): 6 HMMs in `results/hmms/dna_repair_nhej/` (not committed).
- Step 2: `slurm/score_refs_decoys.sbatch` run through `slurm/scratch_tmp_wrapper.sbatch` (sets TMPDIR to the node-local $SCRATCH), partition short, 2 CPUs. Job 32483714 (37 s).
- `curation_scripts/dna_repair/step2_single_ref_floor.py` wrote `step_scores.artefact_excluded.PROVISIONAL.tsv` (single-reference steps: own reference not counted as a decoy; steps with no rule value left out). `bin/make_min_scores.py` (no option) on that table gave `min_scores.PROVISIONAL.tsv` (4 steps).
- Add-on `slurm/target_scores_at_min.sbatch` (same wrapper): job 32483752.
- Diagnostic with a dummy min_score of 0 for the steps with no rule value (`diag_undefined/`, not a floor): job 32483760 (xlf, xrcc4; 4 rows, all own references listed as decoys of the other step).
- No override, no --scale. No genome search. Full record: `../dna_repair_all/RUN.md`. Note: `docs/superpowers/notes/2026-11-26-dna-repair-step2.md`.
