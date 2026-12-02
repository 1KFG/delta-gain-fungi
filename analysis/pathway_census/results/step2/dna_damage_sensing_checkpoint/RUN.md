# dna_damage_sensing_checkpoint step 1 and 2 run (2026-11-26, PROVISIONAL)

- Step 1: `bin/build_step_hmms.py --provisional` (login node, mafft 7.505, hmmer 3.4, 51.6 s): 19 HMMs in `results/hmms/dna_damage_sensing_checkpoint/` (not committed).
- Step 2: `slurm/score_refs_decoys.sbatch` run through `slurm/scratch_tmp_wrapper.sbatch` (sets TMPDIR to the node-local $SCRATCH), partition short, 2 CPUs. Job 32483716 (3 min 11 s).
- `curation_scripts/dna_repair/step2_single_ref_floor.py` wrote `step_scores.artefact_excluded.PROVISIONAL.tsv` (single-reference steps: own reference not counted as a decoy; steps with no rule value left out). `bin/make_min_scores.py` (no option) on that table gave `min_scores.PROVISIONAL.tsv` (17 steps).
- Add-on `slurm/target_scores_at_min.sbatch` (same wrapper): job 32483754, then 32483788 after the floor of dun1 was corrected.
- Diagnostic with a dummy min_score of 0 for the steps with no rule value (`diag_undefined/`, not a floor): job 32483761 (clspn, hus1; 0 rows).
- `min_scores.tool_values.PROVISIONAL.tsv` is the rule table from the unchanged tool columns (single-reference floors equal to the own reference score). It is kept for comparison and is not the proposed table.
- No override, no --scale. No genome search. Full record: `../dna_repair_all/RUN.md`. Note: `docs/superpowers/notes/2026-11-26-dna-repair-step2.md`.
