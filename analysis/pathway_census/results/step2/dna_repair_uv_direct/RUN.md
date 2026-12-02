# dna_repair_uv_direct step 1 and 2 run (2026-11-26, PROVISIONAL)

- Step 1: `bin/build_step_hmms.py --provisional` (login node, mafft 7.505, hmmer 3.4, 16.0 s): 7 HMMs in `results/hmms/dna_repair_uv_direct/` (not committed).
- Step 2: `slurm/score_refs_decoys.sbatch` run through `slurm/scratch_tmp_wrapper.sbatch` (sets TMPDIR to the node-local $SCRATCH), partition short, 2 CPUs. Job 32483711 (23 s).
- `curation_scripts/dna_repair/step2_single_ref_floor.py` wrote `step_scores.artefact_excluded.PROVISIONAL.tsv` (single-reference steps: own reference not counted as a decoy; steps with no rule value left out). `bin/make_min_scores.py` (no option) on that table gave `min_scores.PROVISIONAL.tsv` (7 steps).
- Add-on `slurm/target_scores_at_min.sbatch` (same wrapper): job 32483749.
- No override, no --scale. No genome search. Full record: `../dna_repair_all/RUN.md`. Note: `docs/superpowers/notes/2026-11-26-dna-repair-step2.md`.
