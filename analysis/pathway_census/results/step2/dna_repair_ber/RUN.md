# dna_repair_ber step 1 and 2 run (2026-11-26, PROVISIONAL)

- Step 1: `bin/build_step_hmms.py --provisional` (login node, mafft 7.505, hmmer 3.4, 27.3 s): 12 HMMs in `results/hmms/dna_repair_ber/` (not committed).
- Step 2: `slurm/score_refs_decoys.sbatch` run through `slurm/scratch_tmp_wrapper.sbatch` (sets TMPDIR to the node-local $SCRATCH), partition short, 2 CPUs. Job 32483709 (24 s).
- `curation_scripts/dna_repair/step2_single_ref_floor.py` wrote `step_scores.artefact_excluded.PROVISIONAL.tsv` (single-reference steps: own reference not counted as a decoy; steps with no rule value left out). `bin/make_min_scores.py` (no option) on that table gave `min_scores.PROVISIONAL.tsv` (12 steps).
- Add-on `slurm/target_scores_at_min.sbatch` (same wrapper): job 32483747.
- No override, no --scale. No genome search. Full record: `../dna_repair_all/RUN.md`. Note: `docs/superpowers/notes/2026-11-26-dna-repair-step2.md`.
