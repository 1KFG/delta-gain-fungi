# dna_repair_hr step 1 and 2 run (2026-11-26, PROVISIONAL)

- Step 1: `bin/build_step_hmms.py --provisional` (login node, mafft 7.505, hmmer 3.4, 46.9 s): 18 HMMs in `results/hmms/dna_repair_hr/` (not committed).
- Step 2: `slurm/score_refs_decoys.sbatch` run through `slurm/scratch_tmp_wrapper.sbatch` (sets TMPDIR to the node-local $SCRATCH), partition short, 2 CPUs. Job 32483713 FAILED (27 s) on step brca2; rerun 32483732 without brca2 (59 s, COMPLETED).
- `curation_scripts/dna_repair/step2_single_ref_floor.py` wrote `step_scores.artefact_excluded.PROVISIONAL.tsv` (single-reference steps: own reference not counted as a decoy; steps with no rule value left out). `bin/make_min_scores.py` (no option) on that table gave `min_scores.PROVISIONAL.tsv` (16 steps).
- Add-on `slurm/target_scores_at_min.sbatch` (same wrapper): job 32483751, then 32483787 after the floors of fbh1 and rad59 were corrected.
- Diagnostic with a dummy min_score of 0 for the steps with no rule value (`diag_undefined/`, not a floor): job 32483759 (ctip, brca2; 0 rows).
- `brca2`: `bin/score_refs_decoys.py` stops in the leave-one-out, because mafft 7.505 exits with an error on a single sequence of this length (human BRCA2, 3,418 residues). The rerun used the same command on `refs_without_brca2/` (a copy of the 17 other step FASTA files and the decoys; not committed). `diag_undefined/brca2_side_check.txt` is a hand check, not a tool output.
- `min_scores.tool_values.PROVISIONAL.tsv` is the rule table from the unchanged tool columns (single-reference floors equal to the own reference score). It is kept for comparison and is not the proposed table.
- No override, no --scale. No genome search. Full record: `../dna_repair_all/RUN.md`. Note: `docs/superpowers/notes/2026-11-26-dna-repair-step2.md`.
