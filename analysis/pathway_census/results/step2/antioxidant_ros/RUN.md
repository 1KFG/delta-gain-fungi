# antioxidant_ros step 2 run (2026-11-26, PROVISIONAL)

- Step 1: `bin/build_step_hmms.py --provisional` (login node, mafft 7.505, hmmer 3.4, 1 min 8 s): 31 HMMs in `results/hmms/antioxidant_ros/`.
- Step 2: `slurm/score_refs_decoys.sbatch`, partition short, job 32483087 (8 CPUs, 2 min 3 s, COMPLETED).
- `make_min_scores.py` stops on `frmsr` (single reference, no decoy score). The 30-row `min_scores.PROVISIONAL.tsv` was made from `step_scores.floor_defined.PROVISIONAL.tsv` (the same table without the `frmsr` row).
- Add-on `slurm/target_scores_at_min.sbatch`: job 32483117 (30 steps, COMPLETED). Job 32483118 is a diagnostic for `frmsr` with a dummy min_score of 0 (`diag_frmsr/`, not a floor): 0 rows, so no decoy and no other-step reference has a hit at E <= 10 on the `frmsr` HMM.
- `bin/target_scores_at_min.py` and `tests/test_target_scores_at_min.py` copied unchanged from the melanin worktree (commit 9e02589); `slurm/target_scores_at_min.sbatch` copied unchanged from the metal worktree.
- Joined with `curation_scripts/antioxidant_ros/step2_summary.py`: `../antioxidant_ros_step2_summary.PROVISIONAL.tsv` (31 rows), `sibling_cross_scores.PROVISIONAL.tsv` (136 rows), `../../step3/antioxidant_ros/min_scores.combined.PROVISIONAL.tsv` (30 rows).
- sha256 combined min_scores: 195389b32209936ff45ead6eb45b9d2f5ad62b4528c630bf17ad7611d5612a01
- sha256 summary: 830cc20589f92857871d45c1deb08b9850eeb4911abb88eee38df9fd758fbf36
- No override, no --scale. No genome search. Note: `docs/superpowers/notes/2026-11-26-ros-step2.md`.
