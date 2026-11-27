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

## Update after the owner decisions (2026-11-26)

- `frmsr` parked (`plan.PARKED`, `build.py`; no hand edit). `validate()`: 30 steps, 0 errors. frmsr HMM deleted from `results/hmms/antioxidant_ros/`.
- Step 2 re-run without `frmsr`: `score_refs_decoys.sbatch` job 32483604 (COMPLETED, 1 min 43 s), `target_scores_at_min.sbatch` job 32483678 (COMPLETED). `make_min_scores.py` now runs on the full `step_scores` table (30 steps); `min_scores` equals the first-run table. `target_scores_at_min` and `leave_one_out` equal the first-run tables, minus the frmsr rows.
- The diagnostic `diag_frmsr/` and `step_scores.floor_defined.PROVISIONAL.tsv` of the first run were removed. The first-run `pc_score_32483087.log`, `pc_tsam_32483117.log`, `pc_tsam_32483118.log` are kept as untracked logs.
- Summary (30 rows) sha256: 6a95111050232a73bf0c3854e26ddfe26c6f7d0382cfa3228e6828f6f1263e3b. Combined min_scores sha256 (unchanged): 195389b32209936ff45ead6eb45b9d2f5ad62b4528c630bf17ad7611d5612a01.
- Pfam GST-domain count (second observable of `gst_family`): `/usr/bin/python3.12 bin/pfam_domain_count.py --fasta results/pfam_gst/targets.faa --out results/pfam_gst/gst_domain_count.PROVISIONAL.tsv --out-models results/pfam_gst/gst_domain_models.PROVISIONAL.tsv`. Models: PF02798, PF00043, PF13409, PF13410, PF13417, PF14497 from `/srv/projects/db/pfam/2026-01-27-Pfam38.2/Pfam-A.hmm` (db-pfam/38.2), `--cut_ga`. 268 targets; 19 with a domain (13 gst_family references, 5 gst_family decoys, 1 grx_dithiol reference B7ZFT1). The domain count and the step profile are two different observables.
