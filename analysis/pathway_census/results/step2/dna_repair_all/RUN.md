# DNA repair and damage sensing, steps 1 and 2, all 8 pathways (2026-11-26, PROVISIONAL)

- Branch `pathway-census-dnarepair`, worktree `DeltaGain_Fungi_wt_dnarepair`. Definitions at commit 345c711 (family step ids, Eso1 cut).
- Step 1: `bin/build_step_hmms.py --provisional`, 8 runs on the login node, 91 HMMs, 230 s in total (15.6 to 51.6 s per pathway).
- Step 2: 8 jobs `slurm/score_refs_decoys.sbatch` through `slurm/scratch_tmp_wrapper.sbatch`, partition short, 2 CPUs each (16 CPUs at once): 32483709 to 32483716. 7 COMPLETED (23 s to 3 min 11 s). 32483713 (`dna_repair_hr`) FAILED on `brca2` (mafft, single sequence); rerun 32483732 without `brca2` COMPLETED.
- `make_min_scores.py` on the tool tables stops at `ctip` (hr), `xlf` (nhej; `xrcc4` is also undefined) and `clspn` (sensing; `hus1` is also undefined): no held-out reference is found.
- Single-reference steps (`mlh2`, `fbh1`, `rad59`, `dun1`): the tool column `max_decoy_score` is the score of the own reference (it is a decoy of a sibling step). `curation_scripts/dna_repair/step2_single_ref_floor.py` writes the rule input with that pair excluded. Floors: mlh2 71.2 (tool 1661.9), fbh1 20.5 (2133.2), rad59 31.3 (568.2), dun1 155.1 (1238.7).
- Add-on `slurm/target_scores_at_min.sbatch`: jobs 32483747 to 32483754, then 32483786 to 32483788 for the three pathways with corrected single-reference floors.
- Diagnostics with a dummy floor of 0 for the 6 steps with no min_score: jobs 32483759 (hr), 32483760 (nhej), 32483761 (sensing).
- Union run: `bin/target_scores_at_min.py` with all 91 HMMs on the references and decoys of all 8 pathways (`union_refs/`, `union_hmms/`: copies, not committed), jobs 32483762 and 32483789 (final, 25 s): `target_scores_at_min.union.PROVISIONAL.tsv`. It gives the scores of sibling references that sit in another pathway file.
- Joined with `curation_scripts/dna_repair/step2_summary.py`: `../dna_repair_step2_summary.PROVISIONAL.tsv` (91 rows), `sibling_cross_scores.PROVISIONAL.tsv` (322 rows), `../../step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv` (85 rows).
- sha256 combined min_scores: 9a454d399617d0cb917915534f9def3536a4fb76290fa89168ffa5c8b25bd91e
- sha256 summary: 262e5db84ee2a706de1f4fece6d7e6f07873fc86d691f884f91080790c959e70
- sha256 sibling table: e41413a2a88221edd4bb63636adb7f8e7b3714cb13402871c814cc863203839b
- `bin/target_scores_at_min.py`, `tests/test_target_scores_at_min.py` and `slurm/target_scores_at_min.sbatch` copied unchanged from the ROS worktree (byte-identical to the melanin and metal copies). `slurm/scratch_tmp_wrapper.sbatch` is new.
- No override, no --scale. No genome search. Note: `docs/superpowers/notes/2026-11-26-dna-repair-step2.md`.

## After the owner decisions of 2026-11-26

- 10 steps parked through `catalogue.py`/`build.py` (`ctip`, `xlf`, `xrcc4`, `clspn`, `hus1`, `brca2`, `rad9`, `atrip`, `tp53bp1`, `nbs1`); 81 active steps.
- Step 2 not rerun (references of the active steps unchanged). `curation_scripts/dna_repair/step2_summary.py` rerun: summary 81 rows, sibling table 304 rows, combined min_scores 81 rows (each row identical to the 85-row table).
- sha256 combined min_scores (81 rows): 34d508ccc42f02af629991f7a5fd3606c06d973dd3817684d0081269bc6676f3
- sha256 summary (81 rows): 5d57ddc1ac6ec9f7ecd8ee457ec67dd4bc028040e7f09d1077514fe95ecb11b3
- sha256 sibling table (304 rows): 52d8f2d038dbed1d858db433875540381cd40298b3526bc2b548269b61a79cfa
- The tables of the run on 91 steps are kept as `*.91_before_parking.*` and `../../step3/dna_repair_all/min_scores.combined.85_before_parking.PROVISIONAL.tsv`. The per-pathway tables in `../<id>/` still hold the rows of parked steps.
