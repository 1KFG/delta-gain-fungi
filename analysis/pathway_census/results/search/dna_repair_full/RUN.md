# Census step 4 for the 8 DNA repair and damage-sensing pathways: full BFD search

Date: 2026-11-26. Branch `pathway-census-dnarepair`. All outputs are PROVISIONAL (the 8 pathway files have `verified: false`).
Labels: MEASURED = read from a file named here or from `sacct`. PROPOSED = a choice or estimate. UNVERIFIED = not checked.
Placement (step 5) was not done. No biology claim is made here. A row is a search hit at or above the rule floor, not a step call.

## Inputs

| Item | Value |
|---|---|
| Cutoff table | `results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv`, 81 rows (one per active step). sha256 `34d508ccc42f02af629991f7a5fd3606c06d973dd3817684d0081269bc6676f3`, checked with `sha256sum -c` before submission (OK). Floors signed off as PROVISIONAL by the owner on 2026-11-26. No override, no `--scale`. |
| HMMs | 81 files in `results/step3/dna_repair_all/hmms_all/` (symlinks to `results/hmms/<pathway>/`). sha256 list `hmms_all.sha256` (copy in this folder); checked before submission and after the run: 81 of 81 OK. Same files as the timing job. |
| Step ids | 81 distinct ids across the 8 pathway files (`results/step3/dna_repair_all/step_pathway.tsv`). One merged search, one pass per genome. |
| Chunk manifest | `results/manifests/chunk_manifest.size1000.tsv.zst` (24 chunks; `bin/make_chunks.py --size 1000 --seed 1`; sha256 `51dd5588fc41b8b5cd504a37e5b332372cfd137c85afce9a0eb8bdf34dccda40`). Same 23,376 genomes and paths as the size-4000 manifest of the melanin search (diff: 0 lines). Chunk size 1,000 and not 4,000: a 4,000-genome job was projected at 5.7 h from the timing run (`results/step3/dna_repair_all/RUN.md`). |
| Genome table | `results/manifests/genomes.tsv.zst` (copy of the melanin worktree file, sha256 equal). |
| Prefix aliases | `results/manifests/prefix_aliases.6rows.tsv`: copy of `DeltaGain_Fungi_wt_search_rm/analysis/pathway_census/prefix_aliases.ros_metal.tsv` (sha256 `df91d669...`, equal). It is the 5 owner rows of the shared `prefix_aliases.tsv` plus one row for F3547434 (alias F201F649), added by the ROS and metal search agent. The shared `prefix_aliases.tsv` and the corrected genome table were not edited. |

## Commands

```
cd analysis/pathway_census
export PC_ROOT=$PWD PC_PATHWAY=$PWD/pathways/dna_repair_ber.yaml PC_HMM_DIR=$PWD/results/step3/dna_repair_all/hmms_all \
  PC_CHUNKS=$PWD/results/manifests/chunk_manifest.size1000.tsv.zst \
  PC_MIN_SCORES=$PWD/results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv \
  PC_OUT_DIR=$PWD/results/search/dna_repair_full PC_PROVISIONAL=1
cd $PC_OUT_DIR
sbatch --export=ALL -p intel --array=0-23%6 --mem=64G --time=04:00:00 --job-name=pc_dna $PC_ROOT/slurm/search_chunk_array_wrapper.sbatch
scontrol update JobId=32484448 MinMemoryNode=32768      # pending tasks only, see Jobs
cd $PC_ROOT && /usr/bin/python3.12 curation_scripts/dna_repair/step4_summary.py results/search/dna_repair_full \
  results/manifests/genomes.tsv.zst results/manifests/prefix_aliases.6rows.tsv \
  results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv results/step3/dna_repair_all/step_pathway.tsv \
  results/search/dna_repair_full/summary results/step3/dna_repair_all/projection.tsv > results/search/dna_repair_full/summary.txt
```

`slurm/search_chunk_array_wrapper.sbatch` (new) sets `PC_CHUNK_ID` to the array task id and runs the unchanged `slurm/search_chunk.sbatch`. The `search_chunk_array.sbatch` of the ROS and metal worktree was not used: this array was submitted before that file was offered. The `--pathway` file is `dna_repair_ber.yaml` only to pass the `verified` gate.

## Jobs (MEASURED, `sacct`, `summary/jobs.tsv`)

- Array job 32484448, tasks 0 to 23, partition `intel` (not `short`: a job of the same user was pending there with AssocGrpMemLimit, and the projected job time is close to the 2 h limit of `short`). 16 CPUs per task, at most 6 tasks at once (`%6`).
- All 24 tasks COMPLETED. Elapsed 1 h 18 min 15 s to 1 h 25 min 47 s for the 23 full chunks, 31 min 20 s for the last chunk (376 genomes). Script time 4,687 to 5,123 s per full chunk (projection from the timing run: 5,172 s). Sum of script time 114,521 s (31.8 h; about 509 CPU hours at 16 CPUs).
- Submitted 09:05:00, last task ended 14:37:51: 5 h 33 min wall time. Nodes i02, i29, i30, i31, i32, i35, i36.
- Memory: tasks 0 to 3 ran with `--mem=64G`. Tasks 4 to 23 ran with 32 GB: after 3 tasks started, the others were pending with reason AssocGrpMemLimit while the ROS and metal search held 6 x 64 GB on the same partition, and the running tasks used 5.9 GB. Highest MaxRSS of any task: 8,934,452 K (8.9 GB). No OOM, no TIMEOUT.
- CPU limit: at submission the user had 100 CPUs running on `intel` (96 of the ROS and metal search). This search added at most 96. The 384-CPU limit of the listed associations was not reached on `intel`.

## Checks (MEASURED, `summary.txt`)

| Check | Result |
|---|---|
| Every chunk wrote `searched.chunkNNNNN.tsv` | PASS: 24 files, 23 x 1,000 + 376 rows |
| Union of searched genomes | PASS: 23,376 unique. Equals the 23,376 genomes with `has_proteins` in `genomes.tsv.zst` (0 missing, 0 extra) |
| A genome searched twice | PASS: 0 duplicates |
| Status of genomes | PASS: all 23,376 `searched` |
| Proteins searched | 244,453,517 (melanin search of 2026-11-24: 244,451,875; difference +1,642; protein files changed in between, see the alias rows) |
| Bad id prefixes before the alias | 44,668 proteins in 6 genomes (every protein of each): F8B45790 5,806; F3547434 4,968; FE750E90 5,021; FE41F6C9 17,618; FF465DA3 4,391; F6D07108 6,864 |
| Bad id prefixes after the alias | PASS: 0 proteins in 0 genomes. All 6 genomes are in the 6-row alias table |
| Candidate rows whose prefix maps to no genome after the alias | PASS: 0 |

## Results (MEASURED)

- 1,834,738 rows; 1,696,293 unique proteins; 23,300 of 23,376 genomes have at least one row. Projection from the timing chunk: 1,823,562 rows (ratio 1.006).
- By pathway (rows; unique proteins; genomes): BER 222,394; 222,366; 23,154. NER 267,812; 267,808; 23,228. UV/direct 98,621; 88,106; 21,898. MMR 230,326; 179,755; 23,125. HR 291,796; 238,490; 23,213. NHEJ 104,967; 104,967; 22,725. TLS 187,832; 187,832; 23,123. Sensing 430,990; 407,041; 23,168.
- Proteins by number of steps hit: 1 step 1,565,125; 2 steps 123,891; 3 steps 7,277.
- Per step: `summary/candidates_per_step.tsv` (81 rows; sha256 `871a6d05bfed92b6a86b200a8de1517a65a206c509fd28a3fbf52db2849d1b87`): rows, unique proteins, genomes with a hit, share of 23,376, rows per genome, score range, rows below 2 x the floor, projection, flags.
- Flags: 12 steps `search_hit_only` (floor below 50 bits; owner decision 5 of 2026-11-26): `rev7`, `csa`, `polx`, `rad55`, `tdp1`, `rad1`, `rad17`, `tipin`, `topbp1`, `alka`, `rad59`, `fbh1`. 12 steps `nearly_every_genome` (a hit in at least 95% of genomes): `chek2`, `mlh3`, `dun1`, `rev7`, `xpc`, `rdh54`, `pms2`, `rad1`, `xpg`, `msh2`, `fen1`, `timeless`. 0 steps with zero rows; `mpg` has 23 rows in 18 genomes and `blm` 103 rows in 103 genomes.
- Other tables: `summary/jobs.tsv`, `summary/proteins_per_n_steps.tsv`, `summary/step_pairs_shared_proteins.tsv`. Candidate tables `candidates.chunk000NN.PROVISIONAL.tsv.zst` (49 MB for the folder; not committed).

Note: `docs/superpowers/notes/2026-11-26-dna-repair-step4-results.md`.
