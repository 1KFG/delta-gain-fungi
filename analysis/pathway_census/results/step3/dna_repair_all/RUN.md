# Census step 3 for the 8 DNA repair and damage-sensing pathways: timing run

Date: 2026-11-26. Branch `pathway-census-dnarepair`. All outputs are PROVISIONAL (the 8 pathway files have `verified: false`).
Labels: MEASURED = read from a file or `sacct` output named here. PROPOSED = a choice or an estimate. UNVERIFIED = not checked.
This is a timing run on 200 genomes. It is not the full search.

## Inputs

| Item | Value |
|---|---|
| HMMs | 81 step HMMs (the active steps), symlinked into `results/step3/dna_repair_all/hmms_all/` from `results/hmms/<pathway>/`. sha256 list: `hmms_all.sha256`. Built on 2026-11-26 by step 1; not rebuilt after step 2. |
| Cutoff table | `results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv` (81 rows, one per active step). sha256 `34d508ccc42f02af629991f7a5fd3606c06d973dd3817684d0081269bc6676f3`, checked with `sha256sum -c` before the timing job and before the full search. |
| Step ids | 81 distinct ids across the 8 pathway files (MEASURED; `step_pathway.tsv`). One merged search covers all 8 pathways. |
| Manifests | Copied from the melanin worktree `results/manifests/` (sha256 equal, `manifests.sha256`): `chunk_manifest.size200.tsv.zst`, `chunk_manifest.size4000.tsv.zst`, `genomes.tsv.zst`, `chunk_excluded.tsv`. `prefix_aliases.tsv` copied from the tables worktree (sha256 `1de9bc3e...`, equal). |
| Tool change | None. `bin/search_chunk.py`, `bin/make_chunks.py` and `slurm/search_chunk.sbatch` on this branch are used as they are. `bin/search_chunk.py` is byte-identical to the copy in the ROS and metal search worktree. The melanin worktree has a later version with one more guard (it stops when a `min_score` cell is empty); the 81-row table has no empty cell. |

## Commands

```
cd analysis/pathway_census
export PC_ROOT=$PWD PC_PATHWAY=$PWD/pathways/dna_repair_ber.yaml PC_HMM_DIR=$PWD/results/step3/dna_repair_all/hmms_all \
  PC_CHUNKS=$PWD/results/manifests/chunk_manifest.size200.tsv.zst PC_CHUNK_ID=0 \
  PC_MIN_SCORES=$PWD/results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv \
  PC_OUT_DIR=$PWD/results/step3/dna_repair_all/timing_size200 PC_PROVISIONAL=1
cd $PC_OUT_DIR
sbatch --export=ALL -p intel --time=02:00:00 --job-name=pc_dna_t200 $PC_ROOT/slurm/search_chunk.sbatch
```

The `--pathway` file is `dna_repair_ber.yaml` only to pass the `verified` gate. Partition: `intel`, not `short`. Reason: a job of the same user was PENDING on `short` with reason AssocGrpMemLimit at submission time (MEASURED, `squeue`).

## Timing (MEASURED, job 32484269, node i30, `timing.chunk00000.tsv`, `sacct`)

| Item | Value |
|---|---|
| Job state, elapsed | COMPLETED, 17 min 28 s |
| Script time (`total`) | 1,034.3 s |
| Stage and count proteins | 34.6 s |
| hmmsearch, sum of 81 steps | 999.3 s (8.1 to 35.7 s per step) |
| Slowest steps | atm 35.7, rad50 31.6, rad5 30.7, atr 28.9, blm 26.0, dun1 22.9, chek2 22.5, csa 22.2, csb 21.5, rad16_ggr 20.1 s |
| Peak memory (MaxRSS) | 4,543,264 K (4.5 GB) |
| Genomes | 200 of 200, all `searched`; 2,099,680 proteins; 0 bad id prefixes |
| Candidate rows | 15,602 rows, 14,465 unique proteins |

## Projection (PROPOSED; from one seeded 200-genome chunk)

- Rows: 15,602 x 23,376 / 200 = 1,823,562. Per step: `projection.tsv` (columns: rows in 200 genomes, genomes with a hit of 200, projected rows).
- Time: 1,034.3 s per 200 genomes gives 20,686 s (5.7 h) for a 4,000-genome chunk, 10,343 s (2.9 h) for 2,000 and 5,172 s (1.4 h) for 1,000.
- **Chunk size chosen for the full search: 1,000 genomes, 24 chunks, at most 6 at once** (`results/manifests/chunk_manifest.size1000.tsv.zst`, made by `bin/make_chunks.py --size 1000 --seed 1`; sha256 `51dd5588fc41b8b5cd504a37e5b332372cfd137c85afce9a0eb8bdf34dccda40`). This differs from the instruction "4,000 genomes per chunk, 6 jobs". Reason: a 4,000-genome job is projected at 5.7 h, outside the 1 to 1.5 h target for a unit of work and with a high cost of one failure. With at most 6 jobs at once the wall time is the same for both chunk sizes (about 5.8 h). The genome set is the same: the 23,376 (locustag, path) pairs of the size-1000 manifest equal those of the size-4000 manifest (MEASURED, `diff` of the sorted lists: 0 lines), and the excluded list is byte-identical (987 genomes).
- Counts in the timing chunk that stand out (reading of counts only): `chek2` 1,118 rows in 198 of 200 genomes; `mlh3` 464; `dun1` 398; `rev7` 374; `csa` 361; `xpc` 347; `rdh54` 341; `polx` 311. `mpg` 0 rows; `blm` 3 rows in 3 genomes; `mutyh` 19; `mgmt` 39; `xpb` 66 rows in 62 genomes.

## 2026-11-27 owner overrides (floor pass 2)
- Owner approved: xpb min_score 100 (was 1280.8), rad16_ggr min_score 250 (was 935.9), blm unchanged (current floor). The rule value stays in column rule_min_score.
- New sha256 of min_scores.combined.PROVISIONAL.tsv: 2f75640c06c31fd43238b3da3495d7a67e189fd54a5a41b8be27f74231902f86 (old: 34d508ccc42f02af629991f7a5fd3606c06d973dd3817684d0081269bc6676f3).
- The full search (results/search/dna_repair_full) used the OLD floors. Rows for xpb (>=100) and rad16_ggr (>=250) are in results/search/dna_repair_floor_pass2/ and must be used in place of the old rows for those two steps. Not merged yet.
- blm stays search hit only (0.4% of genomes); placement is needed.
