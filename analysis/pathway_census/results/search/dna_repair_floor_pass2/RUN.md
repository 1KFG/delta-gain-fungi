# DNA repair floor pass 2: blm, xpb, rad16_ggr searched below the rule floor

Date: 2026-11-27. Branch `pathway-census-dnarepair`. All outputs are PROVISIONAL. Rows below the old rule floor are PROPOSED-floor rows. They are not part of the PROVISIONAL tables of `../dna_repair_full/`.
Labels: MEASURED = read from a file named here or from `sacct`. PROPOSED = a choice. UNVERIFIED = not checked.
No placement. No presence or absence call. The rule table was not changed.

## Inputs (MEASURED)

- HMMs: `hmms/` (3 symlinks to `results/step3/dna_repair_all/hmms_all/`: `blm`, `xpb`, `rad16_ggr`). Same files as the full search.
- Run thresholds: `run_thresholds.PROVISIONAL.tsv` (sha256 `6cac0895...`): blm 20, xpb 0, rad16_ggr 100. These are search thresholds, not proposed floors. They are below every proposed floor so that any floor can be applied afterwards. For xpb the only limit is hmmsearch `-E 10`.
- Chunk manifest: `chunk_manifest.size6000.tsv.zst` (sha256 `6424737918...`; `bin/make_chunks.py --size 6000 --seed 1`; 4 chunks: 6000, 6000, 6000, 5376). Same 23,376 genomes and paths as `chunk_manifest.size1000` (set compared: equal). Size 6000 because 3 HMMs run in about 40 min per 6,000 genomes.
- Genome table `results/manifests/genomes.tsv.zst`. Prefix aliases `results/manifests/prefix_aliases.6rows.tsv` (6 rows). Driver `bin/search_chunk.py` through `slurm/search_chunk_array_wrapper.sbatch`, unchanged.

## Command

```
cd analysis/pathway_census
export PC_ROOT=$PWD PC_PATHWAY=$PWD/pathways/dna_repair_ber.yaml PC_HMM_DIR=$PWD/results/search/dna_repair_floor_pass2/hmms \
  PC_CHUNKS=$PWD/results/search/dna_repair_floor_pass2/chunk_manifest.size6000.tsv.zst \
  PC_MIN_SCORES=$PWD/results/search/dna_repair_floor_pass2/run_thresholds.PROVISIONAL.tsv \
  PC_OUT_DIR=$PWD/results/search/dna_repair_floor_pass2 PC_PROVISIONAL=1
cd $PC_OUT_DIR
sbatch --export=ALL -p intel --array=0-3 --mem=32G --time=03:00:00 --job-name=pc_floor2 $PC_ROOT/slurm/search_chunk_array_wrapper.sbatch
scontrol update JobId=32502010 MinMemoryNode=16384     # while all tasks were pending (AssocGrpMemLimit)
/usr/bin/python3.12 curation_scripts/dna_repair/floor_pass2_summary.py results/search/dna_repair_floor_pass2 results/search/dna_repair_full results/search/dna_repair_floor_pass2/summary/pass2
/usr/bin/python3.12 curation_scripts/dna_repair/floor_pass2_thresholds.py > results/search/dna_repair_floor_pass2/summary/thresholds_and_siblings.txt
```

## Jobs (MEASURED, `summary/jobs.tsv`)

- Array 32502010, partition `intel`, 16 CPUs per task. All 4 tasks COMPLETED. Elapsed 43:19, 39:45, 41:16, 38:55. Nodes i17, i33, i35.
- Tasks waited about 1.5 h in the queue (AssocGrpMemLimit from other jobs of the same user). Memory was lowered from 32 GB to 16 GB before they started. `sacct` MaxRSS of the batch step 16.78 GB in all tasks, all COMPLETED (no OOM).
- Task 0 timing: stage 1,040 s; hmmsearch blm 699 s, xpb 290 s, rad16_ggr 554 s.

## Checks (MEASURED)

- 4 `searched.chunkNNNNN.tsv`, 23,376 genomes, all `searched`. Proteins searched 244,453,517 (sum of 4 timing files). Equal to the full search.
- Reproduction: pass 2 rows at or above the old floor equal the pass 1 rows for the same step: blm 103 rows, xpb 6,285, rad16_ggr 9,173 (rows, proteins and genomes all equal).

## Files

- `candidates.chunkNNNNN.PROVISIONAL.tsv.zst` (4; not committed). `summary/pass2.rows.PROVISIONAL.tsv.zst`: all pass 2 rows with genome id.
- `summary/pass2.counts.PROVISIONAL.tsv`, `summary/pass2.overlap.PROVISIONAL.tsv`, `summary/summary.txt`, `summary/thresholds_and_siblings.txt`, `summary/jobs.tsv`.
- `step2_rescore/scores_on_three_hmms.PROVISIONAL.tsv`: best-domain score of every reference and decoy of the 8 pathways (500 sequences) on the 3 HMMs (E <= 10 only).

Note: `docs/superpowers/notes/2026-11-27-dna-repair-floor-pass2.md`.
