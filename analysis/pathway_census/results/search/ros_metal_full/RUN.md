# Census steps 3 and 4 for antioxidant_ros and the six metal pathways: one full BFD search with 64 step HMMs

Date: 2026-11-26. Branch `pathway-census-search-ros-metal` (from `pathway-census-metal`, HEAD 82ecd2b). All outputs are PROVISIONAL (every pathway file has `verified: false`; the step 2 floors were accepted as PROVISIONAL by the owner on 2026-11-26).
Labels: MEASURED = read from a file or `sacct` output named here. PROPOSED = a choice or an estimate. UNVERIFIED = not checked.
Placement (step 5) was not done. No biology claim is made here.

## Inputs

| Item | Value |
|---|---|
| ROS min_scores | `DeltaGain_Fungi_wt_ros/.../results/step3/antioxidant_ros/min_scores.combined.PROVISIONAL.tsv`, 30 rows, sha256 `195389b32209936ff45ead6eb45b9d2f5ad62b4528c630bf17ad7611d5612a01` (MEASURED, equals the value given by the owner). Branch `pathway-census-ros` HEAD c0c408b. |
| Metal min_scores | `DeltaGain_Fungi_wt_metal/.../results/step3/metal/min_scores.combined.PROVISIONAL.tsv`, 34 rows, sha256 `e9eac5815116e1071e450776d5fb9a98dbc146d6d08b772c0aeb8a3f59279d67` (MEASURED, equals the value given by the owner). Branch `pathway-census-metal` HEAD 82ecd2b. |
| ROS file line endings | MEASURED: all 31 lines of the ROS file end in CR LF. The metal file has none. The merge removed the CR (`tr -d '\r'`). No value changed. The two source copies are kept unchanged in `results/step3/ros_metal/ros.min_scores.tsv` and `metal.min_scores.tsv`. |
| Merged table | `results/step3/ros_metal/min_scores.ros_metal.PROVISIONAL.tsv`: header + 64 rows (30 ROS, then 34 metal, same order as the sources). sha256 `4540b645ebc2fff4d4342d3cdda2f7169f8a351b8c13cc5d1cbac80a60a9c3b0`. MEASURED: 64 distinct step ids (no collision between pathways); every row has 5 columns. |
| HMM folder | `results/step3/ros_metal/hmms_all/`: 64 files `<step>.PROVISIONAL.hmm`, copied (not linked) from `results/hmms/antioxidant_ros/` of the ROS worktree (30 files) and `results/hmms/<six ids>/` of the metal worktree (34 files). sha256 list: `hmms_all.sha256` (this folder and `results/step3/ros_metal/`). MEASURED: the step set of the folder equals the step set of the merged table (`comm` of the two lists is empty). |
| Parked steps | MEASURED: no file for `frmsr`, `sidg_fsc_acetyltransferase` or `mt_type8` exists in the ROS or metal HMM folders, so there was nothing to delete. None of the three is in the merged table. `search_chunk.py` takes its step list from the table, so a stray HMM file would not be searched either. |
| Pathway gate | `search_chunk.py --pathway` is used only for the `verified` gate. `pathways/copper.yaml` was passed with `--provisional`. |
| Genome table | `results/manifests/genomes.tsv.zst` (same file as the melanin run) and `results/manifests/genomes.corrected.tsv.zst` (from the `wt_tables` worktree, sha256 `4d45542c10d90a599a398149d3c1569ee52216f4c893a9e3845df6d787dad1aa`). 23,376 genomes have `has_proteins`; 987 are excluded (`chunk_excluded.tsv`). |
| Alias file | `prefix_aliases.tsv` (the owner file of the melanin run: 5 genomes; byte-equal to `wt_tables/.../results/prefix_aliases.tsv`) and `prefix_aliases.ros_metal.tsv` (the same 5 rows plus one new row, F3547434; see Checks). |
| Manifest | `chunk_manifest.size2000.tsv.zst`, made with `bin/make_chunks.py --size 2000 --seed 1` from `genomes.tsv.zst`. MEASURED: it lists the same 23,376 genomes in the same order as the melanin `chunk_manifest.size4000.tsv.zst` (chunk k of 4,000 = chunks 2k and 2k+1 of 2,000). The excluded list is byte-equal to `chunk_excluded.tsv`. |

## Step 3: timing job (200 genomes, 64 HMMs)

Job 32483838, partition `short`, node r43, 16 CPUs, `--mem=32G`. Manifest `chunk_manifest.size200.tsv.zst`, chunk 0 (the chunk of the carotenoid and melanin timing jobs). Output in `results/step3/ros_metal/timing_size200/`.

| Item | Value (MEASURED: `timing.chunk00000.tsv`, `sacct`) |
|---|---|
| Job elapsed | 7 min 31 s, COMPLETED, exit 0:0 |
| Script time | 447.1 s. Stage and count proteins 44.3 s. hmmsearch of 64 steps about 403 s |
| MaxRSS | 2,236,852 K (2.2 GB) |
| Genomes, proteins | 200 of 200, 2,099,680 proteins |
| Candidate rows | 20,000 (no duplicate protein-step pair). The count is exactly 20,000; I checked the file with `wc -l` (20,000 data rows) and found no cap in `search_chunk.py` or `hits.py`. I take it as a coincidence. |
| Slowest steps (s) | ycf1_abcc 35.3; sit_transporter 16.9; hmt1_abcb 15.4; cu_atpase_p1b 12.6; pca1_cd_atpase 11.3; sidi_mevalonyl_coa_ligase 9.3. The other 58 steps took 4.2 to 6.7 s each. |

Projection (PROPOSED): 447 s x 10 = 4,470 s (75 min) for 2,000 genomes on a `short` ryzen node; x 20 = 149 min for the 4,000-genome chunk of the melanin run. Rows x 116.88 = 2,337,600 (`results/step3/ros_metal/projection.tsv`).
Decision on the chunk size (PROPOSED, mine): the 4,000-genome chunk projects to about 149 min on ryzen, and the melanin run took about 1.5 times its ryzen projection on `intel`. That is 2 to 3.7 h, above the 1 to 1.5 h target and above the 2 h limit of `short`. I used 2,000 genomes per chunk (12 chunks, last one 1,376 genomes), 16 CPUs, at most 6 running at once (array throttle `%6`). The instruction was to keep 6 chunks unless the timing was far off; I judged a factor of 1.7 to 2.5 over the target as far off. The genomes, the HMMs and the table are the same. Total work is the same.

## Step 4: full search

Commands:

```
cd analysis/pathway_census
export PC_ROOT=$PWD PC_PATHWAY=$PWD/pathways/copper.yaml PC_HMM_DIR=$PWD/results/step3/ros_metal/hmms_all \
  PC_CHUNKS=$PWD/results/manifests/chunk_manifest.size2000.tsv.zst \
  PC_MIN_SCORES=$PWD/results/step3/ros_metal/min_scores.ros_metal.PROVISIONAL.tsv \
  PC_OUT_DIR=$PWD/results/search/ros_metal_full PC_PROVISIONAL=1
cd $PC_OUT_DIR
sbatch --export=ALL --array=0-11%6 $PC_ROOT/slurm/search_chunk_array.sbatch     # job 32483945
cd $PC_ROOT && /usr/bin/python3.12 curation_scripts/ros_metal_step4_summary.py results/search/ros_metal_full \
  results/manifests results/step3/ros_metal/step_pathway.tsv results/step3/ros_metal/min_scores.ros_metal.PROVISIONAL.tsv \
  prefix_aliases.ros_metal.tsv results/search/ros_metal_full/summary results/step3/ros_metal/projection.tsv \
  > results/search/ros_metal_full/summary.txt
```

`slurm/search_chunk_array.sbatch` is new. It runs `bin/search_chunk.py` as `slurm/search_chunk.sbatch` does, with the chunk id from `SLURM_ARRAY_TASK_ID`. No tool code was changed.

## Jobs (MEASURED: `sacct.txt`, `timing.chunk*.tsv`, `pc_chunk_*.log`)

Partition: `intel`, `--mem=64G`, `--time=04:00:00`, 16 CPUs, array 32483945, tasks 0 to 11, throttle 6. Submitted 2026-11-26 08:21:55. I used `intel` and not `short` or `stajichlab` because the projected time is near or above the 2 h limit of `short` (see above) and because the melanin run used `intel` for the same reason. I did not test whether `stajichlab` was blocked. All 6 tasks of the first wave started within 1 s. All 12 are COMPLETED, exit 0:0.

| Chunk | Task | Node | Genomes | Proteins | Rows | Script time (s) | Job elapsed | MaxRSS (K) |
|---|---|---|---|---|---|---|---|---|
| 0 | 32483945_0 | i29 | 2,000 | 20,818,231 | 202,951 | 6,762 | 1:52:48 | 12,395,072 |
| 1 | 32483945_1 | i29 | 2,000 | 20,931,511 | 207,063 | 6,965 | 1:56:10 | 12,457,828 |
| 2 | 32483945_2 | i31 | 2,000 | 21,245,531 | 206,438 | 6,609 | 1:50:23 | 12,609,296 |
| 3 | 32483945_3 | i32 | 2,000 | 20,696,845 | 203,719 | 6,629 | 1:50:40 | 12,351,928 |
| 4 | 32483945_4 | i32 | 2,000 | 21,104,320 | 205,618 | 6,676 | 1:51:43 | 12,445,668 |
| 5 | 32483945_5 | i32 | 2,000 | 20,886,012 | 206,513 | 6,825 | 1:53:54 | 12,420,596 |
| 6 | 32483945_6 | i31 | 2,000 | 20,900,678 | 206,783 | 6,680 | 1:51:30 | 12,464,428 |
| 7 | 32483945_7 | i32 | 2,000 | 20,614,590 | 202,754 | 6,674 | 1:51:25 | 12,314,744 |
| 8 | 32483945_8 | i01 | 2,000 | 20,724,556 | 202,176 | 6,859 | 1:54:38 | 12,312,988 |
| 9 | 32483945_9 | i29 | 2,000 | 21,205,961 | 204,297 | 6,782 | 1:53:19 | 12,426,428 |
| 10 | 32483945_10 | i32 | 2,000 | 21,018,941 | 206,868 | 6,813 | 1:53:42 | 12,485,740 |
| 11 | 32483945_11 | i29 | 1,376 | 14,306,341 | 142,191 | 4,760 | 1:19:40 | 8,868,852 |

Timing against the projection: script time 6,609 to 6,965 s for 2,000 genomes. Projection from the timing job on `short`: 4,470 s. Ratio 1.48 to 1.56. The same ratio (about 1.5) was seen in the melanin run on `intel` (melanin RUN.md). The jobs ran 1 h 50 min to 1 h 56 min: about 20 to 25 min above the 1.5 h target. Wall time from submit to the last end: 08:21:55 to 12:09:34 (3 h 48 min), two waves. Peak memory (MaxRSS) 12.3 to 12.6 GB of the 64 GB requested (timing job, 200 genomes: 2.2 GB). A request of 32 GB would have been enough for these chunks. Stage and count proteins took 341 to 511 s per chunk. The slowest steps per chunk (mean over chunks): ycf1_abcc 524 s; sit_transporter 223 s; hmt1_abcb 201 s; cu_atpase_p1b 163 s; pca1_cd_atpase 147 s; sidi_mevalonyl_coa_ligase 126 s.

## Checks (MEASURED, `summary.txt`: CHECK PASS)

| Check | Result |
|---|---|
| Every chunk wrote `searched.chunkNNNNN.tsv` | PASS: 12 files, 11 x 2,000 + 1,376 rows |
| Union of searched genomes | PASS: 23,376 unique. Equals the 23,376 genomes with `has_proteins` in `genomes.tsv.zst`: 0 missing, 0 extra |
| A genome searched twice | PASS: 0 duplicates |
| Status | PASS: all 23,376 `searched` |
| Proteins searched | 244,453,517. Melanin full search: 244,451,875 (difference +1,642). Carotenoid: 244,451,335 (+2,182). Not explained; one protein file with 4,968 proteins changed since (see below), others not checked. |
| Bad id prefixes, raw (against `locustag`) | 44,668 proteins in 6 genomes: all proteins of each of these genomes. |
| Bad id prefixes after the alias | PASS: 0. The 5 genomes of `prefix_aliases.tsv` (39,700 proteins, equal to the melanin value) and one more genome, F3547434 (4,968 proteins). |
| Candidate prefixes that map to no locustag and no alias | PASS: 0 after the alias. With the 5-row alias file alone: 60 rows with prefix F201F649 did not map. |

The sixth genome (new, not in the owner alias file): F3547434, *Arxiozyma pintolopesii* RIM (`GCA_059056125.1_ASM5905612v1`), protein file `.../Arxiozyma_pintolopesii_RIM/predict_results/Arxiozyma_pintolopesii_RIM.proteins.fa.gz`, mtime 2026-11-26 01:48:32 (after the melanin search of 2026-11-24). MEASURED: all 4,968 ids in the file have the prefix F201F649, which is not a locustag in `genomes.corrected.tsv.zst`. The genome was searched in full. I added the row to `prefix_aliases.ros_metal.tsv` (evidence text in the last column). I did not change `prefix_aliases.tsv` (owner file) or `genomes.corrected.tsv.zst`. Decision for the owner: add F3547434 to the shared alias file and the corrected table. UNVERIFIED: whether other protein files changed after the search started; the check covers only the genomes searched here.
The summary uses the alias for per-genome counts: the 60 rows of F201F649 count as genome F3547434.

## Results

Files in `summary/`: `candidates_per_step.tsv` (rows, unique proteins, genomes, fraction of 23,376, score range, projection, ratio), `step_combinations.tsv` (steps hit by the same protein), `top_classes_per_step.tsv` (5 most frequent taxonomic classes per step). Candidate tables: `candidates.chunk000NN.PROVISIONAL.tsv.zst` (44 MB in total; not committed).

Totals: 2,397,371 rows; 2,365,831 unique proteins; 23,333 of 23,376 genomes (99.8%) with at least one candidate in any step. Projection from the timing job: 2,337,600 (ratio 1.03).
Per pathway (rows; unique proteins; genomes with a row):
antioxidant_ros (30 steps) 1,104,417; 1,076,912; 23,331.
siderophore_iron (16) 619,738; 619,539; 23,144.
heavy_metal_detox (6) 332,135; 332,135; 23,117.
copper (4) 164,581; 164,577; 23,093.
zinc (4) 131,196; 131,196; 23,038.
manganese_nickel_cobalt (2) 44,769; 44,769; 21,376.
metallothionein (2) 535; 535; 264.
The per-step table is in the note `docs/superpowers/notes/2026-11-26-ros-metal-step4-results.md`.

## Owner override of the sod_cuzn floor (2026-11-27; PROVISIONAL)

- Owner decision: `sod_cuzn` `min_score` = 140. The rule value 242.7 (lowest leave-one-out score) stays in the column `rule_min_score`. Basis text: `owner override 2026-11-27 (floor decoy check; extra hits on sod2 tree)`. The rule table was not edited; new tables sit next to the old ones, which are kept as records.
- New tables (MEASURED, sha256 in `results/step3/ros_metal/min_scores_sodfloor140.sha256`):
  - `results/step3/ros_metal/min_scores.ros_metal.sodfloor140.PROVISIONAL.tsv` 62484b1609e1e50c... (old `min_scores.ros_metal.PROVISIONAL.tsv` 4540b645ebc2fff4...)
  - `results/step3/antioxidant_ros/min_scores.combined.sodfloor140.PROVISIONAL.tsv` 94ff036120100ca6... (old 195389b32209936f...)
  - `results/step3/ros_metal/ros.min_scores.sodfloor140.tsv` 94ff036120100ca6... (old 195389b32209936f...)
  - The metal tables have no `sod_cuzn` row and are unchanged.
- The `sod_cuzn` candidate set at 140 was built from the floor-100 search of the unchanged HMM (`results/step5/ros_metal/sod_floor_check/search/`, 12 chunks, all 23,376 genomes), not from a new search: `results/search/sod_cuzn_floor140/`. Rows: 24,174 at 100; **23,783 at 140**; 19,846 at 242.7. The 19,846 old rows are a subset of the new rows at 242.7, with identical scores (0 mismatches). Expected 19,846 + 2,867 = 22,713 (the three phyla of the SOD tree); the full set at 140 is 23,783 because 1,070 more rows score 140 to 242.7 in Ascomycota (566) and in other early-diverging phyla (504: Kickxellomycota 219, Mortierellomycota 109, Glomeromycota 75, Basidiobolomycota 72, Zoopagomycota 11, Blastocladiomycota 10, Monoblepharomycota 7, Aphelidiomycota 1). The 1,070 were placed on the `sod2_joint` tree in `sod2_floor_rest/`.
- Other steps keep their floors; the full 64-step search table of 2026-11-26 is unchanged.
