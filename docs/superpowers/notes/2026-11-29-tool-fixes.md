# Pathway census tool fixes (2026-11-29)

Branch `pathway-census-tool-fixes`. Owner approved the work on 2026-11-29. No push, no merge. No rule table was changed.

## 1. Own-reference decoy artefact in `bin/score_refs_decoys.py`

### Exact path of the defect (read from the code)

The tool builds one target set. Each target has an id `kind|step|index|accession`. For the step being scored, the loop skipped a target only when `kind == ref` and the target step equals the step. A protein that is an own reference of step A and also a decoy row (or a reference row) of step B has a second target record. That record has another step id, so it was not skipped. It scored as a decoy of A. Its score is the own score of A.

Two columns carried the error: `max_decoy_score` and `n_decoys_at_or_above` (also `n_other_step_refs_at_or_above` and the `targets_at_or_above_min` table). For a single-reference step, `bin/make_min_scores.py` takes `max_decoy_score` as the floor. The floor was then the score of the reference itself.

The tool has no named-leaf input, so named members are not a path. A duplicate record of an own reference inside the same step is skipped by the old rule already. The path is the accession match across step ids.

### Fix

New function `floor_stats`. It skips a target when it is an own reference record of the step, or when its accession is an own reference accession of the step. New column `own_refs_listed_as_decoy` counts the targets skipped by accession. Skipping by accession also drops a reference of another step that is the same protein as an own reference. That is a change of `n_other_step_refs_at_or_above` for those pairs only.

### Tests

`tests/test_score_refs_decoys.py`, 5 tests, no hmmer needed (the search is replaced by a fake in the command line test). Run on the old script: 5 failed (4 because `floor_stats` does not exist; the command line test also failed). Run on the fixed script: 5 passed.

### Effect on floors (MEASURED from files, read only)

The signature of the artefact in a single-reference step is `max_decoy_score` equal to the own score. I scanned every `step_scores*.tsv` under `results/step2` of all worktrees in the shared project folder (`DeltaGain_Fungi_wt_*`). Rows with `n_refs == 1`:

| Step | Pathway | Tool `max_decoy_score` (own score) | Floor with the fix | Rule table value now |
|---|---|---|---|---|
| `mlh2` | MMR | 1661.9 | 71.2 | 71.2 |
| `fbh1` | HR | 2133.2 | 20.5 | 20.5 |
| `rad59` | HR | 568.2 | 31.3 | 31.3 |
| `dun1` | sensing | 1238.7 | 155.1 | 155.1 |

The fixed values come from the `step_scores.artefact_excluded.PROVISIONAL.tsv` files of the DNA repair worktree. I did not re-run hmmsearch with the fixed tool, so these four numbers come from the earlier corrected files, not from the new code. The rule tables in the DNA repair worktree already hold the corrected values. So no published floor changes.

No other single-reference step shows the signature. Checked: carotenoid (7 steps), melanin DHN (3), melanin L-DOPA (3), heavy metal detox (2), siderophore iron (1). In each, `max_decoy_score` is below the own score. The antioxidant ROS table has no single-reference step.

Steps with two or more references use the leave-one-out minimum as the floor. Their floors do not change. Their columns `max_decoy_score` and `n_decoys_at_or_above` change when the tool is re-run. Known counts, from the earlier notes: 44 of 91 DNA repair steps and 17 ROS steps list own references as decoys of other steps. Metal note: the same defect is reported there; I did not count it. In the ROS table, 18 of 30 steps have `max_decoy_score` at or above `ref_min`. This is the same signature. The rule floors of these steps stay at the leave-one-out values.

Not done: re-run of step 2 with the fixed tool on any pathway. Any new run of step 2 will give the corrected columns.

## 2. Per-job failure catching in `bin/step5_place.py`

`step5_place.py` runs one command for one step. It had no loop over steps or trees, so nothing caught a failure between steps. The caller (a shell loop or a job array) had to do it.

Added:

- `run_jobs(jobs, failures_path)`. It runs each job in turn. It catches `Exception` and `SystemExit` with a non-zero code (the `clades` command exits 3 when the references do not form a clade, and argparse exits 2). It records `step`, `stage`, `error` and goes on. It writes a TSV of the failures (header only when none).
- Command `batch --jobs jobs.tsv --failures failures.tsv`. `jobs.tsv` has the columns `step`, `stage`, `args`. `args` is the argument string of one existing command, and its first word must equal `stage`. A batch cannot start a batch. The command exits 1 when any job failed, else 0. It prints one `FAILED step=... stage=...: ...` line per failure.

Limits: a job that is killed by the system (out of memory, time limit) cannot be caught inside Python. Jobs that call external tools (epa-ng, raxml-ng) through the sbatch script are not changed. The slurm scripts do not use `batch` yet.

Tests: 5 new tests in `tests/test_step5_place.py` (exception and non-zero exit continue and are recorded; zero exit is not a failure; header-only file; command line exit 1 with the later job still run; exit 0; bad job table). `tests/test_step5_place.py`: 60 passed, 1 skipped.

## 3. Variants in the dnarepair and rm_place worktrees (read only, not merged)

Both variants differ from this file only in `extract`. The owner decision is that the three variants stay. My view for the owner:

| Option | dnarepair | rm_place | What it does |
|---|---|---|---|
| Source of proteins | `--searched` (files `searched.chunk*.tsv`, columns locustag, proteins_path) | `--proteins-manifest` (chunk manifest, columns locustag, proteins_path) | Reads each protein from the file that the search scored, not from the seqdb |
| Prefix alias | `--alias` (locustag, alias_prefix) | `--aliases` (same columns) | Adds the id prefix of re-annotated genomes |
| Length check | hit end beyond protein length is a failure `hit_end_beyond_protein_length` | same check, named `hit_end_exceeds_protein_length` | Replaces a silent clamp |
| Extra output | none | `failures_by_cause` and `source` in the extract summary | |
| Early stop | reads whole file | stops when all ids are found | |

Do they belong in the shared tool? The function is the same in both: read proteins from the file the search used, with an alias table, and fail on a hit that ends past the protein. A search that scored one file and an extraction that reads another file can disagree on the sequence. So the option is of general use, and I recommend one shared implementation. I did not choose one. The two differ in option names (`--searched`/`--alias` against `--proteins-manifest`/`--aliases`), in the failure cause string, and in file format (the manifest can be `.zst`; the `searched` reader is plain text only). A merge needs one decision on names. I did not verify that the two read the same files for the same genomes. Not done: merge of either variant.

## 4. Large text file warning

- `scripts/hooks/check_large_text.sh`: lists staged files over 5 MB with the extensions tsv, csv, fasta, fa, gff3, vcf, txt, log, json (case-insensitive). A name ending in .gz, .zst, .bz2 or .xz is not listed. It prints a message about `zstd -T0`. It always exits 0.
- `scripts/hooks/pre-commit.example`: calls the script from the working tree of the commit when the script exists there. It does not use `BASH_SOURCE`.
- README section added.
- Installed as `/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/.git/hooks/pre-commit`. No `pre-commit` hook existed and `core.hooksPath` was not set when I checked. The hooks directory is shared by every worktree. A worktree without the script runs the hook and does nothing. The main checkout will not warn until this branch is merged and the script exists there.
- Tests: manual test in a temporary repo in `$SCRATCH` (6 files: 3 listed, 3 not; commit exit 0). Automated: `tests/test_check_large_text_hook.py`, 2 passed.
- The hook checks the index size, not the compressed size. It was not tested through a commit in a linked worktree.

## 5. Test results (MEASURED)

- New and touched test files, run together: `test_step5_place.py`, `test_score_refs_decoys.py`, `test_make_min_scores.py`, `test_check_large_text_hook.py`, `test_single_ref_tools.py`, `test_tree_members.py`: 122 passed, 2 skipped, 35 s.
- Full suite of `analysis/pathway_census/tests`: NOT completed. Two runs did not finish. The first hit a 590 s limit. The second was stopped after about 10 minutes at 7% of the tests. I did not find which test is slow. No full-suite pass count is claimed.
