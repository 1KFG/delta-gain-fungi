# Removed worktrees: where their files went

On 2026-12-20 five git worktrees were removed after their branches were merged into `main`. Many scripts, configs and reports on `main` still contain their absolute paths, for example `/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin/analysis/pathway_census/...`. These paths do not exist now.

The git-ignored result files of each worktree are in a compressed archive next to the repository. Tracked files are in `main`.

| Worktree (old path suffix) | Archive folder under `/bigdata/stajichlab/shared/projects/BFD/` | Files | Bytes |
|---|---|---:|---:|
| `DeltaGain_Fungi_wt_melanin` | `DeltaGain_Fungi_archive_wt_melanin_20261220` | 1,133 | 182,382,234 |
| `DeltaGain_Fungi_wt_step5b` | `DeltaGain_Fungi_archive_wt_step5b_20261220` | 2,106 | 528,066,700 |
| `DeltaGain_Fungi_wt_dnarepair` | `DeltaGain_Fungi_archive_wt_dnarepair_20261220` | 8,692 | 5,441,048,872 |
| `DeltaGain_Fungi_wt_laccase` | `DeltaGain_Fungi_archive_wt_laccase_20261220` | 456 | 341,900,133 |
| `DeltaGain_Fungi_wt_ros` | `DeltaGain_Fungi_archive_wt_ros_20261220` | 258 | 9,713,976 |

Each folder holds `<name>_ignored_results.tar.zst`, `SHA256SUMS`, `real_paths.txt`, `symlinks.tsv` and a `README.md`. Each archive passed `zstd -t`, and its file count and byte total matched the source when it was made.

## Restore

```
analysis/pathway_census/bin/restore_archived_worktree.sh melanin   # or step5b, dnarepair, laccase, ros
```

The script checks the checksum, makes a detached worktree of `origin/main` at the old path, and extracts the archive into it. Scripts and configs with the old absolute paths then resolve again. It does not overwrite an existing folder.

## What was checked

- 213 old-path references (path strings matched by a pattern) were found in 74 files on `main` outside `docs/`. Each referenced file is either tracked in `main` or in the archive of the same worktree, with 19 exceptions. The 19 are not real files: a `%j` job-id placeholder, a trailing brace, or a RAxML output prefix named in a log. I did not run any of the scripts.
- The files restore from `main`, not from the removed branch tips. One commit was dropped on purpose: `5109238`, an old docs re-render in the melanin worktree.
- Logs, `RUN.md` files and `REPORT.md` files that name the old paths are records of what was run. They were not edited.

## Not covered

- Absolute paths to the shared checkout (`.../DeltaGain_Fungi/...`) are not affected.
- The archives are not backed up anywhere else.
