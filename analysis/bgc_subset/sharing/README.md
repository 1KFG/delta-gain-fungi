# sharing: shared and unique antiSMASH clusters across BFD genomes (no tree)

Report: [`REPORT.md`](REPORT.md). Plan: [`../PLAN_cluster_sharing_refined.md`](../PLAN_cluster_sharing_refined.md).

Run order (SLURM, `/usr/bin/python3.12` with duckdb, pandas, scipy, matplotlib in the user site):
1. `sbatch run_build_sharing.sbatch` writes `results/` (identity tables, units, MIBiG map). About 1 min.
2. `python3.12 summarize_sharing.py` writes the span and singleton tables and figures 1 and 2.
3. `sbatch run_stage_b.sbatch` writes figures 3 to 9. About 1 min.

Inputs are read from `Fungi_BFD_runs` (v5 export `antismash_merged/20261127/export` and `gcf_census_20261206`). The parquet copy of the identity table and the SLURM logs are not kept in git.
