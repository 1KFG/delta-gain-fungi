# Code-12 (CUG = Ser) pilot: antiSMASH rerun on 10 genomes against v5

Status: complete. Gate passed (2026-12-02). Reviewed: PLAN.md §8a D1 and §8c; the review text is in `../REVIEW_8b_opus_2026-12-02.md`.

## Question

Does translating with genetic code 12 change antiSMASH terpene region calls? The v5 snapshot ran antiSMASH 8.0.4 with table 1 (no fix). Table 12 applies to 1,164 BFD genomes (Pichiomycetes, order Serinales). Of these, 1,143 have terpene regions (exact token).

## Method

- Genomes: `../pilot_genomes.tsv` (10 genomes, 1 to 10 v5 terpene regions each).
- Run: `scripts/run_cug_pilot.sbatch`, one SLURM job per genome, 8 CPUs, `short` partition. Environment: `TRANSL_TABLE=12 NO_CBG=1`.
  - `NO_CBG=1`: no `--cb-general`, as in v5.
  - `TRANSL_TABLE=12`: appends `;transl_table=12` to each CDS line of the GFF3, then runs antiSMASH in `$SCRATCH`. This is the fix found in `../../bgc_subset/REPORT.md` §4.4.
- Extractor: `../../bgc_subset/extract_antismash_subset.py` with `--minimal`. It writes the top 3 MIBiG hits per region.
- Comparison: `../scripts/compare_cug_pilot_v5.py`. It reads the v5 export (`compare/v5_regions.tsv`, `compare/v5_genes.tsv`, made with DuckDB from the v5 parquet files) and the pilot outputs in `results/`.

## Jobs (SLURM, all COMPLETED, exit 0)

| Job | Genome | Elapsed |
|---|---|---|
| 32621588 | F0004BF1 | 00:14:44 |
| 32621589 | F32F689D | 00:04:55 |
| 32621590 | F8541374 | 00:01:14 |
| 32621591 | FD5EC088 | 00:01:30 |
| 32621592 | F47A4C82 | 00:03:27 |
| 32621593 | F7E385CD | 00:01:45 |
| 32621594 | FB1198FD | 00:04:07 |
| 32621595 | FE2A6A0F | 00:03:04 |
| 32621596 | F7B62D90 | 00:05:12 |
| 32621597 | F00892D1 | 00:01:58 |

Check: `sacct -j 32621588-32621597 -X -o JobID,JobName%20,State,Elapsed,ExitCode`. Logs: `logs/`. Timings: `results/timings.tsv` (wall time 69 to 877 s; median 176 s; mean 244 s).

## Result (MEASURED)

`compare/compare_by_genome.tsv`, `compare/compare_regions.tsv`, `compare/compare_genes.tsv`, `compare/compare_mibig.tsv`.

| Quantity | v5 | pilot | matched |
|---|---|---|---|
| Regions (10 genomes) | 77 | 77 | 77 of 77 (record, start, end, product list, contig edge) |
| Region genes | 1,172 | 1,172 | 1,172 of 1,172 (gene ID, gene kind, subtype labels) |
| MIBiG hits, top 3 per region | 25 | 25 | 25 of 25 |

Differences: none in region calls, product lists, contig-edge flags, gene kinds, subtype labels, or MIBiG hits.

Translation check: the 4 biosynthetic proteins in `results/F8541374.biosyn_proteins.faa.gz` are identical to the BFD proteins in `Fungi_BFD_runs/genome_annotation/Yamadazyma_diddensiae/`. This is a small check.

## Gate and what it means

Gate (PLAN.md §8a D1): identical in all pilot genomes, then no rerun of the other 1,133 table-12 genomes with terpene regions. Result: passed.

Limit: 10 genomes. With 0 changes in 10, the 95% upper bound on the per-genome change rate is 26%. This pilot rules out large per-genome effects only.

## Folder contents

- `logs/`: SLURM stdout and stderr, one per job.
- `results/`: antiSMASH extractor output per genome (`<ID>.regions.tsv.gz`, `.cds.tsv.gz`, `.known.tsv.gz`, `.known_pairs.tsv.gz`, `.domains.tsv.gz`, `.modules.tsv.gz`, `.adomain.tsv.gz`, `.blast_top.tsv.gz`, `.biosyn_proteins.faa.gz`, `.run.json`) and `timings.tsv`.
- `compare/`: v5 exports for the 10 genomes and the comparison tables above.

## Purgeable?

No. Keep `results/` and `compare/`, which are the evidence for the D1 gate. `logs/` can be removed after the owner has read them.
