# bin/ — how each result in `../REPORT_gellin_family_distribution.md` was produced

Run order and where the outputs land. All paths are absolute (no `BASH_SOURCE`, which breaks under SLURM).

| Step | Script | Run how | Output |
|---|---|---|---|
| 1 Ricin Pfam census (all BFD) | `01_ricin_census.sh` | login/compute shell, ~1 min | `ricin_domains.parquet`, `ricin_proteins_annot.parquet` |
| 2 *C. tenue* search with the *C. replicatum* candidates | `02_ctenue_search.sh` | compute shell | `../GCA_026954515/{hits.tsv,ct_hits*.tsv,ph*.tbl}` |
| 3 Family phmmer, 796 zoosporic + zygomycete genomes | `../search_family.py` via `../search_family.sbatch` | `sbatch` (short, 16 cpu, ~30 min) | `../tbl/*.tbl`, `../phmmer_hits_annot.tsv` (annotation: `03_annotate_family_hits.sh`) |
| 4 Dikarya ricin proteins vs 4 gellins | `04_dikarya_ricin_phmmer.sh` | compute shell, ~2 min | `../dikarya_ricin/{ph.tbl,ph_hits_annot.tsv}` |
| 5 Gll HMM vs all 23,412 BFD proteomes | `../gll_bfd_wide/search_gll.py` via `search_gll.sbatch` | `sbatch` (short, 16 cpu, ~5 min) | `../gll_bfd_wide/{shards,gll_domains_all.tsv,gll_proteins_annot.tsv}` (extraction: `05_gll_extract.sh`) |
| 6 Full-length alignment + occupancy trim | `../alignment/mafft_family.sbatch`, `06_trim_alignment.py` | `sbatch` (short, 16 cpu, 11 min); trim: seconds | `../alignment/{family_full_length.mafft.faa,family_trim_occ05.faa,family_trim_occ08.faa}` |

Provenance: steps 3, 5 and 6 (MAFFT) were run as the submitted jobs (33310896, 33311600, 33312707). Steps 1, 2 and 4 were run interactively
in the same session; the scripts here are those commands saved verbatim, **not re-run as scripts**. Re-run and diff the outputs before relying on them.
