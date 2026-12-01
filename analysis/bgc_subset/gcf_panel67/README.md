# gcf_panel67: gene-cluster families of the 67 panel genomes (EBC request ebc-claude-063)

Run 2026-11-29. Labels: MEASURED = counted from the files named; PROPOSED = my view; UNVERIFIED = not checked.

## What was run
1. `run_antismash_gbk_array.sbatch` (SLURM 32584450): antiSMASH 8.0.4 `--taxon fungi --genefinding-gff3 --cb-knownclusters` (the v5 flags; no `--cb-general`) on the 67 genomes of `panel67_genomes.tsv` (the genomes of `panel_genomes_and_pestalamide_B.csv.gz` from EBC message 062; all genetic code 1), region GenBank files kept. 4,412 regions. **MEASURED: the regions and `known` hits equal the stored v5 tables for all 67 genomes** (no difference). `tables/` holds the lite tables of this rerun; `gbk/` (2.2 GB) and `bigscape_input/` (symlinks named `<LOCUSTAG>__<record>.regionNNN.gbk`) are git-ignored.
2. `install_bigscape.sbatch` (SLURM 32584449): BiG-SCAPE v2.0.3 (medema-group/BiG-SCAPE, 2026-04-01) as conda env `/bigdata/stajichlab/shared/condaenv/bigscape-2.0.3`; module file `/rhome/jstajich/local_modules/bigscape/2.0.3` (`module use /rhome/jstajich/local_modules; module load bigscape/2.0.3`).
3. `run_bigscape.sbatch` (SLURM 32590600, 20 min): `bigscape cluster --record-type region --classify legacy --legacy-weights --include-singletons --gcf-cutoffs 0.25,0.30,0.35,0.40 --no-trees`, Pfam 38.2 (`$PFAM_DB` of module `db-pfam/38.2`), no MIBiG reference set. Other options at their defaults (alignment mode and extend strategy not checked). BiG-SCAPE processed 4,412 BGC records in 7 class bins (NRPS 1,049; PKSI 1,021; other 1,003; terpene 911; PKS-NRP_Hybrids 361; PKSother 49; RiPP 18).
4. `build_gcf_tables.py`: tables in `results/`.

## Results (`results/`)
- `regions_families.tsv.gz`: genome (LOCUSTAG), record, region, class, category, and one family column per cut-off (`family_c0.25` ... `family_c0.4`). 4,412 rows; every region has a family at every cut-off.
- `families_c<cutoff>.tsv.gz`: family_id, class, n_regions, n_genomes, n_genera, genera.
- `cutoffs_summary.tsv`: families, singleton families and largest family per cut-off and class.

| Cut-off (distance) | Families | Singleton families | Families in 2 or more genomes | Largest family (regions) |
|---|---|---|---|---|
| 0.25 | 3,252 | 2,628 | 622 | 17 |
| 0.30 | 3,095 | 2,443 | 650 | 20 |
| 0.35 | 2,930 | 2,256 | 672 | 23 |
| 0.40 | 2,776 | 2,082 | 691 | 41 |

## Caveats
- The classes are BiG-SCAPE's legacy classes, not the backbone classes of Caesar et al. 2023 (their definition not checked). I did not tune cut-offs per class. That distance 0.25 to 0.40 corresponds to the paper's similarity 60 to 75 is my assumption (similarity = 1 minus distance), UNVERIFIED.
- 67 genomes from many genera give mostly singleton families (75 to 81%: 2,628 of 3,252 at 0.25, 2,082 of 2,776 at 0.40). A family here means similarity of Pfam domain content, not shared metabolite.
- No MIBiG reference set was added, so no family is labelled with a known cluster.
