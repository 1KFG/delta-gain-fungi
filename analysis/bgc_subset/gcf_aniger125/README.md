# gcf_aniger125: gene-cluster families of the 125 *A. niger* genomes (EBC request ebc-claude-063, optional item)

Run 2026-11-30. Same method as `../gcf_panel67/`. Labels: MEASURED = counted from the files named.

- Genomes: all 125 genomes named *Aspergillus niger* in the BFD sample sheet (`aniger_genomes.tsv`), all genetic code 1; the same set as the pestalamide search of EBC message `2026-11-29-ebc-dgf-doagentwork-013`.
- antiSMASH 8.0.4 lite with the v5 flags and region GenBank files kept (SLURM array 32599261): 11,759 regions. **MEASURED: regions and `known` hits equal the stored v5 tables for all 125 genomes** (0 genomes differ; 11,759 region files kept).
- BiG-SCAPE 2.0.3 (SLURM 32599270, 57 min, 16 CPUs): `--record-type region --classify legacy --legacy-weights --include-singletons --gcf-cutoffs 0.25,0.30,0.35,0.40`, Pfam 38.2, no MIBiG reference set. Class bins: terpene 2,732; NRPS 2,460; PKSI 2,388; other 2,191; PKS-NRP_Hybrids 1,780; PKSother 124; RiPP 84.
- Tables in `results/` (built by `../gcf_panel67/build_gcf_tables.py`): `regions_families.tsv.gz`, `families_c<cutoff>.tsv.gz`, `cutoffs_summary.tsv`. **Family ids are numbered by this run and are not comparable with the ids of the 67-genome run.**
- Large directories (`gbk/`, `bigscape_input/`, `bigscape_out/`, `tables/`, `logs/`) are git-ignored.
