# Gene-cluster families of the 67 panel genomes

**BiG-SCAPE 2.0.3 families of the antiSMASH regions of the 67 genomes in the EBC stemphone panel, at four cut-offs, with the pestalamide cluster as a control.**

2026-11-30. Working analysis; nothing is bench-tested. A family here groups regions by similarity of their Pfam domain content. **It does not show that two regions make the same compound.** Most families are singletons (75 to 81%), because the 67 genomes come from many genera. The classes are BiG-SCAPE's legacy classes, not necessarily the backbone classes of the paper that motivated the request, and no cut-off was tuned.

## 1. Why this was done
The EBC collaboration (the metabolomics side) tests whether a genome-side cluster family matches a metabolite family across strains. Their genome evidence was limited to MIBiG-similarity hits and product-type counts, and **10 of the 25 metabolite-to-cluster pairs validated by Caesar et al. 2023 had no carrier among the 58 panel strains with a genome**, because MIBiG does not report those clusters there (REPORTED by EBC in `ebc-claude-063`). A cluster with no MIBiG relative could not be tested at all. EBC asked for families built from the antiSMASH regions, in the way the paper did. See the [antiSMASH page](https://dgf.fungalgenomes.org/reports/antismash_lite/index.html) for the run and the [regions page](https://dgf.fungalgenomes.org/reports/antismash_regions/index.html) for the region statistics.

## 2. What was run
| Step | What | Result |
|---|---|---|
| antiSMASH region files | antiSMASH 8.0.4, the v5 flags (`--taxon fungi --genefinding-gff3 --cb-knownclusters`, no `--cb-general`), region GenBank files kept; 67 genomes, all genetic code 1; SLURM array 32584450 | 4,412 regions; **identical to the stored v5 tables for all 67 genomes** (regions and `known` hits) |
| BiG-SCAPE | v2.0.3 (latest release, 2026-04-01), Pfam 38.2, `--record-type region --classify legacy --legacy-weights --include-singletons`, distance cut-offs 0.25, 0.30, 0.35, 0.40, no MIBiG reference set; SLURM 32590600, 20 min on 16 CPUs | 4,412 records in 7 class bins (NRPS 1,049; PKSI 1,021; other 1,003; terpene 911; PKS-NRP_Hybrids 361; PKSother 49; RiPP 18) |
| Tables | `build_gcf_tables.py` | one family per region at every cut-off |

BiG-SCAPE v2.0.3 was installed as a lab module (`module use /rhome/jstajich/local_modules; module load bigscape/2.0.3`, conda env `/bigdata/stajichlab/shared/condaenv/bigscape-2.0.3`). Other BiG-SCAPE options were left at their defaults and not checked. Code and logs: [`analysis/bgc_subset/gcf_panel67/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/bgc_subset/gcf_panel67).

## 3. Result: families by cut-off (MEASURED)
| Cut-off (distance) | Families | Singleton families | Families in 2 or more genomes | Largest family (regions) |
|---|---|---|---|---|
| 0.25 | 3,252 | 2,628 (80.8%) | 622 | 17 |
| 0.30 | 3,095 | 2,443 (78.9%) | 650 | 20 |
| 0.35 | 2,930 | 2,256 (77.0%) | 672 | 23 |
| 0.40 | 2,776 | 2,082 (75.0%) | 691 | 41 |

![Figure 6. Family size distribution and singleton share at four cut-offs.](figures/out/fig6_gcf_size_by_cutoff.png)

*Evidence that the family structure is stable across the cut-offs tried: the size distribution is nearly the same and the singleton share changes by only 6 points (80.8% to 75.0%), while the largest family grows from 17 to 41 regions at the loosest cut-off. **It does not show that any cut-off is right**: with 67 genomes from many genera, most regions have no relative in the set.* [PDF](figures/out/fig6_gcf_size_by_cutoff.pdf) · [data](figures/out/fig6_gcf_size_by_cutoff.csv)

## 4. A control that was not used for tuning: the pestalamide (pst) cluster
In the companion protein search (EBC message `2026-11-29-ebc-dgf-doagentwork-013`), 5 of the 67 genomes carry the full 14-gene pst chain: *A. brasiliensis*, *A. niger* ATCC 10864 and N402 (ATCC 64974), *A. phoenicis* ATCC 13157 and *A. tubingensis* CBS 134.48.

- **At all four cut-offs the five regions holding pstD are one family with exactly five regions in five genomes, and no other region is in it.**
- *Chloridium humicola* NRRL 62979 (pstD 33.1%, chain of 2) and *Talaromyces amestolkiae* G173 (a related 10-gene chain, pstD 52.6%) are singleton families at all four cut-offs.
- The test is one cluster and five carriers. It shows that the families neither pull in the non-carrier nor merge the related *Talaromyces* cluster with the pst family; it does not show how the method behaves for other classes. The 15 testable validated pairs of the paper were not evaluated here; that comparison is EBC's.

## 5. Negative results and limits
- **63 to 81% was a mistake:** an early message gave the singleton share as 63 to 81%; the correct range is 75 to 81% (correction `2026-11-30-ebc-dgf-doagentwork-016`).
- **No per-class cut-offs.** The paper used a different cut-off per backbone class. I used the same four cut-offs for every class. That distance 0.25 to 0.40 corresponds to the paper's similarity 60 to 75 is an assumption (similarity = 1 minus distance), UNVERIFIED.
- **Legacy classes** (PKSI, PKSother, NRPS, RiPP, terpene, PKS-NRP_Hybrids, other), not the paper's backbone classes (their definition was not checked).
- **No MIBiG reference set** (it needs a download), so no family is labelled with a known cluster; the MIBiG hits of the same regions are in the antiSMASH tables.
- **A singleton is not an orphan candidate.** A singleton in 67 genomes can have relatives in the other 24,000 BFD genomes.

## 6. The same method on 125 *A. niger* genomes
EBC asked for the optional run on all genomes named *Aspergillus niger* in BFD. The method is the one of section 2. Code and tables: [`analysis/bgc_subset/gcf_aniger125/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/bgc_subset/gcf_aniger125).

- **Regions:** 11,759 in 125 genomes (all genetic code 1); **identical to the stored v5 tables for all 125 genomes**. BiG-SCAPE took 57 minutes on 16 CPUs. Class bins: terpene 2,732, NRPS 2,460, PKSI 2,388, other 2,191, PKS-NRP_Hybrids 1,780, PKSother 124, RiPP 84.

| Cut-off | Families | Singleton families | Families in 2 or more genomes | Families in 100 or more genomes | Largest family (regions) |
|---|---|---|---|---|---|
| 0.25 | 516 | 179 (34.7%) | 337 | 31 | 129 |
| 0.30 | 488 | 168 (34.4%) | 320 | 32 | 129 |
| 0.35 | 466 | 158 (33.9%) | 308 | 34 | 129 |
| 0.40 | 459 | 151 (32.9%) | 308 | 37 | 125 |

- **A single species gives far fewer singletons than the 67-genome set** (33 to 35% against 75 to 81%): 11,759 regions fall into only 459 to 516 families, and 23 families at cut-off 0.30 are present in 120 or more of the 125 genomes. This is expected for one species and shows what a core set of clusters looks like in the method; it does not mean the families are the same cluster in each genome.
- **The pestalamide family.** At every cut-off one family holds the pstD region of **115 of the 125 genomes** (116 regions in 116 genomes at 0.25, 0.30, 0.35 and 0.40; one member does not contain the pstD best hit, not examined). The 10 genomes whose pstD region is in other families are 7 of the 8 genomes that the protein search of EBC message `2026-11-29-ebc-dgf-doagentwork-013` had classed as `fragmented` and all 3 classed `none_or_isolated`. All 114 genomes the search called a full `cluster` are in the family, together with the one remaining `fragmented` genome (derived from the counts, not checked genome by genome).
- **Limits.** Family ids are numbered by this run and are not comparable with those of the 67-genome run. A family of 129 regions in 125 genomes contains genomes with more than one member. The same caveats as in section 5 apply (legacy classes, no MIBiG reference set, cut-offs not tuned).

## 7. What would change this, and what was not done
- **More genomes:** families over the full v5 snapshot (840,295 regions) would show which singletons have relatives. BiG-SCAPE at that size needs a different strategy than the 20-minute run here; it was not tested.
- **Per-class cut-offs** chosen from the paper's own validation pairs, and a comparison with the paper's families, were not done.
- A second, per-class cut-off for the *A. niger* set was not run.

## 8. Files
| Path | What |
|---|---|
| `analysis/bgc_subset/gcf_panel67/results/regions_families.tsv.gz` | genome (LOCUSTAG), record, region, class, category, and one family column per cut-off (4,412 rows) |
| `results/families_c<cutoff>.tsv.gz` | family_id, class, n_regions, n_genomes, n_genera, genera |
| `results/cutoffs_summary.tsv` | families, singletons and largest family per cut-off and class |
| `analysis/bgc_subset/gcf_aniger125/` | the same for the 125 *A. niger* genomes |
| `run_antismash_gbk_array.sbatch`, `install_bigscape.sbatch`, `run_bigscape.sbatch`, `build_gcf_tables.py`, `make_figs_gcf.py` | the run, the install, the tables and the figure |
| EBC-KT `collab/to-ebc/` | messages `ebc-dgf-doagentwork-013`, `-014`, `-015`, `-016`, `-017` |
