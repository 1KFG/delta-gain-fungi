# Contig-edge regions and the unannotated regions in the v5 antiSMASH snapshot

**How many regions sit on a contig edge, and what the 596,180 regions with no MIBiG hit look like by taxon, product type, size, core-gene count and spread across species.**

2026-11-28. All numbers are counted from the v5 tables (`antismash_v5_20261127`: `regions_v5.tsv.gz`, `genomes_v5.tsv.gz`, `bgc_cluster_gene.parquet`; 840,295 regions in 24,227 genomes with at least one region). The query is [`region_summaries/region_summaries.sql`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/region_summaries/region_summaries.sql), run by [`region_summaries.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/region_summaries/region_summaries.py) as SLURM job 32554880; one CSV per query is in [`region_summaries/out/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/bgc_subset/region_summaries/out/). Figures: [`region_summaries/make_figs_regions.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/region_summaries/make_figs_regions.py).

> **What this is, and where it stops being reliable.** Descriptive counts, not a test, and nothing is bench-tested. "Unannotated" means only that no MIBiG 4.0 entry matched the region among the kept hits (`evidence_class = none`); it does not mean new or novel. **Most unannotated regions are small: 84.1% have a single core gene.** The size, uniqueness and edge-effect statistics below are coarse (see §5). I did not join contig counts or N50, so the cause of the edge differences between taxa is not tested.

## 1. Contig-edge regions

**327,432 of 840,295 regions (39.0%) are on a contig edge.** `contig_edge` is the antiSMASH flag that the region touches the end of its contig; a cluster split by an assembly break looks like two small regions or like a missing one.

| Quantity | Value |
|---|---|
| Genomes with at least 1 region | 24,227 |
| Genomes with at least 1 edge region | 19,469 (80.4%) |
| Genomes with no edge region | 4,758 (19.6%) |
| Genomes with 50% or more of their regions on an edge | 8,661 (35.7%); they hold 310,772 regions (37.0% of all) |
| Edge fraction per genome: quartiles / 90th percentile | 0.042 / 0.268 / 0.650 / 0.931 |
| Correlation of regions per genome with edge fraction (Pearson r) | 0.074 |

**By taxon (regions on an edge).** The share differs more between groups than within the common classes. Rows below 500 or 2,000 regions are not shown.

| Group | Regions | % on edge |
|---|---|---|
| Eurotiomycetes | 193,089 | 27.3 |
| Sordariomycetes | 329,699 | 38.7 |
| Dothideomycetes | 138,919 | 43.6 |
| Agaricomycetes | 69,554 | 47.4 |
| Lecanoromycetes | 26,737 | 78.5 |
| Saccharomycetes | 13,123 | 18.5 |
| Mucoromycota (phylum) | 4,239 | 52.9 |
| Mortierellomycota | 1,919 | 82.1 |
| Kickxellomycota | 1,439 | 84.0 |
| Basidiobolomycota | 1,480 | 94.3 |
| Neocallimastigomycota | 1,014 | 86.9 |

![Figure 4. Share of regions on a contig edge by class (blue) and by smaller phylum (red).](figures/out/fig4_contig_edge_by_group.png)

*Evidence that the edge share is not a constant of the snapshot: it is 17 to 27% in some classes and over 80% in several early-diverging phyla. **It does not show that those taxa have more split clusters in nature**; the likely driver is assembly fragmentation, which I did not test. The dashed line is the overall 39.0%.* [PDF](figures/out/fig4_contig_edge_by_group.pdf)

**By region type and class of hit.**

| Group | Regions | % on edge | Median length, edge / not edge (bp) |
|---|---|---|---|
| Unannotated (`none`) | 596,180 | 39.7 | 28,333 / 54,570 |
| `known_single` | 87,606 | 37.5 | 32,131 / 63,972 |
| `weak` | 82,947 | 39.2 | 42,323 / 67,268 |
| `known_multigene` | 47,113 | **31.1** | 51,206 / 67,314 |
| `partial_multigene` | 25,863 | 40.8 | 44,268 / 66,797 |

- 14,664 of 47,113 `known_multigene` regions (31.1%) are on an edge. Edge regions are shorter than the rest in every class, as expected for a region cut by a contig end.
- By product category the edge share runs from 27.6% (NRPS;PKS;terpene) to 44.4% (NRPS).
- **Effect on counts.** Dropping edge regions cuts the median regions per genome in Ascomycota from 38 to 16 (37.9% of regions removed), in Basidiomycota from 21 to 7 (44.5%), in Mucoromycota from 14 to 7 (52.9%), in Kickxellomycota from 6 to 1 (84.0%), in Mortierellomycota from 11 to 1 (82.1%).

**Use.** Report counts with and without edge regions. Do not compare region counts across genomes of different assembly quality without it.

## 2. The 596,180 unannotated regions: how many, where

- **70.9%** of regions are unannotated. They occur in 24,221 genomes, 7,462 of the 7,465 species and 1,660 genera that have a region.
- **Core genes:** 501,566 (84.1%) have 1 core gene, 79,653 (13.4%) have 2, 12,379 (2.1%) have 3, 2,582 (0.4%) have 4 or more.
- By phylum (share of the phylum's regions that are unannotated): Ascomycota 69.1% (25.8 per genome), Basidiomycota 86.8% (20.8), Mucoromycota 92.7% (13.2), Neocallimastigomycota 100% (25 genomes), Chytridiomycota 92.1%, Mortierellomycota 33.6% (the lowest; not explained).
- By class (share): Eurotiomycetes 60.3%, Sordariomycetes 69.6%, Dothideomycetes 70.7%, Agaricomycetes 87.3%, Saccharomycetes 99.3%, Pichiomycetes 93.0%. The yeasts have few regions per genome (4.6 and 5.0 unannotated), the filamentous Pezizomycotina 33 to 43.

## 3. Unannotated regions by product type

| Broad category (antiSMASH) | Unannotated regions | % of all unannotated | % of the category unannotated | Genomes | Species | Median length (bp) | % on edge |
|---|---|---|---|---|---|---|---|
| terpene | 231,678 | 38.9 | 80.5 | 24,214 | 7,459 | 31,111 | 35.3 |
| NRPS | 169,049 | 28.4 | 75.3 | 17,584 | 5,907 | 63,201 | 45.9 |
| PKS | 102,243 | 17.1 | 59.3 | 15,044 | 4,922 | 63,322 | 45.3 |
| other | 45,948 | 7.7 | 92.9 | 15,782 | 4,465 | 31,694 | 29.3 |
| NRPS;PKS | 23,586 | 4.0 | 43.2 | 10,333 | 3,294 | 72,228 | 43.4 |
| NRPS;terpene | 7,113 | 1.2 | 62.0 | 5,123 | 1,695 | 69,346 | 32.0 |
| PKS;terpene | 4,191 | 0.7 | 35.9 | 3,418 | 964 | 68,316 | 30.8 |

The shares of the first product type of a region (`products`): terpene 176,673 (29.6%), T1PKS 90,156 (15.1%), NRPS-like 81,704 (13.7%), NRPS 67,978 (11.4%), terpene-precursor 54,903 (9.2%), indole 16,703 (2.8%).

![Figure 5. Unannotated regions by product type: count and share of that type.](figures/out/fig5_unannotated_by_product.png)

*Evidence that the unannotated set is dominated by terpene, PKS, NRPS and NRPS-like regions by count, and that some small types are almost entirely unannotated (betalactone 99.5%, T3PKS 99.4%, isocyanide 99.4%, NI-siderophore 99.1%, terpene-precursor 97.4%). **The right panel does not say these types are novel**: I did not count how many MIBiG entries exist for each type, so a high share may reflect MIBiG's content.* [PDF](figures/out/fig5_unannotated_by_product.pdf)

Types with a low unannotated share are the multi-enzyme ones: PKS;terpene 35.9%, NRPS;PKS;terpene 29.1%, NRPS;PKS 43.2%, T1PKS;NRPS 44.1%, T1PKS 56.3%.

## 4. Size, and how widely the types are spread over species

**Region size (bp).** Unannotated regions: 10th percentile 16,938, quartiles 30,972 / 33,351 / 63,398, 90th percentile 69,847, maximum 281,701. Regions with a MIBiG hit (`known*`): median 63,216, 90th percentile 87,096, maximum 366,622. Unannotated regions have a median of 13 CDS, known regions 18. Median lengths cluster near 31 kb (terpene, other) and 63 to 66 kb (NRPS, PKS) in every group, which looks defined by the antiSMASH detection rules and not by cluster size. I did not check the rule cutoffs. Edge regions are about half as long (28,333 against 54,570 bp for unannotated).

**Spread across species (species with 5 or more genomes: 536).** For each category, how many of these species have at least one unannotated region of it in how many of their genomes:

| Category | Species carrying it | Median share of a species' genomes | Species with 90% or more of their genomes | Species with under 20% |
|---|---|---|---|---|
| terpene | 536 | 1.00 | 534 | 0 |
| NRPS | 442 | 1.00 | 422 | 9 |
| PKS | 379 | 1.00 | 353 | 9 |
| other | 376 | 1.00 | 314 | 7 |
| NRPS;PKS | 299 | 1.00 | 190 | 25 |
| NRPS;terpene | 176 | 0.80 | 67 | 25 |
| PKS;terpene | 127 | 0.58 | 41 | 28 |
| RiPP | 111 | 0.57 | 35 | 32 |

Simple types (terpene, NRPS, PKS) are carried in nearly every genome of the species that has them. Hybrid and RiPP types are more sporadic within species.

**Uniqueness of a region (coarse).** A region's signature here is its product string plus the sorted smCOG ids of its core genes. This gives only **2,185 distinct signatures for the 596,180 regions**:

- 78 signatures occur in 100 or more species and cover 566,694 regions (95.1%).
- 330 signatures occur in 10 or more species and cover 588,576 regions (98.7%).
- 938 signatures occur in a single genome and cover 942 regions (0.16%); 1,081 occur in a single species and cover 1,614 regions.
- The widest signatures are `terpene-precursor + SMCOG1182` (53,260 regions in 7,364 species), `terpene` with no smCOG (108,092 regions, 7,179 species), `NRPS-like + SMCOG1002` (73,720 regions, 5,560 species), `T1PKS + SMCOG1022` (60,050 regions, 4,523 species).

So almost all unannotated regions belong to a few very common region types. **This signature does not measure whether two regions are the same cluster.** Two NRPS regions with the same core smCOG can differ in every other gene. A real uniqueness measure needs gene-family or sequence comparison of the cluster genes; I did not do it.

## 5. What to look at, and what this does not show

- **Candidate subset.** Unannotated, not on a contig edge, and 2 or more core genes: **63,566 regions (10.7% of the unannotated)** in 14,817 genomes, 4,299 species and 1,157 genera. By category: other 12,738, NRPS 12,198, NRPS;PKS 9,302, terpene 9,118, NRPS;terpene 4,832, PKS 3,946, PKS;terpene 2,901. This is the set I would use for any first look at novel clusters or for matching to metabolomics features. It is still defined only by "no MIBiG hit".
- **Reading traps.** (1) "Unannotated" is not "novel": MIBiG 4.0 has few entries for several region types and for most fungal clades. (2) Region size is mostly set by the detection rule and by contig edges. (3) The signature count (2,185) is not a count of distinct clusters. (4) A species-level share needs 5 or more genomes per species; the other species are not in the table.
- **Not done.** No sequence-level grouping of the cluster genes; no join of contig counts, N50 or BUSCO to the edge share; no count of MIBiG entries by region type; no comparison with a second cluster-calling tool; no test of any region against metabolomics features.
