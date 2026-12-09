# How widely are antiSMASH clusters shared across fungal genomes?

**Shared and unique clusters in the v5 antiSMASH snapshot, their mapping to MIBiG 4.0, and how far apart the carrier species are, using taxonomy only.**

2026-12-07. Working analysis; nothing is bench-tested.

::: {.callout-important}
## What this is, and where it stops being reliable

- **"Shared" means shared homologous genes, not the same compound.** A shared identity does not show that two species make the same product.
- **"Unique" means "not seen elsewhere in these genomes".** It does not mean novel. MIBiG covers few clades, and the rarefaction curves of the large orders have not plateaued (Fig. 7).
- **No tree is used.** Distance is the taxonomic rank of the lowest common ancestor (NCBI ranks). Above genus it is coarse. Mash distance and a BUSCO tree are not used here (a tree is being built by another tool).
- **The core-protein family (U2a) is an enzyme family, not a cluster.** One protein at 50% identity and 80% coverage joins two regions. U2b (the set of families in a region) is nearer to a cluster, but it is still not a cluster family.
- **Species units are names, not ANI clusters.** Names with sp., cf., aff., uncultured or no species become one unit per genome. Taxonomic ranks are incomplete for some genomes (empty rank = unknown, ignored).
- **Contig-edge regions are excluded** from U1 and U2 (39.0% of regions are on an edge). The check with edge regions kept was not done.
:::

## 1. What was measured
Source tables: the v5 snapshot `regions_v5`, `mibig_hits_v5`, `genomes_v5` (24,345 genomes with a run, 840,295 regions) and the 079 core-protein census (`gcf_census_20261206`, MMseqs2 50% identity, 80% coverage, 21,532 families). Code: [`build_sharing.py`](build_sharing.py), [`stage_b.py`](stage_b.py), [`summarize_sharing.py`](summarize_sharing.py); SLURM jobs 32795154 (stage A) and 32795578 (stage B).

| Identity | Definition | Carrier rows (non-edge regions) | Identities |
|---|---|---|---|
| U1a | best MIBiG accession, evidence class `known_multigene` | 32,449 | 293 |
| U1b | best MIBiG accession, `known_single` (a one-protein entry) | 54,726 | 56 |
| U2a | core-protein family | 420,834 (352,950 regions; a region can be in several families) | 21,532 |
| U2b | sorted set of U2a families in one region | 352,950 | 25,311 |

Denominators: 24,345 genomes, 7,826 species units, 512,863 non-edge regions of 840,295 (`results/denominators.tsv`). "Span" is the lowest common ancestor rank of the carrier species units. "Robust span" is the most specific rank at which one taxon holds at least 90% of the carrier units, so that one mislabelled genome does not set the span.

## 2. Shared and unique: three meanings of "singleton"
| Identity | Identities | In one species unit | Regions in those | In one genus | Regions in those |
|---|---|---|---|---|---|
| U1a | 293 | 10.2% | 0.5% | 37.5% | 21.2% |
| U1b | 56 | 3.6% | 0.004% | 3.6% | 0.004% |
| U2a | 21,532 | 62.1% | 5.2% | 75.8% | 14.3% |
| U2b | 25,311 | 68.4% | 8.2% | 82.0% | 21.2% |

(`results/singleton_definitions.tsv`.) **Most core-protein identities are seen in one species unit, but those identities hold only 5.2% of the regions (U2a).** The two shares answer different questions: how many kinds are rare, and how much of the data they cover.

![Figure 1. Share of identities and share of regions by robust span.](figures/out/fig1_span_shares.png)

*Evidence that the identity share and the region share differ strongly for the core-protein identities (62% of U2a identities in one unit; 5% of regions). **Reading trap:** "phylum" here means at least 90% of carrier units share a phylum with no smaller shared taxon. Ascomycota dominates the sampling, so this category is weakly informative.* [PDF](figures/out/fig1_span_shares.pdf) · [data](figures/out/fig1_span_shares.csv)

![Figure 2. Carrier species units against robust span.](figures/out/fig2_span_by_size.png)

*Evidence that identities with many carrier units are mostly spread to phylum rank or wider, and that single-unit identities are the bulk of the U2 counts. It does not show how the spread arose (inheritance, loss or transfer).* [PDF](figures/out/fig2_span_by_size.pdf)

## 3. Reading the MIBiG identities
- **U1a:** 29.4% of the 293 multigene accessions span a phylum or more, holding 37% of their regions. 10.2% are in one species unit.
- **U1b:** 48% of the 56 one-protein accessions span a phylum and 14% span several (`results/span_summary.tsv`). These matches are enzyme homology, not cluster sharing, and are kept apart.
- **Reading trap:** one MIBiG accession is the best hit of many regions, so "regions with a hit" counts regions, not compounds.
- **Core-protein families against MIBiG** (`results/u2a_to_mibig.tsv.gz`): 6,615 of 21,532 families (30.7%) have a region with any MIBiG best hit; 1,288 have a multigene hit; 1,733 hit more than one accession.

![Figure 9. Share of core-protein families with a multigene MIBiG hit, by number of carrier species units.](figures/out/fig9_u2a_mibig_by_size.png)

*Evidence that MIBiG coverage rises with how widely a family is carried: of 13,373 single-unit families, 304 have a multigene hit and 10,468 have no hit; of 221 families in 100 or more units, 140 have a multigene hit and 10 have none (`fig9_u2a_mibig_by_size.csv`). It does not show that the unmatched families make novel compounds.* [PDF](figures/out/fig9_u2a_mibig_by_size.pdf)

![Figure 8. Fraction of species units per order that carry each of the 40 most widespread multigene MIBiG accessions.](figures/out/fig8_mibig_by_order.png)

*Evidence that most accessions concentrate in one or two orders, and a few reach several (for example alternapyrone, BGC0000012.3, in 258 species units). Cells use the number of units in the order as the denominator; orders with fewer than 10 units are not shown. Compound names are those of the best-hit MIBiG entry.* [PDF](figures/out/fig8_mibig_by_order.pdf) · [data](figures/out/fig8_mibig_by_order.csv)

## 4. How far apart are the carriers? (taxonomy only)
![Figure 6. Shared-family Jaccard of species-unit pairs, by lowest shared rank.](figures/out/fig6_pair_sharing.png)

*Evidence that sharing of core-protein families falls quickly above genus: the median Jaccard of a pair is 0.15 within a genus and 0.05 within an order, and is 0 between phyla. With families carried by more than 5% of units removed, it is 0.10, 0.015 and 0. Based on 2,000 randomly chosen units against all others (`fig6_pair_sharing.csv`). **Reading trap:** the mean for "same family" (0.35) is inflated by pairs that each carry one or two families; use the median. The figure does not give a distance in time.* [PDF](figures/out/fig6_pair_sharing.pdf)

![Figure 5. Median Jaccard of core-protein families between 73 orders (10 species units per order, 100 draws).](figures/out/fig5_order_jaccard.png)

*Evidence that most order pairs share almost no families at this depth: the median pair is 0, the 75th percentile 0.026, and 5.5% of the 2,628 pairs exceed 0.1. Orders with fewer than 10 units (121 of 194 orders) are not shown.* [PDF](figures/out/fig5_order_jaccard.pdf) · [data](figures/out/fig5_order_jaccard.csv)

## 5. Sampling dependence
![Figure 7. Families seen, and families seen in two or more units, against species units sampled, for the 14 orders with at least 149 units.](figures/out/fig7_rarefaction.png)

*Evidence that "unique" depends on sampling: in the large filamentous orders 53% to 72% of families are seen in one unit only, and the curves still rise by about 3 to 6 families per added unit in the last 10% of sampling (`fig7_rarefaction.csv`). **Reading trap:** the yeast orders (Saccharomycetales, Dipodascales, Pichiales, Serinales) have 6 to 62 families in all, because they carry few PKS, NRPS, terpene or DMATS core genes; their singleton shares are not comparable.* [PDF](figures/out/fig7_rarefaction.pdf)

## 6. UpSet plots
![Figure 3. UpSet A: 840,295 regions by six evidence properties.](figures/out/fig3_upsetA_regions.png)

*Evidence for how the regions divide: 233,249 regions have a core-protein family found in two or more genera and no other listed property; 199,344 are only on a contig edge; 149,101 have no core gene; 25,643 have none of the six. **Reading trap:** a region can belong to several sets, so set sizes do not add to 840,295.* [PDF](figures/out/fig3_upsetA_regions.pdf) · [data](figures/out/fig3_upsetA_regions.csv)

![Figure 4. UpSet B: families shared among the 14 largest orders.](figures/out/fig4_upsetB_orders.png)

*Evidence that most families shared within an order are not shared with another order: the largest bar is Eurotiales only (637 families), then Xylariales, Glomerellales, Agaricales, Hypocreales, Pleosporales and Helotiales (237 to 317 each); the largest cross-order bar (Hypocreales and Eurotiales) holds 31. Each order is rarefied to 149 units, 100 draws, median shown; a family counts in an order if two or more units carry it. 155 intersections occur; the top 25 hold 90.7% of the families.* [PDF](figures/out/fig4_upsetB_orders.pdf) · [data](figures/out/fig4_upsetB_orders.csv)

## 7. Negative and null results
- **No plateau.** The rarefaction curves of the six largest filamentous orders did not level off, so the singleton shares are upper bounds on how rare a family is.
- **Two of the draft's assumptions were wrong.** The census table stores only the top genus per family, so carrier fractions were recomputed here; and the largest core-protein family (10,625 regions, 2,873 species) mostly hits a one-protein MIBiG entry (clavaric acid, BGC0001248), so it is probably not secondary metabolism (UNVERIFIED; this was reported by the plan review, not tested here).
- **Housekeeping flag:** only 1 identity each in U1b, U2a and U2b is carried by at least 50% of the species units of two or more phyla (`results/housekeeping_flag.tsv.gz`).
- **The first stage B figures were unreadable** (UpSet labels and set-size axis); the code was changed and the figures rebuilt.

## 8. What would change this, and what was not done
- **Distance above genus** needs a tree. A BUSCO tree is being built elsewhere. With it, the sharing-against-distance curve (Fig. 6) and the span of each identity can use distance rather than rank. Wide, sparse identities remain leads, not horizontal-transfer calls, until a gain-and-loss null on that tree is run.
- **Not done:** ANI species units; Mash distance within genus (1,778 genomes have no sketch); the check with contig-edge regions kept; a BiG-SCAPE comparison at the scale of all v5 regions; sections within *Aspergillus* (no section column in BFD); a test of different MMseqs2 identity levels.

## 9. Files
| Path | What |
|---|---|
| `results/identity_stats_{U1a,U1b,U2a,U2b}.tsv.gz` | per identity: regions, genomes, units, distinct taxa per rank, span, robust span, k/N with Wilson bounds |
| `results/span_summary.tsv`, `singleton_definitions.tsv`, `housekeeping_flag.tsv.gz`, `u2a_to_mibig.tsv.gz`, `u2a_mibig_pairs.tsv.gz`, `units.tsv.gz`, `unit_genome.tsv.gz` | summaries and the unit definitions |
| `figures/out/fig1` to `fig9` | PNG, PDF and CSV for each figure |
| `build_sharing.py`, `stage_b.py`, `summarize_sharing.py`, `run_build_sharing.sbatch`, `run_stage_b.sbatch` | the code |
| `../PLAN_cluster_sharing.md`, `../PLAN_cluster_sharing_refined.md` | the draft plan and the reviewed plan |
