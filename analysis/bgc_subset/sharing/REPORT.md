# How widely are antiSMASH clusters shared across fungal genomes?

**Shared and unique clusters in the v5 antiSMASH snapshot, their mapping to MIBiG 4.0, and how far apart the carrier species are, using taxonomy only.**

2026-12-09 (revised from 2026-12-07). Working analysis; nothing is bench-tested.

::: {.callout-important}
## What this is, and where it stops being reliable

- **"Shared" means shared homologous genes, not the same compound.** A shared identity does not show that two species make the same product.
- **"Unique" means "not seen elsewhere in these genomes".** It does not mean novel. MIBiG covers few clades, and the rarefaction curves of the large orders have not plateaued (Fig. 7).
- **No tree is used.** Distance is the taxonomic rank of the lowest common ancestor (NCBI ranks). Above genus it is coarse. Mash distance and a BUSCO tree are not used here (a tree is being built by another tool).
- **An "enzyme family" is not a cluster.** One core protein at 50% identity and 80% coverage joins two regions. The "enzyme combination" (the set of families in a region) is nearer to a cluster, but it is still not a cluster family.
- **Many genomes per species inflate counts.** *F. oxysporum* has 859 genomes. With one random genome per species unit, the order-level counts fall by about 15%, and the single-order share does not change (Section 6, Fig. 14).
- **Species units are names, not ANI clusters.** Names with sp., cf., aff., uncultured or no species become one unit per genome. Taxonomic ranks are incomplete for some genomes (empty rank = unknown, ignored).
- **Contig-edge regions are excluded** from U1 and U2 (39.0% of regions are on an edge). The check with edge regions kept was done for the two MIBiG identities only (Section 7.6); it is not possible for enzyme families.
:::

## What the four identity types are
Earlier versions of this report used the codes U1a, U1b, U2a and U2b. The table gives each code a plain name. The files keep the codes.

![Figure 0. The four identity types, in plain words.](figures/out/fig0_identity_glossary.png)

| Plain name | Code | What is counted | Question it answers |
|---|---|---|---|
| **Known cluster** | U1a | A region whose best MIBiG match is a multigene entry. The identity is the MIBiG accession. | Is a *characterised* cluster found in several species? |
| **Known enzyme** | U1b | A region whose best MIBiG match is a one-protein entry. | Is a *characterised enzyme* found in several species? (Weak evidence for a cluster.) |
| **Enzyme family** | U2a | A family of core PKS, NRPS, terpene or DMATS proteins (50% identity, 80% coverage). | Is this *enzyme* found in several species, known or not? |
| **Enzyme combination** | U2b | The set of enzyme families found together in one region. | Is this *combination* of enzymes (nearest to a cluster) found in several species? |

Only "Known cluster" and "Known enzyme" depend on MIBiG. The two enzyme types cover all regions with a core enzyme, so they also include unknown clusters. A **species unit** is a species name (unnamed genomes count as one unit each). A **family** or **order** in the text is a taxonomic rank, so "enzyme family" always carries the word "enzyme".

## 1. What was measured
Source tables: the v5 snapshot `regions_v5`, `mibig_hits_v5`, `genomes_v5` (24,345 genomes with a run, 840,295 regions) and the 079 core-protein census (`gcf_census_20261206`, MMseqs2 50% identity, 80% coverage, 21,532 families). Code: [`build_sharing.py`](build_sharing.py), [`stage_b.py`](stage_b.py), [`summarize_sharing.py`](summarize_sharing.py); SLURM jobs 32795154 (stage A), 32878376 (stage B, rerun with larger figures) and 32878462 (stage C).

| Identity | Definition | Carrier rows (non-edge regions) | Identities |
|---|---|---|---|
| Known cluster (U1a) | best MIBiG accession, evidence class `known_multigene` | 32,449 | 293 |
| Known enzyme (U1b) | best MIBiG accession, `known_single` (a one-protein entry) | 54,726 | 56 |
| Enzyme family (U2a) | core-protein family | 420,834 (352,950 regions; a region can be in several families) | 21,532 |
| Enzyme combination (U2b) | sorted set of enzyme families in one region | 352,950 | 25,311 |

Denominators: 24,345 genomes, 7,826 species units, 512,863 non-edge regions of 840,295 (`results/denominators.tsv`). "Span" is the lowest common ancestor rank of the carrier species units. "Robust span" is the most specific rank at which one taxon holds at least 90% of the carrier units, so that one mislabelled genome does not set the span.

## 2. Shared and unique: three meanings of "singleton"
| Identity | Identities | In one species unit | Regions in those | In one genus | Regions in those |
|---|---|---|---|---|---|
| Known cluster | 293 | 10.2% | 0.5% | 37.5% | 21.2% |
| Known enzyme | 56 | 3.6% | 0.004% | 3.6% | 0.004% |
| Enzyme family | 21,532 | 62.1% | 5.2% | 75.8% | 14.3% |
| Enzyme combination | 25,311 | 68.4% | 8.2% | 82.0% | 21.2% |

(`results/singleton_definitions.tsv`.) **Most enzyme families are seen in one species unit, but those families hold only 5.2% of the regions.** The two shares answer different questions: how many kinds are rare, and how much of the data they cover.

![Figure 1. Share of identities and share of regions by robust span.](figures/out/fig1_span_shares.png)

*Evidence that the identity share and the region share differ strongly for the core-protein identities (62% of U2a identities in one unit; 5% of regions). **Reading trap:** "phylum" here means at least 90% of carrier units share a phylum with no smaller shared taxon. Ascomycota dominates the sampling, so this category is weakly informative.* [PDF](figures/out/fig1_span_shares.pdf) · [data](figures/out/fig1_span_shares.csv)

![Figure 2. Carrier species units against robust span.](figures/out/fig2_span_by_size.png)

*Evidence that identities with many carrier units are mostly spread to phylum rank or wider, and that single-unit identities are the bulk of the U2 counts. It does not show how the spread arose (inheritance, loss or transfer).* [PDF](figures/out/fig2_span_by_size.pdf)

## 3. Reading the MIBiG identities
- **Known clusters:** 29.4% of the 293 multigene accessions span a phylum or more, holding 37% of their regions. 10.2% are in one species unit.
- **Known enzymes:** 48% of the 56 one-protein accessions span a phylum and 14% span several (`results/span_summary.tsv`). These matches are enzyme homology, not cluster sharing, and are kept apart.
- **Reading trap:** one MIBiG accession is the best hit of many regions, so "regions with a hit" counts regions, not compounds.
- **Enzyme families against MIBiG** (`results/u2a_to_mibig.tsv.gz`): 6,615 of 21,532 families (30.7%) have a region with any MIBiG best hit; 1,288 have a multigene hit; 1,733 hit more than one accession.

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
The UpSet plots are larger, with set sizes written next to the bars. A bar is the number of items in exactly that combination of sets. The dots under the bar show which sets are in it.

![Figure 3. UpSet A: 840,295 regions by six evidence properties.](figures/out/fig3_upsetA_regions.png)

*Evidence for how the regions divide: 233,249 regions have an enzyme family found in two or more genera and no other listed property; 199,344 are only on a contig edge; 149,101 have no core enzyme; 25,643 have none of the six. **Reading trap:** a region can belong to several sets, so set sizes do not add to 840,295.* [PDF](figures/out/fig3_upsetA_regions.pdf) · [data](figures/out/fig3_upsetA_regions.csv)

![Figure 4. UpSet B: enzyme families shared among the 14 largest orders.](figures/out/fig4_upsetB_orders.png)

*Evidence that most families shared within an order are not shared with another order: the largest bar is Eurotiales only (637 families), then Xylariales, Glomerellales, Agaricales, Hypocreales, Pleosporales and Helotiales (237 to 317 each); the largest cross-order bar (Hypocreales and Eurotiales) holds 31. Each order is rarefied to 149 species units, 100 draws, median shown; a family counts in an order if two or more units carry it. 155 intersections occur; the top 25 hold 90.7% of the families. **Reading trap:** four of the 14 orders are yeasts with 6 to 62 families in all (Pichiales, Dipodascales, Saccharomycetales, Serinales); their rows are empty by construction. Fig. 14 drops them.* [PDF](figures/out/fig4_upsetB_orders.pdf) · [data](figures/out/fig4_upsetB_orders.csv)

![Figure 14. UpSet B without yeast orders, with and without one genome per species unit.](figures/out/fig14_upsetB_one_genome_per_unit.png)

*Evidence that the order-level result does not come from the number of genomes per species. With one random genome per species unit (40 draws), the largest bar falls from 635 to 527 families and the sum of all bars from 3,118 to 2,638 (about 15% fewer). The share of families found in one order only is 83% with the standard sampling and 82% with one genome per unit. Hypocreales and Glomerellales share 19.5 families in the standard run and 17 with one genome per unit. The version without the control is [here](figures/out/fig14_upsetB_unit_matrix.png).* [data](figures/out/fig14_upsetB_one_genome_per_unit.csv)

### 6.1 Inside an order: genera as sets
For each of four orders, the sets are the genera with at least 8 species units that are named and carry at least 5 enzyme families (top 8 by size). Each genus is rarefied to 8 species units (100 draws, median). A family counts in a genus if 2 or more of the 8 carry it.

| Order | Genera used | Families (sum of medians) | In one genus only |
|---|---|---|---|
| Hypocreales | Fusarium, Trichoderma, Calonectria, Cordyceps, Epichloe, Tolypocladium, Metarhizium, Beauveria | 369 | 284 (77%) |
| Agaricales | Mycena, Pleurotus, Armillaria, Psilocybe, Inocybe, Pholiota | 156 | 137 (88%) |
| Eurotiales | Aspergillus, Penicillium, Talaromyces, Paecilomyces | 262.5 | 223 (85%) |
| Pleosporales | Alternaria, Curvularia, Didymella, Bipolaris | 109.5 | 81 (74%) |

![Figure 10a. Hypocreales: families shared among genera.](figures/out/fig10_upset_genera_Hypocreales.png)

![Figure 10b. Agaricales.](figures/out/fig10_upset_genera_Agaricales.png)

![Figure 10c. Eurotiales.](figures/out/fig10_upset_genera_Eurotiales.png)

![Figure 10d. Pleosporales.](figures/out/fig10_upset_genera_Pleosporales.png)

*Evidence that, at 8 species per genus, 74% to 88% of the families of these genera are found in one genus only. Inside Hypocreales the largest single-genus bar is Calonectria (86 families, of 133 in that genus); the largest bar for two or more genera together has 14 families (Cordyceps and Beauveria). **Reading traps:** (1) "one genus only" means "not seen in the other genera plotted here"; it does not mean specific to that genus (Fig. 13 tests that). (2) At depth 8 the rule of 2 carriers removes many rare families, so the numbers are lower bounds. (3) Hypocreales has more than 8 genera that qualify; only the 8 largest are shown. Data: `fig10_upset_genera_<order>.csv`; summary `results/within_order_genus_summary.tsv`.*

### 6.2 Inside a genus: how many species carry each family
An UpSet with species as sets is not useful here (too many sets and too few families per species). Fig. 11 counts families by how many of 30 sampled species carry them. Fig. 12 shows the species-by-family presence table for five genera.

![Figure 11. Occupancy of enzyme families within the seven genera with 30 or more usable species units.](figures/out/fig11_genus_occupancy.png)

*Evidence that most families of a genus are carried by 1 to 4 species of 30 and few by 20 or more. Examples (mean of 50 draws): Aspergillus 597 families in 1 species of 30 and 4.7 in 20 to 30; Fusarium 153 and 8.4; Colletotrichum 246 and 23. **Reading trap:** a family in one species is a family seen once. It can be a sequencing or assembly gap in the other species, so this is an upper bound on "private".* [data](figures/out/fig11_genus_occupancy.csv)

![Figure 12a. Fusarium: presence of enzyme families by species.](figures/out/fig12_presence_Fusarium.png)

*Evidence for blocks of species that carry the same families (dark vertical bands). Rows are ordered by the similarity of their family sets, not by a phylogeny, so a block is a statement about families and not about descent.* Other genera: [Aspergillus](figures/out/fig12_presence_Aspergillus.png), [Colletotrichum](figures/out/fig12_presence_Colletotrichum.png), [Penicillium](figures/out/fig12_presence_Penicillium.png), [Trichoderma](figures/out/fig12_presence_Trichoderma.png).

![Figure 13. For each genus, the share of families that are private to the genus, shared inside the order, or also found in other orders.](figures/out/fig13_genus_shared_fraction.png)

*Evidence that the share of private families ranges widely between genera: below 5% in Fusarium (4.1%), Alternaria (1.7%) and Hypoxylon (1.5%), and 43% to 47% in Pleurotus, Aureobasidium and Morchella. 15 species per genus, 50 draws, mean. **Reading trap:** "also in other orders" is judged against all 7,826 species units, while the genus has 15 sampled. A well-sampled neighbour can raise this share. The Morchella, Aureobasidium and Pleurotus results come from genera with 15 to 17 usable species units and few related genera in the data, so they may reflect sampling and not biology.* [data](figures/out/fig13_genus_shared_fraction.csv)

### 6.3 One pair of orders: Hypocreales and Glomerellales
![Figure 15. Enzyme families carried by 2 or more species of both Hypocreales and Glomerellales.](figures/out/fig15_hypocreales_glomerellales.png)

*Evidence that the 160 shared families are mostly not specific to this pair: 19 are in no other order, the median is 5 other orders, and 34 are in 10 or more. 100 have a region with a multigene MIBiG hit, 53 only one-protein or weak hits, and 7 none. Species were not rarefied here (819 Hypocreales, 149 Glomerellales). Under the rarefied view of Fig. 4 the pair holds about 19.5 families. **Reading trap:** the MIBiG class comes from all carriers of a family in all orders, not from these two orders.* List: `results/hypocreales_glomerellales_shared_families.tsv`.

## 7. Follow-up checks
These checks came from the review of Sections 1 to 6. Code: [`stage_d.py`](stage_d.py), [`stage_e.py`](stage_e.py). Every check uses taxonomy only.

### 7.1 Genomes per species: rarefaction with one genome per species unit
![Figure 16. Rarefaction by order, all genomes of a unit against one random genome per unit.](figures/out/fig16_rarefaction_onegenome.png)

*Evidence that the number of genomes per species changes the totals but not the conclusion. With one genome per unit (20 draws), families seen in the whole order fall by 30% in Hypocreales (3,841 to 2,679), 24% in Eurotiales (4,351 to 3,327) and 19% in Agaricales, and by 5% in Sordariales and Lecanorales. The share of families seen in one unit falls by 0 to 5 points (Hypocreales 58% to 55%; Eurotiales 53% to 51%; Glomerellales 56% to 51%). The curves still rise at the end for every order; the slope over the last 10% of units is lower with one genome (Eurotiales 4.1 to 2.9 new families per added unit). **Reading trap:** the dashed curves are the better estimate of "families per species"; the solid curves count every genome of a species.* [data](figures/out/fig16_rarefaction_onegenome.csv)

### 7.2 Inside a species: accessory share
![Figure 17. Families seen in 1 of 10 genomes, for species units with 10 or more genomes.](figures/out/fig17_accessory_within_species.png)

*Evidence that even inside one species many families appear in a single genome. 233 species units have 10 or more genomes; 157 of them have 5 or more families in a random set of 10 genomes (30 draws). The median share of families seen in 1 of 10 genomes is 24% (interquartile range 17% to 34%). The median share seen in all 10 genomes is 4.6%. By genus (5 or more units each): Trichophyton 13%, Trichoderma 17%, Aspergillus 19%, Colletotrichum 20%, Penicillium 20%, Fusarium 24%, Beauveria 36%. **Reading trap:** a family seen in one genome can be a real accessory region or a gap in that assembly or annotation. This check cannot separate the two, so "unique to a species" in Sections 2 to 6 may include such gaps.* [data](results/accessory_within_species.tsv)

### 7.3 How much is left unseen: Chao2 richness
![Figure 18. Observed families and Chao2 estimate, by order and by genus.](figures/out/fig18_chao2.png)

*Evidence that observed counts are far from complete. Chao2 (a lower bound from the numbers of families seen in exactly one and exactly two species units) is 1.8 to 3.3 times the observed count for the 14 orders with at least 500 observed families, for example Eurotiales 4,351 observed and 8,737 estimated, Hypocreales 3,841 and 8,819, Agaricales 2,710 and 8,617. Aspergillus is 2,701 and 5,804. Yeast orders are near 1 because they carry few of these enzymes. **Reading traps:** (1) Chao2 assumes the units are a random sample; the BFD genomes are not. (2) No interval is given. A bootstrap over units was tried and was biased low (its intervals did not contain the estimate), so it was removed.* [data](results/chao2_richness.tsv)

### 7.4 Patchy families: a lead list
![Figure 19. Share of the modal genus that carries each family, against the number of other orders with a carrier.](figures/out/fig19_patchiness.png)

*Evidence that a small set of families is common in one genus and present at low frequency in unrelated orders. Of 3,530 families carried by 5 or more species units, 178 meet all of: carried by at least half of the units of their most common genus (that genus has 5 or more units); a carrier in 2 or more other orders; no other order with more than 10% of its units carrying it. 47 of the 178 have a region with a multigene MIBiG hit. Genera with most leads: Apiospora 8, Diaporthe 7, Trichoderma 6, Clonostachys 6, Calonectria 6. Examples: GCF000418 (80% of Trichoderma, Colletochlorin A cluster) and GCF000026 (62% of Fusarium, prolipyrone B / gibepyrone D). 172 of the 178 have no carrier outside the phylum of the modal genus. **Reading trap:** these are leads only. Gene loss, uneven sampling, a mislabelled genome or a merged cluster gives the same pattern as horizontal transfer, and no tree or null model was used. The thresholds are my choice; the table has all columns, so it can be refiltered.* [list](results/patchy_families.tsv)

### 7.5 Enzyme combinations instead of enzyme families
![Figure 20. Enzyme combinations shared among orders.](figures/out/fig20_upsetB_combinations.png)

*Evidence that the combination of enzymes in one region behaves like the single family, with slightly less sharing. There are 25,311 combinations. In the order UpSet, 86.0% of combination counts are in one order only (families: 83% in Fig. 14). The share of combinations seen in one species unit within an order is 61% to 76%, against 53% to 72% for families (Eurotiales 62% against 53%). The median Jaccard of pairs (1,500 units) is 0.125 within a genus, 0.083 within a family, 0.045 within an order, 0.030 within a class, and 0 between species units of one phylum or of different phyla (`fig20_combination_pair_sharing.csv`). **Reading trap:** most regions carry one family, so a combination is often the same as the family; the difference is small by construction.* [data](figures/out/fig20_upsetB_combinations.csv)

### 7.6 Contig-edge regions kept
Edge regions have no enzyme-family assignment (the census excluded them), so only the two MIBiG identities can be checked. 39.0% of regions are on an edge.

| Identity | Edge regions | Identities | Regions | In one species unit | In one genus | Regions in one-unit identities |
|---|---|---|---|---|---|---|
| Known cluster | excluded | 293 | 32,449 | 10.2% | 37.5% | 0.50% |
| Known cluster | kept | 301 | 47,113 | 7.6% | 31.6% | 0.19% |
| Known enzyme | excluded | 56 | 54,726 | 3.6% | 3.6% | 0.00% |
| Known enzyme | kept | 59 | 87,606 | 6.8% | 6.8% | 0.00% |

*Evidence that edge regions add 8 Known-cluster and 3 Known-enzyme accessions and shift the single-unit share by a few points, and the direction differs between the two identity types. The spread of accessions across species units does not change much (median units per Known cluster 10 to 15). **Reading trap:** the new Known-enzyme accessions are 3 of 59, so 6.8% is 4 accessions; do not read the rise as a trend.* [data](results/edge_sensitivity.tsv)

### 7.7 Other MMseqs2 identity levels
Code: [`stage_e.py`](stage_e.py). The 706,439 core proteins were clustered again at 30% and 70% identity (80% coverage; SLURM job 32880480). The 50% row uses the existing census clustering. The unit counted is the protein cluster. It includes proteins from contig-edge regions, and it is not the region-level enzyme family of the other sections, so the 50% row (34,580 clusters) differs from the 21,532 census families. I did not reconcile the two counts.

| Identity | Protein clusters | In 1 species unit | Proteins in those clusters | In 2+ genera | In 2+ orders | In 2+ phyla |
|---|---|---|---|---|---|---|
| 30% | 16,145 | 62.3% | 2.3% | 27.9% | 21.3% | 3.2% |
| 50% | 34,580 | 62.9% | 5.1% | 23.5% | 13.3% | 0.55% |
| 70% | 72,209 | 67.5% | 11.4% | 14.9% | 4.9% | 0.06% |

![Figure 21. Share of protein clusters seen in one species unit, in 2+ genera, 2+ orders and 2+ phyla, at three identity levels.](figures/out/fig21_identity_levels.png)

*Evidence that the share of single-species clusters is stable (62% to 68%) while the sharing across genera, orders and phyla depends on the identity level: clusters in 2 or more orders fall from 21.3% at 30% identity to 4.9% at 70%, and in 2 or more phyla from 3.2% to 0.06%. This supports the statement that "shared" means homologous at a stated threshold, and that wide sharing above genus is a property of loose clusters. The median number of species units per cluster is 1 at all three levels. **Reading trap:** the proteins in single-unit clusters are only 2.3% to 11.4% of all proteins, so the high share of single-unit clusters is a share of clusters, not of proteins (the same point as in Section 2).* [data](results/mmseqs_identity_levels.tsv)

## 8. Negative and null results
- **No plateau.** The rarefaction curves of the six largest filamentous orders did not level off, so the singleton shares are upper bounds on how rare a family is.
- **Two of the draft's assumptions were wrong.** The census table stores only the top genus per family, so carrier fractions were recomputed here; and the largest core-protein family (10,625 regions, 2,873 species) mostly hits a one-protein MIBiG entry (clavaric acid, BGC0001248), so it is probably not secondary metabolism (UNVERIFIED; this was reported by the plan review, not tested here).
- **Housekeeping flag:** only 1 identity each in U1b, U2a and U2b is carried by at least 50% of the species units of two or more phyla (`results/housekeeping_flag.tsv.gz`).
- **Chao2 bootstrap intervals were biased low** and were dropped (Section 7.3).
- **The first stage B figures were unreadable** (UpSet labels and set-size axis); the code was changed and the figures rebuilt.

## 9. What would change this, and what was not done
- **Distance above genus** needs a tree. A BUSCO tree is being built elsewhere. With it, the sharing-against-distance curve (Fig. 6) and the span of each identity can use distance rather than rank. Wide, sparse identities remain leads, not horizontal-transfer calls, until a gain-and-loss null on that tree is run.
- **Done after the Fable review:** one-genome rarefaction (7.1), accessory share within species (7.2), Chao2 (7.3), patchy-family list (7.4), enzyme combinations (7.5), contig-edge check for MIBiG identities (7.6). The test of other MMseqs2 identity levels (7.7). **Not done:** ANI species units; Mash distance within genus (1,778 genomes have no sketch); the contig-edge check for enzyme families (the census excluded edge regions); a BiG-SCAPE comparison at the scale of all v5 regions; sections within *Aspergillus* (no section column in BFD).

## 10. Files
| Path | What |
|---|---|
| `results/identity_stats_{U1a,U1b,U2a,U2b}.tsv.gz` | per identity: regions, genomes, units, distinct taxa per rank, span, robust span, k/N with Wilson bounds |
| `results/span_summary.tsv`, `singleton_definitions.tsv`, `housekeeping_flag.tsv.gz`, `u2a_to_mibig.tsv.gz`, `u2a_mibig_pairs.tsv.gz`, `units.tsv.gz`, `unit_genome.tsv.gz` | summaries and the unit definitions |
| `figures/out/fig0` to `fig21` (stage C: `fig0`, `fig10` to `fig15`; stage D: `fig16` to `fig20`; stage E: `fig21`) | PNG, PDF and CSV for each figure |
| `build_sharing.py`, `stage_b.py`, `stage_c.py`, `stage_d.py`, `stage_e.py`, `upsetlib.py`, `run_stage_c.sbatch`, `summarize_sharing.py`, `run_build_sharing.sbatch`, `run_stage_b.sbatch` | the code |
| `../PLAN_cluster_sharing.md`, `../PLAN_cluster_sharing_refined.md` | the draft plan and the reviewed plan |
