# Plan (refined, Fable review of draft 1): shared and unique BGC clusters

Status: 2026-12-07. Nothing is run. Source: Fable review of `PLAN_cluster_sharing.md`. MEASURED = counted by the reviewer from the v5 export or census tables on 2026-12-07 (I have not re-counted them). PROPOSED = plan. UNVERIFIED = not checked.

## 0. Corrections to draft 1
1. U1 covers 29.1% of regions (244,115) with any hit. The main filter (non-edge, similarity >= 75, multigene) keeps 32,449 regions (3.9%), 293 accessions.
2. "Singleton" has three meanings. Of 21,532 core-protein families: 52.3% hold one region, 62.2% one species, 75.0% one genus. The one-region families are at most 3.2% of the 352,950 regions. Report family share and region share together.
3. `gcf_table.tsv.gz` gives only the top genus, not k/N per family. Recompute carrier fractions.
4. The largest core-protein families are probably not secondary metabolism. GCF000001: 10,625 regions, 2,873 species, 10,134 hit BGC0001248 (clavaric acid, one-protein entry). GCF000003 is terpene-only and includes yeasts. Likely sterol-pathway cyclases (UNVERIFIED).
5. The core-protein family is an enzyme family, not a cluster. 15.3% of regions are in more than one family.
6. The census holds non-edge regions only. A "keep edge regions" control needs a census rerun.
7. Ranks are incomplete (order empty for 280 genomes, family 487, genus 322, class 202). There is no section column, so "Aspergillus sections" cannot be sets.
8. Species names are unreliable units: 74.4% of 7,538 names have one genome; 1,906 names are sp./cf./uncultured.
9. Worst sampling skew: S. cerevisiae 1,273, Candidozyma auris 1,256, F. oxysporum 859 genomes (A. fumigatus 417 is not the largest).
10. Drop rank-step distance. Ranks are not equal in depth.

## 1. Units and measures
- U1a multigene MIBiG identity (non-edge). U1b one-protein MIBiG identity, shown apart (56 accessions, 54,726 regions). Use all kept hits (`mibig_hits_v5`) for the many-to-many map; 32,876 regions have tied best hits.
- U2a core-enzyme family (existing; rename). U2b core-set signature (sorted set of U2a families per region; new).
- U3 BiG-SCAPE on one genome per taxonomic family (546 families, ~19,000 regions, UNVERIFIED) to test agreement with U2a/U2b.
- Housekeeping flag: family in >= 50% of species in >= 2 phyla, or dominated by one-protein hits. Report with and without.
- Species unit = ANI-95 cluster, not a name.
- Span = LCA rank plus robust span (lowest clade with >= 90% of carrier species) and outlier count.
- k/N with Wilson bounds; N counts only genomes passing an assembly filter. Empty rank = "unknown".

## 2. Distance (MEASURED inventory)
- Mash sketches: 22,815 (k=21, 10,000 hashes), 22,567 of 24,345 genomes (92.7%); 1,778 missing; no distance table.
- skani: SPECIES/ 1,873 folders (1,827 with pairwise tables); GENUS/ 933 folders; no pairs across genera; ANI only, no aligned fraction.
- Tiers: (1) LCA rank + robust span for all; (2) Mash for species units and within-genus, sketch the missing 1,778, cap 0.25, no use across genera; (3) BUSCO protein tree, one genome per genus (up to 1,686 tips) for distance above genus, only if the owner agrees. If not, report tier 1 only and say so.

## 3. Figures
1. Span by size: 2-D histogram, carrier species vs span rank (U1a, U1b, U2a panels). Main figure.
2. Region share and family share by span, side by side.
3. UpSet A: regions as elements; sets = multigene MIBiG, one-protein MIBiG, family in >= 2 genera, single-species family, no core gene, contig edge.
4. UpSet B: families as elements; sets = 14 orders with >= 149 species, rarefied to 149 species, 100 draws, median with range; top 25 exclusive intersections, state the cut share.
5. Order-by-order Jaccard heatmap (orders with >= 10 species; 122 of 195 orders are smaller and are listed only).
6. Shared-family fraction vs distance for species pairs.
7. Rarefaction of families vs species per order.
8. MIBiG accession x order heatmap (>= 3 species), with compound and source organism.
9. U2a -> MIBiG matrix (3,358 of 21,532 families have a region at >= 75).
10. Within Aspergillus: UpSet over the 10 most-sampled ANI species units.

## 4. Statistics
Description only: spectrum, singleton shares, MIBiG map, UpSets. Test: singleton share vs sampling (rarefaction); decay of sharing with distance (bootstrap over genera, no pairwise p-values). Wide-and-sparse families stay leads unless a tree supports a gain/loss null, run on a shortlist with BH correction.

## 5. Controls
ANI units; rarefaction; edge regions counted for presence only when the core protein is complete; assembly filter; housekeeping flag; single-outlier spans listed, not totalled; state region vs region-family pair counts (352,950 vs 420,834); with and without Saccharomycotina; MIBiG 50 and 75.

## 6. Order of work
1. Sketch 1,778 missing genomes; all-pairs Mash (SLURM). 2. ANI species units. 3. DuckDB tables U1a/U1b/U2a/U2b, span, k/N (SLURM, not the login node). 4. Edge-inclusive census rerun. 5. Rarefactions. 6. BiG-SCAPE on 546 genomes. 7. BUSCO tree (owner decision). 8. Figures, then report. Steps 1-3 give first numbers; 6 and 7 are independent.

## 7. Report outline (WRITING.md)
Limits callout first; headline numbers with denominators; the three units and why counts differ; shared vs unique by rank; distance; MIBiG mapping; controls; negative results; what would change this / not done; files. Write "unique" as "not seen elsewhere in these genomes".
