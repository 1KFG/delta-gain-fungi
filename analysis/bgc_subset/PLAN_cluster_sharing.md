# Plan (draft 1): shared and unique BGC clusters, and how far apart the species are that share them

Status: draft for review, 2026-12-07. Nothing here is run. Labels: MEASURED = read from a file or report named here. PROPOSED = my choice. UNVERIFIED = not checked.

## 1. What exists (MEASURED from the docs)

| Piece | Where | Size | What it gives |
|---|---|---|---|
| antiSMASH v5 snapshot (8.0.4 lite, `--cb-knownclusters`, no `--cb-general`) | `Fungi_BFD_runs/results/antismash_merged/20261127/` and `export/{regions,mibig_hits,genomes}_v5.tsv.gz` | 24,345 genomes with a run, 840,295 regions, 561,375 MIBiG hit rows | Regions, products, contig-edge flag, best MIBiG accession, similarity, `evidence_class`, `n_entry_proteins`, `entry_fraction_hit`; per genome the NCBI ranks phylum to genus |
| MIBiG 4.0 | `analysis/bgc_subset/refs/mibig_json_4.0.tar.gz` | 3,013 entries | Compound, class, entry quality |
| BiG-SCAPE 2.0.3 families | `gcf_panel67/`, `gcf_aniger125/` | 4,412 and 11,759 regions | Pfam-based families at 4 cut-offs. 75 to 81% singletons in the 67 genomes, 33 to 35% in 125 *A. niger*. No MIBiG reference set. Not run on v5. |
| Core-protein families (MMseqs2 50% id, 80% cov) | `Fungi_BFD_runs/gcf_census_20261206/` (`gcf_table.tsv.gz`, `core_genes.tsv`, `clu50_cluster.tsv.gz`), EBC message 048 | 593,472 regions with a core gene, 352,950 not on a contig edge, 21,532 families, 11,259 singleton families, 18,166 "unexplained" (no MIBiG >= 75, no chain) | BFD-wide family definition. Per-family genus and species k/N with Wilson bounds. A region sits in every family where it has a core gene. |
| Overview and caveats | `BGC_OVERVIEW.md`, `REPORT.md`, `FINDINGS.md`, `gcf_panel67/REPORT.md` | | 39.0% of regions on a contig edge. 70.9% have no MIBiG hit. 65% of hits at similarity >= 75 rest on a MIBiG entry of fewer than 3 proteins. |
| Taxonomy | `genomes_v5.tsv.gz`, `panel64_taxonomy.tsv.gz` | | NCBI ranks only. **No species tree found** (EBC 043; search was incomplete). |

**What is missing.** The project reports MIBiG hits per region and families per subset. It has no BFD-wide table that says, for each cluster identity, how many species, genera and orders carry it and how far apart they are. The 079 census has genus and species k/N per core-protein family but no rank-of-spread or distance measure, and no link from family to MIBiG accession.

## 2. Questions

1. Of the regions, how many belong to a cluster identity seen in only one genome (singleton) and how many in two or more? Report per taxonomic rank (species, genus, family, order, class, phylum).
2. For shared identities, how far apart are the carriers? Rank of the lowest common ancestor (LCA), and a distance if one can be built.
3. How do the MIBiG accessions map onto families? One accession to many families, many accessions to one family, no accession?
4. How much of "shared" is real versus produced by sampling (417 *A. fumigatus* genomes) and by assembly (contig edges, fragments)?

## 3. Units of "cluster identity" (three, kept separate)

- **U1, MIBiG identity.** Region -> best MIBiG accession. Filters: not contig edge; similarity >= 75 (and a 50 sensitivity run); `evidence_class` multigene only in the main table; one-protein entries reported separately. Result: genome x accession presence matrix. Covers only the 29% of regions that have a hit.
- **U2, core-protein family** (existing 079 table, 21,532 families). Covers regions with PKS, NRPS, terpene cyclase or DMATS core. Not transitive, so no giant component.
- **U3, BiG-SCAPE GCF.** Exists for 67 + 125 genomes only. PROPOSED: use these as a validation set for U1 and U2 (do U1 and U2 groupings agree with GCFs?), not as the main unit. A full-v5 BiG-SCAPE run is not planned.

Cross-tabulation U2 x U1: for each U2 family, the MIBiG accessions its regions hit and the fraction of regions with a hit. This answers question 3.

## 4. Measures (per identity)

- `n_genomes`, `n_species`, `n_genera`, `n_families`, `n_orders`, `n_classes`, `n_phyla` among carriers, after dropping contig-edge regions.
- Collapse to one observation per species before any sharing statement, because genome counts reflect sampling effort, not biology.
- `singleton` = one species (also at genus level: one genus).
- `span_rank` = the highest rank at which carriers differ (LCA rank).
- Carrier fraction k/N within the carrier's lowest shared clade, with Wilson bounds (already in the 079 table at genus and species level; extend to family and order).
- Distance (PROPOSED options, needs a decision):
  - (a) LCA rank only (no tree needed; coarse).
  - (b) Mash or ANI distance between genomes, from `Fungi_BFD_runs/results/{mash_sketch,ANI}` (exists; coverage and usability UNVERIFIED). Mash is meaningful within genera, saturated across orders.
  - (c) A BUSCO-protein tree for a subsample (one genome per species, quality-filtered). Not built. Costs HPC time. Needs a decision.
  - (d) Patristic distance on the NCBI taxonomy (rank steps), as a fallback.

## 5. Figures (PROPOSED)

1. **Sharing spectrum.** Stacked bar of identities by `span_rank`, for U1 and U2 side by side.
2. **Singleton fraction by clade** (order or family), with the number of species sampled, to show the sampling dependence.
3. **Accumulation / rarefaction.** Distinct identities against species sampled, per order, to separate "unique" from "not yet sampled".
4. **UpSet plots.** 24,000 genomes cannot be sets. Sets must be clades. PROPOSED: sets = the ~10 to 15 largest orders (or classes); intersections = identities shared between them; a second UpSet for MIBiG classes (PKS, NRPS, terpene, hybrid, RiPP) x clade. A third, within *Aspergillus* sections or genera, where sharing is dense. Limit to the top ~20 intersections and say what was cut.
5. **MIBiG-anchored heatmap.** Rows = the MIBiG accessions with multigene hits in >= 3 species; columns = orders; cell = carrier fraction. Annotate with compound.
6. **Alluvial or matrix U2 -> U1** to show which core-protein families map to which MIBiG accession and how many map to none.
7. **Distance distribution.** For shared identities, histogram of carrier-pair distance, against a null of pairs of random genomes of the same size.

## 6. Biases and controls

- Sampling skew: collapse to species; rarefy to equal species per clade for comparisons across clades.
- Contig edge (39.0%): drop; check that results hold with edge regions kept.
- One-protein MIBiG entries: separate `evidence_class`.
- Hybrid regions: a region has several core genes and sits in several U2 families; count identity-region pairs, state the denominator.
- Horizontal transfer versus loss: a wide span with sparse carriage is a lead, not a finding. Do not call it HGT.
- Taxonomy is NCBI and may be wrong for some genomes. UNVERIFIED how many.
- Threshold sensitivity: MIBiG 50 and 75; mmseqs 50% id only (a second identity level, 30%, would cost a rerun).

## 7. Deliverables and place

- `analysis/bgc_subset/sharing/`: SQL or DuckDB scripts, tables (gz), figure scripts, `REPORT.md` in the style of `WRITING.md` (limits callout first, every number with bound and denominator, negative results section, "not done here").
- A `reports/antismash_sharing/index.qmd` wrapper with a `figures` symlink as in `reports/README.md`. Add a row to `BGC_OVERVIEW.md` step 8.
- Compute: DuckDB over 840k regions and the mmseqs tables runs as a SLURM job (the login node is capped at 3 GB; census.py is killed there).

## 8. Open questions for review

1. Is U1 + U2 enough, or should a v5-wide BiG-SCAPE run (or a cheaper Pfam-set Jaccard on regions) be added as U3?
2. Which distance: LCA rank only, Mash, or a new BUSCO tree? What would a reviewer in fungal comparative genomics accept?
3. UpSet design: which sets? Is there a better display for hundreds of clades?
4. How to present "unique" without implying novelty (MIBiG covers little of most clades)?
5. Which statistics are worth testing (observed span against permutation null) and which are only description?
6. Report structure and ordering for the Quarto page.
