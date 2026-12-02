# Protein search of the clusters behind the validated pairs of Caesar et al. 2023

**Is each of 16 reference clusters (the 15 of the request and the fumitremorgin cluster for tryprostatin B) present in the 67 genomes of the stemphone panel, judged by protein homology and gene order and not by the antiSMASH MIBiG comparison?**

2026-12-01. Working analysis; nothing is bench-tested. **Homology of a cluster's proteins shows that a cluster is present, not that it makes the compound.** The anchors and class thresholds were fixed by a mechanical rule before any result was seen and were not tuned. The tryprostatin B row uses queries that were not part of the request (see section 2).

## 1. Why this was done
The EBC collaboration (the metabolomics side) tests whether a genome-side cluster family matches a metabolite family across strains. Caesar et al. 2023 validated 25 metabolite-to-cluster pairs (their Table S4, 15 distinct MIBiG clusters). Using the [gene-cluster families](https://dgf.fungalgenomes.org/reports/antismash_gcf/index.html), EBC found that **10 of the 25 pairs had no seed region in the 58 panel strains with a genome**, because no region had a MIBiG hit of similarity 50 or more to the pair's cluster (REPORTED by EBC in `ebc-claude-064`). A family needs a seed, so those pairs could not be tested. This search looks for seeds by protein homology instead.

## 2. What was run
| Item | Value |
|---|---|
| Queries | 176 proteins of the 15 clusters of the request, fetched by EBC from the GenBank records named in the MIBiG 4.0 entries (REPORTED); tryprostatin B (BGC0000356) is not in MIBiG 4.0, so I used my 8 fumitremorgin-cluster queries (UniProt Q4WAW3 to Q4WAX1, *A. fumigatus* Af293) as an assumption that this is the intended cluster |
| Genomes | the 67 genomes of the panel (the `panel_genomes_and_pestalamide_B` table of EBC message 062) |
| Method | DIAMOND blastp `--sensitive`, e-value 1e-4, query coverage 50% or more, best hit per genome and query; chain on one scaffold with at most 4 genes between neighbours (the method of the earlier searches of this collaboration); one run per cluster |
| Anchor | chosen before any result: among proteins whose product text matches a backbone keyword (PKS, NRPS, synthetase and similar) the longest; if none matches, the longest protein of the cluster (6 clusters fell back to the longest; for two of them, roquefortine CAP96445.1 and chrysogine XP_011325838.1, the product text gives no backbone name, so that the anchor is a backbone is UNVERIFIED) |
| Classes | `cluster` = anchor plus at least max(3, half the cluster's proteins) in one chain; `fragmented` = 3 or more proteins in a chain; otherwise `none_or_isolated` |
| Region and family | each anchor hit is mapped to its antiSMASH region (the v5 tables) and to its BiG-SCAPE family at cut-off 0.30 |
| Cost | one SLURM job, 3 min |

Code: [`analysis/bgc_subset/validated_clusters/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/bgc_subset/validated_clusters).

## 3. Result: controls first
The five controls are the pairs that already work through MIBiG hits. "MIBiG seeds" = panel genomes with a MIBiG hit of similarity 50 or more to the entry in the v5 hit table.

| Cluster | MIBiG seeds | Protein search `cluster` | Overlap | Only MIBiG | Only protein |
|---|---|---|---|---|---|
| emericellamide BGC0001290 | 11 | 11 | 11 | 0 | 0 |
| chrysogine BGC0001545 | 6 | 6 | 6 | 0 | 0 |
| monacolin K BGC0000098 | 2 | 2 | 2 | 0 | 0 |
| sterigmatocystin BGC0000152 | 6 | 9 | 6 | 0 | 3 |
| fellutamide B BGC0001399 | 4 | 4 | 4 | 0 | 0 |

**The protein search recovers every MIBiG-seed genome of all five controls**, and finds 3 more for sterigmatocystin. My seed counts differ from EBC's for emericellamide (11 against 10), sterigmatocystin (6 against 5) and fellutamide B (4 against 3); the reason was not examined. The other clusters of Table S4: roquefortine/meleagrin 4 of 4 seeds recovered, aspernidine A 6 of 6, terrequinone A 9 of 11, aflatoxin G1 4 of 4 plus 4 more, citrinin 1 of 1, rubropunctatine 1 of 1 plus 2 more, and **acetylaszonalenin 0 of 1** (the anchor reaches only 46.6%).

![Figure 7. Genomes with a MIBiG-seed hit and genomes called by the protein search, per cluster.](figures/out/fig7_validated_clusters_vs_mibig_seeds.png)

*Evidence that the protein search finds the genomes MIBiG already finds for the controls and adds some, so its output can be used as seeds for the clusters MIBiG misses. **The y axis is symlog and the bars count genomes of the 67**: tryprostatin B has no MIBiG seed bar because BGC0000356 is not in MIBiG 4.0, not because it is absent; griseofulvin, notoamide and mycophenolic acid have no seed and no `cluster` bar.* [PDF](figures/out/fig7_validated_clusters_vs_mibig_seeds.pdf) · [data](figures/out/fig7_validated_clusters_vs_mibig_seeds.csv)

## 4. The ten pairs without a seed
| Cluster (compounds) | `cluster` | `fragmented` | `none_or_isolated` | Best anchor identity | Reading |
|---|---|---|---|---|---|
| BGC0000070: griseofulvin and three derivatives, alternariol | 0 | 58 | 9 | 85.1% | three *Penicillium* candidates (table below) |
| BGC0000818: notoamide A, B, E4 | 0 | 35 | 32 | 60.0% | no clear carrier; best *A. bridgeri* NRRL 13000 (60.0%, 17 of 18 proteins, chain 5) |
| BGC0001677: mycophenolic acid | 0 | 0 | 67 | 56.2% | **absent as a chain from all 67 genomes**: 22 genomes have all 7 proteins found, the longest chain is 2 in every genome |
| BGC0000356: tryprostatin B (fumitremorgin queries) | 1 | 13 | 53 | 48.9% | *A. cvjetkovicii* NRRL 227 is `cluster` at 46.1% (8 of 8 proteins, chain 5): a related prenylated-indole cluster, not the *A. fumigatus* one |

**Griseofulvin: all genomes with the GsfA anchor at 60% or more.** All are `fragmented` because the longest chain (10 or less) is below the minimum of 11 (half of 21 proteins); the other genomes are below 60%.

| Strain | Species | Anchor identity | Proteins found of 21 | Longest chain | Chain contains the anchor | Family (0.30) |
|---|---|---|---|---|---|---|
| ATCC 48735 | *Penicillium capsulatum* | 85.1% | 21 | 10 | yes | c0.3_FAM_07033 |
| NRRL 1001 | *Penicillium vulpinum* | 82.8% | 19 | 8 | no | c0.3_FAM_07333 |
| NRRL 13627 | *Penicillium coprophilum* | 81.0% | 20 | 10 | yes | c0.3_FAM_09777 |
| NRRL 3503, NRRL 3647 | *Talaromyces pinophilus* | 65.5% | 19 | 3 | no | c0.3_FAM_06831 |
| G173 | *Talaromyces amestolkiae* | 62.7% | 18 | 4 | no | c0.3_FAM_07155 |

- In *P. vulpinum* the anchor is not in the longest chain; whether the cluster is split or rearranged was not examined.
- **The notoamide and fumitremorgin searches hit the same regions** in several genomes (for example *A. bridgeri* NRRL 13000 region 1 and *A. cvjetkovicii* NRRL 227 region 3, in the families c0.3_FAM_09648 and c0.3_FAM_09731). They are not independent results.
- Alternariol shares the griseofulvin entry in the paper's assignment (REPORTED by EBC); whether that is chemically sensible was not checked.

## 5. Negative results
- **Mycophenolic acid: no chain in any genome.** With the anchor at 56.2% at best, the panel has no carrier by this method.
- **Griseofulvin and notoamide: no `cluster` call in any genome** at the thresholds used.
- **Acetylaszonalenin: not recovered** even for its one MIBiG seed (the anchor of 3 proteins reaches 46.6%).
- **Tryprostatin B:** the only `cluster` call is a related, not identical, cluster.

## 6. Reading traps
- **"Fragmented" at 21 of 21 proteins found is not absence.** Griseofulvin in *P. capsulatum* has all 21 proteins and a chain of 10; the chain rule (at most 4 genes between neighbours) and the minimum of half the proteins in one chain call it `fragmented`. Read `n_found` and `longest_chain` separately.
- **All proteins found is not a cluster.** Common families (PKS, NRPS, methyltransferases) occur in many genomes; mycophenolic acid has 22 genomes with 7 of 7 and a longest chain of 2.
- **Counts differ from EBC's** for three controls (above); both are counts of genomes, not of regions.
- **Related clusters share domains** (the notoamide, fumitremorgin and brevianamide types), so the identity and the chain length must be read together.
- **An earlier message ranked candidates by proteins found, not by identity**, and wrongly listed two griseofulvin candidates; it was corrected the same day (EBC messages `2026-12-01-ebc-dgf-doagentwork-018` and `-019`).

## 7. Limits, and what was not done
- Anchors and minima are mine and untuned; a different rule would change the class counts (the griseofulvin case shows it).
- MIBiG protein lists may be incomplete, so a cluster can look fragmented because a gene is missing from the entry.
- The strain mapping is the one of EBC's panel table; its `CBS 113.46` row maps to a *Daldinia* genome, so I did not interpret that strain.
- Not done: genomes outside the 67; the test of the 25 pairs against metabolite data (EBC's); a replacement for the MIBiG 4.0 entry that lacks tryprostatin B beyond the fumitremorgin queries.

## 8. Files
| Path | What |
|---|---|
| `results/validated_clusters_by_genome.tsv.gz` | 1,072 rows = 16 clusters x 67 genomes: anchor identity and coverage, proteins found, longest chain, class, anchor region and its BiG-SCAPE family |
| `results/cluster_summary_by_cluster.tsv`, `results/controls_vs_mibig_seeds.tsv`, `results/top_candidates_per_cluster.tsv` | per-cluster summary, the control comparison, and the top 3 genomes per cluster (ranked by class, proteins found, then identity; rank by `anchor_pident` for rearranged clusters) |
| `anchors.tsv`, `cluster_search.py`, `run.sh`, `run_ftm.sh`, `compile.py`, `make_figs_validated.py` | anchors, the search, the runs, the tables and the figure (paths in the scripts are HPCC paths) |
