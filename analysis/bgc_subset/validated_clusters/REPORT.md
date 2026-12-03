# Protein search of the clusters behind the validated pairs of Caesar et al. 2023

**Is each of 16 reference clusters (the 15 of the request and the fumitremorgin cluster for tryprostatin B) present in the 67 genomes of the stemphone panel, judged by protein homology and gene order and not by the antiSMASH MIBiG comparison?**

2026-12-01, extended 2026-12-02 (sections 8 and 9). Working analysis; nothing is bench-tested. **Homology of a cluster's proteins shows that a cluster is present, not that it makes the compound.** The anchors and class thresholds were fixed by a mechanical rule before any result was seen and were not tuned. The tryprostatin B row uses queries that were not part of the request (see section 2). Sections 1 to 7 are the search in the 67 panel genomes; **section 8 scans all of BFD for the anchors, and section 9 tests the three clusters that had no seed in the 67 genomes across BFD.**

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
- Not done in sections 1 to 7: genomes outside the 67 (done for the anchors and for three clusters in sections 8 and 9); the test of the 25 pairs against metabolite data (EBC's); a replacement for the MIBiG 4.0 entry that lacks tryprostatin B beyond the fumitremorgin queries.

## 8. Beyond the 67 genomes: where the anchors occur in BFD
The ten pairs without a seed lacked one in the 67 genomes. The anchors were searched in **24,394 of the 24,395 BFD proteome files** (one file missing: `Coleodictyospora_muriformis_UPVMICC_25-AK302`) with the same DIAMOND settings (`--sensitive`, e-value 1e-4, query coverage 50% or more), in 25 chunks of about 1,000 genomes, 4 to 6 minutes per chunk (SLURM array 32643877, merge job 32643878). Only the best hit per genome and anchor was kept: 224,619 hits in 16,529 genomes. Most hits are weak, because the anchors are common PKS and NRPS families; **an identity of 80% or more is the informative range.** This is presence of one anchor protein, not a cluster call.

| Cluster (compounds) | Anchor | Genomes with a hit | At 60% or more | At 80% or more | Species at 80% or more |
|---|---|---|---|---|---|
| BGC0000070 griseofulvin and alternariol | ADI24953.1 (GsfA) | 15,043 | 781 | 41 | 24 |
| BGC0000818 notoamide | AGC83576.1 | 14,287 | 35 | 28 | 24 |
| BGC0001677 mycophenolic acid | API82664.1 | 14,477 | 86 | 54 | 6 |
| BGC0000293 acetylaszonalenin | EAW16180.1 | 14,207 | 29 | 13 | 7 |
| BGC0000356 tryprostatin B (fumitremorgin anchor ftmA) | ftmA | 14,315 | 449 | 433 | 14 |

The table of all 16 anchors, with the 30, 40, 50, 70 and 90% columns, is in `results/bfdwide_summary_by_identity.tsv`; the top species per anchor in `results/bfdwide_top_species_per_anchor.tsv` and all species in `results/bfdwide_species_by_anchor.tsv.gz`.

- **Griseofulvin (GsfA) at 80% or more:** *Penicillium canescens* 7 of 7 genomes, *Aspergillus alliaceus* 4 of 4, *P. griseofulvum* 4 of 4 (maximum 82.1%), *P. coprophilum* 3 of 3, *P. capsulatum* 2 of 4, *P. vulpinum* 2 of 2, *P. egyptiacum* and *Xylaria flabelliformis*. No genome reaches 90%.
- **Notoamide at 80% or more:** *A. protuberus* 3 of 3 (maximum 94.7%), *A. versicolor* 2 of 6 (94.8%), *A. amoenus* (97.9%) and *A. puulaauensis*.
- **Mycophenolic acid at 80% or more:** ***P. roqueforti* in 49 of its 50 genomes (maximum 99.5%)**, then *P. carneum*, *P. psychrosexuale*, *P. samsonianum* and *P. egyptiacum*, one genome each.
- **The 67 panel genomes lacked the right species**, which is why the pairs had no seed. Genome counts follow BFD's sampling (*P. roqueforti* 50 genomes, *A. fumigatus* about 417), so species counts are the fairer summary. That *P. griseofulvum* and *P. roqueforti* lead their anchors' lists agrees with what is known about these producers; the literature was not checked.

## 9. The chain test across BFD
The chain test of section 2 (all proteins of the cluster, at most 4 genes between neighbours) was run for **griseofulvin, notoamide and mycophenolic acid in every BFD genome whose anchor is at 60% or more**: 781, 35 and 86 genomes (901 distinct). SLURM 32652003, 27 minutes. Anchors and class minima are those of section 2 (11 of 21, 9 of 18 and 4 of 7 proteins) and were not changed. Per-genome results are in `results/chain_by_genome.tsv.gz` (anchor identity and coverage, proteins found, longest chain, whether the chain contains the anchor, class, and the antiSMASH region holding the anchor), per-species counts in `results/chain_by_species.tsv`.

| Cluster | Genomes tested | `cluster` | `fragmented` | `none_or_isolated` | Species with a `cluster` genome |
|---|---|---|---|---|---|
| griseofulvin | 781 | 1 | 110 | 670 | 1 |
| notoamide | 35 | 31 | 4 | 0 | 27 |
| mycophenolic acid | 86 | 78 | 8 | 0 | 18 |

![Figure 9. Longest chain of the griseofulvin genomes with the anchor at 80% or more, and the class of the chain test per cluster.](figures/out/fig9_griseofulvin_chain_and_classes.png)

*Evidence that the cluster-class minimum for griseofulvin (11 of 21 proteins) sits just above where the data cluster: of 41 genomes with the anchor at 80% or more, 16 have a longest chain of exactly 10 and one has 16. **It does not show that 10 is the correct minimum**; the chain length also depends on the rule of at most 4 genes between neighbours. The right panel shows classes under the untuned minima, so the griseofulvin bar is mostly `none_or_isolated` because 781 genomes (anchor 60% or more) include many partial matches.* [PDF](figures/out/fig9_griseofulvin_chain_and_classes.pdf) · [data](figures/out/fig9_griseofulvin_chain_and_classes.csv)

- **Griseofulvin: the chain-of-10 pattern.** Of the 41 genomes at 80% or more, 18 have all 21 proteins found; 17 contain the anchor in a chain of 10 or more, in 6 species: *P. canescens*, *P. capsulatum*, *P. coprophilum*, *P. egyptiacum* (the only `cluster`, chain 16), *P. griseofulvum* and *P. sclerotigenum*. All 7 *P. canescens* genomes (IBT strains) have the anchor at 82 to 86%, 21 of 21 proteins and a chain of 10 containing the anchor. A rule of "chain of 10 or more with the anchor" is not applied here; it is shown to mark the natural break, and the raw table lets a reader apply their own rule.
- **Notoamide:** 26 of the 28 genomes at 80% or more are `cluster`; **mycophenolic acid:** 51 of the 54 are `cluster`. The cluster is therefore present in BFD in 27 and 18 species, although absent from the 67 panel genomes.
- **Strains.** The strongest griseofulvin producers in the metabolomics data (*P. raistrickii* ATCC 10490, *P. lanosocoeruleum* ATCC 48919, *P. canescens* ATCC 10419) have no BFD genome of that strain: BFD holds none of *P. raistrickii* or *P. lanosocoeruleum* under any label searched (species, strain, assembly id, the ATCC numbers, the JGI ids Penra1, Penca1, Penla1), and only other strains of *P. canescens*. A carrier species is a proxy for a measured strain, and the cluster can differ between strains.

## 10. Limits of sections 8 and 9, and what was not done
- **One anchor is not a cluster** (section 8); the chain test is the cluster-level evidence, with the thresholds of section 2.
- **Tested genomes depend on the 60% anchor filter:** a genome with a rearranged or divergent cluster whose anchor is below 60% was not tested.
- **The reference proteins come from single genomes**, not from the producers' own strains.
- **Not done:** the chain test for the other 13 clusters across BFD; genomes outside BFD (the three MycoCosm proteomes for the strongest griseofulvin strains would need the BFD owner's approval); a comparison with the metabolite data (EBC's).

## 11. Files
| Path | What |
|---|---|
| `results/validated_clusters_by_genome.tsv.gz` | 1,072 rows = 16 clusters x 67 genomes: anchor identity and coverage, proteins found, longest chain, class, anchor region and its BiG-SCAPE family |
| `results/cluster_summary_by_cluster.tsv`, `results/controls_vs_mibig_seeds.tsv`, `results/top_candidates_per_cluster.tsv` | per-cluster summary, the control comparison, and the top 3 genomes per cluster (ranked by class, proteins found, then identity; rank by `anchor_pident` for rearranged clusters) |
| `anchors.tsv`, `cluster_search.py`, `run.sh`, `run_ftm.sh`, `compile.py`, `make_figs_validated.py` | anchors, the search, the runs, the tables and figure 7 (paths in the scripts are HPCC paths) |
| `bfdwide/` (`scan_chunk.sbatch`, `reduce.py`, `reduce.sbatch`, `make_chunks.py`, `anchors.faa`) and `results/bfdwide_*` | the BFD-wide anchor scan of section 8 and its summary tables (the full 224,619-row hit table is on HPCC, not in the repository) |
| `chain/` (`run.sh`, `compile_chain.py`), `results/chain_by_genome.tsv.gz`, `results/chain_by_species.tsv`, `make_figs_chain.py` | the chain test across BFD of section 9 and figure 9 |
