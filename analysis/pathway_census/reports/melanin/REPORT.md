# DHN melanin and L-DOPA melanin genes in 23,376 BFD fungal genomes

::: {.callout-important}
## What this is, and where it stops being reliable

- **This is a working census of candidate genes, not a map of melanin production.** Nothing here was tested at the bench. No call shows that a protein has the function of its step, and no absence call shows that a genome lacks the step. Both pathway files have `verified: false`, so every result is PROVISIONAL.
- A `target` call means that a protein sits in a tree region bounded by the labelled leaves put in that step's tree (references, decoys, named members, outgroups). The call depends on which leaves were chosen. It is not an ortholog call. A step is labelled `target` only if three terms hold (owner rule of 2026-11-28, applied 2026-11-29): the target holds at most 90% of the tree leaves, the target region exists in at least 80% of the bootstrap trees, and at least 50% of the step's proteins are not in the target of another step. Five steps are labelled **family present** and are not placed calls: `t4hn_reductase` (target region in 48 of 100 bootstrap trees), `ayg1` (target holds 267 of 283 leaves, 94.4%), `tyrosinase` (1,007 of 1,010 leaves, 99.7%), `hppd` (662 of 667) and `hmga` (75 of 76). `mco_abr1` and `laccase_diphenol` stay `target` by owner ruling. In the clade-by-step heatmaps a dagger marks a blue step whose target holds at least 95% of its placed candidate proteins (owner rule, 2026-11-30; counted on the tree call, before the Fet3 filter): `heptaketide_pks`, `t3hn_reductase`, `mco_abr1` and `laccase_diphenol`. For these the call is close to an HMM hit. `scytalone_dehydratase` (93.8%) has no dagger. `laccase_abr2` is `target` with a leaf-set flag: the region exists in 100 of 100 bootstrap trees, but the median Jaccard of its leaf set with the target is 0.317 (flag below 0.5).
- The tyrosinase and hppd trees have only 3 and 4 labelled leaves outside the target. Both are labelled family present.
- The PKS steps share one joint tree at identity 0.8. Its sampling is labelled **not yet adequate** (criterion C4 failed for 200 of 8,842 domains, section 4.2). Bootstrap support is from NNI-only searches, which are less optimised than standard searches. The effect on each support value is unverified. There is no outgroup in the PKS tree. The target region of `thn_synthase`, `hexaketide_pks` and `heptaketide_pks` exists in 88, 99 and 81 of 100 NNI bootstrap trees (full-length tree).
- The tree for `scytalone_dehydratase` (v2) drops one leaf after the first tree was seen (selection with hindsight). The `omt` placement belongs to the mycosporine report and is not covered here.
- The per-species comparison (section 6) uses placed-step calls only. `t4hn_reductase`, `ayg1` and `tyrosinase` are no longer placed steps, so the rules and counts of section 6 changed (section 6.2). The L-DOPA side has no tyrosinase left: 250 genomes are positive (`laccase_diphenol` 215 genomes and 35 more with both Asp-melanin steps). A different reasonable rule moves the counts by thousands of species. The comparison reports counts only.
- Gain and loss (section 7) cover 7 placed DHN steps. `t4hn_reductase` and `ayg1` are family present and are not modelled, so the co-loss results that involved `t4hn_reductase` (5 of 144 tests at q below 0.05 before) no longer exist. Matched-null result of the 7-step run: 0 of 84 tests with q below 0.05 (smallest q 0.866). `mco_abr1` is counted without the 254 proteins that also hit the Fet3 HMM (owner ruling 2026-11-29). Model choice (ARD against ER) changes gain counts strongly.
- Labels: **MEASURED** is read from a file named in the text. **PROPOSED** is a choice or a rule. **UNVERIFIED** is not checked.
:::

::: {.callout-note}
## Update 2026-12-05: what the other pathway analyses change here

- **The L-DOPA laccase step sees only *Cryptococcus*.** `laccase_diphenol` has three *Cryptococcus* references, and it calls 0 Agaricomycete proteins. A broader laccase-family search (Run 2, 15 references) places 18,711 target proteins in 1,679 genomes, 18,670 of them Agaricomycete. None of these is a melanin call. The L-DOPA counts in this report describe *Cryptococcus* only (section 6.3).
- **The earlier L-DOPA headline is withdrawn.** It counted the `tyrosinase` family as a placed step. The earlier headline was 133 DHN-only and 2,933 L-DOPA-only species. Current placed-step rule: DHN only 1,858, L-DOPA only 20 (section 1, item 3).
- **`laccase_abr2` has three placements.** This report uses the melanin placement (3,411 genomes in the placement table; 98 present tips in gain and loss). The metals report places the same 9,631 candidates on the `mco2_joint` tree (1,125 genomes). The family search uses a different candidate set. These numbers are not interchangeable.
- **The `t4hn_reductase` co-loss result is a BUSCO-filter result.** It was checked on 2026-11-29 (`docs/superpowers/notes/2026-11-29-t4hn-busco-check.md`). The co-loss with `thn_synthase`, `ayg1` and `mco_abr1` holds at a BUSCO threshold of 90 (q 0.014). `t4hn_reductase` is now family present and is not modelled here.
- **Cross-pathway synthesis.** See the synthesis page, "Pigment, antioxidant and metal pathways in 23,376 fungal genomes" (`analysis/pathway_census/reports/synthesis/REPORT.md`; site page `reports/pathway_synthesis/`) for the hypotheses that held and those that did not.

:::

::: {.callout-note}
## Update 2026-12-05: BUSCO and Run 2 laccase sensitivity

- BUSCO ≥90 (1,282 tips): 11 of 144 co-event tests have q below 0.05 (`results/gainloss/melanin_dhn_busco90`). This includes `t4hn_reductase` × `laccase_abr2` gain-loss (5 against 0.16, q 0.014). The unfiltered run has 5 tests below 0.05. The filter is a sensitivity layer only. See synthesis section 3.8.
- Run 2 laccase tree (owner decision, 2026-12-05): `laccase_abr2` has 283 present tips of 1,609 (ARD; 1 gain, 16 losses). The 98 present tips above come from the melanin placement, a different tree. The two counts are not comparable. Run 2 co-event tests: 3 of 144 below 0.05 (`ayg1` × `t4hn_reductase` co-loss, q 0.048; `t4hn_reductase` × `scytalone_dehydratase` co-gain, q 0.036; `t4hn_reductase` × `mco_abr1` co-loss, q 0.036). Run 2 is unfiltered.
:::

## 1. Findings so far

All numbers are MEASURED unless marked. Denominators: 23,376 searched genomes and 7,387 species with at least one searched genome (section 6.1).

1. **The search covers every genome with proteins.** 18 HMMs (15 are melanin steps) ran on 244,451,875 proteins in 23,376 genomes with no missing or duplicate genome. Of the 15 melanin steps, 12 are placed on a tree and 3 are PKS steps placed on one joint tree, and none is left as a search-hit step (section 3). By the stability rule 10 of the 15 are `target` and 5 are `family present` (`t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`; section 4.1).
2. **Step presence differs by clade.** `thn_synthase` is placed in 3,124 of 23,376 genomes (13.4 %), `heptaketide_pks` in 2,091 (8.9 %), `hexaketide_pks` in 600 (2.6 %). A protein in the `tyrosinase` target region (family present, not a placed call) is in 14,219 genomes (60.8 %): Ascomycota 12,643 of 19,203 and Basidiomycota 1,491 of 3,242. Placed PKS calls are almost all in Ascomycota (section 5).
3. **The per-species comparison.** Under the placed-step rules (`D_pks`, `L_route`), of 7,387 species: DHN only 1,858, L-DOPA only 20, both 0, neither 5,509. At genome level (23,376): 5,523, 250, 0, 17,603 (section 6). The earlier headline (133, 2,933, 1,725, 2,596 species; 316, 9,232, 5,207, 8,621 genomes) counted the `tyrosinase` family as a placed L-DOPA step. With the tyrosinase-family hit counted as family-level evidence, the counts are unchanged by the Fet3 ruling (`tables_mco_only/sensitivity_four_class.tsv`).
4. **The result depends on the rule.** The strict yaml-route rule (placed steps only: the PKS step, `scytalone_dehydratase`, `t3hn_reductase`) gives DHN only 703, L-DOPA only 20, both 0, neither 6,664 species. The wide rule (any placed step) gives 2,967, 19, 15, 4,386. The strict rule is small outside route (a) because almost no genome has all placed steps of the hexaketide or heptaketide route: 1,219 genomes have `heptaketide_pks` and `scytalone_dehydratase` placed and none has a placed `t3hn_reductase`; for the hexaketide route 559 genomes and 1 (section 6.2).
5. **The L-DOPA side has no tyrosinase left.** `tyrosinase` is family present (1,007 of 1,010 tree leaves in the target), so `L_route` counts only `laccase_diphenol` (215 genomes) and genomes with both Asp-melanin steps (35 more): 250 genomes (section 6.3). With the tyrosinase family counted, 14,439 genomes were positive.
6. **The heptaketide PKS step has no target under the union decoy rule.** Alb1, AlbA and wA cannot be separated in the tree (separated in 2 of 100 NNI bootstrap trees and 0 of 2 standard trees). The headline uses the per-step rule (the Alb1/AlbA/wA clade, target of 22 leaves, 2,123 of 2,200 candidate proteins in 2,091 genomes). The wA placement is unresolved (section 4.2).

## 2. The pathways, references and decoys

::: {.callout-note}
## Sources
`pathways/melanin_dhn.yaml` (9 steps, 22 references, 40 decoy records) and `pathways/melanin_ldopa.yaml` (6 steps, 15 references, 33 decoy records); counts from `docs/superpowers/notes/2026-11-23-melanin-mycosporine-step2.md`, section 2 and section 9. Decoys of five steps were fetched from UniProt on 2026-11-23 (28 decoys; owner decision of the same day).
:::

**DHN melanin.** The yaml has three PKS routes to 1,8-dihydroxynaphthalene and a polymerisation group. Route (a) `pks_thn`: `thn_synthase`, `t4hn_reductase`, `scytalone_dehydratase`, `t3hn_reductase`, `scytalone_dehydratase`. Route (b) `pks_hexaketide`: `hexaketide_pks`, `ayg1`, then the same four enzyme steps. Route (c) `pks_heptaketide`: `heptaketide_pks`, `ayg1`, then the same. The three PKS steps are alternatives, never consecutive. `laccase_abr2` and `mco_abr1` form the polymerisation group; the yaml says the order is not settled and the evidence is a colour phenotype only. The polymer is not a compound in the tables.

**L-DOPA melanin.** The yaml has four routes. `tyrosinase_dopa`: `tyrosinase`. `laccase_exogenous`: `laccase_diphenol`; its substrate comes from outside the fungus, so gene presence alone shows nothing about a pigment. `pyomelanin`: `hppd`. `tyrosine_degradation`: `hppd`, `hmga`; the yaml declares it "so that hmgA counts against pyomelanin". `asp_melanin`: `aspulvinone_e_synthase`, `asp_melanin_tyrosinase`. Owner decision 6: `hppd` is reported as "family present", not as a placed step. This report treats `hmga` the same way, because its placement carries no information (decision of 2026-11-24, "keep as is").

![Figure 1. DHN melanin: three PKS routes meet at T4HN, then one reduction and dehydration chain, and a polymerisation group.](figures/out/fig1_pathway_dhn.png)

*The DHN pathway as curated in `kb/melanin_dhn`, with the three alternative PKS routes of `pathways/melanin_dhn.yaml` drawn as separate edges: (a) `thn_synthase` makes T4HN directly; (b) `hexaketide_pks` makes 2-acetyl-T4HN and `ayg1` deacetylates it; (c) `heptaketide_pks` makes YWA1 and `ayg1` shortens it. Edge colour and line style give the best evidence tier among the curated reactions on that edge (T1a darkest, T4 dotted). The letter after a step is its census label: [T] `target`, [F] `family present` (Table 2). The tables link both reductase steps to both reduction reactions, so both ids sit on each reduction edge. The two polymerisation oxidases (`laccase_abr2`, `mco_abr1`) are drawn on one edge because their order is not settled (T1c, colour-phenotype evidence only). Flaviolin from T4HN autooxidation is a non-enzymatic side product with no census step. This figure is evidence for which steps and alternative routes the census definition contains. It is not evidence that a fungus uses a route, and an edge tier is not a route tier (the tier of a route is its weakest step).*

![Figure 2. L-DOPA and related melanins: tyrosinase, exogenous-substrate laccase, pyomelanin and Asp-melanin routes.](figures/out/fig2_pathway_ldopa.png)

*The L-DOPA side as curated in `kb/melanin_ldopa`, drawn from the four routes of `pathways/melanin_ldopa.yaml` plus Asp-melanin. `tyrosinase` makes L-dopaquinone from L-tyrosine or L-DOPA. `laccase_diphenol` oxidises diphenols that are supplied from outside the fungus (L-DOPA, dopamine; also homogentisic acid at T3), so its presence alone shows no pigment. From L-dopaquinone onward the tables list no fungal enzyme (T4). Pyomelanin forms from homogentisic acid with no enzyme link; `hmga` removes homogentisic acid and competes with it. The Asp-melanin products are not in the tables. Tyrosine aminotransferase (L-tyrosine to 4-hydroxyphenylpyruvate) is not a census step. Labels and edge styles as in Figure 1. This figure is evidence for which steps and alternative routes the census definition contains. The `laccase_diphenol` references are all *Cryptococcus* (section 2.1), so the step does not represent laccases of other lineages.*

**Steps defined by reaction.** The PKS steps are defined by reaction (`thn_synthase`, `hexaketide_pks`, `heptaketide_pks`; owner decision 9), plus an "any DHN PKS" column (`D_pks`, section 6). The owner did not answer whether to define them by pathway role instead; the yaml definition stays (open, section 8).

### 2.1 Steps, references and cutoffs

`min_score` is the step cutoff. The rule is the lowest leave-one-out score of the references, or the highest decoy score for a one-reference step ("decoy floor"). Hit rows are rows at or above `min_score` in the full search (all 23,376 genomes; `summary.txt` of `results/search/melanin_myco_full`). The genome column counts genome prefixes of the hit rows and includes the 3 unmapped prefixes of the re-annotated genomes (section 3).

<!-- BEGIN steps -->
| Step | Pathway | Route (yaml) | Refs | `min_score` | Basis | Hit rows | Genomes with a hit row |
|---|---|---|---:|---:|---|---:|---:|
| `thn_synthase` | DHN | pks_thn | 1 | 1908.6 | decoy floor | 7,286 | 6,535 |
| `hexaketide_pks` | DHN | pks_hexaketide | 1 | 1839.0 | decoy floor | 8,604 | 7,819 |
| `heptaketide_pks` | DHN | pks_heptaketide | 2 | 3656.7 | leave-one-out | 2,200 | 2,168 |
| `ayg1` | DHN | (b), (c) | 3 | 374.2 | leave-one-out | 11,836 | 8,526 |
| `t4hn_reductase` | DHN | (a), (b), (c) | 5 | 356.0 | leave-one-out | 10,010 | 8,092 |
| `t3hn_reductase` | DHN | (a), (b), (c) | 3 | 550.4 | leave-one-out | 2,240 | 2,203 |
| `scytalone_dehydratase` | DHN | (a), (b), (c), twice | 4 | 240.5 | leave-one-out | 8,604 | 7,511 |
| `laccase_abr2` | DHN | polymerisation | 1 | 464.3 | decoy floor | 9,631 | 4,923 |
| `mco_abr1` | DHN | polymerisation | 2 | 638.2 | leave-one-out | 1,918 | 1,897 |
| `tyrosinase` | L-DOPA | tyrosinase_dopa | 7 | 63.6 | leave-one-out | 50,452 | 14,220 |
| `laccase_diphenol` | L-DOPA | laccase_exogenous | 3 | 1127.7 | leave-one-out | 402 | 215 |
| `aspulvinone_e_synthase` | L-DOPA | asp_melanin | 1 | 1205.5 | decoy floor | 168 | 127 |
| `asp_melanin_tyrosinase` | L-DOPA | asp_melanin | 1 | 320.5 | decoy floor | 2,471 | 1,847 |
| `hppd` | L-DOPA | pyomelanin (family present) | 1 | 164.3 | decoy floor | 20,103 | 16,847 |
| `hmga` | L-DOPA | tyrosine_degradation (family present) | 2 | 983.2 | leave-one-out | 2,313 | 2,280 |
<!-- END steps -->

Table 1. Steps of the two pathways. MEASURED (`min_scores.combined.omt100.6.PROVISIONAL.tsv`, the yaml files, `summary.txt`). The `omt` override of 100.6 belongs to mycosporine and is not in this table.

Reading notes on the cutoffs (MEASURED, step 2 note, section 3):

- `thn_synthase` and `hexaketide_pks` have the decoy wA (Q03149) as floor (1,908.6 and 1,839.0). Two PKS references of other steps score above these floors.
- `heptaketide_pks`: wA scores 3,904.0, above the lowest leave-one-out score of its two references (3,656.7). **No cutoff separates wA from the heptaketide references.** The decoy files never held wA for `heptaketide_pks` (correction of 2026-11-25 in the PKS note); wA is a decoy of `thn_synthase` and `hexaketide_pks`.
- `t4hn_reductase`: the margin to the best decoy is 13.1 bits, and a `t3hn_reductase` reference (A7DWM6, 357.1) scores above the `t4hn_reductase` cutoff. The two SDR steps are paralogues; 583 proteins hit both HMMs (section 4.3).
- `tyrosinase`: the cutoff 63.6 is set by one reference (Q00234, melO). The next lowest leave-one-out score is 239.8. 3,475 of 50,452 rows (6.9 %) score below 127.2 (2 x the cutoff).
- `hppd`, `aspulvinone_e_synthase` and `asp_melanin_tyrosinase` have floors set by one decoy each (HmaS O52791, atrA Q0CT94, ivoB Q5BGU9). The `aspulvinone_e_synthase` floor is 54 % of the reference score and does not separate atromentin synthetases from the step.
- `scytalone_dehydratase` and `hmga`: the decoys score nothing on the HMM, so no check of separation exists at the HMM level.

## 3. The genome-wide search (step 4)

- 18 HMMs (3 pathways), one combined cutoff table, 6 chunks of 4,000 genomes (the last has 3,376). The union of the searched lists is 23,376 genomes, 0 duplicates, 0 missing and 0 extra against `has_proteins` in `genomes.tsv.zst`. 244,451,875 proteins were searched (MEASURED, `summary.txt`).
- Rows: DHN 62,329 rows in 53,024 proteins; L-DOPA 75,909 rows in 75,909 proteins. Genomes with at least one hit row: DHN 11,254, L-DOPA 19,073 (prefix counts; MEASURED).
- **The 6 re-annotated genomes (`prefix_aliases.tsv`, 6 rows).** Five genomes were searched from protein files whose ids have a prefix that is not the locus tag of the genome table: 39,700 proteins (5,021 + 5,806 + 17,618 + 4,391 + 6,864; `n_bad_id_prefix` in `searched.chunk*.tsv`; `bad id prefixes 39,700` in `summary.txt`) in FE750E90, F8B45790, FE41F6C9, FF465DA3 and F6D07108 (new prefixes F7CB232C, F317F9F5, FB9275E9, F629B7B9, FAD1592B). The headers of the current protein files of these five genomes give the same 39,700 proteins. These genomes were re-annotated from new assembly versions and got new locus tags. The search covered all their proteins. The sixth alias row, F3547434 (*Arxiozyma pintolopesii*, alias prefix F201F649), was searched under its table locus tag with 4,967 proteins (`n_bad_id_prefix` 0; the seqdb file has 4,967 ids with prefix F3547434). Its file in `genome_annotation/` was rewritten on 2026-11-26, after the search (summary written 2026-11-24), and now has 4,968 ids with prefix F201F649. So the search read 44,667 proteins in the six genomes, and the current six files hold 44,668. It is UNVERIFIED whether the 4,967 and 4,968 proteins of F3547434 are the same annotation. Our copy maps the new prefixes to the old table rows with `analysis/pathway_census/prefix_aliases.tsv`; 13 of 13 unmapped hit rows map (11 to FE41F6C9, 1 to F8B45790, 1 to F6D07108). BUSCO and N50 in those rows describe the OLD assembly, and for FF465DA3 the new assembly has another accession. The BFD owner decides the real fix; this report does not change BFD files. Details: `docs/superpowers/notes/2026-11-24-genome-prefix-mismatch.md`.
- Rows lost in placement (MEASURED; counts of candidates minus placed rows in the runs of Table 2): 11 melanin hit rows were not placed (`ayg1` 1, `hppd` 5, `tyrosinase` 5). 9 of them carry an alias prefix of a re-annotated genome (`ayg1` 1, `hppd` 3, `tyrosinase` 5; candidates files of the full search), and the protein file for the new prefix is missing for placement. The cause of the other 2 `hppd` rows was not checked (UNVERIFIED). The 6 genomes have no placed call for any step (Table 8, section 6.4).
- A pathway is not "present" because of a hit. Many step HMMs are broad families: 84 % of genomes have a hit row for some step of the three pathways (19,645 of 23,376; including mycosporine steps).

## 4. Placement per step (step 5)

### 4.1 Calls per step

Each step has one tree. The 12 non-PKS steps use `epa-ng`, with all placements kept for the steps rerun on 2026-11-25 (owner decision 7). Run used per step (owner decisions): `_allplace` where it exists, `v2` for `scytalone_dehydratase`, `tyrosinase` and `hppd`. `hppd_v2` has no all-placements run; `hppd_allplace` belongs to the first (300-representative) tree and is not used. Other-side calls are decoy-side or outgroup-side placements. "Unassigned" is a clade weight below 0.5. Genomes with a placed call are genomes with at least one protein labelled `assigned`.

<!-- BEGIN placement -->
| Step | Run used | Candidate proteins | Target | Other side | Unassigned | Genomes with a placed call | Genomes searched |
|---|---|---:|---:|---:|---:|---:|---:|
| `thn_synthase` | PKS joint tree, identity 0.8, per-step decoys | 7,286 | 3,163 | 4,005 | 118 | 3,124 | 23,376 |
| `hexaketide_pks` | PKS joint tree, identity 0.8, per-step decoys | 8,604 | 609 | 7,838 | 157 | 600 | 23,376 |
| `heptaketide_pks` | PKS joint tree, identity 0.8, per-step decoys | 2,200 | 2,123 | 7 | 70 | 2,091 | 23,376 |
| `ayg1` | `ayg1` (family present) | 11,836 | 11,835 | 0 | 0 | 8,525 | 23,376 |
| `t4hn_reductase` | `t4hn_reductase` (family present) | 10,010 | 8,457 | 666 | 887 | 7,852 | 23,376 |
| `t3hn_reductase` | `t3hn_reductase` | 2,240 | 2,236 | 0 | 4 | 2,199 | 23,376 |
| `scytalone_dehydratase` | `scytalone_dehydratase_v2_allplace` | 8,604 | 8,050 | 533 | 21 | 7,408 | 23,376 |
| `laccase_abr2` | `laccase_abr2` | 9,631 | 3,809 | 5,822 | 0 | 3,411 | 23,376 |
| `mco_abr1` | `mco_abr1`, without the 254 Fet3 dual-hit proteins | 1,918 | 1,664 | 0 | 0 | 1,647 | 23,376 |
| `tyrosinase` | `tyrosinase_v2_allplace` (family present) | 50,452 | 50,447 | 0 | 0 | 14,219 | 23,376 |
| `laccase_diphenol` | `laccase_diphenol_v2_allplace` | 402 | 402 | 0 | 0 | 215 | 23,376 |
| `aspulvinone_e_synthase` | `aspulvinone_e_synthase` | 168 | 83 | 85 | 0 | 49 | 23,376 |
| `asp_melanin_tyrosinase` | `asp_melanin_tyrosinase` | 2,471 | 42 | 2,429 | 0 | 42 | 23,376 |
| `hppd` | `hppd_v2` (family present) | 20,103 | 20,083 | 1 | 14 | 16,830 | 23,376 |
| `hmga` | `hmga` (family present) | 2,313 | 2,313 | 0 | 0 | 2,280 | 23,376 |
<!-- END placement -->

Table 2. Calls per step. MEASURED: PKS rows from `pks_joint_id0.8/joint_report/calls_per_step.tsv`; other rows from `other_steps_summary.tsv`, `.v2.tsv` and `.allplace.tsv`. The `aspulvinone_e_synthase` row is the main run (identity 0.95, 38 representatives); the `_id50_allplace` run is a diagnostic with 2 representatives and is not used. The candidate column is rows at the cutoff; 5 `tyrosinase` and 5 `hppd` rows were not placed (section 3).

Table 2 labels. `target`: `thn_synthase`, `hexaketide_pks`, `heptaketide_pks`, `t3hn_reductase`, `scytalone_dehydratase`, `laccase_abr2` (leaf-set flag), `mco_abr1`, `laccase_diphenol`, `aspulvinone_e_synthase`, `asp_melanin_tyrosinase`. `family present`: `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`. Source of the three terms: `term_b_table.tsv` (`wt_bootstrap`) and the exclusivity note of 2026-11-29 (`wt_notes`).

Reading traps for Table 2:

- **A large target is not a result.** `tyrosinase`: target 1,007 of 1,010 leaves (99.7%; 3 vertebrate outgroups outside); 50,447 of the 50,452 candidate rows are target (5 rows were not placed). `hppd_v2`: 662 of 667 leaves (99.3%). `ayg1`: 267 of 283 leaves (94.4%) and 11,835 of 11,836 candidates. `hmga`: 75 of 76 leaves (98.7%; one archaeal outgroup). These five are labelled family present (term (a): at most 90% of the leaves). `mco_abr1` (106 of 124 leaves, 85.5%; 1,918 of 1,918 candidates in the target) and `laccase_diphenol` (70 of 87 leaves, 80.5%; 402 of 402) pass term (a) and stay `target`; in these two the target still holds nearly all candidates, so the call is close to an HMM hit. The same holds for `t3hn_reductase` (2,236 of 2,236 placed) and `heptaketide_pks` (2,123 of 2,130 placed): the dagger rule of 2026-11-30 marks all four (target holds at least 95% of the placed candidates). For `mco_abr1` 254 of the 1,918 proteins also hit the Fet3 HMM and are removed (owner ruling 2026-11-29): 1,664 remain. In these steps the target says "near the references in a tree with few neighbours".
- **`t4hn_reductase` is family present although 8,457 of 10,010 candidates are target.** The target region (192 of 281 leaves) exists in 48 of 100 bootstrap trees (the rule needs 80). Its median Jaccard with the target is 0.946 where the region exists and 0.0 if a tree without the region counts as 0. The step is not modelled in section 7.
- **`laccase_abr2` carries a leaf-set flag.** The target region (82 of 267 leaves) exists in 100 of 100 bootstrap trees, but only 29 of them have exactly the same leaf set, and the median Jaccard is 0.317. The target label is kept (owner ruling). Read its counts as 'a region near the references', not as a fixed set of leaves.
- **The `hppd` split depends on the tree.** With 300 representatives 5,850 candidates were target and 14,216 were on the decoy side. With all 662 clusters 14,212 of those 14,216 move into the target (MEASURED, step 5 note, 10.3). The v1 split was a property of the 300-representative tree.
- **`tyrosinase` v1 and v2 differ by 13 of 50,447 calls.** The 1,000 representatives cover 48.3 % of the 50,447 domains by cluster. The all-placements run puts every one of the 14 earlier-unassigned queries into the target.
- **`t3hn_reductase`: the target has 5 leaves** (3 references, 2 representatives), yet holds 2,236 of 2,240 candidates. Of its 250 representatives, 52 are nearest to a reference and 196 to a named member.
- **`laccase_diphenol`: the default epa-ng setting gave 204 of 402 `unassigned`.** All placements give 402 target. The `v2` row of `other_steps_summary.tsv` (198 target) is a record of the artefact. The all-placements row is used. The 402 proteins are 67 distinct sequences, and all lie in *Cryptococcus* (215 genomes).
- **`aspulvinone_e_synthase` and `asp_melanin_tyrosinase`.** 83 of 168 and 42 of 2,471 candidates are target. The `asp_melanin_tyrosinase` floor is the score of the decoy ivoB, so most candidates (2,429) are on the decoy side; the 42 target proteins score 466.3 to 878.6. All target genomes of both steps are in Eurotiomycetes (49 and 42 genomes; step 5 note, section 3).
- **`laccase_abr2`** is rooted on one aligned decoy (P17489): 3,809 target, 5,822 decoy side.
- **`scytalone_dehydratase` v2**: the first run (4 references, 8 named members) stopped, because the references did not form a clade free of a named member. The owner chose to drop that leaf (A0A2I2F2K6, cfoI) and rerun. The v2 target is bounded by 7 named members, with no decoy and no outgroup. **This is selection with hindsight.** It is UNVERIFIED whether another leaf choice would also separate the references.
- **`hmga` and `hppd`** are family present. The only alignable non-target leaf for `hmga` is one archaeal protein of unknown function; the placement carries no information.

### 4.2 The three PKS steps on one joint tree

- **Tree and sampling.** 559 leaves (identity 0.8: 532 cluster representatives, none drawn), 4,118 alignment columns, LG+G4, 2 raxml-ng starts, no outgroup (LovB, EryA1, yeast FAS1 and FAS2 failed the alignability rule). 9,374 candidate proteins: 994 hit one of the three PKS HMMs, 8,044 two, 336 all three (MEASURED).
- **Sampling label: not yet adequate.** The criterion was written before the comparison (`SAMPLING_CRITERION.txt`). C1 (under 2 % of protein-step pairs change target status) passed with 0 of 15,890. C2 and C3 passed. **C4 failed**: 200 of 8,842 non-representative domains (2.3 %) lie outside identity 0.8 and coverage 0.8 of their representative (194 on identity, minimum 0.758; 6 on coverage). The criterion was not changed afterwards. Owner decision 10 accepted the label; no identity-0.9 rerun.
- **Bootstrap is NNI-only.** One standard replicate takes 4.1 to 4.7 h; 100 would take about 70 to 80 h. The 100 replicates are NNI searches. On the same two resampled alignments the NNI tree differs from the standard tree by relative RF 0.113 and 0.129 and has a lower log-likelihood (by 727 and 522). NNI trees are less optimised than standard trees. The effect on each support value is unverified. Owner decision 2 accepted this for now.
- **Support (100 NNI replicates; FBP percent, TBE fraction).** `thn_synthase` target node (240 leaves) FBP 88, TBE 0.997. `hexaketide_pks` target (56 leaves) FBP 99, TBE 0.999. The node that bounds the heptaketide target (22 leaves) FBP 100, TBE 1.000. The node that joins the four references of the three steps: FBP 66, TBE 0.965. The target region exists in 88, 99 and 81 of 100 NNI bootstrap trees for `thn_synthase`, `hexaketide_pks` and `heptaketide_pks`. For `heptaketide_pks` this is 1 tree above the 80 line.
- **Heptaketide headline (owner decision 3).** The heptaketide target is the **Alb1/AlbA/wA clade** under the per-step decoy rule: 22 leaves (Alb1, AlbA, wA and 19 representatives). It holds 2,123 of 2,200 candidate proteins in 2,091 genomes (Table 2). Beside it, the union rule (decoys of all three PKS steps pooled) gives **no target**. The union rule gives a target in 2 of 100 bootstrap trees, and the per-step rule in 100 of 100.
- **The wA placement is unresolved.** Alb1 and AlbA are separated from wA in 2 of 100 NNI trees and in 0 of 2 standard trees. In the best tree the node of Alb1 and wA with 8 other leaves has FBP 50 and TBE 0.836, inside a 13-leaf node of all three (FBP 100). This supports "wA is unresolved as an outgroup of Alb1 and AlbA". It does not show that wA makes YWA1 in any sense. wA stays in the target because the per-step rule does not use it as a boundary.
- **Per-step decoys do not change `thn_synthase` and `hexaketide_pks`.** Their decoy sets equal the union (5 decoys), so the `assign` files are identical under both rules (`cmp`, MEASURED).
- **HMM hit and tree call differ.** Of 6,316 proteins that hit both the `thn_synthase` and `hexaketide_pks` HMMs, 2,741 are in the `thn_synthase` target, 523 in the `hexaketide_pks` target and 3,052 in neither (0.7 run, `hit_pattern_vs_target.tsv`; the 0.8 run has the same pattern). No protein is target for two steps (0 of 9,374).
- **Dothideomycetes reading trap.** 2,550 Dothideomycetes genomes have a `thn_synthase` hit row, and 5 have a placed call (0.7 run, PKS note section 6). Their proteins lie next to named leaves (nearest labelled leaf A7UMW1 for 13 of 24 representatives), which are outside every target by rule. So a missing PKS placed call in a class does not show that the class lacks a PKS.
- **Not covered by the epa-ng cap.** The 2026-11-25 all-placements rerun changed 0 of 7,286, 8,604 and 2,200 PKS calls: the maximum number of placements per query was 6, so the PKS unassigned fractions (1.6 % to 3.2 % at identity 0.8) are not a cap artefact.

### 4.3 Overlaps between steps

MEASURED (`tyrosinase_v2_laccase_target_overlap.tsv`, `sdr_target_overlap.tsv`, the PKS `target_overlap.tsv`):

- `tyrosinase` shares 0 proteins with the target sets of `laccase_abr2`, `mco_abr1`, `laccase_diphenol` and `asp_melanin_tyrosinase`. `laccase_diphenol` shares 0 proteins with `laccase_abr2` or `mco_abr1`. `laccase_abr2` and `mco_abr1` share the same 4 proteins in 3 genomes. None of the 254 removed proteins is among them (checked).
- At genome level (from the per-genome table of section 6): 0 genomes have both a placed `tyrosinase` and a placed `laccase_diphenol`; 0 genomes have a placed `laccase_diphenol` and a placed `laccase_abr2`; 3,205 genomes have a placed `tyrosinase` and a placed `laccase_abr2` (different proteins).
- **For the comparison in section 6**: `laccase_abr2` and `mco_abr1` are DHN steps (polymerisation group) and are not counted as L-DOPA evidence. The L-DOPA rules use only `tyrosinase`, `laccase_diphenol`, `aspulvinone_e_synthase` and `asp_melanin_tyrosinase`. So no protein is counted as evidence for both pathways through a shared target.
- `t4hn_reductase` and `t3hn_reductase`: 583 proteins hit both HMMs; their target sets share 0 proteins (8,457 and 2,236); 974 of 11,667 candidate proteins are in neither.
- No protein is a `target` for more than one PKS step (0 of 9,374).

## 5. Step presence by clade

Presence here is the fraction of searched genomes with at least one placed call in the step (an `assigned` row, with the 6 re-annotated genomes mapped through the alias file). Denominator: genomes of the group, from `species.parquet` joined to the searched list. Genomes without proteins are not in any denominator (section 6.1). `hppd` and `hmga` are family present.

<!-- BEGIN phylum_steps -->
| Phylum | Genomes | `thn_synthase` | `hexaketide_pks` | `heptaketide_pks` | `ayg1` | `t4hn_reductase` | `t3hn_reductase` | `scytalone_dehydratase` | `laccase_abr2` | `mco_abr1` | `tyrosinase` | `laccase_diphenol` | `aspulvinone_e_synthase` | `asp_melanin_tyrosinase` | `hppd` | `hmga` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Ascomycota | 19,203 | 3,123 (16.3) | 600 (3.1) | 2,091 (10.9) | 8,524 (44.4) | 7,851 (40.9) | 2,198 (11.4) | 7,406 (38.6) | 3,411 (17.8) | 1,647 (8.6) | 12,643 (65.8) | 0 (0.0) | 49 (0.3) | 42 (0.2) | 16,119 (83.9) | 2,280 (11.9) |
| Basidiomycota | 3,242 | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 1 (0.0) | 0 (0.0) | 0 (0.0) | 1,491 (46.0) | 215 (6.6) | 0 (0.0) | 0 (0.0) | 24 (0.7) | 0 (0.0) |
| Mucoromycota | 292 | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 1 (0.3) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 277 (94.9) | 0 (0.0) |
| Kickxellomycota | 177 | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 136 (76.8) | 0 (0.0) |
| Microsporidia | 133 | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) |
| Mortierellomycota | 100 | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 23 (23.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 95 (95.0) | 0 (0.0) |
| Chytridiomycota | 83 | 0 (0.0) | 0 (0.0) | 0 (0.0) | 1 (1.2) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 22 (26.5) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 77 (92.8) | 0 (0.0) |
| Glomeromycota | 59 | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 24 (40.7) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 49 (83.1) | 0 (0.0) |
| all searched genomes | 23,376 | 3,124 (13.4) | 600 (2.6) | 2,091 (8.9) | 8,525 (36.5) | 7,852 (33.6) | 2,199 (9.4) | 7,408 (31.7) | 3,411 (14.6) | 1,647 (7.0) | 14,219 (60.8) | 215 (0.9) | 49 (0.2) | 42 (0.2) | 16,830 (72.0) | 2,280 (9.8) |
<!-- END phylum_steps -->

Table 3. Genomes with a placed call, by phylum (phyla with 50 or more genomes). Each cell is the count and the percent of the genomes in the row. MEASURED (`tables_relabel/step_presence_by_phylum.tsv`). The 8 phyla listed have 23,289 of the 23,376 searched genomes; the other 87 genomes are in smaller phyla or have no phylum label.

![Figure 3. Step presence by class.](figures/out/fig3_step_presence_by_class.png)

*Percent of searched genomes (23,376; class size in brackets, classes with 25 or more genomes) with a placed call. Blue panels are the 7 placed DHN steps and the 3 placed L-DOPA steps. The grey panel holds the 5 family present steps (`t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`); its numbers are the share of genomes with a protein in the step's target region, and they are not placed calls. `mco_abr1` is drawn without the 254 proteins that also hit the Fet3 HMM (1,647 genomes, 7.0%). This figure is evidence for where each placed step has a call, not for pathway presence: a blank cell is "no placed call", and the placement targets are bounded by the labelled leaves (section 4). Read the Dothideomycetes row with section 4.2: 2,550 genomes have a `thn_synthase` hit row and 5 have a placed `thn_synthase` call (2,558 have a hit row for any of the three PKS HMMs and 15 have a placed call for any of the three PKS steps). Classes with no label (177 genomes) are drawn as "(no label)". [PDF](figures/out/fig3_step_presence_by_class.pdf)*

Counts behind the figure, as genome counts per class, are in `tables_relabel/step_presence_by_class.tsv`.

![Figure 4. Clade-by-step heatmap: percent of searched genomes with a call for each of the 15 melanin steps, by class, in taxonomy order.](figures/out/fig4_clade_step_heatmap_class.png)

*Percent of searched genomes with a call, for each melanin step, by class. Denominators: 23,376 searched genomes; 27 classes with at least 25 searched genomes are shown (22,976 genomes); 43 smaller groups with 400 genomes are not shown, and 177 of those have no class label. 987 genomes in the taxonomy table were not searched and are in no denominator. Rows follow phylum, subphylum and genome count. The column groups (polyketide synthase, chain shortening and so on) follow the module draft `pathway_modules.DRAFT.tsv`. That file is a DRAFT; the owner reviewed part of it on 2026-11-29. **Blue** is a placed call: at least one protein in the target clade of the step's tree; the dot is the median copy number among genomes with the step. **Grey with hatching** is "family present", not a placed call (`t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`); its percent is the share of genomes with a protein in the step's placement target. **A dagger (†)** marks a blue step whose target holds at least 95% of its placed candidate proteins, counted on the tree call before the Fet3 filter: `heptaketide_pks`, `t3hn_reductase`, `mco_abr1` and `laccase_diphenol`. The step stays blue, and the call is close to an HMM hit. `mco_abr1` is drawn without the 254 Fet3 dual-hit proteins (1,664 remain). Leaf-set flag: for `laccase_abr2` the target leaf set is not stable (median Jaccard 0.317, flag below 0.5). The footnotes inside the figure give the bootstrap counts. The 405 shown cells (27 classes by 15 steps) equal `tables_mco_only/step_presence_by_class.tsv` (0 mismatches; checked 2026-11-30). **This figure is evidence for which classes carry each placed step or family hit. It is not evidence that a genome makes DHN or L-DOPA melanin: it shows steps one by one and does not combine them (section 6), the targets are bounded by labelled leaves (section 4), and a blank cell is "no placed call".** [PDF](figures/out/fig4_clade_step_heatmap_class.pdf)*

![Figure 4b (supplementary). The same heatmap with the classes ordered by the genome species tree inside the phylum bands.](figures/out/fig4b_clade_step_heatmap_class_treeorder.png)

*Same data, columns, denominators and legend as Figure 4 (27 classes, 22,976 of 23,376 searched genomes; 43 groups with 400 genomes not shown, 177 of them with no class label). Only the row order differs: inside each phylum band the classes follow their rank on the primary rooted genome tree (`primary_rooted_1613`) instead of genome count. The taxonomy order and the tree order agree for 27 classes with Kendall tau 0.852 (p 5.4e-14; `class_order_stats.txt`); within Ascomycota tau is 0.848 (12 classes), and within Basidiomycota it is 0.056 (9 classes, p 0.92). Of the 24 shown classes with two or more tips in that tree, 13 are monophyletic, so a class is not always one clade of the tree. **This figure is evidence that the pattern of Figure 4 does not depend on the row order. It does not show gains or losses, because it has no tree of the steps.** [PDF](figures/out/fig4b_clade_step_heatmap_class_treeorder.pdf)*

## 6. DHN melanin and L-DOPA melanin per species

Owner request of 2026-11-25. This section reports counts of species and genomes in four classes: DHN only, L-DOPA only, both, neither. It makes no claim about pigment production. All counts are MEASURED from `tables_relabel/`, and all rules are PROPOSED.

### 6.1 The unit: species from the BFD taxonomy

- Species names come from `SPECIES` in `Fungi_BFD_runs/tables/species.parquet`, joined to the searched genomes by locus tag. The names are the BFD names; they were not re-curated.
- **Collapse rule (PROPOSED).** A species is positive for a pathway when at least one of its searched genomes is positive (`any`). Sensitivity: positive only when all its searched genomes are positive (`all`); and species with one searched genome only (no collapse needed).
- Genomes without proteins (987) were not searched. They are not assessed. They are not "neither". They are out of every genome and species denominator. 181 species have no searched genome and are out of the species denominator. A species whose searched genomes are all negative counts as "neither" even when it also has unsearched genomes (`neither` is a statement about searched genomes only).

<!-- BEGIN collapse -->
| Quantity | Value |
|---|---:|
| Genomes in the BFD species table | 24,363 |
| Genomes searched (have proteins); the denominator of every genome count | 23,376 |
| Genomes not searched (no proteins); not assessed, left out of all denominators | 987 |
| Species in the table | 7,568 |
| Species with at least one searched genome; the denominator of every species count | 7,387 |
| Species with no searched genome (not assessed) | 181 |
| Species with one searched genome | 5,545 |
| Species with 2 to 9 searched genomes | 1,609 |
| Species with 10 or more searched genomes | 233 |
| Searched genomes inside those 10-or-more species | 12,677 |
| Median / maximum searched genomes per species | 1 / 1,260 |
| Species whose genomes carry more than one class label / order label | 0 / 0 |
| Searched genomes with no phylum / class / order label | 2 / 177 / 255 |
| Re-annotated genomes among the searched (mapped through the alias file) | 6 |
| Species with most genomes | Saccharomyces cerevisiae 1,260; Candidozyma auris 951; Fusarium oxysporum 811; Pyricularia oryzae 494; Macrophomina phaseolina 466 |
<!-- END collapse -->

Table 4. Genomes per species and genomes not assessed. MEASURED (`tables_relabel/species_collapse.tsv`, `species_most_genomes.tsv`).

**Reading trap: genome counts and species counts differ by design.** 233 species have 10 or more searched genomes and hold 12,677 of the 23,376 genomes. *Saccharomyces cerevisiae* alone has 1,260 genomes. Genome-level counts weigh heavily sequenced species; species-level counts weigh each species once. The two tables below give both. Neither is an estimate of how common a pathway is among fungi.

### 6.2 The presence rule per genome

Rules are built from placed-step calls only. Placed steps are the 7 DHN steps `thn_synthase`, `hexaketide_pks`, `heptaketide_pks`, `t3hn_reductase`, `scytalone_dehydratase`, `laccase_abr2`, `mco_abr1` and the 3 L-DOPA steps `laccase_diphenol`, `aspulvinone_e_synthase`, `asp_melanin_tyrosinase`. `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd` and `hmga` are family present and are not counted. The yaml routes are applied without the family-present steps. The PKS steps count by reaction, with the "any DHN PKS" column. A search-hit level rule is shown once, as a contrast, and is not a placed call. `mco_abr1` is counted without the 254 Fet3 dual-hit proteins.

<!-- BEGIN rules -->
| Rule | Definition | Genomes positive |
|---|---|---:|
| `D_any` | any placed call in any of the 7 placed DHN steps | 10,161 of 23,376 (43.5 %) |
| `D_pks` | any placed call in a DHN PKS step (thn_synthase, hexaketide_pks or heptaketide_pks) (headline) | 5,523 of 23,376 (23.6 %) |
| `D_route` | all placed steps of at least one yaml PKS route (strict; `t4hn_reductase` and `ayg1` not required) | 1,968 of 23,376 (8.4 %) |
| `D_route_ox` | D_route and a placed laccase_abr2 or mco_abr1 | 82 of 23,376 (0.4 %) |
| `D_hit_any` | search-hit level: at least one hit row in any of the 9 DHN steps (not placed) | 11,254 of 23,376 (48.1 %) |
| `L_any` | any placed call in laccase_diphenol, aspulvinone_e_synthase or asp_melanin_tyrosinase | 271 of 23,376 (1.2 %) |
| `L_dopa` | laccase_diphenol placed | 215 of 23,376 (0.9 %) |
| `L_tyr` | tyrosinase family present (target region hit; contrast only, not placed) | 14,219 of 23,376 (60.8 %) |
| `L_nontyr` | laccase_diphenol placed, or both Asp-melanin steps placed (excludes the tyrosinase family) | 250 of 23,376 (1.1 %) |
| `L_route` | complete route: laccase_diphenol, or both Asp-melanin steps (headline; equals `L_nontyr` now) | 250 of 23,376 (1.1 %) |
| `L_hit_any` | search-hit level: at least one hit row in the 4 pigment-forming L-DOPA steps (not placed) | 14,674 of 23,376 (62.8 %) |
| `route_pks_thn` | all placed steps of yaml route pks_thn (thn_synthase, scytalone_dehydratase, t3hn_reductase) | 1,968 of 23,376 (8.4 %) |
| `route_pks_hexaketide` | all placed steps of yaml route pks_hexaketide (hexaketide_pks, scytalone_dehydratase, t3hn_reductase) | 1 of 23,376 (0.0 %) |
| `route_pks_heptaketide` | all placed steps of yaml route pks_heptaketide (heptaketide_pks, scytalone_dehydratase, t3hn_reductase) | 0 of 23,376 (0.0 %) |
<!-- END rules -->

Table 5. Presence rules and the number of searched genomes positive for each. PROPOSED rules, MEASURED counts (`tables_relabel/rule_counts.tsv`). Definitions from the yaml routes of section 2: `D_route` uses the step lists of routes `pks_thn`, `pks_hexaketide`, `pks_heptaketide` (the `scytalone_dehydratase` step is listed twice in the yaml and counted once). `D_pks` is the "any DHN PKS" column: the three PKS genome counts sum to 5,815 and the union is 5,523 genomes (`tables_relabel/pks_union.tsv`). The `L_route` rule is "complete route" for the L-DOPA yaml: one step for `tyrosinase_dopa` and `laccase_exogenous`, two for `asp_melanin`.

**Headline rules (PROPOSED): `D_pks` and `L_route`.** Reason: every yaml DHN route starts with a PKS step, so a genome with no placed PKS is not counted as DHN. The strict rule `D_route` is shown beside it, because it needs all placed enzyme steps of one route. **I chose the headline after seeing that `D_route` is nearly empty outside route (a)** (Table 5: 1,968 genomes for `pks_thn`, 1 for the hexaketide route and 0 for the heptaketide route). That choice is made with hindsight, and the strict result stays in the tables. The headline pair stays `D_pks` and `L_route` (owner decision 2026-11-30). `L_route` has 250 genomes and rests on `laccase_diphenol` (215 genomes) and the two Asp-melanin steps (35 more); it has no `tyrosinase`, which is family present. A contrast with the tyrosinase family counted is in `reports/melanin/tables_mco_only/`.

Why `D_route` is small (MEASURED, `route_gap_placed.tsv` in `docs/superpowers/notes/2026-11-30-melanin-manual-pairs/` of `wt_notes`, from the per-genome table of `build_genome_calls.py` and `relabel_rules.py`; `tables_relabel/route_gap_t3hn.tsv` is a copy of the earlier table that required `t4hn_reductase` and `ayg1` and is not used): 1,219 genomes have `heptaketide_pks` and `scytalone_dehydratase` placed, and 0 of them has a placed `t3hn_reductase`. For the hexaketide route the numbers are 559 and 1. For route (a), 2,713 genomes have `thn_synthase` and `scytalone_dehydratase`, and 1,968 of them also have `t3hn_reductase`. The `t3hn_reductase` target holds 2,187 Sordariomycetes genomes of its 2,199 genomes.

### 6.3 Four classes: species and genomes

<!-- BEGIN sensitivity -->
| Rule pair (DHN / L-DOPA) | Unit | n | DHN only | L-DOPA only | Both | Neither |
|---|---|---:|---:|---:|---:|---:|
| `D_pks` / `L_route` | species, any genome positive | 7,387 | 1,858 | 20 | 0 | 5,509 |
| `D_pks` / `L_route` | species, all genomes positive | 7,387 | 1,807 | 17 | 0 | 5,563 |
| `D_pks` / `L_route` | species with one genome | 5,545 | 1,400 | 12 | 0 | 4,133 |
| `D_pks` / `L_route` | genomes | 23,376 | 5,523 | 250 | 0 | 17,603 |
| `D_any` / `L_any` | species, any genome positive | 7,387 | 2,967 | 19 | 15 | 4,386 |
| `D_any` / `L_any` | species, all genomes positive | 7,387 | 2,891 | 16 | 10 | 4,470 |
| `D_any` / `L_any` | species with one genome | 5,545 | 2,146 | 11 | 8 | 3,380 |
| `D_any` / `L_any` | genomes | 23,376 | 10,139 | 249 | 22 | 12,966 |
| `D_route` / `L_route` | species, any genome positive | 7,387 | 703 | 20 | 0 | 6,664 |
| `D_route` / `L_route` | species, all genomes positive | 7,387 | 661 | 17 | 0 | 6,709 |
| `D_route` / `L_route` | species with one genome | 5,545 | 515 | 12 | 0 | 5,018 |
| `D_route` / `L_route` | genomes | 23,376 | 1,968 | 250 | 0 | 21,158 |
| `D_pks` / `L_nontyr` | species, any genome positive | 7,387 | 1,858 | 20 | 0 | 5,509 |
| `D_pks` / `L_nontyr` | species, all genomes positive | 7,387 | 1,807 | 17 | 0 | 5,563 |
| `D_pks` / `L_nontyr` | species with one genome | 5,545 | 1,400 | 12 | 0 | 4,133 |
| `D_pks` / `L_nontyr` | genomes | 23,376 | 5,523 | 250 | 0 | 17,603 |
| `D_route_ox` / `L_route` | species, any genome positive | 7,387 | 28 | 20 | 0 | 7,339 |
| `D_route_ox` / `L_route` | species, all genomes positive | 7,387 | 22 | 17 | 0 | 7,348 |
| `D_route_ox` / `L_route` | species with one genome | 5,545 | 20 | 12 | 0 | 5,513 |
| `D_route_ox` / `L_route` | genomes | 23,376 | 82 | 250 | 0 | 23,044 |
| `D_hit_any` / `L_hit_any` | species, any genome positive | 7,387 | 105 | 1,610 | 3,124 | 2,548 |
| `D_hit_any` / `L_hit_any` | species, all genomes positive | 7,387 | 116 | 1,634 | 3,048 | 2,589 |
| `D_hit_any` / `L_hit_any` | species with one genome | 5,545 | 86 | 1,263 | 2,258 | 1,938 |
| `D_hit_any` / `L_hit_any` | genomes | 23,376 | 218 | 3,638 | 11,036 | 8,484 |
<!-- END sensitivity -->

Table 6. DHN only, L-DOPA only, both and neither, for six rule pairs and four units. MEASURED (`tables_relabel/sensitivity_four_class.tsv`). Each row sums to its `n`. The first block is the headline.

![Figure 5. The four classes under each rule pair.](figures/out/fig5_rule_sensitivity.png)

*Species level (any genome positive; 7,387 species) and genome level (23,376 searched genomes) for five rule pairs. The pair `D_pks / L_nontyr` is not drawn: it equals the headline pair now. This figure is evidence that the split between the four classes depends on the rule, not that any rule is right. Read the wide rule (any placed step) and the headline against the strict route: the strict rule moves DHN only from 1,858 to 703 species because it needs `scytalone_dehydratase` and `t3hn_reductase` placed. The L-DOPA side is 20 species (headline, strict, strict with oxidase) or 19 (wide), and "both" is 0 except under the wide rule (15). L-DOPA is positive in 250 genomes, and this rests on `laccase_diphenol` (215 genomes) and the two Asp-melanin steps (35 more); `tyrosinase` is family present and is not counted. The search-hit rows are a contrast (3,124 species "both") and not placed calls. [PDF](figures/out/fig5_rule_sensitivity.pdf)*

What the sensitivity shows (counts only):

- **Collapse rule.** Under the headline, `any` and `all` differ by 51 species in DHN only (1,858 and 1,807), by 3 in L-DOPA only (20 and 17), by 0 in both and by 54 in neither (5,509 and 5,563). 5,545 of the 7,387 species have one searched genome, so the collapse matters for 1,842 species.
- **Pathway rule.** "Both" is 0 under the headline, the strict route and `D_route_ox`, and 15 under the wide rule. "DHN only" ranges from 28 (`D_route_ox`) to 2,967 species (wide rule).
- **Search-hit level versus placed level.** The wide placed rule and the search-hit rule now differ by 3,109 species in "both" (15 and 3,124) and by 1,591 in "L-DOPA only" (19 and 1,610). The difference is the tyrosinase family and `t4hn_reductase` and `ayg1`, which are hits here and not placed calls. This is a count comparison; it does not show that the placed calls are right.
- **The 6 re-annotated genomes.** Dropping them changes the headline genome counts from 5,523 / 250 / 0 / 17,603 to 5,523 / 250 / 0 / 17,597 (n 23,370) and the species counts from 5,509 to 5,507 neither (n 7,385; two species, *Blastobotrys sasensis* and *Sugiyamaella casensis*, have only a re-annotated genome). They have no placed call (Table 8), so they fall into "neither" under every placed rule.

#### By clade

Species counts use the headline rules and the `any` collapse. Genome counts use the same rules per genome. Groups with fewer than 20 species (class) or 100 species (order) are in `tables_relabel/four_class_by_*.tsv` and not here.

<!-- BEGIN four_phylum -->
| Phylum | Genomes | Species | Sp. DHN only | Sp. L-DOPA only | Sp. both | Sp. neither | Gen. DHN only | Gen. L-DOPA only | Gen. both | Gen. neither |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Ascomycota | 19,203 | 5,155 | 1,857 | 11 | 0 | 3,287 | 5,522 | 35 | 0 | 13,646 |
| Basidiomycota | 3,242 | 1,655 | 0 | 9 | 0 | 1,646 | 0 | 215 | 0 | 3,027 |
| Kickxellomycota | 177 | 157 | 0 | 0 | 0 | 157 | 0 | 0 | 0 | 177 |
| Mucoromycota | 292 | 118 | 0 | 0 | 0 | 118 | 0 | 0 | 0 | 292 |
| Microsporidia | 133 | 93 | 0 | 0 | 0 | 93 | 0 | 0 | 0 | 133 |
| Chytridiomycota | 83 | 59 | 0 | 0 | 0 | 59 | 0 | 0 | 0 | 83 |
| Mortierellomycota | 100 | 55 | 0 | 0 | 0 | 55 | 0 | 0 | 0 | 100 |
| Glomeromycota | 59 | 31 | 0 | 0 | 0 | 31 | 0 | 0 | 0 | 59 |
| Basidiobolomycota | 18 | 17 | 0 | 0 | 0 | 17 | 0 | 0 | 0 | 18 |
| Zoopagomycota | 11 | 11 | 0 | 0 | 0 | 11 | 0 | 0 | 0 | 11 |
| Neocallimastigomycota | 25 | 9 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 25 |
| Blastocladiomycota | 14 | 9 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 14 |
| Entomophthoromycota | 9 | 8 | 0 | 0 | 0 | 8 | 0 | 0 | 0 | 9 |
| Monoblepharomycota | 3 | 3 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 3 |
| (no label) | 2 | 2 | 1 | 0 | 0 | 1 | 1 | 0 | 0 | 1 |
| Aphelidiomycota | 2 | 2 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 2 |
| Calcarisporiellomycota | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 1 |
| Olpidiomycota | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 1 |
| Rozellomycota | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 1 |
<!-- END four_phylum -->

Table 7a. Four classes by phylum, headline rules. MEASURED (`tables_relabel/four_class_by_phylum.tsv`). "Sp." = species; "Gen." = genomes.

<!-- BEGIN four_class -->
| Class | Phylum | Genomes | Species | Sp. DHN only | Sp. L-DOPA only | Sp. both | Sp. neither | Gen. DHN only | Gen. L-DOPA only | Gen. both | Gen. neither |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Sordariomycetes | Ascomycota | 5,981 | 1,613 | 853 | 0 | 0 | 760 | 2,479 | 0 | 0 | 3,502 |
| Agaricomycetes | Basidiomycota | 1,844 | 1,171 | 0 | 0 | 0 | 1,171 | 0 | 0 | 0 | 1,844 |
| Eurotiomycetes | Ascomycota | 3,201 | 742 | 511 | 11 | 0 | 220 | 2,334 | 35 | 0 | 832 |
| Pichiomycetes | Ascomycota | 2,929 | 666 | 0 | 0 | 0 | 666 | 0 | 0 | 0 | 2,929 |
| Dothideomycetes | Ascomycota | 2,724 | 611 | 15 | 0 | 0 | 596 | 15 | 0 | 0 | 2,709 |
| Lecanoromycetes | Ascomycota | 478 | 406 | 278 | 0 | 0 | 128 | 333 | 0 | 0 | 145 |
| Saccharomycetes | Ascomycota | 2,560 | 366 | 0 | 0 | 0 | 366 | 0 | 0 | 0 | 2,560 |
| Leotiomycetes | Ascomycota | 429 | 236 | 191 | 0 | 0 | 45 | 348 | 0 | 0 | 81 |
| Tremellomycetes | Basidiomycota | 556 | 220 | 0 | 9 | 0 | 211 | 0 | 215 | 0 | 341 |
| Dipodascomycetes | Ascomycota | 393 | 210 | 0 | 0 | 0 | 210 | 0 | 0 | 0 | 393 |
| Kickxellomycetes | Kickxellomycota | 158 | 141 | 0 | 0 | 0 | 141 | 0 | 0 | 0 | 158 |
| (no label) | (mixed) | 177 | 122 | 6 | 0 | 0 | 116 | 10 | 0 | 0 | 167 |
| Pezizomycetes | Ascomycota | 171 | 121 | 0 | 0 | 0 | 121 | 0 | 0 | 0 | 171 |
| Mucoromycetes | Mucoromycota | 273 | 106 | 0 | 0 | 0 | 106 | 0 | 0 | 0 | 273 |
| Microbotryomycetes | Basidiomycota | 318 | 78 | 0 | 0 | 0 | 78 | 0 | 0 | 0 | 318 |
| Chytridiomycetes | Chytridiomycota | 82 | 58 | 0 | 0 | 0 | 58 | 0 | 0 | 0 | 82 |
| Mortierellomycetes | Mortierellomycota | 100 | 55 | 0 | 0 | 0 | 55 | 0 | 0 | 0 | 100 |
| Ustilaginomycetes | Basidiomycota | 133 | 54 | 0 | 0 | 0 | 54 | 0 | 0 | 0 | 133 |
| Exobasidiomycetes | Basidiomycota | 91 | 37 | 0 | 0 | 0 | 37 | 0 | 0 | 0 | 91 |
| Lipomycetes | Ascomycota | 59 | 35 | 0 | 0 | 0 | 35 | 0 | 0 | 0 | 59 |
| Glomeromycetes | Glomeromycota | 59 | 31 | 0 | 0 | 0 | 31 | 0 | 0 | 0 | 59 |
| Orbiliomycetes | Ascomycota | 67 | 30 | 0 | 0 | 0 | 30 | 0 | 0 | 0 | 67 |
| Pucciniomycetes | Basidiomycota | 116 | 28 | 0 | 0 | 0 | 28 | 0 | 0 | 0 | 116 |
| Cystobasidiomycetes | Basidiomycota | 29 | 22 | 0 | 0 | 0 | 22 | 0 | 0 | 0 | 29 |
| Malasseziomycetes | Basidiomycota | 82 | 22 | 0 | 0 | 0 | 22 | 0 | 0 | 0 | 82 |
<!-- END four_class -->

Table 7b. Four classes by class (25 classes with 20 or more species; 7,181 of 7,387 species). The class "(no label)" collects genomes with no class label and mixes phyla. MEASURED (`tables_relabel/four_class_by_class.tsv`). The same table for the wide and strict rules is in `tables_relabel/four_class_by_class.D_any.L_any.tsv` and `.D_route.L_route.tsv`.

<!-- BEGIN four_order -->
| Order | Phylum | Genomes | Species | Sp. DHN only | Sp. L-DOPA only | Sp. both | Sp. neither | Gen. DHN only | Gen. L-DOPA only | Gen. both | Gen. neither |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Hypocreales | Ascomycota | 3,515 | 756 | 13 | 0 | 0 | 743 | 54 | 0 | 0 | 3,461 |
| Eurotiales | Ascomycota | 2,480 | 564 | 414 | 11 | 0 | 139 | 2,100 | 35 | 0 | 345 |
| Serinales | Ascomycota | 2,345 | 475 | 0 | 0 | 0 | 475 | 0 | 0 | 0 | 2,345 |
| Agaricales | Basidiomycota | 818 | 440 | 0 | 0 | 0 | 440 | 0 | 0 | 0 | 818 |
| Boletales | Basidiomycota | 505 | 409 | 0 | 0 | 0 | 409 | 0 | 0 | 0 | 505 |
| Pleosporales | Ascomycota | 1,011 | 277 | 5 | 0 | 0 | 272 | 5 | 0 | 0 | 1,006 |
| Dipodascales | Ascomycota | 393 | 210 | 0 | 0 | 0 | 210 | 0 | 0 | 0 | 393 |
| (no label) | (mixed) | 255 | 190 | 28 | 0 | 0 | 162 | 36 | 0 | 0 | 219 |
| Helotiales | Ascomycota | 368 | 188 | 150 | 0 | 0 | 38 | 302 | 0 | 0 | 66 |
| Saccharomycetales | Ascomycota | 2,230 | 181 | 0 | 0 | 0 | 181 | 0 | 0 | 0 | 2,230 |
| Lecanorales | Ascomycota | 191 | 176 | 158 | 0 | 0 | 18 | 172 | 0 | 0 | 19 |
| Pichiales | Ascomycota | 564 | 173 | 0 | 0 | 0 | 173 | 0 | 0 | 0 | 564 |
| Xylariales | Ascomycota | 256 | 163 | 161 | 0 | 0 | 2 | 253 | 0 | 0 | 3 |
| Sordariales | Ascomycota | 429 | 160 | 157 | 0 | 0 | 3 | 421 | 0 | 0 | 8 |
| Glomerellales | Ascomycota | 566 | 149 | 146 | 0 | 0 | 3 | 553 | 0 | 0 | 13 |
| Kickxellales | Kickxellomycota | 158 | 141 | 0 | 0 | 0 | 141 | 0 | 0 | 0 | 158 |
| Phaffomycetales | Ascomycota | 184 | 128 | 0 | 0 | 0 | 128 | 0 | 0 | 0 | 184 |
| Pezizales | Ascomycota | 171 | 121 | 0 | 0 | 0 | 121 | 0 | 0 | 0 | 171 |
| Polyporales | Basidiomycota | 198 | 118 | 0 | 0 | 0 | 118 | 0 | 0 | 0 | 198 |
| Mycosphaerellales | Ascomycota | 408 | 107 | 5 | 0 | 0 | 102 | 5 | 0 | 0 | 403 |
| Mucorales | Mucoromycota | 273 | 106 | 0 | 0 | 0 | 106 | 0 | 0 | 0 | 273 |
<!-- END four_order -->

Table 7c. Four classes by order (orders with 100 or more species). The order "(no label)" mixes classes and phyla. MEASURED (`tables_relabel/four_class_by_order.tsv`; 35 orders with 50 or more species are in Figure 6).

<!-- BEGIN dominant -->
| Class | Rank | Groups with 90 % or more of their species in the class (species in the class of species in the group) |
|---|---|---|
| DHN only | class | none |
| L-DOPA only | class | none |
| both | class | none |
| neither | class | Agaricomycetes (1,171 of 1,171); Pichiomycetes (666 of 666); Dothideomycetes (596 of 611); Saccharomycetes (366 of 366); Tremellomycetes (211 of 220); Dipodascomycetes (210 of 210); Kickxellomycetes (141 of 141); Pezizomycetes (121 of 121); Mucoromycetes (106 of 106); Microbotryomycetes (78 of 78); Chytridiomycetes (58 of 58); Mortierellomycetes (55 of 55); Ustilaginomycetes (54 of 54); Exobasidiomycetes (37 of 37); Lipomycetes (35 of 35); Glomeromycetes (31 of 31); Orbiliomycetes (30 of 30); Pucciniomycetes (28 of 28); Cystobasidiomycetes (22 of 22); Malasseziomycetes (22 of 22) |
| DHN only | order | Xylariales (161 of 163); Sordariales (157 of 160); Glomerellales (146 of 149); Microascales (81 of 84); Ophiostomatales (78 of 81); Chaetothyriales (78 of 80); Diaporthales (79 of 79); Amphisphaeriales (66 of 67) |
| L-DOPA only | order | none |
| both | order | none |
| neither | order | Hypocreales (743 of 756); Serinales (475 of 475); Agaricales (440 of 440); Boletales (409 of 409); Pleosporales (272 of 277); Dipodascales (210 of 210); Saccharomycetales (181 of 181); Pichiales (173 of 173); Kickxellales (141 of 141); Phaffomycetales (128 of 128); Pezizales (121 of 121); Polyporales (118 of 118); Mycosphaerellales (102 of 107); Mucorales (106 of 106); Tremellales (85 of 94); Onygenales (78 of 78); Russulales (76 of 76); Trichosporonales (70 of 70); Mortierellales (55 of 55); Cladosporiales (54 of 55); Botryosphaeriales (49 of 50); Ustilaginales (50 of 50) |
<!-- END dominant -->

Table 7d. Groups in which 90 % or more of the species fall in one class (classes with 20 or more species, orders with 50 or more; groups with no label left out). MEASURED (block `dominant` of `make_report_tables.py`, from `tables_relabel/four_class_by_class.tsv` and `four_class_by_order.tsv`; orders with 50 or more species are used here, Table 7c shows 100 or more). No class reaches 90 % in "DHN only", "L-DOPA only" or "both", and no order reaches it in "L-DOPA only" or "both". 8 orders reach 90 % in "DHN only": Xylariales (161 of 163); Sordariales (157 of 160); Glomerellales (146 of 149); Microascales (81 of 84); Ophiostomatales (78 of 81); Chaetothyriales (78 of 80); Diaporthales (79 of 79); Amphisphaeriales (66 of 67). The largest "DHN only" share among classes is Leotiomycetes, 80.9 % of species (191 of 236); among orders it is Diaporthales, 100.0 % (79 of 79).

![Figure 6. Four classes per species, by class and by order.](figures/out/fig6_four_class_by_clade.png)

*Percent of species in each class, headline rules, `any` collapse; the number in brackets is the species count of the group. This figure is evidence that the four classes are lineage-structured under these rules; it does not show why. Read it with Figure 5: under the strict route rule the blue segments shrink, and under the wide rule they grow. The green segment ("both") is empty under the headline rules (0 species and 0 genomes). Groups with few species have coarse percentages (an order with 50 species moves 2 points per species). Numbers in the bars are percent; segments under 8 % are not labelled. [PDF](figures/out/fig6_four_class_by_clade.pdf)*

Counts that stand out (MEASURED; counts only, no biological reading):

- Under the headline rules, DHN only is positive in 6 of the 25 classes of Table 7b: Sordariomycetes (853 of 1,613 species), Eurotiomycetes (511 of 742), Dothideomycetes (15 of 611), Lecanoromycetes (278 of 406), Leotiomycetes (191 of 236), (no label) (6 of 122). It is 0 in the other 19 classes. This counts species; the class "(no label)" mixes phyla.
- "L-DOPA only" is positive in Eurotiomycetes (11 of 742 species) and Tremellomycetes (9 of 220 species), and is 0 in the other 23 classes of Table 7b. "Both" is 0 species and 0 genomes in every class and every order under the headline rules (0 and 0 in the classes of Table 7b). Under the wide rule (`D_any` / `L_any`, `tables_relabel/four_class_by_class.D_any.L_any.tsv`) "both" is positive in Eurotiomycetes (15 of 742 species) and 0 in every other class of Table 7b.
- "Neither" holds every species of 18 of the 25 classes of Table 7b. The five largest are Agaricomycetes (1,171 of 1,171), Pichiomycetes (666 of 666), Saccharomycetes (366 of 366), Dipodascomycetes (210 of 210), Kickxellomycetes (141 of 141). Classes with 90 % or more in "neither" are listed in Table 7d.
- Basidiomycota: 9 of 1,655 species are L-DOPA only and 0 are DHN only (Table 7a). No Basidiomycota genome has a placed PKS call (0 of 3,242 genomes for `thn_synthase`, `hexaketide_pks` and `heptaketide_pks`; Table 3).

### 6.4 The six re-annotated genomes

<!-- BEGIN reannot -->
| Locus tag (table) | Species | Class | Steps with a placed call | `D_pks` | `L_route` |
|---|---|---|---|---:|---:|
| FE750E90 | Arxiozyma pintolopesii | Saccharomycetes | none | 0 | 0 |
| F3547434 | Arxiozyma pintolopesii | Saccharomycetes | none | 0 | 0 |
| F8B45790 | Blastobotrys sasensis | Dipodascomycetes | none | 0 | 0 |
| FE41F6C9 | Fusarium oxysporum | Sordariomycetes | none | 0 | 0 |
| FF465DA3 | Saccharomyces cerevisiae | Saccharomycetes | none | 0 | 0 |
| F6D07108 | Sugiyamaella casensis | Dipodascomycetes | none | 0 | 0 |
<!-- END reannot -->

Table 8. The six genomes whose protein ids changed prefix. MEASURED (`tables_relabel/reannotated_5_genomes.tsv`, 6 rows). The sixth genome, F3547434 (*Arxiozyma pintolopesii*, alias prefix F201F649), has no placed call and no hit row (`reannotated_5_hit_rows.tsv`, all 0). No step has a placed call. Among the melanin steps, FE41F6C9 (*Fusarium oxysporum*) has hit rows for `ayg1`, `tyrosinase` and `hppd`, and F8B45790 and F6D07108 have a hit row for `hppd` (`tables_relabel/reannotated_5_hit_rows.tsv`). These proteins were not placed (the protein file for the new prefix is missing), so no placed call exists. FE750E90 and FF465DA3 have no melanin hit row. *Fusarium oxysporum* has 811 searched genomes, so the species call does not depend on this genome.

### 6.5 What this comparison does not show

- It does not show pigment production or that a pathway is intact. A placed call is "a protein in a tree region". The strict route rule needs 3 steps placed (one PKS step, `scytalone_dehydratase` and `t3hn_reductase`); the headline needs one PKS placed.
- `tyrosinase` is family present and is not counted. L-DOPA only = 20 species under the headline rule.
- It does not show absence. "Neither" is "no placed call under the PROPOSED rule" in genomes that were searched. The cutoffs are PROVISIONAL, and the targets are bounded by labelled leaves.
- Gain and loss for this comparison is in the separate gain and loss job (section 7).

## 7. Gain and loss

::: {.callout-important}
## Limits of this section

- Only placed steps are modelled. `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd` and `hmga` are "family present" and are excluded. The three remaining L-DOPA steps are not modelled, because fewer than 5 genus tips have them present (`laccase_diphenol` 1, `asp_melanin_tyrosinase` 0, `aspulvinone_e_synthase` 0). So only the DHN set is modelled. The 5-tip rule is PROPOSED.
- The `mco_abr1` call is close to a search hit: the placed target holds all 1,918 candidates before the Fet3 removal and 1,664 after it. For this step a "loss" is an absent call. `mco_abr1` is modelled without the 254 proteins that also hit the Fet3 HMM (owner ruling 2026-11-29; record file in `results/gainloss/melanin_dhn_v2/`). `laccase_abr2` carries a leaf-set flag (median Jaccard 0.317).
- PKS calls carry the label "sampling not yet adequate" and an NNI-only bootstrap. `heptaketide_pks` is the Alb1/AlbA/`wA` clade.
- `hmga` and `tyrosinase` were modelled before they were set to "family present" (`results/gainloss/melanin_ldopa/`). Those rows are not interpreted here.
- DHN and L-DOPA are modelled separately. 1,609 genus tips with data. Method as in the carotenoid report (6g, 6h); ARD beat ER for all 7 modelled steps, so gain counts depend heavily on the model (for example `hexaketide_pks`: 0 gains under ARD, 24 under ER). Commands and jobs: `results/gainloss/<set>/RUN.md`; note `docs/superpowers/notes/2026-11-25-gainloss-melanin-myco.md`.
:::

### DHN melanin

| Step | Gains | Losses | Uncertain |
|---|---:|---:|---:|
| `thn_synthase` | 6 | 36 | 25 |
| `hexaketide_pks` | 0 | 43 | 143 |
| `heptaketide_pks` | 2 | 0 | 3 |
| `t3hn_reductase` | 0 | 18 | 19 |
| `scytalone_dehydratase` | 16 | 44 | 30 |
| `laccase_abr2` | 7 | 39 | 458 |
| `mco_abr1` | 1 | 45 | 106 |

**No co-event test has q below 0.05 against the prevalence-matched null (0 of 84; smallest q 0.866).** The five earlier results all involved `t4hn_reductase`, which is not modelled now (family present, target region in 48 of 100 bootstrap trees); they are not results of this set. The BH q is over 84 tests. Co-loss of `hexaketide_pks` with `mco_abr1` is 8 branches against a null mean of 1.91 (q 0.866) and of `laccase_abr2` with `mco_abr1` 5 against 0.92 (q 0.866); neither is significant. Under the tree-blind permutation test (10,000 permutations, BH q over 84 tests) four pairs have q below 0.05: co-loss of `thn_synthase` with `t3hn_reductase` (4 branches, q 0.0026) and with `scytalone_dehydratase` (13, q 0.0026), co-loss of `hexaketide_pks` with `scytalone_dehydratase` (7, q 0.0051) and co-gain of `scytalone_dehydratase` with `mco_abr1` (1, q 0.047). None of them has q below 0.05 under the matched null (q 1.000, 0.866, 0.866 and 0.233). The permutation test ignores the tree-aware null; read the matched null.

"Any DHN PKS" is present in 402 of 1,609 tips (7 gains, 41 losses; unchanged). The two co-losses it had (with `t4hn_reductase` and `ayg1`) are gone with those steps. Matched null over 40 tests: 0 with q below 0.05 (smallest q 0.107). Permutation test (40 tests): co-loss with `scytalone_dehydratase` 15 (q 0.0032), `laccase_abr2` 6 (q 0.0032), `mco_abr1` 6 (q 0.010), `t3hn_reductase` 4 (q 0.030). `heptaketide_pks` (9 present tips) shares no event (no test of the 7-step matched null has q below 0.05). Pagel was not run (owner decision 2026-11-30).

![Figure 7. Gain and loss counts per DHN step. This figure is evidence for how model choice and tip-edge losses drive the counts.](figures/out/gl_melanin_dhn_v2_counts.png)

![Figure 8. DHN co-events against the prevalence-matched null. This figure is evidence that no pair of the 7 placed steps exceeds the null after BH correction (0 of 84 tests with q below 0.05). It is not evidence of a mechanism.](figures/out/gl_melanin_dhn_v2_coevents_null_matched.png)

### L-DOPA melanin

No L-DOPA step is modelled: `tyrosinase` is family present, and the three placed L-DOPA steps have 1, 0 and 0 present genus tips (fewer than 5). The earlier tyrosinase run (1,146 present tips, 14 gains, 47 losses, 68 uncertain) is kept in `results/gainloss/melanin_ldopa/` and is not interpreted. The species comparison for L-DOPA is in section 6.

### Negative results and not done

- No heptaketide co-event and no matched-null co-event (0 of 84). Pagel was not run for the 7-step set (owner decision 2026-11-30).
- The as-specified null of the any-PKS run was stopped at 500 of 2,000 replicates; only its matched null is complete.
- The co-loss signal of `t4hn_reductase` is gone as a result for this report (the step is family present). The BUSCO check of 2026-11-29 (`2026-11-29-t4hn-busco-check.md`) found that its co-loss with thn_synthase, ayg1 and mco_abr1 survives a BUSCO 90 filter and that with laccase_abr2 does not (matched null, N = 2,000); that result belongs to the family-present step and is not repeated here. Not done: a larger N for the DHN null; the effect of PKS sampling on these counts.

## 8. Owner decisions

All apply and keep the PROVISIONAL stamp. Source: `docs/superpowers/notes/2026-11-24-owner-decisions-melanin-myco.md` (quotes verbatim). Items of the mycosporine pathway are left out.

| Date | Item | Owner's words | Applied as |
|---|---|---|---|
| 2026-11-23 | Step 2 decisions 3 to 9 | "accept 3-9 as listed" | PKS rule values kept, joint PKS tree; t4hn and t3hn rule values kept, one SDR tree; tyrosinase cutoff 63.6 kept; no lowering; decoys added for `ayg1`, `scytalone_dehydratase`, `hmga` |
| 2026-11-23 | Decoys for `hppd` and `aspulvinone_e_synthase` | "add decoys if you can identify them" | 28 decoys fetched from UniProt for five steps |
| 2026-11-24 | Step 5 order | "step 5 with PKS tree ... fix tables makes sense if they are needed" | PKS joint tree; genome prefix fix in our copy only (alias file) |
| 2026-11-24 | `heptaketide_pks` and wA | "can report wA as unresolved but need more details on how to rescure this information as it is still a valid gene to include"; then "wA - yes per-step decoys" | per-step decoys in the joint tree; wA reported unresolved. The owner did not answer the question of step definition (by reaction or by pathway role); the yaml definition (by reaction) stays |
| 2026-11-24 | PKS outgroup | "leave it as no outgroup with note to return to this" | no outgroup; separate investigation later |
| 2026-11-24 | PKS rerun | "yes do this with identity 0.8 and bootstrap of the tree if we believe we have a good sampling" | rerun at identity 0.8 with bootstrap |
| 2026-11-24 | `scytalone_dehydratase` | "drop cfoI leaf and rerun. can you regen the tree?" | leaf A0A2I2F2K6 dropped after seeing the tree; tree regenerated |
| 2026-11-24 | `hmga` | "keep as is" | placed; read as "family present" |
| 2026-11-24 | Target rule, 2 or more references | "accept largest side-rule or steps with 2 or more references" | largest-side rule accepted as PROVISIONAL |
| 2026-11-24 | `tyrosinase` and `hppd` | "yes address this with high rep cap" | rerun with a high representative cap |
| 2026-11-25 | PKS tree support | (decision 2 of the 2026-11-25 list; no quote in the note) | NNI-only bootstrap accepted for now; stated in the opening callout |
| 2026-11-25 | `heptaketide_pks` headline | (decision 3) | per-step decoy rule; wording "the Alb1/AlbA/wA clade", with the union-rule result (no target) and the unresolved wA placement beside it |
| 2026-11-25 | `scytalone_dehydratase` v2 | (decision 4) | accepted as PROVISIONAL with the hindsight disclosure |
| 2026-11-25 | `hppd` | (decision 6) | "family present", not a placed step |
| 2026-11-25 | epa-ng | (decision 7) | keep all placements for steps with few distinct sequences; the `_allplace` rows are used |
| 2026-11-25 | `tyrosinase` representative cap | (decision 8) | stays at 1,000 |
| 2026-11-25 | PKS steps | (decision 9) | defined by reaction, plus an "any DHN PKS" column |
| 2026-11-25 | PKS sampling label | (decision 10) | "not yet adequate" accepted and stated; no identity-0.9 rerun |
| 2026-11-25 | BFD re-annotation message | (decision 11) | written as a note by the owner (`Fungi_BFD_runs/docs/NOTE_reannotated_genome_prefixes_2026-11-25.md`, not committed there) |
| 2026-11-25 | Report layout | (decision 12) | DHN and L-DOPA melanin in one report; mycosporine separate |
| 2026-11-25 | Per-species comparison | owner request to the report agent | section 6 (rules PROPOSED, not owner-approved) |

Decisions 2 to 4, 6 to 12 of 2026-11-25 are summarised from the notes' list; the notes give the owner's decisions without verbatim quotes.

**Open (not decided).** (1) Step definition for `heptaketide_pks` by reaction or by pathway role. (2) BFD data fix for the 6 re-annotated genomes (the BFD owner's call). (3) The identity rule for clustering (lowest identity giving at least 100 clusters) is a choice of the step-5 agent. (4) Merge of PR #22 (the owner). (5) PKS outgroup definition (separate investigation).

## 9. Negative and unresolved results

- **No target for `heptaketide_pks` under the union decoy rule.** wA scores above the heptaketide cutoff (3,904.0 against 3,656.7) and sits inside the smallest clade of Alb1 and AlbA.
- **The strict route rule finds 1 genome for the hexaketide route and 0 for the heptaketide route** (section 6.2). The cause is the `t3hn_reductase` step, not the PKS steps.
- **`scytalone_dehydratase` first run stopped** (4 references, 8 named members; the references did not form a clade free of a named member; exit 3). The v2 run is selection with hindsight.
- **`atp_grasp_ligase`, `omt`**: mycosporine steps, see the mycosporine report.
- **`hmga` placed with no information**: one archaeal outgroup, all 2,313 candidates target.
- **`hppd` split was an artefact of the 300-representative tree**: 14,212 of 14,216 other-side calls moved to target with 662 representatives.
- **PKS sampling not adequate** (C4: 200 of 8,842, 2.3 %). Rarefaction showed 0 target/non-target changes in 6 subsets, which is expected from the rule and is not independent evidence of topology stability.
- **Standard bootstrap did not finish in a useful time** (4.1 and 4.7 h per replicate; 4 of 6 started tasks cancelled at 1 h 45 min).
- **The node joining the four PKS references has low support** (FBP 66).
- **Step 4 projection**: observed rows were 1.07 times the projection from a 200-genome pilot overall, with `asp_melanin_tyrosinase` 1.63 and `aspulvinone_e_synthase` 0 projected against 168 observed (MEASURED).
- **`laccase_diphenol_v2` default epa-ng setting**: 204 of 402 unassigned; an artefact of the 7-placement cap, repaired by all placements.
- **Disjoint classes under one rule pair**: the species-level "both" class is zero under `D_pks / L_nontyr`, because no species has both a PKS placed call and a placed `laccase_diphenol` or Asp-melanin pair (0 of 7,387). This is a count, not a test of independence.

## 10. What would change this, and what was not done

**What would change the conclusions.**

- A known-ortholog test set for each step. If a step's known members fall outside its target, the target boundary is wrong. If non-members fall inside, the call is too wide.
- More labelled leaves for `tyrosinase` and `hppd`. A target that separates tyrosinase from other family members would change `L_route` from "family present" to a step call. Decisive test: add reviewed tyrosinase-family members of known other function (for example hemocyanin-like and catechol oxidase) as outgroups; if the target shrinks by thousands of proteins, the L-DOPA columns of Table 6 shrink with it.
- A defined PKS outgroup (a separate investigation). Until then no statement about the order of divergence of the three PKS clades is supported.
- A standard (non-NNI) bootstrap, or identity 0.9. If standard replicates separate Alb1 and AlbA from wA more often than 2 of 100, the heptaketide union-rule result would change.
- A different step definition for the PKS steps (by pathway role). It would change which genomes count under `D_route`.

**Not done here.**

- Gain and loss for the DHN versus L-DOPA species comparison (section 7 models each pathway separately; no cross-pathway event test).
- PKS outgroup; resolution of wA; a hand check of the 157 + 118 unassigned PKS proteins.
- Ortholog naming of any candidate. No literature check of any labelled leaf. No bench test.
- The 45 other genomes whose protein file was rewritten with the same locus tag (the protein count differs between the carotenoid and melanin searches for 50 genomes: the 5 above and 45 more), and the 47 files newer than the genome table with an unchanged prefix, were not re-checked. Whether the 45 equal the 47 was not checked.
- No BUSCO filter. The carotenoid pipeline measured that a BUSCO filter of 90 removes whole lineages (MEASURED 2026-11-22: Saccharomycetes 2,560 genomes to 0, Pichiomycetes 2,929 to 2; `fig_presence_heatmap.py` docstring). It is not applied here; not re-measured for these pathways.
- No standard bootstrap for the PKS tree; no bootstrap for the 0.7 PKS tree. No second seed or tree for any non-PKS step. No tyrosinase tree above 1,000 representatives (the 1,000-representative tree covers 48.3 % of domains by cluster).
- Mycosporine (separate report).
- A test of the species collapse rule beyond `any`, `all` and single-genome species; no taxonomy re-curation of the BFD species names; no phylogenetic weighting.

## 11. Methods, tools, versions and files

All `results/` files are git-ignored. This report reads them by path (read only):

- `DeltaGain_Fungi_wt_melanin/analysis/pathway_census/results/`: `search/melanin_myco_full/` (`summary.txt`, `searched.chunk*.tsv`, `candidates.chunk*.PROVISIONAL.tsv.zst`), `step3/melanin_myco/min_scores.combined.omt100.6.PROVISIONAL.tsv`, `step5/melanin_dhn/pks_joint_id0.8/` (`assigned.*.PROVISIONAL.tsv`, `joint_report/calls_per_step.tsv`), `step5/other_steps_summary.tsv`, `.v2.tsv`, `.allplace.tsv`.
- `DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/melanin_dhn/` and `melanin_ldopa/` (`assigned.PROVISIONAL.tsv` of each run listed in `reports/melanin/bin/steps.tsv`).
- `Fungi_BFD_runs/tables/species.parquet` (taxonomy and species names), `analysis/pathway_census/prefix_aliases.tsv`.

| Item | File |
|---|---|
| Per-genome calls and rules | `reports/melanin/bin/build_genome_calls.py`, `reports/melanin/bin/steps.tsv` |
| Summary tables | `reports/melanin/bin/relabel_rules.py` (rule columns from placed steps) then `reports/melanin/bin/summarise_calls.py` -> `reports/melanin/tables_relabel/*.tsv` (current). `reports/melanin/tables/` holds the earlier tables (before the stability-rule labels); `tables_mco_only/` holds the earlier rules with the Fet3 filter |
| Generated tables of this file | `reports/melanin/bin/make_report_tables.py` (fills the blocks between `<!-- BEGIN ... -->` markers) |
| Figures | `reports/melanin/figures/bin/fig_melanin.py` -> `reports/melanin/figures/out/` |
| One command | `reports/melanin/bin/run_tables.sh` (set `OUT` to a scratch folder) |
| Tool versions | Python 3.12 (`/usr/bin/python3.12`), pandas, duckdb 1.5.5, matplotlib; hmmer 3.4, mafft 7.505, raxml-ng 2.0.4, epa-ng 0.3.8, mmseqs2 17-b804f, clipkit 1.3.0 (step 5 notes) |
| Notes used | `docs/superpowers/notes/2026-11-23-melanin-mycosporine-step2.md`, `2026-11-24-melanin-myco-step4-results.md`, `-step5-other-steps.md`, `-pks-placement.md`, `2026-11-24-wA-heptaketide-options.md`, `2026-11-25-epa-all-placements.md`, `2026-11-24-genome-prefix-mismatch.md`, `2026-11-24-owner-decisions-melanin-myco.md` |

Regenerate (run from `analysis/pathway_census`): `OUT=<scratch dir> reports/melanin/bin/run_tables.sh`.

The `mycosporine` and `carotenoid` reports are separate pages.
