# Pigment, antioxidant and metal pathways in 23,376 fungal genomes: synthesis (2026-12-05)

::: {.callout-important}
## Read this first

- **Scope.** This report joins four census analyses on one genome set: DHN and L-DOPA melanin, ROS, metals, and the laccase-family follow-up. It adds a BUSCO check and a focused multicopper-oxidase (MCO) tree. All evidence is sequence and tree evidence. Nothing was tested at the bench. No step shows enzyme function.
- **Three states of a step.** *Placed* means a protein sits in a tree region (the target) bounded by labelled reference leaves. *Family present* means a hit only, with no separation of lineages; it is not used in gain and loss. *Absent* means no placed call. An absent call is not a loss.
- **Trees matter.** Most placed calls depend on the tree they were placed on. Section 4 gives the cases where this changes the answer.
- **No single laccase count.** Three placements give three different numbers (section 4). Do not quote one as the laccase count.
- **L-DOPA counts.** They describe *Cryptococcus* only until Agaricomycete references are added (section 7).
- **Null tests.** The *matched null* is the co-event test used for claims (section 10). The *permutation test* is tree-blind and is not used for claims.
- **Models.** Gain and loss were fitted with two models: ARD (asymmetric rates) and ER (equal rates). Gain counts depend on the model. Loss counts are more stable. Method and limits are in section 10.
- **Status.** All results are PROVISIONAL. All numbers are MEASURED from the named result files unless marked UNVERIFIED.
:::

## 1. What we learned

Four results are firm enough to carry forward. The clade pattern is the most stable. DHN PKS calls are mostly Ascomycota. Laccase-family targets are mostly Agaricomycetes. Fusarinine siderophore calls are Ascomycota only, and coprinoferrin calls are Agaricomycetes only; no genome has both. The NOX steps are mostly Pezizomycotina (Ascomycota).

Two comparisons are not yet possible. The DHN and L-DOPA routes cannot be compared, because `tyrosinase` is family present, and the only placed L-DOPA laccase step (`laccase_diphenol`) sees only *Cryptococcus*. Gain counts depend on the model, so evidence for ancient gains is weak.

Two ROS co-loss pairs pass the matched null after correction. No DHN pair (0 of 84) and no metal pair (0 of 60) passes it. None of these results shows a functional link.

Short list of the main numbers, each with its denominator:

- **DHN melanin.** `thn_synthase` is placed in 3,124 of 23,376 genomes (13.4%); `heptaketide_pks` in 2,091 (8.9%); `hexaketide_pks` in 600 (2.6%). (3.1)
- **L-DOPA melanin.** `laccase_diphenol` is placed in 215 genomes, all *Cryptococcus*. With Asp-melanin genomes, the route is positive in 250. Under the placed-step rule, 20 of 7,387 species are L-DOPA only; the earlier headline is withdrawn (3.2, section 4).
- **Laccase family.** 18,676 target proteins in 1,657 genomes after the owner's non-target ruling for Chytridiomycetes and Mortierellomycetes (2026-12-05; 18,711 before it), 18,670 of them Agaricomycete. This is a family-level target, not a melanin call. (3.3)
- **ROS.** `sod_cuzn` placed in 21,172 genomes (90.6%) at the working floor; `nox_a` in 11,919 (51.0%); `nox_b` in 8,848 (37.9%). (3.5)
- **Metals.** `ccs1` placed in 19,444 genomes (83.2%); `nrps_fusarinine_type` in 8,068 (34.5%); `nrps_coprinoferrin_type` in 674 (2.9%). (3.6)

## 2. Hypotheses: what held and what did not

Status key: **supported** (holds under the tests run), **revised** (the original statement was wrong or too wide), **rejected** (the data contradict it), **open** (the data do not decide it), **owner ruling** (decided by the owner, not by data).

| # | Hypothesis | Status | Decided in |
|---|---|---|---|
| H1 | `laccase_diphenol` finds the L-DOPA laccases of most fungi. | **rejected** for current references | 3.2 |
| H2 | The earlier L-DOPA-only species headline (section 4) is correct. | **revised** (counted `tyrosinase` as placed) | 4 |
| H3 | Agaricomycete laccase-like proteins form one clade. | **supported** as a target region; **weak** as an exact clade | 3.3 |
| H4 | The Chytridiomycetes and Mortierellomycetes targets are laccases. | **open**; the Mortierellomycetes T1 test is negative | 3.4 |
| H5 | The 16 Mortierellomycetes target proteins are laccases. | **not supported**: 0 of 16 have the T1 motif in full-length sequence (`chy_mort_laccase_test.tsv`, checked 2026-12-05) | 3.4 |
| H6 | The `t4hn_reductase` co-loss is not a BUSCO artefact. | **supported** for three of four partners, with limits | 3.7 |
| H7 | NOX steps co-lose more than chance. | **supported** against the matched null; not a functional result | 3.5 |
| H8 | `sod_cuzn` gains can be placed on this tree. | **rejected**: 0 gains under either model | 3.5 |
| H9 | Heptaketide PKS (Alb1/AlbA/wA) is one resolvable clade. | **not supported** under the union decoy rule | 3.1 |
| H10 | Fusarinine and coprinoferrin calls occur in the same genomes. | **rejected**: 0 genomes have both | 3.6 |
| H11 | The 254 dual Fet3/ABR1 proteins are MCO-ABR1 type. | **owner ruling** (2026-11-29): removed from `mco_abr1` | 4 |
| H12 | Gain counts are a fixed property of the tree. | **rejected**: gain counts depend on the model | 3.1, 3.5, 3.6 |

## 3. Pathway by pathway

### 3.1 DHN melanin

- **Placed calls.** `thn_synthase` 3,124 genomes (13.4%); `heptaketide_pks` 2,091 (8.9%); `hexaketide_pks` 600 (2.6%). `t4hn_reductase` is family present; its target region is in 48 of 100 bootstrap trees, below the rule. `ayg1` is family present for another reason: its target holds 267 of 283 leaves (94.4%).
- **Rules.** The three rules differ in what counts as DHN-positive. The table gives the species counts. Genome counts under the PKS rules: `D_pks` (any placed PKS step) 5,523 genomes (23.6%); `D_any` (any of the seven placed DHN steps) 10,161 (43.5%); `D_route` (all steps of one PKS route, strict) 1,968 (8.4%).

| Rule | What counts | DHN-only species (of 7,387) | L-DOPA-only species |
|---|---|---:|---:|
| Placed-step rule (headline) | placed DHN PKS step; placed L-DOPA route | 1,858 | 20 |
| Strict | only the steps the yaml route names | 703 | 20 |
| Wide | any placed step | 2,967 | 19 |

- **Strict route counts.** Few genomes carry the full set of steps of one route. 1,219 genomes have `heptaketide_pks` and `scytalone_dehydratase`, but none has a placed `t3hn_reductase`. So the strict rule finds 1 genome for the hexaketide route and 0 for the heptaketide route. The cause is `t3hn_reductase`, not the PKS steps (melanin report 6.2).
- **Gain and loss** (placed steps; ARD model, which has the lower AIC for all seven modelled steps in the melanin report). `thn_synthase` 6 gains and 36 losses; `hexaketide_pks` 0 and 43; `heptaketide_pks` 2 and 0; `t3hn_reductase` 0 and 18; `scytalone_dehydratase` 16 and 44; `laccase_abr2` 7 and 39 (458 uncertain; melanin placement); `mco_abr1` 1 and 45. No co-event passes the matched null (0 of 84 tests, smallest q 0.866). The permutation test gives some co-loss pairs q below 0.05 (for example `scytalone_dehydratase` with any-PKS-DHN, q 0.0032); it is tree-blind and is not used for claims.
- **Heptaketide PKS.** Alb1, AlbA and wA cannot be separated under the union decoy rule. wA scores above the cutoff (3,904.0 against 3,656.7) and sits inside the smallest Alb1/AlbA clade. The clade is separated in 2 of 100 bootstrap trees. The headline uses the per-step rule (22 leaves, 2,091 genomes). The wA placement is unresolved.
- **Sampling.** The PKS sampling check is labelled "not yet adequate" (200 of 8,842, 2.3%). The PKS tree has NNI-only bootstrap and no outgroup. The support of the node joining the four PKS references is 66.
- **Dothideomycetes.** 2,550 Dothideomycetes genomes have a `thn_synthase` hit row, and 5 have a placed call (melanin report, section 4.2).

### 3.2 L-DOPA melanin

- **Placed calls.** `laccase_diphenol` 215 genomes, all *Cryptococcus* (402 candidate proteins). Asp-melanin steps add 35 genomes. Total 250. `laccase_diphenol` is an L-DOPA step. It is also counted among the seven metal steps in 3.6, because the metals report places it on the MCO tree with the other MCO steps. The two reports use the same calls.
- **Why it is small.** Its three references are all *Cryptococcus*. The Agaricomycete laccases that the broader search finds are not called by this step. The question of whether L-DOPA melanin is common in Basidiomycota is open. It is not answered as "rare".
- **Tyrosinase and HPPD.** `tyrosinase` is family present: its target holds 1,007 of 1,010 tree leaves, so it does not separate tyrosinases from the family. The 14,219-genome count (60.8%) is a family-present count. `hppd` (pyomelanin route) and `hmga` (tyrosine degradation) are also L-DOPA-side steps and family present.
- **Species.** L-DOPA only: 20 species (strict and placed-step rules), 19 (wide rule). The DHN count depends more on the rule (table in 3.1).

### 3.3 Laccase family

- **Search.** Run 2 uses 15 references: 10 Agaricomycete and 2 Russulales laccases (the target-defining set), and 3 *Cryptococcus* laccases (non-target leaves, covered by `laccase_diphenol`). 76,518 candidates in 18,635 genomes; cutoff 348.6 (lowest leave-one-out score, P56193 held out). Highest decoy score 339.0 (margin 9.6 bits). Decoys: Fet3, ascorbate oxidase, Abr1, gedJ, phlC and ceruloplasmin. No decoy reaches the cutoff.
- **Placement.** 18,676 target proteins in 1,657 genomes after the 2026-12-05 owner ruling (18,711 before). Agaricomycetes 18,670 in 1,654 of 1,844 searched genomes; Geminibasidiomycetes 2; Tremellomycetes 1; 3 with no class assigned (1 genome). Chytridiomycetes (19 proteins, 12 genomes) and Mortierellomycetes (16 proteins, 10 genomes) are now non-target. No target protein is in Sordariomycetes, Dothideomycetes, Eurotiomycetes, Leotiomycetes, Pichiomycetes or Saccharomycetes.
- **Stability.** (a) 123 of 318 leaves (38.7%); (b) target in 98 of 100 bootstrap trees; (c) 0 of the 18,711 pre-ruling target proteins are in another step's target. All three pass.
- **Two exact-set values, resolved.** The best tree's 123-leaf split is present in 76 of 100 bootstrap trees (`bootstrap_regions.py`). The target rule, applied to each bootstrap tree, gives exactly the same 123 leaves in 57 of 100 (`tables/term_b.json`). The two numbers answer different questions: the first counts the split, the second counts the rule's output on each tree. 911 target proteins sit on the 123-leaf side outside the 104-leaf refs-MRCA clade (`tables/target_by_tree_region.tsv`).
- **Composition.** Mostly Agaricales (774 of 818 genomes with a target protein), Boletales (443 of 505), Polyporales (170 of 198), Russulales (83 of 92).
- **Reference quality.** Most Agaricomycete references carry ECO:0000250 (by similarity) only. Experimental codes appear on three entries. The references note says no reference is tied to melanin (`docs/superpowers/notes/2026-12-02-laccase-family-references.md`). Two Russulales references are unreviewed and one cites its paper by title only. Boletales has no reference. A hit is a laccase-family hit, not a melanin call.

### 3.4 Chytridiomycetes and Mortierellomycetes

- **Which proteins.** The HMM classifier calls 42 Chytridiomycetes and 22 Mortierellomycetes proteins laccase-like. Of these, 19 and 16 are in the Run 2 target. The other 23 Chytridiomycetes lie on the other side of the tree. Of the 22 Mortierellomycetes, 6 are not in the target; the focused tree puts 5 of them inside the clade of the 16 targets. Sequence tests and the focused tree below use the 64 focal proteins, or the 35 Run 2 targets, as the text says.
- **T1 site and ligands** (laccase README; `tables/chy_mort_laccase_test.tsv`). Chytridiomycetes (19): the T1 H-C-H motif is present in all 19, with an axial Leu. 12 of 13 core His are present in all 19; the 13th column is His in 7 of 19. 0 of 19 have 3 or 4 disulfide Cys. Mortierellomycetes (16): the exact T1 motif is absent in all 16 in full-length sequence (median 528 residues). 3 of 16 match a looser H-C-H core in the table's `T1_core_HCH` column.
- **Ferroxidase residues.** No target has all three Fet3 acidic residues (Glu185, Asp283, Asp409). The Asp283 column is a gap in all 12 references, all 19 Chytridiomycetes targets and all 30 Agaricomycete targets; the source does not state it for Mortierellomycetes. Chytridiomycetes keep Glu185; the laccase references do not.
- **Signal peptide and length.** Chytridiomycetes targets: SignalP-positive in 15 of 19, no TM helix, 474 to 549 residues. Mortierellomycetes targets: 440 to 893 residues. The top Swiss-Prot hit is a fungal laccase for every target, but also for 297 of 500 other-side proteins, so BLAST does not separate the groups.
- **Focused tree** (194 sequences, Q.PFAM+R4; figure below). Mortierellomycetes (22 focal): one clade, UFBoot 99. Chytridiomycetes (42 focal): not one clade. All 64 focal proteins sit in a 146-leaf clade, UFBoot 90, with 82 non-focal taxa. In the dense tree the 19 Chytridiomycetes targets form one clade (UFBoot 96).
- **AU test.** The ML tree is the only tree not rejected (p-AU 0.997). Each constraint forces all 64 focal proteins together with one family: H_fet3 p-AU 0.0049 (p-SH 0.108); H_asco 0.00024; H_cryp 2.9e-05; H_basidio 2.1e-45. The test does not isolate the Chytridiomycetes.
- **Status.** Mortierellomycetes: the T1 test is negative for the 16 targets, and the HMM and focused tree place them nearest basidiomycete laccase references. These two results disagree and the disagreement is not resolved; the status is open. Chytridiomycetes: T1-intact, SignalP-positive MCOs whose family (laccase or ferroxidase-type) is open. Target-side support is 71 of 100 trees, below the rule.
- **Owner decision (applied 2026-12-05).** Chytridiomycetes and Mortierellomycetes target calls are set to non-target. The raw placement file is unchanged; the rule is in `placement_by_class.py`. Laccase target: 18,676 proteins in 1,657 genomes (18,711 before).

![Focused MCO tree of 194 sequences, rooted on the 13 bacterial MCO references (monophyletic, UFBoot 96), drawn with ggtree. Points mark UFBoot 95 or more (94 nodes). This figure is evidence for where the 64 focal Chytridiomycetes and Mortierellomycetes proteins sit relative to labelled laccase, Fet3, ascorbate-oxidase and ceruloplasmin references. It is not evidence of enzyme function.](figures/out/focused_tree_rooted_bacteria.png)

### 3.5 ROS steps

- **Placed calls.** `sod_cuzn` 21,172 genomes (90.6%) at floor 140; `sod_cu_only` 16,479 (70.5%); `nox_a` 11,919 (51.0%); `nox_b` 8,848 (37.9%). `ferric_reductase` is family present, in 23,034 genomes (98.5%).
- **Taxonomy.** `nox_a` is in 11,917 Ascomycota genomes and 2 outside Ascomycota; `nox_b` in 8,846 and 2. In Saccharomycetes both are absent in all 2,560 genomes.
- **Floor effect.** At floor 242.7, `sod_cuzn` is in 18,930 genomes. The extra genomes at 140 are mostly Basidiomycota (464 to 1,802 of 3,242) and early-diverging phyla (Mucoromycota 0 to 282 of 292). These added hits are not shown to be Cu/Zn SOD.
- **Gain and loss** (ARD has the lower AIC for all four). `sod_cuzn` 0 gains and 110 losses (90 tip, 20 internal). `sod_cu_only` 8 and 52. `nox_a` 1 and 69. `nox_b` 3 and 58. Under ER, `sod_cu_only` has 17 gains and `nox_b` 6. Chytridiomycota root gives the same counts for three steps; for `sod_cu_only` it gives 10 gains, 51 losses.
- **Co-events.** Two pairs pass the matched null. The NOX pair (`nox_a` × `nox_b`): 16 shared branches, null mean 5.07, p 0.0040, q 0.048. The SOD pair (`sod_cuzn` × `sod_cu_only`): 13 against 4.25, p 0.0015, q 0.036. Nearly all branches are tips. The SOD pair has the smaller p, but it rests on a matched null that simulates `sod_cuzn` under equal rates (ER) although its observed fit is ARD. That matched null is permissive on losses (85.5 simulated against 110 observed). The NOX steps share no target leaf and no protein. Whether the 16 NOX branches are one pattern or independent tip events was not tested.
- **Gains.** `sod_cuzn` has 0 gains under either model, so no gain test can use it.

### 3.6 Metal steps

- **Placed calls.** `ccs1` 19,444 genomes (83.2%); `pca1_cd_atpase` 13,234 (56.6%); `nrps_fusarinine_type` 8,068 (34.5%); `nrps_coprinoferrin_type` 674 (2.9%); `laccase_abr2` 1,125 (4.8%, metals placement); `mco_abr1` 1,645 (7.0%, without the Fet3 dual-hit proteins); `laccase_diphenol` 215 (0.9%; L-DOPA step, see 3.2). At least one of the seven is present in 20,970 genomes (89.7%).
- **Family present.** `cu_atpase_p1b` (22,875), `ferric_reductase` (23,034), `ferroxidase_fet3` (20,672), `nrps_ferrichrome_type` (13,388).
- **Taxonomy.** Fusarinine: Ascomycota only. Coprinoferrin: Agaricomycetes only (674 of 1,844). No genome has both.
- **Gain and loss.** The model is ARD for all steps except `laccase_abr2`, where ER has the lower AIC by 2.0.

| Step | Present tips | Model | Gains (tip/internal) | Losses (tip/internal) | Uncertain |
|---|---:|---|---:|---:|---:|
| `ccs1` | 1,086 | ARD | 1 (1/0) | 96 (76/20) | 26 |
| `pca1_cd_atpase` | 845 | ARD | 44 (41/3) | 96 (86/10) | 197 |
| `nrps_fusarinine_type` | 334 | ARD | 0 | 107 (91/16) | 130 |
| `nrps_coprinoferrin_type` | 107 | ARD | 0 | 32 (27/5) | 93 |
| `mco_abr1` (no Fet3 dual hits) | 66 | ARD | 1 (1/0) | 45 (38/7) | 106 |
| `laccase_abr2` | 7 | ER | 4 (2/2) | 0 | 0 |

- **Weak rows.** `laccase_abr2` rests on 7 present tips and is too few to read. `nrps_coprinoferrin_type` rests on 107.
- **Null.** No shared event passes (60 tests, smallest p 0.046, q 1.0). The largest co-loss is `pca1_cd_atpase` with `nrps_fusarinine_type` (14 against 10.95, p 0.24).

### 3.7 BUSCO check of the `t4hn_reductase` co-loss

- **Question.** Is the co-loss of `t4hn_reductase` with four other steps an artefact of incomplete genomes? The check used BUSCO `fungi_odb12` as the completeness filter (`docs/superpowers/notes/2026-11-29-t4hn-busco-check.md`).
- **Result.** At BUSCO threshold 90 (1,282 tips), the co-loss with `thn_synthase`, `ayg1` and `mco_abr1` holds under the matched null (q 0.014 each). The co-loss with `laccase_abr2` does not (q 0.22). The permutation test gives the same result at thresholds 70, 80 and a lineage-relative rule.
- **Limits.** `t4hn_reductase` is family present now and is not modelled here; this result is for the earlier placed step. Absent tips have lower BUSCO (p 6.9e-05), so a small effect of incomplete genomes cannot be excluded. `scytalone_dehydratase` becomes significant after the filter (q 0.039). The filter removes all yeasts, whose low BUSCO may reflect the marker set (UNVERIFIED). Gene-prediction gaps were not tested.

- **tblastn check of the absent tips (2026-12-05).** In the 102 genomes where `t4hn_reductase` is absent and another DHN step is present, tblastn finds a hit with at least 40% identity and 50% query coverage in 55 genomes. Every hit overlaps an annotated gene. The 85 proteins under these hits are not assigned to `t4hn_reductase` in the placement table (32 unassigned, 53 not in the table). Six of the 53 match a t4hn reference at 60% or more identity. The absence in the calls may not reflect a missing gene. A placement check (ML tree, 1,000 UFBoot, no outgroup) puts five of the six next to a t4hn reference, joined at UFBoot 99 to 100, in clades of 2 to 7 tips. One does not resolve. Stable clades do not show t4hn membership without an outgroup. A second tree with four SDR outgroup proteins (one non-outgroup tip removed post hoc to make the outgroup monophyletic) gives the same joins: five candidates at UFBoot 99 to 100, and FF3C82E0 at UFBoot 100 with Q9HFV6, W3XAA0 and F8WTI4. The five t4hn references are not monophyletic in that tree (their smallest clade holds 84 tips), so membership is not established. A broader SDR outgroup (40 Pfam adh_short sequences from 60 genomes, job 32761932) did not separate the outgroup from the target proteins: the outgroup is not monophyletic, and the tree cannot be rooted on it. The placement is unresolved (owner decision, 2026-12-06). Two more outgroup runs on 2026-12-08 (FabG, job 32823775; Carpinus with plant tropinone copies, job 32834873) also failed the criterion, and the owner closed the question with no usable outgroup. No claim of t4hn membership is made. The 85 target proteins in this section are 87 in the placement file. Note: `docs/superpowers/notes/2026-12-05-t4hn-tblastn-check.md`.

### 3.8 BUSCO completeness filter (threshold 90), gain and loss sensitivity

Run 2026-12-05 to 2026-12-06. Threshold 90 on genome-mode `busco_complete` (`bin/filter_calls_busco.py`). Each set uses the same tree (`tree.noMicrosporidia.nwk`) and the same null (matched, prevalence window 10%, N = 2,000). Outputs: `results/gainloss/<set>_busco90/` and `<set>_busco90_null/`. This is a sensitivity layer. It does not replace the unfiltered results.

| Set | Tips after filter | Co-event tests with q below 0.05 | Note |
|---|---|---|---|
| DHN melanin (9 steps) | 1,282 (330 removed) | 11 of 144 | Includes `t4hn_reductase` x `laccase_abr2` gain-loss (5 against 0.16, q 0.014) and the `t4hn_reductase` loss partners of 3.7. The earlier 3.7 values were loss-loss tests at threshold 90. |
| ROS (4 steps) | 1,282 | 0 of 24 | Minimum p 0.004. `sod_cuzn` ARD gain rate is 0; the null used `--force_er sod_cuzn`, as in the unfiltered run. The first array (job 32748317) failed on this; the rerun is job 32748787. |
| Metals (6 steps) | 1,282 | 0 of 60 | Minimum p 0.024. `laccase_abr2` has 7 present tips and ER is the better model. |

Caveat: the melanin filter flags 330 rows of the calls table. The earlier note gave 327. The difference is 3 rows that are not in the 1,613-tip tree. Of the flagged rows, 327 are tree tips, and those 327 match the earlier note. The analysis uses only tree tips, so the 1,282 remaining tips are the same as before. The melanin calls table was regenerated for this run because the original file was missing from this checkout. Caveat: a filter on genome completeness does not show whether a single gene is absent from a complete genome (see 3.7).

## 4. Where the analyses disagree

**Laccase placements.** Two analyses used the same 9,631-row candidate set (cutoff 464.3) but placed it on different trees. A third search used a different candidate set (76,518 candidates, cutoff 348.6). No single number is the laccase count.

| Analysis | Candidate set | Tree | `laccase_abr2` result |
|---|---|---|---|
| Melanin census | 9,631 rows (cutoff 464.3) | melanin placement | 3,411 genomes in the placement table; 98 present tips in gain and loss, ARD model (7 gains, 39 losses, 458 uncertain) |
| Metals report | same 9,631 rows | `mco2_joint` (330 leaves) | 1,125 genomes; 5-leaf target; 7 present tips; ER model: 4 gains, 0 losses |
| Laccase-family search, Run 2 | 76,518 candidates (cutoff 348.6) | 318-leaf laccase tree | 18,676 target proteins in 1,657 genomes after the 2026-12-05 ruling (18,711 before; Agaricomycete side) |

Read these as three questions. The melanin and metals numbers describe the same candidates on different trees. The family-search number describes a larger candidate set.

**Decision (owner, 2026-12-05): adopt the Run 2 family-search tree as the single laccase call.** The melanin and metals placements are superseded for `laccase_abr2`. The Run 2 gain/loss run used the owner-ruled set (18,676 target proteins; `melanin_dhn_run2/steps.config.tsv`) and the 1,609-tip tree. It gave `laccase_abr2` 283 present tips (ARD better than ER by 32.5 AIC; 1 gain, 16 losses). It is an unfiltered run. Its co-event result: 3 of 144 tests with q below 0.05 (`ayg1` x `t4hn_reductase` co-loss 20 against null 6.01, q 0.048; `t4hn_reductase` x `scytalone_dehydratase` co-gain 4 against 0.11, q 0.036; `t4hn_reductase` x `mco_abr1` co-loss 17 against 2.72, q 0.036). The 98 present tips of the melanin placement and the 283 of Run 2 are not the same tree, so they are not comparable counts. `laccase_diphenol` is not modelled, as before (1 present tip).

**Species counts.** The earlier headline was DHN only 133; L-DOPA only 2,933; both 1,725; neither 2,596 (of 7,387 species). It counted `tyrosinase` as a placed L-DOPA step, and it is withdrawn. The current placed-step rule gives DHN only 1,858; L-DOPA only 20; both 0; neither 5,509. The table in 3.1 gives the rules.

**`mco_abr1`.** The melanin run has 1,918 candidates in the target before removing the 254 Fet3 dual-hit proteins, and 1,664 after. The melanin and metals reports give 1,647 and 1,645 genomes after removal. This difference is not reconciled.

## 5. Negative results

- No heptaketide PKS target under the union rule. wA is unresolved.
- No DHN co-event passes the matched null (0 of 84). No metal pair passes (0 of 60).
- The matched null for `sod_cuzn` is a poor match on gains (9.6 simulated against 0 observed).
- The `t4hn_reductase` co-loss with `laccase_abr2` does not survive the BUSCO filter (q 0.22).
- Mortierellomycetes proteins lack the T1 site in the 16 targets tested.

## 6. Reading traps

- `sod_cuzn` has three correct counts: 23,783 candidate rows, 23,039 in the target, and 21,172 genomes with at least one. Do not compare them.
- The `laccase_abr2` placed counts differ by tree (section 4).
- "Family present" is a hit, not a call. The `tyrosinase`, `ferroxidase_fet3`, `ferric_reductase` and `cu_atpase_p1b` counts are hit counts.
- Gains depend on the model. Quote losses with the model name, and quote gains only with both models.
- Co-events are branch counts on one tree. 16 shared branches is not 16 losses in 16 genomes.
- Genome percentages weigh heavily sequenced species.
- Four steps are close to an HMM hit in the melanin report: `heptaketide_pks`, `t3hn_reductase`, `mco_abr1` and `laccase_diphenol`. Read their placed calls with that in mind.
- Swiss-Prot top hits do not separate laccases from ferroxidases in this set.

## 7. What would change these conclusions

- **Agaricomycete L-DOPA references.** Reviewed Agaricomycete laccases with a melanin assay would change the `laccase_diphenol` count. The size of the change is unknown. Until then, L-DOPA counts describe *Cryptococcus* only.
- **Tip-independent gain evidence.** Internal-edge gains that hold under both models would support an ancient-gain claim. None exists now.
- **Gene-level checks.** A tblastn or assembly search for `t4hn_reductase` in the loss tips would test whether the co-loss is a real absence.
- **Enzyme or structure data** on the Chytridiomycetes MCOs would settle the laccase-versus-ferroxidase question.
- **A defined PKS outgroup** would fix the root of the three PKS clades.

## 8. Owner decisions still open

1. Decided 2026-12-05: the Run 2 tree is the single laccase call (section 4). The melanin and metals census tables still carry the older placements until they are regenerated.
2. BUSCO filter: run for the melanin, ROS and metals sets as a sensitivity layer (section 3.8). Open: whether any filtered result replaces the unfiltered primary result.
3. The step definition for `heptaketide_pks` (by reaction or by pathway role).

## 9. Not done

- No enzyme assay, structure prediction, or ortholog naming for any labelled leaf.
- No literature check of the Chytridiomycetes proteins.
- No reconciliation with a species tree (GeneRax not installed).
- No standard (non-NNI) bootstrap for the PKS tree. The standard bootstrap did not finish (4.1 to 4.7 h per replicate; 4 of 6 tasks cancelled at 1 h 45 min).
- No second seed or second tree for the non-PKS steps.
- The DHN null for the any-PKS run was stopped at 500 of 2,000 replicates; only its matched null is complete.
- The Mucoromycota and early-diverging placements were not checked by hand.

## 10. Methods and limits

- **Stability rule.** Owner rule (2026-11-28), applied in the 2026-11-29 reports. A step is `target` only if (a) the target holds 90% or less of the tree leaves, (b) the target exists in 80% or more of 100 NNI bootstrap trees, and (c) at least 50% of its proteins are not in another step's target. Some steps are kept by owner ruling.
- **Denominators.** 23,376 searched genomes (of 24,363 in the genome table; 987 have no protein file and are never counted absent). 1,609 genus representatives with data for gain and loss. 7,387 species for the species comparison.
- **Floors and cutoffs.** `sod_cuzn` working floor 140 (owner override); rule floor 242.7. Laccase family cutoff 348.6; `laccase_diphenol` cutoff 1127.7 (leave-one-out of its three *Cryptococcus* references); laccase placement candidate cutoff 464.3.
- **Null models.** *Matched null*: prevalence-matched simulation, N = 2,000, so the smallest p is 0.0005. The ROS and metals reports call this the tree-aware null; it is the same test. *Permutation test*: tree-blind, 10,000 permutations; not used for claims. `sod_cuzn` is simulated under ER (owner accepted, 2026-11-29).
- **Gain and loss models.** ARD (asymmetric rates) and ER (equal rates). The model with the lower AIC is named in each table.
- **Trees.** NNI bootstrap, 100 replicates. Alignments gap-trimmed with clipkit `gappy -g 0.9` (owner-accepted deviation from the melanin method). Focused MCO tree: IQ-TREE 3.0.1, Q.PFAM+R4, 1,000 UFBoot.

## 11. Files

- Melanin report: `analysis/pathway_census/reports/melanin/REPORT.md`
- ROS report: `analysis/pathway_census/reports/ros/REPORT.md`
- Metals report: `analysis/pathway_census/reports/metals/REPORT.md`
- Laccase family README: `analysis/pathway_census/candidate_search/laccase/README.md`
- Focused MCO report: `analysis/pathway_census/candidate_search/mco_family_classifier/tables/focused_tree/REPORT.md`
- BUSCO check: `docs/superpowers/notes/2026-11-29-t4hn-busco-check.md`
- Figure: `figures/out/focused_tree_rooted_bacteria.png` (this folder)
