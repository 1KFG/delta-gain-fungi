# Laccase-family search for the melanin census (2026-12-02)

**Run 2 (current, 15 references) is the first section. Run 1 (13 references) follows and is superseded; its results are archived as `results/*_v13refs` (git-ignored).** All outputs are PROVISIONAL. A hit is a laccase-family hit, not a melanin call. Worktree: `/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_laccase` (branch `pathway-census-laccase-agaricomycotina`, PR #43); all paths below are relative to its `analysis/pathway_census`.

## Owner ruling, 2026-12-05 (applied)

The owner ruled that the Chytridiomycetes and Mortierellomycetes target calls are non-target. `step5/placement_by_class.py` now sets `clade_call = nontarget_owner_2026-12-05` for target proteins in those two classes (35 proteins). The raw placement output (`results/step5/melanin_laccase/laccase_agaricomycotina/placements_detail.tsv`) is unchanged.

Current target: 18,676 proteins in 1,657 genomes (Agaricomycetes 18,670 in 1,654 of 1,844 searched genomes; Geminibasidiomycetes 2; Tremellomycetes 1; 3 with no class assigned). The counts in the run sections below (18,711, 18,725 and others) are from before this ruling.

## Run 2: 15 references (owner ruling 2026-12-02: add Russulales references under a relaxed rule)
- **Owner decisions, 2026-12-02:** (1) the target is the Agaricomycete-side clade; *Cryptococcus* LAC1 and LAC2 stay non-target leaves, covered by `laccase_diphenol` (accepted; no longer only PROPOSED). (2) Boletales stays placement-only: no reference is added for it.
- References: the 13 of run 1 plus two Russulales laccases, A0A2S0X9K6 (*Peniophora lycii* Laccase A, PMID 27400399 cited by the entry) and A0A873P8Q8 (*Amylostereum areolatum* Laccase 1; the entry cites its paper by title only, so PMID 33266512 is tied by title and `verified: false`). Both are unreviewed (TrEMBL), full length (528, 523), EC 1.10.3.2, protein existence 2 (transcript level). Relaxed rule: UniProt has no reviewed laccase of Boletales and only a 10-residue reviewed fragment for Russulales (B3A0L4). **Boletales has no reference** (all 15 of its UniProt laccase entries are homology-inferred). Both PMIDs describe gene identification and cloning; neither gives an assay of the named protein (PubMed abstracts only; full texts not read).
- Step 2 (job 32652162): `min_score` 348.6 (lowest leave-one-out, P56193 held out; run 1: 343.4). Highest decoy 339.0; 0 decoys at or above the cutoff (margin 9.6 bits).
- Step 4 (jobs 32652257 to 32652262, `step4_submit.sh`): 76,518 candidates in 18,635 genomes (run 1: 83,059).
- Step 5 inputs (job 32652263): the automatic outgroup choice picked P9WEI1 (*claX*, a laccase-like protein of the Agaricomycete *Ampulloclitocybe clavipes*). It sat inside the smallest side holding the 12 references, so no clean target formed (run archived as `results/step5/melanin_laccase_v15refs_autoOutgroups/`). The outgroups of run 1 (3 plant ascorbate oxidases, 3 ascomycete multicopper oxidases) were reused. The automatic set is kept as `outgroups.autoselected.faa` in `results/step5/laccase_inputs/tree/`.
- Prepare (job 32654715): 283 clusters, tree of 318 leaves. rc=3 again (the 15 references are not one clade). `step5/clades_split.sh` defines the target from the 12 non-*Cryptococcus* references (10 Agaricomycete + 2 Russulales); *Cryptococcus* LAC1/LAC2 stay non-target (covered by `laccase_diphenol`). Target 123 of 318 leaves (38.7%; 111 representatives + 12 references); the smallest side is 104.
- Placement (`step5/place_parallel.sh`, job 32656489, 12 min 47 s): 18,711 target, 44,738 other side, 12,954 unassigned, 115 outgroup side; no long pendant; target support at least 0.999. Run 1: 18,725 / 56,636 / 7,383 / 315.
- Against run 1: 18,671 target proteins are in both; 54 are only in run 1 (49 are no longer candidates under the higher cutoff, 5 changed call) and 40 only in run 2. The two Russulales references did not change the Russulales count materially (Russulales 825 target proteins; run 1: 826).
- By class (`tables/step5_placement_by_class.tsv`, `step5/placement_by_class.py`): Agaricomycetes 18,670 target proteins in 1,654 of 1,844 searched genomes; Chytridiomycetes 19 (12 genomes); Mortierellomycetes 16 (10 genomes); Tremellomycetes 1; 0 in Sordariomycetes, Dothideomycetes, Eurotiomycetes, Leotiomycetes, Pichiomycetes and Saccharomycetes. In total 18,711 proteins in 1,679 of 23,376 genomes. The Chytridiomycetes and Mortierellomycetes calls were not examined.
- Stability rule: (a) 123 of 318 leaves, 38.7%: pass. (b) `curation_scripts/pigment_term_b/term_b.py` on 100 NNI trees (job 32656515, raxml-ng 2.0.4, LG+G4): a target exists in 98 of 100 trees (rule: at least 80): pass; the exact 123-leaf set in 57 of 100; median Jaccard 1.0, minimum 0.553, 96 of 100 at 0.9 or more (`tables/term_b.json`). (c) 0 of 18,711 target proteins are in the target of any of 51 placement files of other steps (`step5/term_c_overlap.py`; wt_step5b and wt_realdata): pass. All three terms pass, so the step can carry `target` as a family-level call.
- Heatmap by order (`fig_laccase_heatmap.py`; run 2 data): `figures/laccase_heatmap_by_order.{png,svg,pdf}`, `tables/heatmap_by_order.tsv`. Agaricales 774 of 818 genomes with a target protein, Boletales 443 of 505, Polyporales 170 of 198, Russulales 83 of 92, Cantharellales 79 of 99, Hymenochaetales 55 of 55.
- Rooting: `step5/root_check.py` and `tables/ref.rooted_AAO.nwk` are from run 1 (see below); they were not rerun on the run-2 tree.

# Run 1: 13 references (superseded)
Definition: `pathways/melanin_laccase.yaml` (one step, `laccase_agaricomycotina`; 13 references, 6 decoys). Evidence review and the reasons for each choice: `docs/superpowers/notes/2026-12-02-laccase-family-references.md`. All outputs are PROVISIONAL, and a hit is a laccase-family hit, not a melanin call.

## Run record (MEASURED from `sacct`, the job logs and the candidate files)
| Stage | Job | Result |
|---|---|---|
| BFD Pfam survey (`bfd_pfam_survey.py`) | 32637670 | 200,605 proteins with all three Cu-oxidase domains; 1,758 of 1,982 Agaricomycetes genomes with one |
| Step 2 (`step2.sbatch`) | 32637860 | `min_score` 343.4 (lowest leave-one-out, P56193 held out); highest decoy 336.2; 0 decoys at or above the cutoff |
| Step 4 search, 6 chunks of the size-4000 manifest | 32637892 to 32637897 | each 22 to 27 min, 16 CPUs, 32 GB, partition intel; 23,376 genomes searched, 0 duplicates |

Commands, from `analysis/pathway_census`: `sbatch candidate_search/laccase/step2.sbatch`; then `PC_ROOT PC_PATHWAY PC_HMM_DIR PC_CHUNKS PC_MIN_SCORES PC_OUT_DIR PC_PROVISIONAL=1` as in `results/search/melanin_myco_full/RUN.md` with `slurm/search_chunk.sbatch` for chunks 0 to 5 (`--mem=32G -c 16 --time=04:00:00`). The five re-annotated genomes (39,700 proteins) were searched but are not mapped back to the genome table here.

## Results (MEASURED)
- 83,059 candidate proteins (one row each) in 18,880 of 23,376 genomes. Scores 343.4 to 874.6, median 365.7.
- All 402 proteins of the old `laccase_diphenol` calls are found. *Cryptococcus*: 483 proteins, scores 344.5 to 718.3.
- Agaricomycetes: 19,660 proteins in 1,687 of 1,844 genomes with proteins (0 genomes had a `laccase_diphenol` call). Tremellomycetes: 1,070 proteins in 479 of 556.
- Score by group (`tables/hits_by_class_score.tsv`): of the Agaricomycetes hits 13,689 score 600 or more. Of the Sordariomycetes, Dothideomycetes and Eurotiomycetes hits (51,379), all score below 500 and 50,999 score below 400.
- The cutoff is low (set by one divergent reference), so the hit set is broad. It includes other multicopper oxidases (Fet3-type, ascorbate-oxidase-like) and ascomycete laccases. It is the candidate set for tree placement (step 5). It is not a laccase count.

## Step 5 (MEASURED; `step5/inputs.sbatch`, `step5/prepare.sbatch`, `step5/submit.sh`; jobs 32638796, 32638800, 32640953)
- Tree inputs: 4 of 6 decoys pass the alignability screen (P00450 ceruloplasmin and P0DYC3 phlC do not), 10 named non-target members (Fet3-type and cluster oxidases) and 6 outgroups (ascorbate oxidases and ascomycete laccases; excluded EC 1.10.3.2 so no laccase of the same enzyme is a non-target leaf).
- Domains: 83,059 of 83,059 cut from the search protein files (chunk manifest), 0 failures. Clustering at 50% identity and 80% coverage gives 290 clusters (137 Basidiomycota, 97 Ascomycota, 56 in seven smaller phyla), all used as representatives (no cap). The tree set has 323 sequences. RAxML-NG LG+G4, 2 parsimony starts.
- First clade call (`clade_report.13refs_one_group.json`): the 13 references do not form a clade free of decoys, exit code 3. The 10 Agaricomycete references form a 94-leaf clade with no decoy, outgroup or named leaf inside; the 3 *Cryptococcus* references form a separate 5-leaf clade. The two are not sisters in this rooting. The rooting is weak: the 6 outgroups are not monophyletic (their common ancestor has 174 leaves).
- Decision made here (PROPOSED, not yet an owner decision): the target is defined by the 10 Agaricomycete references, and the *Cryptococcus* LAC1 and LAC2 are labelled non-target leaves, because `laccase_diphenol` already covers them. Script: `step5/clades_split.sh` (`bin/step5_multi_ref_clades.py`, largest-side rule; the two FASTA files it writes are in the git-ignored `results/step5/laccase_inputs/tree/`). The placement was then run with `slurm/step5_place_parallel.sbatch` (the chain job that would have followed prepare was cancelled). Target 109 of 323 leaves (10 references and 99 representatives); the smallest side is 94.
- Placement (`slurm/step5_place_parallel.sbatch`, 15 min, epa-ng with `--filter-acc-lwr 0.999 --filter-max 10000`): of 83,059 candidates, 18,725 target, 56,636 other side (labelled `decoy`), 7,383 unassigned, 315 outgroup side. No long-pendant flag.
- Target by class (`tables/step5_placement_by_class.tsv`): Agaricomycetes 18,679 proteins in 1,654 of 1,844 genomes (89.7%); Mortierellomycetes 21 (14 genomes); Chytridiomycetes 19 (12 genomes); Tremellomycetes 1; Sordariomycetes, Dothideomycetes, Eurotiomycetes, Leotiomycetes and Pichiomycetes 0. In total 18,725 proteins in 1,683 of 23,376 genomes.
- In Agaricomycetes the candidate score separates the calls: target median 677 (343.4 to 874.6), non-target median 424.5 (343.4 to 511.6).
- Overlap with other steps: 0 of 18,725 target proteins are in the target of any of 33 placement folders of the other melanin steps (including `laccase_abr2` 3,809, `mco_abr1` 1,918 and `laccase_diphenol`).

## Stability rule (owner rule of 2026-11-28) for this step
(a) target holds at most 90% of the leaves: yes, 109 of 323 (33.7%). (c) at least 50% of the step's proteins exclusive: yes, 100% against the other melanin steps. (b) the target region exists in at least 80% of bootstrap trees: NOT RUN. No label is given here until (b) is run.

## Not done
- The bootstrap for term (b); a heatmap; gain and loss; any link to melanin. A hit is a laccase-family hit, not a melanin call.
- A better root. The tree is rooted on a non-monophyletic outgroup set. A rooting on the ascorbate oxidases alone, or an unrooted check, was not tried.
- The small early-diverging target calls (Mortierellomycetes, Chytridiomycetes) were not examined.

## Files
`bfd_pfam_survey.py`, `bfd_pfam_survey.sbatch`, `step2.sbatch`, `tables/` (Pfam survey tables, `ref_review.tsv`, `hits_by_class_score.tsv`). Not committed (git-ignored `results/`): HMM, step 2 scores, the candidate tables.

## Term (b), root check and heatmap (2026-12-02, MEASURED)
- Bootstrap: 100 NNI replicates on the stored alignment (job 32643086, 20 tasks of 5, raxml-ng 2.0.4, LG+G4, seeds 4001-4020, about 600 s per replicate; see `*.time` in `results/step5/pigment_term_b/laccase_agaricomycotina/bootstrap_nni/`), scored with `curation_scripts/pigment_term_b/term_b.py` (rule `largest_free` reproduces the stored 109-leaf target). A target region exists in 100 of 100 trees (term b passes). The exact 109-leaf set appears in 74 of 100; median Jaccard 1.0, minimum 0.893. Table: `tables/term_b.json`. With (a) 33.7% and (c) 100% (no overlap with other steps), all three terms of the stability rule pass; the step can carry the label `target` for the family-level step. It is still not a melanin call.
- Root: the 3 plant ascorbate oxidases form a 4-leaf clade; the other 3 "outgroups" are ascomycete MCOs inside the ingroup (MRCA of all 6 = 174 leaves). Rooted on the plant clade, the 10 Agaricomycete references form a 94-leaf clade, the 3 Cryptococcus references a separate 5-leaf clade, and the MRCA of all 13 has 316 of 323 leaves. So the split of the references does not depend on the root. `step5/root_check.py`, `tables/ref.rooted_AAO.nwk`. The stored tree was not rebuilt.
- Heatmap by order: `fig_laccase_heatmap.py`, `figures/laccase_heatmap_by_order.*`, `tables/heatmap_by_order.tsv`.

## Chytridiomycetes and Mortierellomycetes target calls, run 2 root and bootstrap check (2026-12-03, MEASURED)

Question: the class table (`tables/step5_placement_by_class.tsv`) has 19 target proteins in Chytridiomycetes (12 genomes) and 16 in Mortierellomycetes (10 genomes). Are these calls supported? Scripts: `step5/tree_regions.py`, `step5/root_check_run2.py`, `step5/bootstrap_regions.py` (run from `analysis/pathway_census`).

**Where the 35 proteins sit.** The target is the 123-leaf side of the root. It holds three parts (leaf counts from the stored rooted tree):
- A 104-leaf clade with the 12 references and 92 Agaricomycete cluster representatives.
- A 7-leaf Mortierellomycetes subclade.
- A 3-leaf Chytridiomycetes subclade.
- The other 9 leaves (8 Agaricomycetes, 1 Geminibasidiomycetes) form a separate part.

Best-placement edge of each of the 18,711 target proteins (`tables/target_by_tree_region.tsv`): 17,765 in the 104-leaf clade, 911 in the 9-leaf part, 19 in the Chytridiomycetes subclade, 16 in the Mortierellomycetes subclade. All 19 Chytridiomycetes and all 16 Mortierellomycetes target proteins are in their own subclade. None is in the 104-leaf clade.

**Root.** The 104-leaf clade is a split of the unrooted tree, so it does not depend on the root. With the root on plant ascorbate oxidases, the three ascomycete outgroups, all six outgroups, plant AAO plus Q8LPL3, Fet3, the three *Cryptococcus* references, or the midpoint, the smallest clade with the 12 references is the same 104 leaves. The Mortierellomycetes and Chytridiomycetes leaves are inside it in 0 of 7 roots. They are on the target side only because the stored root puts the 123-leaf side opposite the 195-leaf side. The six outgroups are not monophyletic in the stored tree (outgroup MRCA = 195 leaves), as in run 1.

**Bootstrap (100 NNI trees, term b).**

| Split | In N of 100 trees |
|---|---:|
| Exact 104-leaf clade | 5 |
| Exact 123-leaf side | 76 |
| Mortierellomycetes 7 leaves as a clade | 95 |
| Chytridiomycetes 3 leaves as a clade | 61 |
| Mortierellomycetes leaves all on the side of the 12 references (smallest side holding them) | 9 |
| Chytridiomycetes leaves all on that side | 71 |

The smallest side holding all 12 references has 104 to 119 leaves (most often 116, 31 of 100 trees) because representatives move between neighbours. A labelled outgroup, decoy or *Cryptococcus* leaf is on that side in 2 of 100 trees.

**Result.** The Mortierellomycetes call (16 proteins) is supported in 9 of 100 bootstrap trees. The Chytridiomycetes call (19 proteins) is supported in 71 of 100, below the 80% of the owner rule. Neither class has a reference or a hit set in the 104-leaf clade. By the stability rule (b) as applied to this region, neither call holds. If both are set to non-target, the target is 18,676 proteins (18,711 minus 35), a drop of 0.19%. The HMM scores of the 35 are 351 to 578 (cutoff 348.6; Agaricomycete median 687), so most are in the lower part of the range, but the score alone does not separate them from other-side hits (other-side Chytridiomycetes 349 to 455).

**Not done / not known (UNVERIFIED).** Whether these Chytridiomycetes and Mortierellomycetes proteins are laccases was not checked (no domain, structure or literature check). Whether the three non-Agaricomycete target proteins in the 104-leaf clade and 3 in the 9-leaf part are real placements was not examined. The census tables and the melanin report still carry the 18,711 figure.

**Owner decision (PROPOSED, not applied):** set the Chytridiomycetes and Mortierellomycetes calls to non-target (family present, outside the Agaricomycete target), or keep the stored rule.

### Sequence test of the Chytridiomycetes and Mortierellomycetes target proteins (2026-12-03, MEASURED; sequence evidence only)

Method (`step5/ligand_inputs.py`, `step5/ligand_run.sh`, `step5/ligand_check.py`; run from `analysis/pathway_census`): the domain extracts of 35 target proteins, 500 other-side Chytridiomycetes and Mortierellomycetes proteins, 30 random Agaricomycete target proteins and 6 target proteins of other classes were added to the reference alignment (mafft 7.505 `--add --keeplength`). Core His set = the 13 columns where at least 11 of the 12 non-*Cryptococcus* references have the same His (*T. versicolor* Q12718 residues 84, 86, 129, 131, 173, 236, 415, 418, 420, 422, 472, 474, 478). T1 site = His-Cys-His of the motif H-C-H-x3-H-x4-[LFM] (Q12718 472 to 474; axial residue 483). Disulfide Cys = the four other Cys columns shared by the references. BLASTP of the extracts against a Swiss-Prot BLAST database (`/bigdata/stajichlab/llofgren/swissprot`, release date not known). Table: `tables/chy_mort_laccase_test.tsv`.

| Group | n | All 13 core His | T1 H-C-H | Axial L/F/M | 3 or 4 disulfide Cys |
|---|---:|---:|---:|---:|---:|
| 12 laccase references | 12 | 12 | 12 | 12 | 11 |
| Agaricomycete target (random 30) | 30 | 16 | 24 | 27 | 21 |
| Chytridiomycetes target | 19 | 7 | 19 | 19 | 0 |
| Mortierellomycetes target | 16 | 0 | 0 | 6 | 0 |
| Other-side Chytridiomycetes and Mortierellomycetes | 500 | 460 | 485 | 490 | 0 |
| Decoys (Fet3, Abr1, gedJ) | 3 | 3 | 3 | 3 | 0 |

- **Chytridiomycetes (19).** All 19 have the T1 site with an axial Leu. All 19 have 12 of the 13 core His. The 13th column (Q12718 173) is His in 7 of 19 (Ser 5, Asn 3, Gly 2). None has the disulfide Cys of the Agaricomycete laccases. The top Swiss-Prot hit of each is a fungal laccase (Laccase-1, -2, -4 or Laccase), 39 to 47% identity, 91 to 98% query coverage.
- **Mortierellomycetes (16).** None has the T1 site HCH. In 7 the extract has no residue at the T1 columns. In the other 9 the T1 columns carry Tyr, Gln or Asn. Core His are replaced in many columns (for example 415: Gln in 12 of 16; 131: Tyr in 9). The top Swiss-Prot hit of each is a fungal laccase, 34 to 44% identity. The full-protein check below shows the proteins are full length (not truncated).
- **Reading.** An intact copper-ligand set is what a laccase-type multicopper oxidase needs. By this test the Chytridiomycetes proteins have it (one column excepted) and the Mortierellomycetes proteins do not. The 500 other-side proteins also have intact sites in 460 of 500 and the Fet3 and Abr1 decoys do too, so the ligand set does not separate a laccase from a ferroxidase or other multicopper oxidase. The disulfide Cys pattern separates the Agaricomycete laccases from every other group here.
- **Swiss-Prot top hit does not separate the groups.** The top hit is a laccase for 100% of the 35 targets and also for 297 of 500 other-side proteins (164 have Fet3 or another ferroxidase as top hit). Swiss-Prot has few non-Agaricomycete laccases.
- **Not done (UNVERIFIED).** No enzyme assay or structure. (Ferroxidase-residue test, full proteins, signal peptide and TM: see the next section.) These sequences cannot be shown to be laccases from sequence alone. The Chytridiomycetes proteins are laccase-type multicopper oxidases by ligands and BLAST, with the family assignment (laccase or ferroxidase-type) open. The Mortierellomycetes proteins are not supported as laccases by this test.

### Full-protein check and ferroxidase-residue test (2026-12-03, MEASURED; sequence evidence only)

Scripts: `step5/full_protein_inputs.py` (full proteins from the BFD seqdb), `step5/ligand_check.py` (rerun on the full proteins), `step5/full_protein_check.py` (regex, SignalP and TMHMM from the BFD tables), `step5/ferroxidase_check.py`. Table: `tables/chy_mort_laccase_test.tsv` (domain and full-protein columns).

| Group | n | Full length (median, range) | T1 H-C-H-x3-H-x4-[LFMIVA] in the full protein | SignalP positive | TMHMM at least 1 helix |
|---|---:|---|---:|---:|---:|
| Chytridiomycetes target | 19 | 524 (474 to 549) | 19 | 15 | 0 |
| Mortierellomycetes target | 16 | 528 (440 to 893) | 0 | 10 | 9 |
| Agaricomycete target (random 30) | 30 | 525 (440 to 1011) | 28 | 25 | 5 |
| Target of other classes | 6 | 564 (515 to 773) | 6 | 5 | 1 |
| Other-side Chytridiomycetes and Mortierellomycetes | 500 | 589 (86 to 2174) | 476 | 314 | 327 |

- **Mortierellomycetes.** The 16 are full length (median 528 residues). None has the T1 motif. The 7 with no residue at the T1 columns in the domain extracts are not truncated: their full proteins are 524 to 812 residues and also lack the motif. Three contain an H-C-H somewhere (positions 82, 85 and 570), but not in the T1 context. Core His and T1 counts from the full-protein alignment equal the domain result (0 of 16 with all 13 core His, 0 of 16 with T1 H-C-H in the alignment).
- **Chytridiomycetes.** All 19 are full length (474 to 549), have the T1 motif with a Leu axial residue, no TMHMM helix, and 15 of 19 a signal peptide. This is the profile of a secreted multicopper oxidase.
- **Ferroxidase test.** Fet3 (P38993) acidic residues Glu185, Asp283, Asp409 (residue letters checked in the sequence). 0 of 19 Chytridiomycetes and 0 of 16 Mortierellomycetes have all three acidic. 142 of 500 other-side proteins and Fet3 itself do. The test is limited: the Asp283 column is a gap in all 12 references, all 19 Chytridiomycetes and all 30 Agaricomycete targets, so it cannot be scored for them. Asp409 is not acidic in any Chytridiomycetes target. Glu185 is Glu in 19 of 19 Chytridiomycetes targets, 0 of 12 references and 1 of 30 Agaricomycete targets. Tyr354 is Tyr only in Fet3 and was not used.
- **Reading.** No Chytridiomycetes or Mortierellomycetes target has the full Fet3 acidic set. The Chytridiomycetes proteins keep the Glu at 185 that the laccase references lack, so the ferroxidase test does not clear them. The family call for the Chytridiomycetes proteins (laccase or another multicopper oxidase) stays open. The Mortierellomycetes proteins lack the T1 copper site and are not laccases by this test.
- **Not done (UNVERIFIED).** Enzyme assay, structure prediction, a phylogeny of these proteins with ferroxidase and laccase references and no other sequences, and a check of the Chytridiomycetes proteins in the literature.
