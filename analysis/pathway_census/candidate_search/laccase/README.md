# Laccase-family search for the melanin census (2026-12-02)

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
