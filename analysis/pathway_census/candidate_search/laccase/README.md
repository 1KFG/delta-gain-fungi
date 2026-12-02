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

## Not done
- Step 5 (tree placement with decoys), the stability label, and any per-class heatmap.
- Reading of the hits by function. No hit is tied to melanin.

## Files
`bfd_pfam_survey.py`, `bfd_pfam_survey.sbatch`, `step2.sbatch`, `tables/` (Pfam survey tables, `ref_review.tsv`, `hits_by_class_score.tsv`). Not committed (git-ignored `results/`): HMM, step 2 scores, the candidate tables.
