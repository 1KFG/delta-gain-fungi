# Candidate search for mycosporine genes (DIAMOND, 1KFG 5k proteome database)

Six query proteins against `/bigdata/stajichlab/shared/projects/Mycosporine/db/fungi_5k.dmnd` (56,670,804 sequences).
Queries (`build_queries.py`): three *Phaffia* proteins (DDGS WEV88679.1, OMT WEV88680.1, ATPG WEV88681.1) and three older queries
(ATPG B2VZE5, DDGS B2VZE7, OMT A1C9L2). All outputs are PROVISIONAL.

Run from `analysis/pathway_census`: `sbatch candidate_search/mycosporine/search.sbatch`, then `place.sbatch`.

## Run record (MEASURED from `sacct` and the job logs)
| Job | What | Partition, CPUs | Limit | Result |
|---|---|---|---|---|
| 32359412 | `search.sbatch`, first run | short, 128 | 2 h | `TIMEOUT` at 2 h 00 min 18 s, "Computing alignments"; `diamond_hits.tsv` empty. `place.sbatch` (32359421) was cancelled. |
| 32374778 | `search.sbatch`, second run (`myco_search`) | highclock, 32, 128 GB | 2 days | Completed in 4 min 38 s; 29,880 pairwise alignments, 6 queries aligned. |
| 32374779 | `place.sbatch` (`myco_place`) | highclock, 32, 64 GB | 12 h | Completed in 12 min 27 s: alignments and FastTree trees for DDGS, OMT and ATPG. |

The scripts here carry the resources of the second run. The sbatch files of the second run were not kept; these were reconstructed from `sacct` and the original scripts.

## Tables (`tables/`)
- `hits_per_query.tsv`, `query_overlap.tsv`, `genome_calls.tsv` come from `summarise.py`. Hit filter (PROPOSED): E-value at most 1e-20, query and subject coverage at least 0.5.
- `genome_calls.tsv` lists only the 2,254 genomes with hits in at least two of the three families. Gene distances are in gene positions on the same contig (`NA` when not on one contig or no GFF3).
- Not committed: `diamond_hits.tsv` (2.6 MB), alignments, trimmed alignments, FastTree trees and tip files. They are in `results/mycosporine_candidates/` of the worktree where the run was made, which is git-ignored.

## Reading limits
The three query families are broad (an EEVS-type DDGS and a catechol-OMT-type OMT). A hit is a family hit, not a mycosporine capability call. No tree was examined, and no horizontal gene transfer call is made.
