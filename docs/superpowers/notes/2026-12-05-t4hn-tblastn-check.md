# t4hn_reductase tblastn check in genomes without a t4hn call

Date: 2026-12-05. MEASURED unless marked. Scope: the 102 genomes where `t4hn_reductase` is absent in `melanin_dhn/calls.tsv` and at least one other DHN step is present. Tables and scripts are in `2026-12-05-t4hn-tblastn-check/`.

## Method
- tblastn (NCBI BLAST+ 2.17.0) of the five references in `refs/melanin_dhn/t4hn_reductase.faa` against each genome's scaffolds, e-value 1e-5. Job 32750784 (intel, 8 CPUs, 102 genomes, about 10 minutes).
- A passing hit: identity ≥ 40% and query coverage ≥ 50% (query span / query length).
- Overlap test: each passing hit against the CDS of the genome's GFF3.
- Protein test: the proteins under passing hits, searched with DIAMOND blastp 2.1.7 against the same five references.

## Results
- Genomes with a passing hit: 55 of 102. Passing hits in total: 373.
- Every passing hit overlaps an annotated CDS. None lies in unannotated sequence.
- The overlapping CDS give 85 proteins. Their best reference hit has median identity 53%, best 76%.
- Placement labels of these 85 proteins in `t4hn_reductase` (step5b, `assigned.PROVISIONAL.tsv`): 32 unassigned, 53 not in the table. No protein is assigned.
- By identity and coverage of the best reference hit:
  - 6 proteins (not in the table): identity ≥ 60% and coverage ≥ 70%.
  - 44 proteins (not in the table) and 32 unassigned: identity 40 to 60%, or coverage below 70%.
  - 3 proteins (not in the table): identity below 40%.

## Reading
- The absence in `calls.tsv` may not reflect the absence of a homologous gene in these genomes. The step5 search did not pass 53 of the 85 proteins, and placement rejected 32 more.
- The 6 strong hits need a check before any claim. These are candidate t4hn orthologs that the pipeline did not call. The check is a tree placement of these proteins with the t4hn references.
- The 40 to 60% group may include other short-chain dehydrogenases. This was not tested. It needs a family tree to separate it from t4hn.
- Not done: no tree, no gene-model check of the 6 strong hits, no expression data.
- Consequence for section 3.7: the co-loss analysis for `t4hn_reductase` depends on a call that this check shows is incomplete. The matched-null q values in 3.7 are for the placed step and should be read with this limit.

## Caveat on the summary script
The first version of `t4hn_tblastn_summary.py` computed query coverage from the alignment length. It was fixed to use the query span before the results above were produced.
