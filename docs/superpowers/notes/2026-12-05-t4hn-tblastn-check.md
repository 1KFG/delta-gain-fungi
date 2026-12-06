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

## Placement check of the six strong candidates (PROVISIONAL)

- Input: the 5 t4hn references, the 85 proteins under passing hits, and the 6 candidates with identity ≥ 60% and alignment length ≥ 70% of the reference (`strong_candidates.tsv`). Alignment: mafft 7.505 `--auto` (92 sequences). Tree: IQ-TREE 3.0.1, ModelFinder, ML tree. Files in `overlap_check` (`placement.treefile`, `placement.log`).
- Ultrafast bootstrap (1,000 replicates) finished. Best-fit model Q.PFAM+I+G4 (BIC). Wall-clock 1 h 10 min.
- The tree is unrooted and has no outgroup from other short-chain dehydrogenase families. The five references are not monophyletic in it (their smallest common clade is the whole tree). Monophyly with the references cannot be tested here.
- Nearest reference for each candidate (patristic distance) and the smallest clade containing that candidate and that reference:

| Candidate | Nearest reference | Distance | UFBoot at joining node | Clade size (tips) | Non-reference, non-candidate tips in clade |
|---|---|---|---|---|---|
| F1FBD2D2 | A7DWM4 (*Sordaria*) | 0.505 | 100 | 3 | 1 |
| F367266E | A7DWM4 | 0.730 | 100 | 7 | 2 |
| F8F055B1 | E9QUT3 (*A. fumigatus* arp2) | 0.914 | 99 | 2 | 0 |
| FA5D32D6 | A7DWM4 | 0.766 | 100 | 7 | 2 |
| FC9EFE31 | A7DWM4 | 1.225 | 100 | 7 | 2 |
| FF3C82E0 | Q9HFV6 (*Pyricularia*) | 0.884 | no value (unresolved) | 92 | 81 |

- Reading: five candidates join a t4hn reference at UFBoot 99 to 100, in clades of 2 to 7 tips with at most two other proteins. FF3C82E0 has no support value at its joining node and does not resolve to a small clade.
- Support says the five small clades are stable within this alignment. It does not say that they are t4hn. Without an outgroup, the same clades could be other members of the family.
- Without an outgroup, these clades do not establish t4hn membership. The candidates could be other members of the same family. A tree with a broader SDR outgroup is needed for that.
