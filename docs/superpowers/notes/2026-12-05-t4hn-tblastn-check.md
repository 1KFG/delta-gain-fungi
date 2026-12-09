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

## Placement with an SDR outgroup (PROVISIONAL)

- Input: 96 sequences in `placement2_input.faa` (the 5 t4hn references, the 85 proteins under passing hits, and 4 SDR outgroup proteins, OUT_Q4WB99, OUT_Q4X117, OUT_Q4WR19, OUT_Q4WKX1). Alignment: `placement2_aln.faa`. Tree: IQ-TREE 3.0.1, Q.PFAM+I+G4, ModelFinder, 1,000 UFBoot. Wall-clock 39 min 44 s. Files: `placement2.contree`, `placement2.iqtree`, `placement2.log`.
- In the ML tree, the outgroup was not monophyletic. Target protein F12E855A_005227 sat inside the outgroup clade on a long branch (length 5.04).
- Check: that one tip was removed from the tree, and the tree was rooted on the outgroup. No tree was re-run. With F12E855A removed, the four outgroup tips are monophyletic. The rooting is a post hoc choice made after seeing this result. Treat it as a sensitivity step.
- Candidate joins on the rooted tree (UFBoot at the joining node):

| Candidate | Nearest reference | UFBoot at join | Clade tips | Reference(s) in clade | Outgroup in clade |
|---|---|---|---|---|---|
| F1FBD2D2 | A7DWM4 | 99 | 3 | A7DWM4 | no |
| F367266E | A7DWM4 | 100 | 7 | A7DWM4 | no |
| F8F055B1 | E9QUT3 | 100 | 2 | E9QUT3 | no |
| FA5D32D6 | A7DWM4 | 100 | 7 | A7DWM4 | no |
| FC9EFE31 | A7DWM4 | 100 | 7 | A7DWM4 | no |
| FF3C82E0 | Q9HFV6 | 100 | 4 | Q9HFV6, W3XAA0, F8WTI4 | no |

- The FF3C82E0 join had no support value in the unrooted tree, because its joining node was the root-level split. After rooting, that split is a monophyletic group of 4 tips at UFBoot 100 (checked against the unrooted tree).
- Test of t4hn membership: the five reference proteins are not monophyletic on the rooted tree. Their smallest common clade has 84 tips, and 79 of those are not references. A group of references that does not form a clade cannot show that the candidates belong to the reference group.
- Reading: every candidate joins a clade that holds a t4hn reference, and the outgroup is outside those clades. The reference set itself does not form a clade in this tree. Membership is therefore not established. The result is that the candidates sit in the same broad SDR region as the references. It does not separate t4hn from other family members.
- Next step if the question stays open: a larger SDR outgroup or a set of reviewed t4hn sequences from more lineages, so the reference group can be tested as a clade.

## Broader SDR outgroup (job 32761932): did not resolve the placement

- Sample: 60 genomes; Pfam PF00106 (adh_short) hits, 7,948 candidates. Removed 3,256 with DIAMOND hits to the t4hn references or the 87 target proteins (e ≤ 1e-5). Kept 4,692. Sampled 40 (one per genome, seed 42).
- Tree: 136 tips (92 target and reference, 40 new SDR, 4 original OUT_), Q.PFAM+I+G4, UFBoot 1,000. Files in `overlap_check/sdr_outgroup/`.
- The outgroup is not monophyletic. Its smallest clade holds 131 tips. For 34 of the 40 new SDR sequences, at least 5 of the 10 nearest tips are target proteins. The Pfam adh_short family covers the whole SDR superfamily, so a random SDR does not sit outside the target group.
- Consequence: the tree cannot be rooted on the outgroup. The candidate joins and the reference-clade test were not computed on a rooted tree, and no membership call follows.
- Status (owner decision, 2026-12-06): the placement is unresolved. Membership of the six candidates in the t4hn family is not established. Further work needs an outgroup from a clearly different SDR family (for example, reviewed sequences of families with known function) or more reviewed t4hn sequences.
- Correction: `overlap_proteins.faa` holds 87 sequences. Earlier text in this note and in the synthesis report says 85.

## Further outgroup attempts (2026-12-08): unresolved, no usable outgroup

- FabG outgroup (job 32823775, 17 reviewed bacterial FabG, one per genus): the outgroup is monophyletic. The five t4hn references are not a clade (MRCA 83 tips, 78 non-references). Criterion not met.
- Tropinone outgroup (job 32833325): cancelled before it ran, replaced by the Carpinus run.
- Carpinus outgroup (job 32834873, outgroup A0A5N6KZA8, *Carpinus fangiana*, 67.7% identity to A7DWM4; plus 6 plant tropinone reductases as copies): the outgroup is one tip at the base, with nearest neighbours F1FBD2D2_000869, F65D1F27_004449 and A7DWM4. The plant tropinone copies fall inside the same 96-tip clade as the references. The five references are not a clade. Criterion not met.
- Reading: none of these outgroups separates the t4hn references from the candidates. The candidates sit in the same broad SDR region as the references. No membership call is made.
- Status (owner decision, 2026-12-08): unresolved; no usable outgroup. Next steps, if reopened: a bacterial SDR class clearly separate from fungal THN reductases, or a broader reference set, judged on the criterion above.
