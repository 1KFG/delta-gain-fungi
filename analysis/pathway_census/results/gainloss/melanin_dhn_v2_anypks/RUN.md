# Any DHN PKS with the four non-PKS placed DHN steps (after the relabel of 2026-11-29)

Date: 2026-11-30. As `../melanin_dhn_anypks/RUN.md` with the changes of `../melanin_dhn_v2/RUN.md` (no t4hn_reductase, no ayg1, mco_abr1 without the 254). `calls.tsv` = t3hn_reductase, scytalone_dehydratase, laccase_abr2, mco_abr1 plus `any_dhn_pks` (`bin/add_union_step.py --drop-members`): 402 present tips in the tree. ASR and permutation run done (session job). Null: see below. Permutation q (40 tests): co-loss of any_dhn_pks with scytalone_dehydratase 15 (0.0032), laccase_abr2 6 (0.0032), mco_abr1 6 (0.010), t3hn_reductase 4 (0.030).


## Null (completed 2026-11-30)
Job 32599069 COMPLETED (4 tasks x 500 replicates, 42 to 46 min each; sim_counts 20,000 rows = 500 x 40 tests). Matched null: 0 of 40 tests with q below 0.05 (smallest q 0.107: any_dhn_pks with scytalone_dehydratase co-loss 15 vs 2.92 and co-gain 2 vs 0.11, with laccase_abr2 co-loss 6 vs 0.59). Pagel not run. Before: 6 of 84 at q 0.014 to 0.028.
