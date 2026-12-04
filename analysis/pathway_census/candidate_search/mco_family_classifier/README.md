# MCO family classifier (profile HMMs), 2026-12-03

Status: PROVISIONAL. MEASURED = read from a file or run named here. UNVERIFIED = not checked.

Question: which multicopper-oxidase (MCO) family is each Chytridiomycetes and Mortierellomycetes laccase-search hit closest to, without a tree and without a root?

## Method (scripts in this folder; run from `analysis/pathway_census`; mafft 7.505, hmmer 3.4)
1. `fetch_labelled.py`: reviewed UniProt entries (REST, queries in the script), family set by protein name, EC number and lineage. 9 families, 152 sequences: plant laccase 45, basidiomycete laccase 23, ascomycete laccase 21, ascomycete other MCO 17 (pigment and other named MCOs), bacterial MCO 13, plant ascorbate oxidase 11, fungal Fet3-type ferroxidase 10, ceruloplasmin type 9, *Cryptococcus* laccase 3. Labels follow the annotation; many UniProt functions are by similarity. `tables/labelled_sets.tsv`.
2. `build_loo.py`: mafft L-INS-i alignment and `hmmbuild` per family; leave-one-out (the own-family HMM is rebuilt without the held-out sequence from the family alignment; the alignment is not remade). `tables/loo_scores.tsv`, `tables/loo_confusion.tsv`.
3. `apply_classifier.py`: full-length proteins scored with `hmmsearch` (-Z 1000). Call = best family if the best score is at least the lowest own-family score among correct leave-one-out calls and the margin to the second family is at least 20 bits; else unassigned. Applied to the 571 proteins of the Chytridiomycetes and Mortierellomycetes check (all 535 Chytridiomycetes and Mortierellomycetes candidates plus controls). `tables/classifier_calls_chy_mort.tsv`.

## Leave-one-out (MEASURED)
143 of 152 correct (94.1%). Basidiomycete laccase 23/23, Fet3-type 10/10, plant laccase 45/45, plant ascorbate oxidase 11/11, ceruloplasmin type 9/9, bacterial 13/13, *Cryptococcus* 3/3. The 9 errors are inside the ascomycete group: ascomycete laccase 18/21 (3 to other MCO), ascomycete other MCO 11/17 (3 to laccase, 3 to Fet3-type). The ascomycete labels are mixed, so the split inside Ascomycota is not reliable. Leave-one-out does not test a lineage with no labelled member.

## Chytridiomycetes and Mortierellomycetes (MEASURED)
Calls (tree side = the run 2 laccase tree: target or other side):

| Class | Tree side | Basidiomycete laccase | Ascomycete laccase | Ascomycete other MCO | Fet3-type | Unassigned |
|---|---|---:|---:|---:|---:|---:|
| Chytridiomycetes | target (19) | 19 | 0 | 0 | 0 | 0 |
| Chytridiomycetes | other side (107) | 23 | 14 | 1 | 5 | 64 |
| Mortierellomycetes | target (16) | 16 | 0 | 0 | 0 | 0 |
| Mortierellomycetes | other side (393) | 6 | 0 | 20 | 135 | 232 |

- All 35 target proteins are called basidiomycete laccase. Best scores: Chytridiomycetes 481 to 592 (median 542), Mortierellomycetes 364 to 616 (median 468). Basidiomycete laccases score a median 820 against their own HMM in leave-one-out (minimum 262). The scores of the 35 are therefore well below a typical member of the family, and the margin to the second family is at least 151 bits (median 205) for Chytridiomycetes and at least 75 bits (median 207) for Mortierellomycetes.
- The tree side does not match the HMM call. 23 Chytridiomycetes proteins on the other side are also called basidiomycete laccase, and 14 ascomycete laccase. The 19 target proteins are about a third of the 56 laccase-like Chytridiomycetes proteins by HMM. The tree side was therefore not a classification.
- Mortierellomycetes: all 22 proteins called basidiomycete laccase (16 target, 6 other side) lack the type 1 copper motif H-C-H-x3-H-x4-[LFMIVA] (0 of 22). The 135 called Fet3-type have it (135 of 135). The laccase-like Mortierellomycetes proteins are a group without the type 1 site.
- Chytridiomycetes: 40 of 42 called basidiomycete laccase and 14 of 14 called ascomycete laccase have the type 1 motif.

## Limits
The classifier can only assign to the 9 labelled families. A lineage not among them is assigned to the nearest family, so "basidiomycete laccase" means nearest, not member. No chytrid or Mortierellomycetes sequence is in the labelled sets (reviewed UniProt has none). Scores were computed on full proteins; the HMMs do not test the type 1 site. UniProt labels were not checked entry by entry. Next: a dense tree with the labelled families as references and an outgroup-free (unrooted) readout, then a focused tree (IQ-TREE 3.0.1, `module load iqtree/3.0.1`).
