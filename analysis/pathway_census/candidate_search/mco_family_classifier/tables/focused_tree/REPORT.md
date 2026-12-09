# Focused MCO tree: Chytridiomycetes and Mortierellomycetes target calls (2026-12-05)

Status: MEASURED from the files named below. Interpretation is marked PROPOSED. Not verified: enzyme activity, structure, and family membership beyond the labelled references.

## Question
Are the 42 Chytridiomycetes and 22 Mortierellomycetes proteins that the classifier calls laccase-like (basidiomycete laccase family) true laccases, and which labelled family do they sit with?

## Data
- Labelled references: 152 (family from UniProt annotation; `candidate_search/mco_family_classifier/labelled/`).
- Focal proteins: 64 (42 Chytridiomycetes, 22 Mortierellomycetes).
- Dense set: 775 sequences, 487 alignment columns after gappy trim (clipkit `-g 0.5`). Job 32705331. Model Q.PFAM+R4 (BIC). Source: `results/mco_dense_tree/dense.log`.
- Focused set: 194 sequences, 487 columns (all focal, all labelled references of 4 laccase/ferroxidase families, 40 Agaricomycete or Geminibasidiomycete representatives from the 136-leaf clade, outgroup MCO families). Job 32713949. Source: `results/mco_focused_tree/focused_set.tsv`.

## Results

### 1. Dense tree (unrooted, 775 sequences)
- Chytridiomycetes "target" proteins (19): one clade, UFBoot 96, nearest labelled family basidiomycete laccase.
- Chytridiomycetes "other-side" proteins (23): nearest labelled family Fet3 ferroxidase (MEASURED, nearest-reference patristic distance, median 2.06 for the 19 targets, 1.3 to 2.4 across all 42).
- Mortierellomycetes target proteins (16): one clade, UFBoot 98, with 5 other Mortierellomycetes focal proteins inside.

Source: `results/mco_dense_tree/dense.contree`, `dense.log`. Nearest-reference analysis: `candidate_search/mco_family_classifier/` (script not committed; see Commit section).

### 2. Focused tree (194 sequences, ML, Q.PFAM+R4)
Source: `results/mco_focused_tree/focused.contree` (ML tree with UFBoot support), `focused.iqtree`.
- Mortierellomycetes (22 focal): clade, UFBoot 99. No other taxa inside.
- All 64 focal proteins: smallest enclosing clade has 146 leaves, UFBoot 90. The clade also contains 82 non-focal taxa: 39 Agaricomycete representatives, 23 basidiomycete laccase references, 10 Fet3 references, 9 ascomycete laccase references, 1 other representative.
- Chytridiomycetes (42 focal): not monophyletic. Their smallest enclosing clade is the same 146-leaf clade, which contains all 22 Mortierellomycetes.
- Nearest labelled reference for 41 of 42 Chytridiomycetes and all 22 Mortierellomycetes: basidiomycete laccase. One Chytridiomycetes protein is nearest to Fet3 ferroxidase. One Mortierellomycetes-set nearest-reference call was *Cryptococcus* in the dense tree (not in focused).

### 3. Rooted figure
- Rooted on the 13 bacterial MCO references, which are monophyletic (UFBoot 96).
- Figure: `candidate_search/mco_family_classifier/figures/focused_tree_rooted_bacteria.{png,pdf}`, drawn with ggtree (`plot_focused_tree.R`).
- Node dots mark UFBoot >= 95 (94 nodes).
- Rooting is on the bacterial clade as requested. The ML tree is not rooted in the output file.

### 4. AU test (ML tree vs four constrained trees, 10,000 RELL replicates)
Source: `results/mco_focused_tree/au.iqtree`. Tree order in `au_trees.nwk`: 1 ML, 2 H_basidio, 3 H_fet3, 4 H_asco, 5 H_cryp.

| Tree | ln L | ΔlnL | p-AU | p-SH | p-KH |
|---|---:|---:|---:|---:|---:|
| ML (free) | −87,358.0 | 0 | 0.997 | 1.000 | 0.996 |
| H_basidio (focal + basidiomycete laccase) | −88,414.8 | 1,056.8 | 2.1e-45 | 0 | 0 |
| H_fet3 (focal + Fet3 ferroxidase) | −87,451.0 | 93.0 | 0.0049 | 0.108 | 0.0038 |
| H_asco (focal + ascomycete laccase) | −87,483.9 | 125.9 | 0.00024 | 0.041 | 0.0002 |
| H_cryp (focal + *Cryptococcus* laccase) | −87,499.6 | 141.6 | 2.9e-05 | 0.022 | 0 |

Reading: the ML tree is the only tree not rejected by p-AU. H_fet3 is rejected by p-AU and p-KH but not by p-SH (0.108). The constraints force one labelled family to be sister to the focal set. They do not test whether Chytridiomycetes and Mortierellomycetes are separate.

## Interpretation (PROPOSED)
- The focal set forms one clade of 146 leaves with labelled laccase and Fet3 references. It does not fall cleanly within the basidiomycete laccase family, and a Fet3-sister placement is the closest alternative.
- Mortierellomycetes are a well-supported clade (UFBoot 99) with basidiomycete laccase as nearest family. This supports a laccase-like family assignment, but not that they are laccases in function.
- Chytridiomycetes are split across the focal clade, so the "target" call is not one clade. A single-family call for all 42 is not supported.

## Not done
- No enzyme assay, structure, or ferroxidase-residue check on the focused set. The earlier ligand/T1-site test is in `candidate_search/laccase/`.
- No rooting test beyond the bacterial outgroup; the bacterial root is on UFBoot-supported monophyly only.
- No separate constrained test of Chytridiomycetes vs Mortierellomycetes.
- No reconciliation against a species tree (GeneRax not installed).

## Files
- Tree: `results/mco_focused_tree/focused.contree`, `focused.treefile`, `focused.iqtree`.
- AU: `results/mco_focused_tree/au.iqtree`, `au_trees.nwk`, constrained trees `constr_*.treefile`.
- Set: `results/mco_focused_tree/focused_set.tsv`.
- Figure: `candidate_search/mco_family_classifier/figures/focused_tree_rooted_bacteria.png`.
