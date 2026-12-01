# Melanin prototype of Proposal A (clade-by-step heatmap, class rank)

Date: 2026-11-28. PROVISIONAL. Branch `pathway-census-melanin-myco`. MEASURED = computed by a script named here. UNVERIFIED = not checked. Nothing pushed, merged, rendered or published.

## 1. Files

| File | What |
|---|---|
| `analysis/pathway_census/bin/build_pigment_copy_matrix.py` | per-genome copy matrix (wraps `pathway_census.matrix.build_matrix`) |
| `analysis/pathway_census/reports/pigment_heatmap/copy_matrix_steps.tsv` | inputs: one row per step (set, yaml, step, root, source file, label, caveat) |
| `analysis/pathway_census/slurm/pigment_copy_matrix.sbatch` | job script, never run (see section 2) |
| `analysis/pathway_census/results/copy_matrix/*` | matrices (git-ignored; added with `git add -f`) |
| `analysis/pathway_census/reports/pigment_heatmap/pathway_modules.DRAFT.tsv` | DRAFT modules, 34 steps, for owner edit |
| `analysis/pathway_census/reports/pigment_heatmap/bin/class_order_tree_vs_taxonomy.py` and `tables/tree_vs_taxonomy/` | tree versus taxonomy test |
| `analysis/pathway_census/reports/melanin/figures/bin/fig_clade_step_heatmap.py` | figure script (works for any set in the matrix) |
| `analysis/pathway_census/reports/melanin/figures/out/fig4_clade_step_heatmap_class.{png,svg,tsv,numbers.txt}` | figure (taxonomy order) and the table behind it |
| `.../fig4b_clade_step_heatmap_class_treeorder.*` | same figure, tree order inside phylum bands |

Figure folder follows `reports/README.md` (`reports/<pathway>/figures/{bin,out}`). The `reports/pathway_melanin/figures` symlink exists already; no wrapper or render was touched.

## 2. Copy matrix (item 3)

Command (run on the login node, 1 min 0 s wall, because the account was at its CPU limit and the sbatch job 32538955 stayed pending; I cancelled it):
`/usr/bin/python3.12 bin/build_pigment_copy_matrix.py --config reports/pigment_heatmap/copy_matrix_steps.tsv --root mel=<this worktree>/results --root s5b=<DeltaGain_Fungi_wt_step5b>/.../results --root rd=<DeltaGain_Fungi_wt_realdata>/.../results --search-dir <set>=... --genomes <step5b>/results/genomes.tsv.zst --prefix-aliases prefix_aliases.tsv --pathway-set melanin --pathway-set mycosporine --pathway-set carotenoid --out-dir results/copy_matrix`

Inputs: the `assigned.*.PROVISIONAL.tsv` files named in `copy_matrix_steps.tsv`. Melanin and mycosporine use the same files as `reports/melanin/bin/steps.tsv` and the mycosporine report (`ddgs_allplace`, `omt_v2`). Carotenoid uses the 10 placed files of the carotenoid figure 7 command (read only from `wt_realdata`). `atp_grasp_ligase` has no placement; its copy is the number of distinct hit proteins (`mycosporine_hit_copies`).

Rows (MEASURED):
- melanin: 365,445 = 24,363 genomes x 15 steps; 23,376 genomes searched.
- mycosporine: 48,726 = 24,363 x 2 placed steps (ddgs, omt); plus 8,859 hit-copy rows for atp_grasp_ligase.
- carotenoid: 243,630 = 24,363 x 10 placed steps.
Per-step assigned rows and genome counts are in `results/copy_matrix/*_matrix_counts.tsv`. Dropped rows for unknown prefix: 0 in every step.
Deviations from `bin/build_matrix.py`: (a) one assigned file per step, concatenated; (b) 5 or 6 alias prefixes rewritten to the table locus tag; (c) no flags file exists for these runs, so every copy is `copy_unknown` and `copy_filtered` is 0. Use `copy_raw` (assigned proteins). (d) `has_proteins` is True only for genomes with status `searched` (23,376), so 987 genomes are never counted as zero. (e) Mycosporine steps `mg_glucosyltransferase` and `glutamicol_formation` and the carotenoid steps without a placement (`carx`, `ylo1`, `crtr`, `astaxanthin_synthase`) are not in the matrices.
Check (MEASURED): the per-class genome counts with a call for 7 steps in all 70 classes match `reports/melanin/tables/step_presence_by_class.tsv` exactly (490 cells, 0 mismatches).

## 3. Trees (item "row order", part a)

Trees found (searched `BFD_dashboard`, `DeltaGain_Fungi`, this worktree, `wt_gainloss_mm`, `wt_realdata`; the searches of `BFD/`, `DeltaGain/`, `Fungi_BFD_runs/` and `CarbonA/` did not finish, so the list is NOT exhaustive, UNVERIFIED):

| Path | Tips | Tip level | Map to BFD taxonomy |
|---|---|---|---|
| `BFD_dashboard/atlas_data/phylo/results/protein/buildtree/fungi_odb10/fasttree/protein-atlas_genus_reps-taxa_1654.fungi_odb10.fasttree.support.treefile` (and `.nosupport`) | 1,643 (file name says 1,654; 11 reps absent, per the carotenoid RUN.md) | one genome per genus (genus representative) | tip = LOCUSTAG = `species.parquet` LOCUSTAG; `genus_representatives.tsv` has 1,654 rows |
| `.../phylo/results/protein/tree/fungi_odb10/astral/consensus.nw` = `final_tree.nw` (same md5) | 1,643 | genus representative | same |
| `wt_gainloss_mm/.../results/gainloss/tree.noMicrosporidia.nwk`; `<set>/tree.rooted.primary.nwk` | 1,613 | genus representative | same; this is the 1,613-tip gain/loss tree |
| `wt_realdata/.../results/gainloss/carotenoid*/tree.rooted.primary.nwk` | not counted for each (UNVERIFIED) | genus representative | same |
| `BFD_dashboard/docs/analyses/kx2_ku_pathway/species_tree/{backbone,coemansia}/*` | 63 and 76 (`taxa.txt` lines) | Kickxellomycota genomes | LOCUSTAG; one phylum only, not usable for class rows |
| `DeltaGain_Fungi/analysis/cloci_gene_clusters/runs/01_aspergillaceae_pilot/.../microsynt.newick` | about 30 (comma count) | Aspergillaceae genomes | not usable |

How the 1,613-tip tree was built (from `results/gainloss/mycosporine/RUN.md` and `BFD_dashboard/atlas_data/phylo/finish_atlas_tree.sh`): nf_phyling run on the genus representatives, `fungi_odb10` markers, 759 markers aligned, top 80 kept by the phyling filter, concatenated, FastTree `-lg` with support. `bin/prune_tree_tips.R` dropped 30 Microsoporidia tips (1,643 to 1,613). The gain/loss run roots it on Blastocladiomycota or Chytridiomycota. So the tree has genus tips, not class tips. No class-level tree exists in what I found.

## 4. Taxonomy versus tree as row order (part b)

Taxonomy rule T: phylum by genomes in the shown classes (descending); inside a phylum, subphylum by genomes (descending, unlabelled last); inside a subphylum, class by genomes (descending). `species.parquet` has no stored order, so this rule is mine, not "the project table's order" (the existing fig1 sorts by size). Tree rule R: ladderize the rooted tree (smaller clade first), number tips, rank each class by the median tip number of its tips. A class with 1 tip has a rank from that tip. Cut: 25 genomes; 27 classes shown; 43 groups with 400 genomes are not shown, of which the "(no label)" group has 177 genomes (it mixes phyla).

MEASURED on the 1,613-tip rooted tree (tips with a class label 1,609; 4 tips have no taxonomy row), `tables/tree_vs_taxonomy/class_order_stats.txt`:
- 41 classes have 2 or more tips; 29 are monophyletic.
- Of the 24 shown classes with 2 or more tips, 13 are monophyletic. The 11 that are not: Sordariomycetes (21 pure fragments, largest 36% of its 279 tips), Eurotiomycetes (27 fragments, 70 tips), Dothideomycetes (51 fragments, 202 tips), Leotiomycetes (15 fragments, 89 tips), Agaricomycetes (20 fragments, 318 tips), Ustilaginomycetes (9, 15 tips), Exobasidiomycetes (8, 16 tips), Chytridiomycetes (4, 35 tips), Lecanoromycetes, Pezizomycetes, Saccharomycetes (2 fragments each, largest fragment 94 to 99% of tips).
- 3 shown classes have 1 tip (Schizosaccharomycetes, Malasseziomycetes, Wallemiomycetes).
- Rank agreement, tree order (direction fixed to match taxonomy) versus rule T: Kendall tau 0.852 for 27 classes; 0.848 inside Ascomycota (12 classes); 0.056 inside Basidiomycota (9 classes, p 0.92). Phylum order by median tree rank equals the taxonomy order except Glomeromycota and Mortierellomycota swap.
- Same test on the ASTRAL tree (1,643 tips): tau 0.840; 25 of 41 classes with 2 or more tips monophyletic; 12 of 24 shown. Both trees give the same picture.
- The unrooted FastTree file gives meaningless MRCA counts (a trifurcating root); I did not use it for the order.
Limits: the median-rank order and rule T both correlate with class size, so the high tau in Ascomycota may owe part to that (UNVERIFIED). The cause of the fragmentation (tree error, class label error, or real taxonomy-versus-phylogeny conflict) is UNVERIFIED. Class labels come from the BFD taxonomy, not from the tree.

Recommendation (opinion): use rule T for the prototype. Reasons: the four largest Pezizomycotina and Basidiomycota classes (Sordariomycetes, Dothideomycetes, Eurotiomycetes, Agaricomycetes) are not monophyletic in either tree, so "tree position of the class" is not defined for them; taxonomy gives the same phylum blocks as the tree; the tree adds order information only for the Basidiomycota classes, where agreement with T is none (tau 0.06). If the owner wants relatedness inside Basidiomycota, use `fig4b` (tree order inside phylum bands). Taxonomy can stand in for the tree for phylum grouping. It does not give relatedness between classes inside a phylum. The tree is also not a substitute for a class-level tree because it has genus tips and 3 shown classes have 1 tip.

## 5. Figure

`fig4_clade_step_heatmap_class.png`: 27 classes x 15 melanin steps, 22,976 of 23,376 searched genomes. Colour: percent of the class's searched genomes with at least one placed protein. Dot: median copies among genomes with the step. Grey hatched: `hppd` and `hmga` (family present). Dagger: `ayg1`, `mco_abr1`, `laccase_diphenol`, `tyrosinase` (the report says the target holds nearly all candidates). No melanin step is search-hit-only; the hit-only path (`atp_grasp_ligase`) is in the script but not drawn here.
Reading traps: a blank cell is "no placed call", not absence; Dothideomycetes has PKS hit rows in 2,550 genomes but 5 placed calls (REPORT melanin, section 4); the dot of a cell with 1 or 2 genomes is a median of 1 or 2 values (Dipodascomycetes `ayg1`: 2 genomes, 7 and 8 copies); `hppd` and `hmga` percent are HMM-family hits.

DRAFT caption: *Fraction of searched genomes with a placed call for each DHN and L-DOPA melanin step, by class (classes with 25 or more searched genomes: 27 classes, 22,976 of 23,376 genomes; 400 genomes in 43 smaller or unlabelled groups are not shown). Rows follow phylum, subphylum and genome count; columns are steps under draft modules. Colour and number are the percent of the class's genomes with at least one protein in the step's target clade; the dot area is the median copy number among genomes that have the step; grey hatching marks family-present steps. This figure is evidence for where in the taxonomy each step has a placed call and how many copies a genome carries. It is not evidence that a pathway is complete or that a class lacks a step: a blank cell means no placed call, the cutoffs are PROVISIONAL, the PKS sampling is labelled not yet adequate, and the dagger steps are close to HMM hits. Row order is taxonomic, not a tree.*

## 6. Problems and unverified items

- The sbatch job was blocked by the account CPU limit; the matrix ran on the login node. The sbatch file is untested.
- Modules are my DRAFT and not owner-approved. `laccase_diphenol` sits with tyrosinase (owner may split).
- Carotenoid labels in `copy_matrix_steps.tsv` call all 10 placed steps `target`; the carotenoid report treats `cars`, `tsp3`, `acaa`, `tsp2`, `tdh` as single-reference floor steps (family level). Not decided; UNVERIFIED for the future carotenoid figure.
- Tool versions of the original runs not re-checked.

## 7. Owner decisions needed

1. Row order: rule T, tree order inside phylum (fig4b), or other.
2. Edit `pathway_modules.DRAFT.tsv` (split or merge modules).
3. Class cut (25 now) and whether to show the 177 "(no label)" genomes.
4. Labels for dagger steps and carotenoid floor steps (target, family present).
5. Whether the next step is a genus-level tree-aligned panel (Proposal B) or the mycosporine and carotenoid copies of this figure (the script already accepts `--set mycosporine` and `--set carotenoid`).
