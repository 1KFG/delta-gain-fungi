# Report layout review: pathway step presence in a phylogenetic context

Date: 2026-11-28. Read-only design review. No report file was edited. No figure was built. Nothing was rendered or pushed.

Labels used in this note: MEASURED = read from a file or seen in an image named here. RECOMMENDATION = an opinion of the reviewer. UNVERIFIED = not checked.

## 0. Scope, sources and limits

Owner question: is the information presentation helpful to show which pathway steps are present in a phylogenetic context across fungi (presence, copy number, gain and loss)?

What was read:

- `CLAUDE.md`, `WRITING.md`, `reports/README.md`, `reports/_quarto.yml` (main checkout).
- Carotenoid, melanin and mycosporine reports in the worktree `DeltaGain_Fungi_wt_melanin` (branch `pathway-census-melanin-myco`, commit `1c867bc`): `analysis/pathway_census/reports/{carotenoid,melanin,mycosporine}/REPORT.md`, wrappers `reports/pathway_{carotenoid,melanin,mycosporine}/index.qmd`.
- DNA repair results in the worktree `DeltaGain_Fungi_wt_dnarepair` (commit `dc78b84`): `analysis/pathway_census/results/step5/dna_repair_v3/*.PROVISIONAL.tsv` and the note `docs/superpowers/notes/2026-11-28-dna-repair-rebuild-18-trees.md`.
- ROS and metal: only the file `DeltaGain_Fungi_wt_rm_place/analysis/pathway_census/results/step5/ros_metal/step_labels.tsv` (first lines).

Limits of this review:

- **The local `main` checkout is behind `origin/main`.** The local `reports/` folder has no `pathway_carotenoid/`. `origin/main` (commit `99b26a6`, PR 21) has `reports/pathway_carotenoid/index.qmd`. The carotenoid report was read from the melanin worktree. `git diff --stat origin/main HEAD -- analysis/pathway_census/reports/carotenoid` in that worktree gave no output, so the copy read is the merged one.
- The rendered HTML pages were not opened. The live site was not opened. Statements about the pages come from the Markdown source and the PNG files.
- Figures viewed with the Read tool (MEASURED): carotenoid `fig7_presence_by_class.png`, `fig9_tree_presence.png`, `fig10_gain_loss_counts.png`; melanin `fig1_step_presence_by_class.png`, `fig2_four_class_by_clade.png`; mycosporine `fig_presence_by_class.png`; `results/gainloss/melanin_dhn/gl_melanin_dhn_tree.png`.
- Figures not viewed (UNVERIFIED content; captions were read for some): carotenoid figures 1 to 6, 8, 11 to 15; melanin `fig3_rule_sensitivity.png` and the four `gl_melanin_*` figures on the page; all mycosporine figures other than the class heatmap.
- The reports were not read in full. Sections on methods, cutoffs, owner decisions and negative results were read only as headings.

## 1. What each page shows now

All three pathway pages are thin wrappers (10 lines) that include one `REPORT.md`. This follows `WRITING.md` rule 1.

### 1.1 Carotenoid (merged, 586 lines)

Sections (MEASURED, headings of `REPORT.md`): "What this is, and where it stops being reliable"; "1. Findings so far"; "2. The pathway, its references and the hits per step"; "3. Step 2"; "4. Step 4: the genome-wide search"; "5. What a high cutoff misses"; "6. Step 5 pilot" with 6b, 6c, 6c-2; "6d. Which taxonomic groups have the steps"; "6e" sensitivity audit; "6f" cutoff tests; "6f-2" single-reference steps; "6g. Are the steps gained and lost together?"; "6h" null models; "7. Negative and unresolved results"; "8. What would change this"; "9. Methods".

Figures and tables that carry taxonomic or phylogenetic information:

| Item | What it encodes (MEASURED) |
|---|---|
| Step table, section 2 | 14 steps, references, decoys, cutoffs, candidate rows, genomes with a row. No taxonomy. |
| Figure 6, pathway diagram | Compounds and reactions. The caption says: "The diagram shows what is curated, not what is present in any genome." |
| Figure 7, `fig7_presence_by_class.png` | Heatmap. Rows = 28 classes with 25 or more genomes, `n` in the row label, horizontal lines between phyla. Columns = steps in three panels: "placed in a target clade" (10 steps plus a column "3 core carotenoid steps", dark blue), "search hit (held-out cutoff)" (`ylo1`, `astaxanthin synthase`), "search hit (decoy floor)" (`carx`, `crtr`, grey, labelled "(family present)"). Cell = percent of genomes with at least one call, printed as a number. |
| Figure 8, by order within Pezizomycotina | Same design, 26 groups with at least 40 genomes (caption; image not viewed). |
| Figure 9, `fig9_tree_presence.png` | Circular cladogram of the genus tree, 1,613 tips, no tip labels. Five rings (one per step): blue present, grey absent, orange no data. Arcs label classes and phyla with the tip count. |
| Figure 10 and table, section 6g | Bars: gains, losses and uncertain branches per step, ARD and ER models, parsimony range as diamonds. Table: present and absent tips, gains, losses, tip and internal edges. |
| Figures 11, 13 | Co-event counts against two null models (captions only). |

### 1.2 Melanin (draft PR 22, 548 lines)

Sections (MEASURED): "What this is..."; "1. Findings so far"; "2. The pathways, references and decoys" (2.1); "3. The genome-wide search"; "4. Placement per step" (4.1 to 4.3); "5. Step presence by clade"; "6. DHN melanin and L-DOPA melanin per species" (6.1 to 6.5); "7. Gain and loss"; "8. Owner decisions"; "9. Negative and unresolved results"; "10. What would change this"; "11. Methods".

| Item | What it encodes (MEASURED) |
|---|---|
| Table 3, by phylum | 8 phyla with 50 or more genomes plus a total row, 15 step columns. Cell = genomes with a placed call and percent. The table is 17 columns wide. |
| Figure 1, `fig1_step_presence_by_class.png` | Heatmap. Rows = 28 classes with 25 or more genomes, class size in brackets. Three panels: "DHN steps (placed)" 9 columns, "L-DOPA-pathway steps (placed)" 4 columns, "family present, not a placed step" (`hppd`, `hmga`, grey). Column labels are at the bottom. The image has no title. |
| Tables 5, 6 and Figure 3 | Presence rules per genome (`D_any`, `D_pks`, `D_route`, `L_route` and others) and their sensitivity. |
| Tables 7a to 7d and Figure 2, `fig2_four_class_by_clade.png` | Stacked bars per class (species 20 or more) and per order (species 50 or more): percent of species that are "DHN only", "L-DOPA only", "both", "neither". The unit is species, not genomes. |
| Section 7 tables and two figures | Gains, losses and uncertain branches per step; co-events against the matched null. |

### 1.3 Mycosporine (draft PR 22, 370 lines)

Sections (MEASURED): "What this is..."; "1. Findings so far"; "2. The pathway, its references, decoys and cutoffs"; "3. Search coverage"; "4. Search results per step"; "5. Tree placement" (5a to 5d); "6. What each result does and does not show"; "7. Step presence by phylum and class"; "8. Gain and loss"; "9. Owner decisions that apply"; "10. Negative and unresolved results"; "11. What would change this"; "12. Methods".

| Item | What it encodes (MEASURED) |
|---|---|
| Table "By phylum" | 13 phyla plus one row for 6 smaller groups plus a total. 5 call columns. |
| Figure 5, `fig_presence_by_class.png` | Heatmap. Rows = 30 classes with at least 25 genomes; the row label has the genome count and a 4-letter phylum tag. Two blue columns ("ddgs placed", "omt target (single ref.)") and three grey columns ("ddgs search hit", "omt search hit", "atp_grasp_ligase search hit"). The image has no title. |
| "Genera named in the literature" | A descriptive check per genus. |
| Section 8, two figures | Gain and loss counts of `ddgs` and `omt`; co-events against the matched null. |

### 1.4 DNA repair (no report page)

MEASURED: the DNA repair worktree has no DNA repair folder under `analysis/pathway_census/reports/` (only `carotenoid`) and no DNA repair wrapper under `reports/`. The results exist as tables and notes:

- `results/step5/dna_repair_v3/step_labels.PROVISIONAL.tsv`: 81 steps. Columns: `step`, `tree`, `label`, `flag_unstable_leaf_set`, `reason`, `treatment`, `note`. Labels: 46 `target`, 35 `family present`. For 21 steps the reason starts with "HMM hit only" and the treatment is "no tree".
- `step_calls.PROVISIONAL.tsv`: 54 step rows in 18 trees. Columns include `proteins_with_hit`, `target`, `other_side`, `genomes_with_hit`, `genomes_with_target_protein`, `tree_leaves`, `target_leaves`, `bootstrap_trees_with_target`, `target_edge_tbe`, `median_jaccard`, `label`.
- `before_after_rebuild.PROVISIONAL.tsv`: 54 rows, 25 columns, old and new values of the same quantities.
- In the note `2026-11-28-dna-repair-rebuild-18-trees.md`, section 3 shows the before and after table as a Markdown table with 15 columns.
- 8 pathway files exist (`pathways/dna_repair_{ber,hr,mmr,ner,nhej,tls,uv_direct}.yaml`, `dna_damage_sensing_checkpoint.yaml`). The step labels table has no pathway column.

### 1.5 What a reader can and cannot answer

| Question | Carotenoid | Melanin | Mycosporine | DNA repair |
|---|---|---|---|---|
| Per class, what share of genomes has each step? | Yes (Figure 7) | Yes (Figure 1) | Yes (Figure 5) | No. No table by taxon was found. |
| Per order? | Only within Pezizomycotina (Figure 8) | Not per step. Only the four classes of the species comparison (Figure 2, Table 7c) | No | No |
| Per phylum? | Not as a figure or table (text only, in 6d) | Yes (Table 3) | Yes (table) | No |
| Copy number per clade? | No | No | No | No |
| Copy number at all? | Yes, as text in per-step tables ("copies per genome: 1 in 9,435, 2 in 354, 3 in 191, 4 in 19, 5 in 1, 6 in 3", section 6b) | No. `grep` for "copy" or "copies" found no count in the melanin report. | Two rows: "Genomes with 1 copy; with 2 or more: 8,658; 102" (`ddgs`) and "9,237; 1,209" (`omt`) | No. `step_calls` has protein counts and genome counts per step, which give a mean only. |
| Is "target" versus "family present" visible? | Yes. Panel headers and the column labels "carx (family present)", "crtr (family present)". | Yes. Third panel header. | Partly. Grey columns are named "search hit", not "family present". | Yes, in the `label` and `reason` columns of the table. |
| Where on the tree is a step present? | Yes, roughly (Figure 9, 5 rings) | A ring figure exists (`results/gainloss/melanin_dhn/gl_melanin_dhn_tree.png`, 9 rings) but `REPORT.md` does not include it (`grep "gl_.*_tree"` gave no match). | Same: `gl_mycosporine_tree.png` exists and is not in the report. | No |
| On which branch was a step gained or lost? | No. Counts only (Figure 10, table). The caption of Figure 9 says: "it does not show where the steps were gained or lost". | No. Counts only. | No. Counts only. | No |
| Which steps make a complete route, per clade? | One column "3 core carotenoid steps" | Rules `D_route`, `L_route` in Tables 5 to 7, per species | "Joint presence" as text | No |

## 2. Weaknesses for a phylogenetic-context reading

Each point is an observation with an example. The judgement that it is a weakness is a RECOMMENDATION-level opinion.

1. **No figure joins the step matrix to a tree.** The class heatmaps have taxonomy rows and no tree. The ring figure has a tree and no readable taxa. Example: carotenoid Figure 9 has 1,613 tips with no tip labels, and the ring order must be read from a 5-line legend above the plot. The melanin ring figure has 9 rings and a 9-line legend.
2. **The three class heatmaps use different row orders and different row sets.** Carotenoid Figure 7 starts with Dothideomycetes, Eurotiomycetes, Lecanoromycetes (alphabetical inside a phylum block, with separator lines). Melanin Figure 1 starts with Sordariomycetes (5,981), Eurotiomycetes (3,201), Pichiomycetes (2,929) (by genome count, no separator lines). Mycosporine Figure 5 uses the same size order but adds a phylum tag and splits "(no label)" into two rows (39 Ascomycota, 133 Microsporidia). Carotenoid and melanin have one "(no label)" row of 177. The mycosporine report states that the two counts "were not reconciled". A reader cannot place the three figures side by side row for row.
3. **Row order is not phylogenetic in any of the three.** In melanin Figure 1, Pichiomycetes sits between Eurotiomycetes and Dothideomycetes, and Schizosaccharomycetes sits between Pezizomycetes and Orbiliomycetes. A loss in one lineage does not appear as a block of adjacent rows.
4. **Grey has three meanings.** Carotenoid: "search hit (decoy floor)", labelled "family present". Melanin: "family present, not a placed step". Mycosporine: "search hit" at the cutoff used, which includes `ddgs`, a step that also has a placed column. The carotenoid figure also has a middle panel ("search hit, held-out cutoff") drawn in the same blue as placed calls.
5. **Layout details differ.** Column labels are on top in carotenoid and mycosporine and at the bottom in melanin. Only the carotenoid image has a title and a footnote in the image. Carotenoid leaves cells of 0 blank; mycosporine prints "0".
6. **Copy number is absent from every taxon view.** A cell is "at least one call". Example: `phytoene_synthase` has 191 genomes with 3 copies (section 6b), and the reader cannot see which class holds them.
7. **Gain and loss are shown as totals, not as places.** Example: melanin section 7 gives `t4hn_reductase` 4 gains and 76 losses, and `laccase_abr2` 7 gains, 39 losses and 458 uncertain branches. No figure or table says which clades hold the 76 losses. The per-edge table exists (`edge_events_primary.tsv`, columns `edge`, `parent`, `child`, `n_tips`, `top_label`, `top_frac`, `<step>_event`; seen for mycosporine in the worktree `DeltaGain_Fungi_wt_gainloss_mm`) but no page uses it.
8. **Three units are mixed.** Heatmaps count genomes. Melanin Figure 2 counts species. Gain and loss use one genome per genus (1,609 tips with data). All three reports warn that "a percent of genomes is not a percent of species". The warning is text; the figures do not show the species count next to the genome count.
9. **Steps are not grouped by pathway module with a visible header, except by pathway.** Melanin separates DHN and L-DOPA. Carotenoid columns mix the core route, the Mucoromycetes single-reference steps and a derived column ("3 core carotenoid steps") in one panel. The pathway diagram (Figure 6) and the heatmap (Figure 7) are in different sections (2 and 6d), and the column order of the heatmap is not tied to the diagram.
10. **Wide Markdown tables carry the phylum view.** Melanin Table 3 has 17 columns with "count (percent)" cells. This is hard to scan for a pattern (opinion; the rendered width was not checked, UNVERIFIED).
11. **The page order puts the taxonomic result late.** In the carotenoid report the first taxon figure is Figure 7 in section 6d, after figures 1 to 6 and before 12, 14, 15, 9, 10, 11, 13. Figure numbers are not in page order.
12. **DNA repair has the largest step set and no taxon view.** 81 steps in 8 pathways. The only tables are method tables (labels, tree stability, before and after). They answer "can this step be called?" and not "which clades have it?". Presented as they are, a reader gets an 81-row list and a 15-column stability table. The `label`, `reason` and `flag_unstable_leaf_set` columns are clear and are worth keeping as a legend source.

What already works (MEASURED, with opinion): every heatmap prints the number in the cell and the `n` in the row label; the placed versus not-placed split is visible in all three; captions state what the figure is not evidence for, as `WRITING.md` rule 7 asks.

## 3. How the two reference figures encode data

### 3.1 Hodges et al. 2010, J Cell Sci 123:1407, Figure 1 (DOI 10.1242/jcs.064873)

Source: the journal page and the PMC page (PMC2858018) through WebFetch, which returned paraphrased legends, not exact quotes. The figure image was viewed (`JCS064873F1.jpg` from the PMC image server, 472 x 490 pixels). At this size the cell symbols can be seen but small text is hard to read.

- **Rows** = 45 genomes, one row per species, with the species name.
- **Row order** = a cladogram drawn at the left of the matrix. Brackets and labels on the right name six groups: Plantae, Excavata, Chromalveolata, Holozoa, Fungi, Amoebozoa. (Seen in the image. The text does not describe the ordering.)
- **Columns** = proteins, one column each, about 27 (counted by eye, UNVERIFIED).
- **Column grouping** = two levels of coloured header bars. Top level: "Ancestral" and "Holozoan". Second level: "Controls", "Core", "Kinase", "Centrosomal", "Pole". The legend defines the categories.
- **Symbols** = a filled pink cell with "+" when a homologue was found; a "-" in an unfilled cell when not.
- **Row shading** = grey for the 16 non-ciliated species, against 29 ciliated species. This is a trait column folded into the row background.
- **Exceptions** = an asterisk on *C. elegans* for sequence drift; a pink border for divergent homologues known from the literature and not found by the method.
- **Not present** = no copy number, no summary bars, no inferred gain or loss marks. The paper infers losses from the pattern by eye and states that absence can be divergence.
- Method behind a "+": BLASTp clustering with seed and liberal sets, clusters defined by eye, trees for unclear cases (from the WebFetch summary).

### 3.2 Ocaña-Pallarès et al. 2020, Genome Biol Evol 12:3878, Figure 3 (PMC7058166)

Both Figure 3 and Figure 2 images were viewed. **Figure 3 is not a matrix on a species tree.** The species-tree figure of this paper is Figure 2. Both are described because the owner's goal matches Figure 2 plus Figure 3A.

Figure 3, panel A (viewed):

- **Rows** = eukaryotic taxa, one per row, about 100 (not counted, UNVERIFIED).
- **Row order** = a dendrogram from clustering the taxa by ORC subunit counts. It is not a phylogeny. Coloured boxes on the dendrogram mark clusters.
- **Columns** = `cdc6/orc1`, `orc2`, `orc3`, `orc4`, `orc5`.
- **Cell** = copy number as a white-to-blue scale, 0 to 6.
- **Side strips** = genome size (log10, green scale, percent of the largest), gene content (purple scale), parasitism (non-parasite, parasite, uncertain), taxonomy (one colour per major group, 10 groups in the legend).
- Panels B and C = scatter plots and box plots of subunit count against genome size, gene content and lifestyle.

Figure 2 (viewed):

- A circular species tree with four-letter species codes at the tips.
- **Gain and loss events** = small circles on branches, one colour per subunit (CDC6/ORC1, ORC2, ORC3, ORC4, ORC5), filled and open circle of each colour under the legend title "Gain / loss event".
- **Clade background colour** = major group. Boxes with solid or dashed outlines name subgroups.
- **Outer squares** = parasite, non-parasite or uncertain.
- **Stars** = whole-genome duplication status in three classes.
- **Branch colour** = two colours are visible (grey and yellow-orange); the legend text returned by WebFetch says parasitic lineages are yellow.

What the two papers give as a design pattern (opinion): (a) taxa in tree order with the tree drawn; (b) one small symbol per taxon and protein; (c) columns grouped under coloured function headers; (d) trait strips beside the matrix; (e) a marked symbol for "known but not detected", which is the same idea as the BFD "family present" label; (f) events drawn on branches, per gene colour.

## 4. Layout proposals for BFD (RECOMMENDATIONS)

Common rules for all three proposals:

- One fixed row order for every pathway, taken from one backbone (phylum, subphylum, class in the branching order of the genus tree).
- One fixed vocabulary and colour set: `target` (placed) in blue; `family present` in grey with hatching; "search hit, not placed" as a third style or left out.
- Step columns in pathway order, grouped under a header bar per module (for example "precursor", "core", "cleavage", "Mucoromycetes route" for carotenoid; "PKS", "ring reduction", "oxidases" for DHN; the 8 pathway files for DNA repair). The module lists do not exist as a file. They need an owner decision.
- Side bars on the right: genomes per row and species per row.

### Proposal A. Clade-by-step heatmap, one design for all pathways

- Rows = classes (25 or more genomes), in tree order, with a small collapsed cladogram at the left. A second figure of the same design at order rank.
- Columns = steps under module headers.
- Cell colour = fraction of searched genomes with a target call. Printed number kept.
- Copy number = a dot in the cell with size by the median copies among genomes with a call, or a second number. Only for `target` steps.
- `family present` steps = hatched grey cells in the same grid position as their module, not in a separate panel at the far right.
- A top or bottom strip per step: gains and losses on the genus tree (two small bars), taken from the existing counts.
- Size: 28 to 30 rows (MEASURED from the three current figures). Columns: carotenoid 14 steps; melanin 15; mycosporine 3 steps (5 columns now); DNA repair 81 steps, so one panel per pathway file (6 to 19 `id:` lines per file by `grep`, which includes route ids; exact steps per pathway UNVERIFIED) or 2 to 3 pages.
- Data that exist:
  - Taxonomy: `/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet` (columns PHYLUM, SUBPHYLUM, CLASS, ORDER, FAMILY, GENUS, SPECIES used by `reports/melanin/bin/build_genome_calls.py`).
  - Melanin: `reports/melanin/tables/step_presence_by_class.tsv` (70 rows), `step_presence_by_phylum.tsv`, `four_class_by_order.tsv`.
  - Mycosporine: `reports/mycosporine/figures/out/presence_by_class.tsv`, `presence_by_phylum.tsv`.
  - Carotenoid: the script `reports/carotenoid/figures/bin/fig_presence_heatmap.py` has a rank option (phylum, subphylum, class, order, family) and a "lineage order" sort. No presence TSV was found in `reports/carotenoid/figures/out/`.
  - Per-protein calls for copy counts: `results/step5/<pathway>/<run>/assigned.<step>.PROVISIONAL.tsv` (columns `protein_id`, `step_id`, `support`, `label`, `fusion_candidate`); for DNA repair `results/step5/dna_repair_v3/<tree>/assigned.<step>.PROVISIONAL.tsv`.
  - Labels: `results/step5/dna_repair_v3/step_labels.PROVISIONAL.tsv`; `ros_metal/step_labels.tsv` in `DeltaGain_Fungi_wt_rm_place`.
  - Gain and loss counts: `results/gainloss/<set>/gainloss_counts.tsv`, `summary_steps.tsv`.
- Missing:
  - A per-genome copy matrix. `bin/build_matrix.py` ("genome x step copy matrix and the phylum summary") exists, and the carotenoid report lists "The copy matrix and phylum summary (step 8)" as not done. The melanin `genome_calls.tsv` is written to a scratch folder (`OUT` in `run_tables.sh`) and holds 1/0, not copies.
  - A class-level backbone tree. The genus tree is at `results/gainloss/<set>/tree.rooted.primary.nwk` (seen in `DeltaGain_Fungi_wt_gainloss_mm`). Whether each class is one clade on it is UNVERIFIED; the Figure 9 caption says clade labels use "the largest clade of at least 90% purity".
  - Any taxon table for DNA repair, ROS and metal.
  - The module list per pathway.
  - Species counts per class for the carotenoid and mycosporine pages (melanin has `tables/species_collapse.tsv`).

### Proposal B. Tree-aligned matrix for a reduced taxon set (the Hodges layout)

- Rows = a reduced set of tips of the genus tree, in tree order, tree drawn at the left with branch lengths or as a cladogram. Options for the set: one representative per order, or collapsed clades with the tip count in the label.
- Columns = steps under module headers, same order as Proposal A.
- Symbol = filled circle for a target call, open circle for no call, grey hatched square for `family present`, a blank for "not searched". Circle size or a small number for copies (1, 2, 3 or more).
- Events = a coloured mark on the branch where a gain or a loss is inferred (the Ocaña-Pallarès Figure 2 idea), only for events on internal edges.
- For collapsed clades the symbol becomes a pie or a shaded circle (fraction of tips with the call).
- Size: the full tree has 1,613 tips, which is too many for one symbol per cell on a page (opinion). A reduced set of 40 to 80 rows matches the Hodges figure (45 rows). The number of orders on the genus tree was not counted (UNVERIFIED). Melanin Figure 2 shows 35 orders with 50 or more species. Columns as in Proposal A.
- Data that exist: `calls.tsv` per gain/loss set (one row per genus representative with PHYLUM to GENUS and 1/0/NA per step; seen for mycosporine in `DeltaGain_Fungi_wt_gainloss_mm`, not present in the melanin worktree copy of `results/gainloss/`), `edge_events_primary.tsv`, `tree.rooted.primary.nwk`, `fig9_clade_labels.tsv` (18 clade labels), `bin/events_on_taxon_edges.R`. Carotenoid sets are under `results/gainloss/carotenoid*` (listed in `DeltaGain_Fungi_wt_realdata`; that worktree was not opened beyond a directory listing).
- Missing: the rule to pick the reduced set (owner decision); calls on genus representatives for DNA repair, ROS and metal; calls for the carotenoid single-reference steps in a gain/loss set (the 5-step run has 5 steps); copies per representative; a check that events on tip edges are not drawn as losses (the reports say most losses are on tip edges and that "an absent call is not a loss").

### Proposal C. Combined overview across pigment, ROS, metal and DNA repair

- One figure for the index or a new overview page. Rows = classes in the shared tree order. Columns = modules, not steps, grouped under four headers: pigment (carotenoid core, DHN, L-DOPA, mycosporine), ROS, metal, DNA repair (8 pathways).
- Cell = fraction of genomes with a complete route by a stated rule, or the mean fraction of the module's `target` steps with a call. A second mark shows how many steps of the module are `family present` only, so a pale cell caused by an uncallable step is not read as a loss.
- Each column header links to the per-pathway figure of Proposal A.
- Size: about 30 rows by 15 to 20 module columns.
- Data that exist: melanin rule columns `D_route`, `L_route`, `D_any`, `L_any` in `step_presence_by_class.tsv`; the carotenoid "3 core carotenoid steps" column; routes in the pathway yaml files (`routes:` blocks, seen in `dna_repair_mmr.yaml`).
- Missing: per-genome calls for DNA repair, ROS and metal joined to taxonomy; a route rule for every module (owner decision; the melanin rules are marked PROPOSED); ROS and metal placement covers few step families so far (`ros_metal/step_labels.tsv` has 33 rows that include "RECORD ONLY" rows; the number of distinct steps was not counted, UNVERIFIED). This proposal has the most missing input.

## 5. Recommendation

RECOMMENDATION: prototype **Proposal A** first, on melanin, at class rank, with the rows in tree order.

Reasons:

- Its inputs exist for three pathways today (the class tables and the taxonomy). The only new input for a first version is the row order.
- It fixes weaknesses 2, 3, 4, 5 and 9 with one shared script, and every later pathway page reuses it.
- It is the base that Proposals B and C need (shared row order, shared label vocabulary, module headers).

Suggested order after that (opinion): add the copy-number dot when the copy matrix exists; add the DNA repair panel when a per-genome call table for the 46 `target` steps is joined to taxonomy; then build Proposal B for a reduced taxon set, because it is the only proposal that shows where on the tree a step is gained or lost.

No data support a choice between class rank and order rank for the first prototype. The melanin report has tables for both.

## 6. Not done here

- No figure or prototype was built.
- The rendered pages and the live site were not opened.
- The ROS and metal results were not reviewed beyond one label file.
- Figures listed in section 0 as not viewed were not checked.
- The legends of the two reference papers are paraphrases from WebFetch, not exact quotes. The supplementary files of both papers were not read.
- `DeltaGain_Fungi_wt_realdata` was not modified. One directory listing of its `results/gainloss/` folder was read.

## Addendum 2026-11-29: status of Proposal A prototypes

The owner chose to implement Proposal A. Prototypes now exist for three pigment pathways (all PROVISIONAL, taxonomy row order, classes with 25 or more searched genomes, 27 classes, 22,976 of 23,376 searched genomes). They are on branch `pathway-census-melanin-myco` in worktree `/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin`, under `analysis/pathway_census/reports/<pathway>/figures/out/`:

- melanin: `fig4_clade_step_heatmap_class.png` (and `fig4b_..._treeorder.png`)
- mycosporine: `fig_clade_step_heatmap_class.png`
- carotenoid: `fig_clade_step_heatmap_class.png`

Shared script: `analysis/pathway_census/reports/melanin/figures/bin/fig_clade_step_heatmap.py`. Module draft (owner edits pending): `reports/pigment_heatmap/pathway_modules.DRAFT.tsv`. Notes: `2026-11-28-melanin-prototype-A.md`, `2026-11-28-mycosporine-heatmap.md`, `2026-11-28-carotenoid-heatmap.md`. Not yet done: copy-number dots for DNA repair, ROS and metal (no per-genome call table joined to taxonomy), and the figures are not yet in the reports (they wait for the module edits).
