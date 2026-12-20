---
title: "Gellin Gll domains: full-length and domain alignments, trees, the di-phenylalanine motif and the C-terminal HAD-like domain"
subtitle: "87 gellin-like proteins and 678 Gll domains from Mucoromycotina, Mortierellomycotina and chytrids"
date: 2026-12-19
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

::: {.callout-note}
## What this is, and where it stops being reliable

A computational comparison of the **87 gellin-like proteins** (at most 2 per genus, ≥ 2,000 aa, from the family search in
[`REPORT_gellin_family_distribution.md`](REPORT_gellin_family_distribution.md)) and their **678 Gll domains**. Nothing here was tested at the bench,
and no gene model was inspected. Limits. (1) The 87 proteins were chosen by two search methods (phmmer and the Gll profile), so they are the
easy-to-find members; no Glomeromycotina protein is included. (2) There is **no truth set** for the alignments: the full-length alignment is 82.5% gaps, and the
domain alignment is judged only against a profile built from 7 *Mucor* domains. (3) The trees are unrooted; there is no outgroup. (4) The HAD-like and
di-phenylalanine calls come from single ESMFold windows and from one profile alignment. (5) The embedding pilot cannot show better sensitivity than the profile,
because its positives and negatives were defined by the profile. The earlier report on the *C. replicatum* and *Mucor* proteins is
[`../REPORT.md`](../REPORT.md).
:::

## Question and answer

| Question | Answer | Evidence | Strength |
|---|---|---|---|
| Do the aligners agree on the Gll domains? | Mostly; none is clearly best | F1 agreement with the profile alignment 0.83–0.90; MUSCLE 5 PPP, MUSCLE 5 super5 and MAFFT L-INS-i are within 0.015 | Moderate (agreement, not accuracy) |
| Does the domain number (d1 … d10) mean the same thing across genera? | Largely for d1–d5 | Nearest domain in another genus has the same number for 566 of 678 (83.5%); shuffled numbers give about 11% | Moderate |
| Is the di-phenylalanine pair (GllA-1 F124/F125) conserved? | In domain 1 of Mucoromycotina; absent in Mortierellomycotina | F-F in d1 of 59 of 61 Mucoromycotina, 2 of 5 chytrids, 0 of 20 Mortierellomycotina (all 20 deleted at those columns) | Moderate (alignment call) |
| Do all 87 proteins have a C-terminal HAD-like domain? | No: 46 of 87 by structure | Foldseek to 3 HAD enzymes on ESMFold windows; 0 of 84 linker control windows hit; profile search finds only 26 | Moderate |
| Can ESM2 embeddings separate Gll domains from other ricin-B domains? | Yes, but the test is easy | AUROC 0.987–1.000; the profile also scores 1.000 (circular) | Weak as evidence of added sensitivity |

## 1. Full-length alignment (MAFFT) and its limits

Job 33312707 (MAFFT 7.505, `--retree 2 --maxiterate 2`, 11 min) aligned 87 proteins: 61 Mucoromycotina (37 genera), 20 Mortierellomycotina
(12 genera), 5 Chytridiomycota and 1 Kickxellomycotina (Linderina pennispora F43C8248_006593, which has no Gll hit). Selection: union of
phmmer E ≤ 1e-10 and Gll ≥ 3 domains, length ≥ 2,000 aa, at most 2 per genus, Pezizomycotina excluded (`alignment/selected.tsv`).
Input length is 2,014–14,459 aa (median 5,771).

| File | Columns | Gap fraction | Use |
|---|---|---|---|
| `family_full_length.mafft.faa` | 31,439 | 0.825 | inspection only |
| `family_trim_occ05.faa` (columns ≥ 50% occupied) | 5,026 | 0.260 | exploratory |
| `family_trim_occ08.faa` (columns ≥ 80% occupied) | 1,676 | 0.052 | exploratory |

Reading limits. Occupancy trimming keeps columns by gap content, not by alignment confidence. The linker is low complexity, so MAFFT
columns there can be arbitrary. In the 80% set the shortest members keep 846 residues (*Dichotomocladium elegans*) and 958 (*C. replicatum* F3B19FD7_011026-T1),
so trimming favours the Gll array and drops sequence-specific regions. The chytrid proteins are the most divergent, so their placement in any
tree from this alignment would be weakly supported. No tree was built.

## 2. Trimming the full-length alignment (clipkit and occupancy)

My own trim is the same as clipkit `gappy`: `-g 0.5` kept the same 5,026 columns as the 50% occupancy trim, and `-g 0.2` kept the same 1,676 as the 80% trim. Outputs are in `alignment/clipkit/` (summary: `inspect.txt`). "Gll-dominated" below means a column where at least 25% of sequences have a residue inside a Gll domain (hmmsearch i-E ≤ 1e-3; 678 domains in 86 of 87 sequences).

Of the 31,439 columns, 2,531 (8%) contain a Gll residue in at least one sequence. These columns have a median occupancy of 66 of 87 sequences. The other columns have a median occupancy of 3 of 87, so most of the full alignment is gap fill around single sequences.

| Mode | Columns | Gap fraction | Gll residues kept | Gll-dominated columns | Residues kept per sequence (min / median) |
|---|---|---|---|---|---|
| `smart-gap` | 22,479 | 0.759 | 99.7% | 6.0% | 2,014 / 5,803 |
| `kpic` | 16,916 | 0.699 | 95.8% | 7.7% | 1,873 / 5,711 |
| `kpic-gappy` (`-g 0.5`) | 10,069 | 0.520 | 95.2% | 12.9% | 1,757 / 5,698 |
| `gappy -g 0.8` | 7,452 | 0.395 | 98.5% | 18.0% | 1,789 / 5,508 |
| `gappy -g 0.5` | 5,026 | 0.260 | 96.1% | 26.1% | 1,707 / 4,163 |
| `gappy -g 0.2` | 1,676 | 0.052 | 80.6% | 61.8% | 846 / 1,642 |

Reading. `gappy -g 0.5` keeps 96.1% of Gll residues, but 73.9% of its columns are not Gll-dominated. Those columns hold non-Gll sequence (the linker and the C-terminal region). I did not check whether they are aligned correctly. The `gappy -g 0.2` trim is mostly Gll, but loses 19.4% of Gll residues. `smart-gap` and `kpic` keep nearly everything and remain mostly gap. Only `gappy -g 0.2` gives an alignment that I would use for a first tree. I have not built one, and I did not inspect the alignment by eye.

## 3. Gll-domain alignment with the profile HMM

The MAFFT alignment above is a **full-length protein alignment**. A second alignment uses only the Gll domains. `domain_alignment/` holds it:
the 678 domains (hmmsearch i-E ≤ 1e-3) in the 87 proteins were cut out (`extract_align_domains.py`) and aligned to `gll.hmm` with
`hmmalign --trim` (HMMER 3.4). The exact command line was not saved. On 2026-12-20 I re-ran `hmmalign [--trim] --amino domain_alignment/gll.hmm domain_alignment/gll_domains_87.faa` on one domain (`F87CA122_011990_Mucor_piriformis/7-160`) with HMMER 3.3.2 and 3.4. Both gave 147 residues in the 149 match columns and SFFARR at column 112, as in `gll_domains_87.match.afa`. Another session aligning the same domain gets SFFARR at column 111 and 146 residues; the cause is not found. The HMM has 149 match states. The file `gll_domains_87.hmmalign.sto` has 402 columns: 149 match and 253 insert columns.
`gll_domains_87.match.afa` keeps the 149 match columns.

| Check | Result |
|---|---|
| Domain length (aa) | median 145, range 65–170 |
| Match columns filled per domain | median 0.94; ≥0.9 in 441 of 678; <0.7 in 46; <0.5 in 8 |
| Match-column occupancy | median 0.97; ≥0.8 in 128 of 149; <0.3 in 3 |
| Occupancy by 25-column block | 0.92, 0.99, 0.97, 0.96, 0.88, 0.70 (last block is the 24-column C-terminal end) |
| Residues in insert columns per domain | median 4, 90th percentile 14, maximum 25; 32 domains have ≥20 |
| Insert columns used by ≥10% of domains | 16 of 253 |

Reading. The match columns are well filled, so the profile fits most domains. It fits the C-terminal end of the profile less well (occupancy 0.70).
The 678 domains come from the same profile that found them, so this check is circular: a domain that the profile cannot align would not be in the set.
The profile was built from 7 *Mucor* domains, so a divergent chytrid or Mortierella domain may be truncated at its ends. I did not test that.
The 46 domains with <70% coverage could be truncated or divergent. I did not inspect them.

## 4. Full-protein tree

Input: `gappy -g 0.2` trim, 87 sequences × 1,676 columns, 1,620 parsimony-informative sites. ModelFinder chose Q.YEAST+F+R5 (BIC). UFBoot 1000, SH-aLRT 1000.
Files: `alignment/tree/gappy02.{treefile,contree,iqtree}`. The tree is unrooted; there is no outgroup.
Of 84 internal nodes in the consensus tree, 66 have UFBoot ≥ 95 and 76 have ≥ 70 (median 100).
All 20 Mortierellomycotina proteins form one clade (support 100) and all 61 Mucoromycotina proteins form one clade (support 96).
The 5 chytrid proteins and the Linderina protein do not form a clade with each other in this tree, and they sit outside the Mucoromycotina and Mortierellomycotina clades.
Without an outgroup I cannot say where the root is, so I make no claim about the order of the lineages.

## 5. Aligner comparison on the 678 Gll domains

Aligners tried: MAFFT `--auto`, MAFFT L-INS-i, FAMSA 2.4.1, MUSCLE 5.3 `-align` (PPP) and `-super5`. ProbCons and PRANK are not installed here and were not tried.
Run times: MAFFT auto 1.4 s, FAMSA 27 s, MUSCLE super5 22 s, MAFFT L-INS-i 96 s, MUSCLE PPP 21.6 min (job 33336800). Files: `domain_alignment/aligners/`.

| Aligner | Columns | Gap fraction | F1 vs `hmmalign` residue pairs |
|---|---|---|---|
| FAMSA | 333 | 0.568 | 0.838 |
| MAFFT auto | 248 | 0.420 | 0.832 |
| MAFFT L-INS-i | 246 | 0.415 | 0.883 |
| MUSCLE 5 PPP | 296 | 0.514 | 0.898 |
| MUSCLE 5 super5 | 338 | 0.574 | 0.886 |

The F1 value is residue-pair agreement over 3,000 random sequence pairs, limited to residues in the profile's match columns (`pairwise_aligners.py`, `pairwise_results.txt`).
MUSCLE PPP and MAFFT L-INS-i agree with each other at 0.939. MUSCLE PPP and super5 agree at 0.944. FAMSA and MAFFT auto agree least with the rest (0.83–0.88).
This is agreement, not accuracy. The reference is the profile built from 7 *Mucor* domains, and there is no structure-based truth set. The differences between the top three aligners (0.883–0.898) are small, and I did not test whether they matter for a tree.
My first comparison script gave much lower values (0.58–0.66). It was wrong: `hmmalign --trim` removed end residues in 550 of 678 domains and I did not account for that offset. I deleted that script and its results.

## 6. Is the HMM alignment accurate?

No structure-based truth set exists for these domains, so accuracy is not measured here. Two indirect checks were made.

1. **Agreement with other aligners.** `hmmalign` agrees with the five aligners at F1 0.83–0.90. The aligners agree with each other at 0.84–0.94. `hmmalign` is not an outlier, and it agrees most with MUSCLE PPP (0.898). The aligners do not agree perfectly with each other either, so none can serve as truth.
2. **Q-x-W motifs.** Ricin-B domains carry up to three Q-x-W motifs. In the 678 domains, 1,512 Q-x-W motifs fall in three columns of the `hmmalign` match columns (42, 86, 134 of 149; 98% of all motifs). These columns hold the motif in 617 (91%), 541 (80%) and 330 (49%) of the domains. Every other aligner also puts 98% of the motifs into three columns, with the same counts (615/541/334 ±3). The spacing (44 and 48 columns) fits three repeated lobes. This check is weak: a strong motif is easy for any aligner. It says nothing about the less conserved columns.

Not done: structure-based comparison (for example AlphaFold models of selected domains superposed on a ricin-B structure), and a held-out profile test. I did not build a v2 HMM, because none of the above showed a case that needs one.

## 7. HAD-like domain by profile search

The BFD Pfam table has **no** HAD-family hit for any of the 87 proteins (i-E ≤ 1e-3; 72 of 87 have some Pfam row). A direct search with 11 Pfam HAD-superfamily profiles (`had_check/`, HMMER 3.4, `-E 1e-3`) gave:

| Search | Proteins with a hit at E ≤ 1e-3 |
|---|---|
| Full-length sequences | 6 of 87 (Hydrolase 5, Hydrolase_like 1) |
| Last 800 aa of each protein | 26 of 87 (Hydrolase 25, Hydrolase_like 2; best i-E 8e-9) |

The searched database has 87 sequences, so these E-values are lenient: at BFD size (about 2.5 × 10⁸ proteins) most would not be significant. The C-terminal hits lie about 70–270 residues from the protein end, which matches where the earlier report placed the HAD-like domain. The full-length search found fewer proteins because the whole-sequence score is diluted by the 3,000-aa linker.
**Answer: a HAD profile hit exists in at most 26 of 87 proteins (30%); for the other 61 the profiles detect nothing at this threshold. This does not show that the other 61 lack the domain.** The earlier report found the domain by Foldseek on ESMFold windows, because sequence profiles are weak here. The structure-based call for all 87 proteins is in section 10 (46 of 87 HAD-like).
Not done: ESMFold and Foldseek on the C-terminal window of all 87 proteins.

## 8. Di-phenylalanine motif (Nguyen et al. 2021)

Nguyen et al. (Curr Biol 31:271) report two phenylalanines, F124 and F125, in the loop between β10 and β11 of the Mucor GllA-1 domain. Replacing them with alanine abolishes membrane localization in yeast. The paper states that this di-aromatic motif is conserved in Gll-1 domains, that a closely related motif is present in Gll-2 domains, and that a similar hydrophobic motif lies in the β7–β8 loop of Gll-6 domains. I checked the numbering against the supplement (`suppl_nguyen2021/MMC.pdf`, GllA-1 alignment): the F-F pair is the "ESFFARRE" stretch; counting from the initial Met it is residues 125–126, so the paper numbers without the Met.
In `gll_domains_87.match.afa` the pair is at **match columns 113–114** (1-based). I confirmed this on the 10 domains that contain "SFFARR" (all have S at 112 and F at 113).
Scoring (`bin/07_score_diphe.py`; output `domain_alignment/diphe_scores.tsv`, `diphe_by_protein.tsv`): *FF* (strict), *di-aromatic* ([FYW][FYW]), *partial* (one aromatic), *none*, *deleted* (the domain spans the columns but has no residue in one or both) and *truncated* (the domain call ends before column 114).

| Domain number | n | FF | di-aromatic (not FF) | partial | none | deleted | truncated |
|---|---|---|---|---|---|---|---|
| d1 | 86 | 61 | 0 | 3 | 0 | 20 | 2 |
| d2 | 86 | 1 | 56 | 3 | 2 | 21 | 3 |
| d3 | 86 | 0 | 1 | 3 | 36 | 44 | 2 |
| d4–d10 | 420 | 0 | 0 | 2 | 181 | 191 | 46 |

Domain 1 by subphylum: Mucoromycotina 59 of 61 have F-F; Chytridiomycotina 2 of 5 (the two *Nowakowskiella* proteins; the *C. replicatum* domains have L-F); Mortierellomycotina 0 of 20, all 20 *deleted*. In the Mortierellomycotina d1 loop the two aromatic residues are absent (the loop reads D-G-D-[gap]-A-T-R) and no other aromatic sits nearby.
By protein, 62 of 86 have at least one F-F or di-aromatic domain, and all 62 have F-F in domain 1 (61) or in domain 2 (1). All 20 Mortierellomycotina and 3 of 5 chytrid proteins have none; 1 of 61 Mucoromycotina has none.
Reading limits. (1) "Deleted" is an alignment call against a profile built from Mucor domains; I have not inspected the Mortierellomycotina loops by structure. (2) The domain number is the order along the protein among hmmsearch hits; the tree test supports it as meaningful but it was done on a preliminary tree. (3) I scored only the β10–β11 motif. The Gll-6 β7–β8 motif is not defined in the text, so I did not score it. A candidate di-aromatic pair at columns 88–89 in domain 6 (23 of 79 domains) is unverified. (4) I did not test membrane binding; the paper did, for Mucor GllA-1 only.

## 9. Gll-domain tree and the domain-number test

IQ-TREE 3.0.1 (job 33336994, 1 h 35 min) on the 149 match columns of 678 domains (146 parsimony-informative sites; model Q.YEAST+R7; 1000 UFBoot + 1000 SH-aLRT). Files: `domain_alignment/tree/gll_domains.{treefile,contree,iqtree}`; tip labels with domain numbers are in `domain_index.tsv`. The tree is unrooted. Of 674 internal nodes, 480 have UFBoot ≥ 95 and 599 have ≥ 70. With only 149 columns, deep nodes are weakly informed, so I did not read the backbone.
**Does the domain number (order along the protein) predict the nearest neighbour?** For each domain, I took the nearest domain (patristic distance) in a different protein and asked whether it has the same domain number (`tree/domain_number_test.py`; null: 1,000 shuffles of the numbers).

| Neighbours allowed | Same N-terminal number | Null median (95th pct) |
|---|---|---|
| Any other protein | 599 of 678 (88.3%) | 77 (94); 0 of 1000 shuffles reached 599 |
| Other genera only | 566 of 678 (83.5%) | 75 (92); 0 of 1000 shuffles reached 566 |

By domain number (other genera only), the fraction with a same-number neighbour is high for d1–d5 (72–84 of 84–86) and lower for d6–d9 (25–61 of 39–79); d10 is 0 of 10. Counting the position from the C-terminal end gives 67% for other genera only, lower than 83.5%, so the N-terminal order fits better.
Reading. The numbers are a meaningful label across genera: domain 1 of one genus is usually closest to domain 1 of another. This supports using "d1 … d10" for the diagram. It does not show one-to-one orthology of every position: d6–d10 are less consistent, protein-level duplications could mimic the pattern, and proteins with fewer than 10 domains cannot be placed against G1–G10. The earlier report found that G1–G10 assignment fails outside the Mucorales; that is a different question (a profile per position), and I did not repeat it.

**Figures of this tree** (`bin/09_domain_tree_ggtree.R`, ggtree; added 2026-12-19). The tree has no outgroup. The ring and rectangular views are midpoint-rooted for display only. The root position carries no evidence.

![Ring view, comparable to Figure 5 of the chytrid-vs-Mucor report. Rings, inside to outside: subphylum, domain number, F-F call at match columns 113-114. This is evidence that domains cluster by number, not by genus, and that F-F sits almost only in the d1 clade.](figures/gll_domain_tree/A_ring_678_domains.png)

![Unrooted view. Tip colour is domain number, shape is subphylum, red ring is F-F. This is evidence that the 24 chytrid domains are scattered over the tree and sit on long branches. It is not evidence for where each one belongs: see the next paragraph.](figures/gll_domain_tree/B_unrooted_678_domains.png)

**Check of the chytrid placements (2026-12-20; `bin/10_chytrid_placement_in_domain_tree.R`, `domain_alignment/tree/chytrid_placement.tsv`).** I first wrote that the chytrid domains sit next to Mucoromycotina clusters of the same number. The tree does not support that. For each of the 24 chytrid domains I took the smallest clade that joins it to a non-chytrid domain.
- Only 7 of 24 join non-chytrid domains at UFBoot ≥ 95: the four d1 domains (as one group with one non-chytrid d1; UFBoot 97), Nowakowskiella F8CE6C00_006403 domain 2 (97), and the two *Cladochytrium* last domains (98).
- 17 of 24 join at UFBoot 44–72. These placements are not resolved.
- The nearest non-chytrid domain has the same number as the chytrid domain in 9 of 24 cases. For all 678 domains the figure is 599 (88.3%); chytrid domains do not follow the rule.
- Chytrid terminal branches have a median of 0.28 substitutions per site (range 0.11–1.67). The median for all other domains is 0.02. Long branches make long-branch attraction possible for every chytrid placement.

**Cross-check with the tree9 work (PR #69, other session).** The chytrid protein F3B19FD7_013580 here is the *Cladochytrium replicatum* protein of the chytrid-vs-Mucor report. That report and its tree9 rebuild with the corrected 90-aa d6 reach the same conclusion: only d1 is placed with support, and the AU tests (`tree9/auB_placement_au.tsv`, my reading of the table) do not reject 4 of 10 graft positions for d1, 8 of 10 for d2 and 10 of 10 for d5. Three points differ in method and must not be merged:
- My domain numbers are the order of the hits at i-E ≤ 1e-3 (a chytrid protein has 3 to 6). The other report uses d1–d7 and dX by sequence position. F3B19FD7_013580 has 5 hits here and 7 plus dX there. My "d5" at 1535–1672 is its "d7" at 1425–1562: the two coordinates differ by 110, the extra residues of the 330-bp intron that BFD keeps and the corrected model removes. So a chytrid "dN" in my figures is not the same label as in that report.
- My set has no domain for the weak d6 (E 0.029 there, above my 1e-3 cutoff), so the corrected 90-aa d6 is not in my tree.
- Its outgroup is non-gellin ricin-B repeats. Mine has no outgroup, so my root is midpoint only.
I did not test whether the other 4 chytrid proteins have the same intron problem. I did not rebuild my tree with the corrected 013580 model.

Zoomed rectangular views with every tip labelled (genus, protein number, domain number / domains in protein): [Chytridiomycotina (24)](figures/gll_domain_tree/C_rect_Chytridiomycotina.pdf), [Mortierellomycotina (123)](figures/gll_domain_tree/C_rect_Mortierellomycotina.pdf), and Mucoromycotina (531) in three parts: [1](figures/gll_domain_tree/C_rect_Mucoromycotina_part1of3.pdf), [2](figures/gll_domain_tree/C_rect_Mucoromycotina_part2of3.pdf), [3](figures/gll_domain_tree/C_rect_Mucoromycotina_part3of3.pdf). Each zoom is a sub-tree of the midpoint-rooted tree, so branch lengths match but the clades shown are cut from it.

## 10. HAD-like domain by structure (ESMFold and Foldseek)

Job 33339363 (23.5 min, `exfab`, one RTX 6000 Ada). For each protein I folded the last 300 aa (`Tlast`), the window 50 aa earlier (`T8`) and, as a negative control, a 300-aa window from the linker between the last Gll domain and the last 400 aa (`CTL`; 84 proteins). The 88th protein is the Mucor *lusitanicus* control F750FE6D_010098. 260 models were made (`had_structure/folds/`). Foldseek compared each model with the three reference HAD enzymes used earlier (8wbk, 1zrm, 3qnm), PDB and CATH. "Called HAD-like" means TM-score ≥ 0.5 normalised by the 300-aa window, E ≤ 1e-3, in either C-terminal window. Scores: `had_structure/had_window_scores.tsv`, summary `had_summary.txt`, script `score_had.py`.

| Group | Called HAD-like | No reference hit |
|---|---|---|
| Mucoromycotina (61) | 43 | 18 |
| Mortierellomycotina (20) | 0 | 20 |
| Chytridiomycotina (5) | 3 | 2 |
| Kickxellomycotina (1) | 0 | 1 |
| **All 87** | **46 (53%)** | **41 (47%)** |

The two positive controls from the earlier report are called (chytrid F3B19FD7_013580 at 0.65, Mucor F750FE6D_010098 at 0.51). **None of the 84 linker control windows hit the references** (best control TM 0.16), so the criterion has no false positives in this control. The scores are bimodal: 43 proteins score 0.6 or higher, 4 score 0.5–0.6, and 41 have no hit at all (none between 0.3 and 0.5).
The 41 with no hit differ from the 46 called: median window pLDDT 0.49 versus 0.78, and median protein length 2,802 versus 6,351 aa. For the 18 *Mucoromycotina* without a hit, the length is 2,434–5,099 aa (median 2,788) versus 6,414 for the called ones. 13 of the 20 *Mortierellomycotina* windows have a PARP/ARTD-like structure (6f1k, 7aeo) as their best PDB hit, which is a different fold at the C-terminus of those proteins; I did not examine it further.
Reading. The domain is present by structure in 46 of 87 proteins, not all 87, and the profile search (26 of 87) found about half of those. For the other 41 the result is "no HAD-like fold in the last 350 aa of the model". It does not show the domain is absent: low-confidence models (pLDDT 0.49) can miss a fold, the protein may be truncated or mis-annotated at the C-terminus, and I only looked at the last 350 aa. The absence in all 20 *Mortierellomycotina* is consistent, but it is a structure-prediction result on single windows. **Not done:** folding the whole C-terminal region of the 41, checking their gene models (RNA-seq or alternative models), and confirming the HAD motif residues as in the table above.

## 11. Embedding pilot: Gll domains versus other ricin-B domains

Setup (`embed_pilot/`). ESM2-650M (`facebook/esm2_t33_650M_UR50D`), mean-pooled last layer (job 33339725). Positives: 917 Gll domains from proteins with ≥ 3 Gll domains (≤ 3 proteins per genus). Negatives A: 2,242 ricin-B domains (Pfam, i-E ≤ 1e-5) from proteins with no Gll hit at all, one per protein, stratified by subphylum (includes 264 Mucoromycotina, 374 Mortierellomycotina and 251 Chytridiomycotina). Set B: 795 domains from proteins with 1–2 Gll hits (unlabelled). Score = highest cosine similarity to a reference set of Gll domains from other genera.

| Test | AUROC vs negatives A |
|---|---|
| All positives, leave-genus-out | 1.000 |
| Mucoromycotina, leave-genus-out | 1.000 |
| Mortierellomycotina, reference = Mucoromycotina only | 0.997 |
| Chytridiomycotina, reference = Mucoromycotina only | 0.987 |
| Same-lineage negatives only (Muco / Mort / Chytrid) | 1.000 / 1.000 / 0.998 |

Embeddings separate Gll domains from other ricin-B domains, including across lineages. **This test is easy, and I do not read it as evidence of better sensitivity than the profile.** Negatives A were chosen to have no Gll-profile hit, and positives were chosen to have one, so the profile also scores 1.000 (circular). No truth set exists for Gll-like domains that the profile misses. Cosines are all high (negatives A median 0.980, positives 0.998), so the signal is in a narrow range. The highest negative (0.991) is below the 5th percentile of the positives (0.993), so no generic ricin-B domain reached the gellin range.
Set B (descriptive). 352 of 795 (44%) score above the 95th percentile of negatives A, but only 27 (3.4%) reach the 5th percentile of the positives. Of those 27, 23 are *Mucoromycotina*, 3 *Mortierellomycotina* and 1 *Glomeromycotina*; 25 have one Gll hit and 2 have two; protein length is median 305 aa (133–5,261). **Most 1–2-domain Gll hits are not gellin-like in embedding space, which supports requiring ≥ 3 domains.** The 27 short proteins could be fragments of a gellin gene model; I did not check them.
Not done: a wider search of genomes that have no Gll hit (shortlist: proteins over 2,000 aa in Zoopagomycota, Glomeromycotina and other chytrids). The pilot shows the embedding is usable for it; it does not show it would find anything the profile misses.

## 12. Whole-protein diagrams (one panel per genus)

[`figures/gellin_architecture_by_genus.pdf`](figures/gellin_architecture_by_genus.pdf): 51 genera on 9 pages, 87 proteins (`bin/08_architecture_pdf.py`). Each row is one protein, drawn to scale (the scale is common to a page, not to the whole file). Boxes are the Gll domains in order (d1, d2, …); circles above d1 and d2 give the di-phenylalanine call (red = F-F, orange = other di-aromatic, open = no residue at the motif columns); the green box is the HAD-like region from the Foldseek alignment to the reference HAD enzymes; a hatched box marks the last 300 aa when no HAD-like hit was found. A hatched box means "no hit in the model", not "no domain" (section 10). The "one Gll count" printed at the right is the number of hmmsearch domains at i-E ≤ 1e-3. Circles show only F-F, other di-aromatic and "deleted" calls; "partial" and "none" calls are not drawn.

## Negative results

1. **The aligners do not differ meaningfully.** The top three agree with each other at 0.92–0.94, and the differences in agreement with the profile (0.883–0.898) are within the noise of this test (section 5).
2. **No generic ricin-B domain looks like a gellin domain in embedding space.** The highest negative (0.991) is below the 5th percentile of the positives (0.993), but this does not show sensitivity beyond the profile (section 11).
3. **The profile search misses the HAD-like domain in about half of the proteins that have it.** 26 of 87 by profile against 46 by structure (sections 7 and 10).
4. **No HAD-like hit in 41 of 87 proteins**, including all 20 Mortierellomycotina. This is a model-based result, not proof of absence (section 10).
5. **The F-F pair is not found in Mortierellomycotina domain 1.** The aromatic residues are deleted in the profile alignment (section 8).

## What would change these conclusions

- A structure-based comparison (AlphaFold or ESMFold models of selected domains superposed on a ricin-B structure) against the profile alignment (section 6).
- A profile built from Mucoromycotina, Mortierellomycotina and chytrid domains with a non-gellin ricin-B negative set.
- Gene-model checks (RNA-seq or alternative models) of the 41 proteins with no HAD-like hit, and folding of their whole C-terminal region.
- A rooted tree, with an outgroup chosen from non-gellin β-trefoil proteins.

## Not done here

- Alignment quality checks beyond column occupancy, profile agreement and the Q-x-W check. No manual inspection.
- A model-selected tree of the full 917-domain set, or a test of position-specific orthology of d6–d10.
- The Gll-6 β7–β8 motif (not defined in the paper text; a candidate pair at columns 88–89 of domain 6 is unverified).
- Glomeromycotina proteins (none among the 87).
- Membrane-binding tests of any domain.

## Corrections to what I said earlier in this session

- My first aligner comparison gave F1 0.58–0.66 against the profile alignment. It was wrong: `hmmalign --trim` removed end residues in 550 of 678 domains and my script did not account for that. I deleted the script and its results, and the numbers in section 5 come from a corrected script.
- I first called match "column 112" for the F-F pair. That was a 0-based index; the 1-based columns are 113–114.

## Files and how they were made

| File | Content | Made by |
|---|---|---|
| [`alignment/`](alignment/) | selected set (`selected.tsv`, `selected.faa`), MAFFT job, full-length alignment, clipkit trims, IQ-TREE run (`tree/`) | jobs 33312707 and 33336737; [`bin/06_trim_alignment.py`](bin/06_trim_alignment.py) |
| [`domain_alignment/`](domain_alignment/) | 678 Gll domains, `hmmalign` alignment (`.sto`, match-only `.afa`), `aligners/` comparison, `tree/` (domain tree, domain index) | `extract_align_domains.py`; jobs 33336800 and 33336994 |
| `domain_alignment/diphe_scores.tsv`, `diphe_by_protein.tsv` | F-F calls per domain and per protein | [`bin/07_score_diphe.py`](bin/07_score_diphe.py) |
| [`had_check/`](had_check/) | Pfam HAD-profile search | session |
| [`had_structure/`](had_structure/) | ESMFold windows, Foldseek results, HAD scores | job 33339363; `score_had.py` |
| [`embed_pilot/`](embed_pilot/) | ESM2 embedding pilot | job 33339725 |
| [`figures/gellin_architecture_by_genus.pdf`](figures/gellin_architecture_by_genus.pdf) | per-genus architecture diagrams | [`bin/08_architecture_pdf.py`](bin/08_architecture_pdf.py) |
| `../suppl_nguyen2021/` | Nguyen et al. 2021 supplement (GllA-1 alignment); not committed (copyrighted) | downloaded from the link supplied by the owner |

Run order for the scripts: [`bin/README.md`](bin/README.md).
