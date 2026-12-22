::: {.callout-note}
## What this page is, and where it stops being reliable

This page is a summary of five working reports on the "gellin" protein family. It adds no new analysis. Every number is copied from one of the reports listed in [Reports behind this page](#reports-behind-this-page).

**Terms.** *Gellin*: a very large protein with an N-terminal array of ricin-B-like "Gll" domains, a long low-complexity linker and a C-terminal HAD-like domain (Nguyen et al. 2021, Curr Biol 31:271). *Gll profile*: the profile HMM used here to find Gll domains. *Gellin-like*: the working definition in these reports, a protein with three or more Gll profile hits. *BFD*: the lab database of fungal genomes. *UFBoot*: ultrafast bootstrap support from IQ-TREE.

**Data.** The Gll profile search covered 23,412 BFD proteomes (about 253.9 M proteins). The detailed comparisons use 87 selected proteins and their 678 Gll domains.

**Limits.**

1. All work is computational. Nothing was tested at the bench.
2. The Gll profile was built from 7 domains of one *Mucor* protein. It has no negative set and no curated cutoff.
3. A protein that is absent from a genome here is absent from the BFD gene models. That does not show it is absent from the genome. For chytrids, blastoclads and a sample of other early lineages, the genomes were searched too ([Search of the genome assemblies](#genome-search)).
4. Gene models were checked with RNA-seq for one protein only (`F3B19FD7_013580`). That check found one error.
5. Structure results are single-sequence ESMFold models of single domains and 300-aa windows. No full-length model was made.
6. The 678-domain tree and the 87-protein tree have no outgroup. Their roots carry no evidence.
7. The reports do not agree on every count. [Numbers that differ between reports](#numbers-that-differ-between-reports) lists each case.
:::

## Short answer

| Question | Answer | Evidence | Strength |
|---|---|---|---|
| (a) What is a gellin, and how widespread is it? | A protein with a Gll domain array, a linker and (in the published description) a C-terminal HAD-like domain. 724 BFD proteins in 373 genomes have ≥ 3 Gll domains | Gll profile search of 23,412 proteomes, i-E ≤ 1e-3 (family report §4) | Strong for the counts. The ≥ 3 rule is a working definition, not a tested cutoff |
| (b) Is it limited to Mucoromycotina and Mortierellomycotina? | Almost. 717 of the 724 proteins are in those two subphyla. 5 are in chytrids (3 genomes). 2 are in one *Penicillium* genome and are unexplained | 612 + 105 + 5 + 2 = 724 (family report §4) | Strong for the counts. Moderate for "only": a genome search of 170 assemblies found no array in other phyla; the remaining genomes were searched as proteomes only |
| (c) Is the C-terminal HAD-like domain present in all? | No. 46 of 87 selected proteins have a HAD-like fold in the model. 0 of 20 Mortierellomycotina proteins have one | ESMFold windows compared with 3 HAD enzymes by Foldseek; 0 of 84 linker control windows hit (domain report §10) | Moderate. No hit in a model does not prove the domain is absent |
| (d) Is the di-phenylalanine motif conserved? | In domain 1 of Mucoromycotina: 59 of 61. In chytrids: 2 of 5. In Mortierellomycotina: 0 of 20 | Residues at profile match columns 113–114 (domain report §8) | Moderate. This is a call from one profile alignment |
| (e) Do domain numbers d1 … d10 mean the same thing across genera? | Mostly, for d1–d5. Not for chytrid domains | The nearest domain in another genus has the same number for 566 of 678 domains (83.5%); shuffled numbers give about 11% (domain report §9) | Moderate. It does not show one-to-one orthology |
| (f) Where do chytrid domains belong in the tree? | Not resolved, except domain 1 | 678-domain tree: 7 of 24 chytrid domains join non-chytrid domains at UFBoot ≥ 95. 401-domain tree: *C. replicatum* d1 joins the Mucorales G1 clade at UFBoot 90 (domain report §9; chytrid report §Gene tree) | Weak. All chytrid domains sit on long branches |
| (g) Are there divergent gellins outside the known lineages? | None found. The scan missed the one known divergent protein | Embedding scan of 42,230 proteins ≥ 2,000 aa from 406 genomes; sensitivity 0 of 1 (family report §5) | Weak. A negative scan does not show absence |
| (h) Is the Gll profile accurate, and does it need a version 2? | Accuracy was not measured. No version 2 was built | No truth set exists. The profile alignment agrees with five aligners at F1 0.83–0.90 (domain report §5–6). Two reports list a rebuilt profile as work that would change the conclusions | Not established |

## 1. What a gellin is, and how many BFD has

**The Gll profile finds 724 proteins with three or more Gll domains in 373 of 23,412 BFD proteomes** (family report §4).

| Subphylum | Proteins with ≥ 3 Gll domains | Genomes | Most domains in one protein |
|---|---|---|---|
| Mucoromycotina | 612 | 274 | 10 |
| Mortierellomycotina | 105 | 95 | 8 |
| Chytridiomycotina | 5 | 3 | 6 |
| Pezizomycotina (*Penicillium* sp. W3) | 2 | 1 | 10 |

- The search gave 5,398 proteins with ≥ 1 Gll domain in 1,029 genomes (family report §4).
- A single hit is not informative. 4,573 proteins have exactly one domain, and their median length is 181 aa (GLL_HMM.md, callout).
- Pfam ricin-B is not a marker for this family. 49,688 BFD proteins carry a Pfam ricin-B domain (in 12,089 of 24,354 genomes). 428 of the 724 gellin-like proteins (59%) carry one, so 41% do not (family report §1 and §4).
- The array is not always ten domains. Mucoromycotina proteins have up to 10, Mortierellomycotina up to 8, and chytrid proteins 3 to 6 at this cutoff (family report §4).

## 2. Chytrids and other lineages

**Five chytrid proteins in three genomes are gellin-like. All are in *Cladochytrium replicatum* and *Nowakowskiella*** (family report §4).

- The proteins are `F3B19FD7_013580` (5 domains), `F3B19FD7_002675` (5) and `F3B19FD7_011026` (3) from *C. replicatum*, and `F8CE6C00_006403` (6) and `F58B3FB2_008053` (5) from two *Nowakowskiella* genomes.
- *Cladochytrium tenue* has no hit. Three queries gave 0 hits against the BFD and NCBI proteomes. A `tblastn` of the genome also gave no hit, but the assembly is incomplete, so its absence is not established (family report §3; genome-search report).
- A phmmer search of 796 genomes found the same five chytrid proteins in 3 of 83 Chytridiomycotina genomes (family report §2).
- One Kickxellomycotina protein, *Linderina pennispora* `F43C8248_006593` (4,401 aa), matches one phmmer query at E 2.8e-13. It has no Gll profile hit. It was not examined further (family report §2).
- Two *Penicillium* sp. W3 proteins have 10 and 8 Gll domains (`FEC17BD2_006398`, `FEC17BD2_002046`). The reports did not test whether this is contamination, horizontal transfer or a mis-assigned genome (family report §3).
- No other Dikarya protein ≥ 2,000 aa matched, among the 42,227 Agaricomycotina and Pezizomycotina proteins with a Pfam ricin hit that were searched (family report §3).

### Search of the genome assemblies: are gellins missed by annotation? {#genome-search}

**No missed gellin was found in Chytridiomycota or Blastocladiomycota.** 170 raw NCBI assemblies were searched with TBLASTN and, in six frames, with Gll profiles. The queries were the *Mucor*, *Phycomyces*, *Cladochytrium* and *Nowakowskiella* gellins, then further members in a second round. None of the 102 chytrid and blastoclad genomes without an annotated gellin has an array (≥ 3 Gll domains). The absence is supported in 77 and inconclusive in 25 (genome-search report).

| Group | Searched | Gellin already annotated | Missed or partly annotated | Possible fragments | Absence supported | Inconclusive |
|---|---|---|---|---|---|---|
| Chytridiomycota | 90 | 3 | 0 | 0 | 69 | 18 |
| Blastocladiomycota | 15 | 0 | 0 | 0 | 8 | 7 |
| Mortierellomycotina (sample) | 18 | 13 | **4** | 1 | 0 | 0 |
| Glomeromycota (sample) | 16 | 0 | 0 | 1 | 12 | 3 |
| Zoopagomycota, broad sense (sample) | 31 | 0 | 0 | 0 | 22 | 9 |

*Counts are genomes. "Absence supported" means no array was found and BUSCO complete + fragmented is ≥ 80 %. "Inconclusive" means no array was found but BUSCO is lower or missing. The samples are one genome per genus, plus every Mortierellomycotina genome with no annotated gellin. "Zoopagomycota, broad sense" is four BFD phyla: Zoopagomycota, Kickxellomycota, Entomophthoromycota and Basidiobolomycota.*

- **Recovery of known genes.** All 5 known chytrid loci were found, also when queries from the same genome were excluded. After the loci were cut into contigs as short as those of the poor assemblies, TBLASTN found them in 500 of 500 trials. Reversed queries gave no hit at E ≤ 1e-3.
- **Recovery of missed genes.** All 5 Mortierellomycotina genomes with no annotated gellin have gellin-like sequence: 4 have an array and *Podila clonocystis* has possible fragments.
- **One was missed because its chromosome was removed.** *Entomortierella parvispora* `FC41EFBB` has a 10-domain array on chromosome 5 (3.05 Mb). BFD assembly cleaning had dropped that chromosome before annotation, with chromosomes 1, 7 and 10.
- **Limit.** Sequence that is absent from an assembly cannot be found. A gellin too divergent for all queries and profiles would also be missed; *Linderina* `F43C8248_006593` was not recovered.

### The *Cladochytrium replicatum* protein in the chytrid report

The chytrid protein of [REPORT.md](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/REPORT.md) is `F3B19FD7_013580` (*Cladochytrium replicatum* JEL 714, 5,075 aa in BFD). It is the same protein as `F3B19FD7_013580` in the other reports.

- **The order of parts is the same as in the *Mucor lusitanicus* gellin**: a Gll array (residues 7–1672), a linker (1673–4817) and a HAD-like domain (4818–5038) (chytrid report §Domain architecture).
- **BFD keeps a 330-bp intron that RNA-seq shows is spliced.** 307 reads splice it out. The BFD protein therefore has about 110 extra residues at 1319–1428. The corrected protein has 4,965 aa. All 17 BFD introns that JGI shares have exact-junction reads (49–646 each). One 6.5-kb internal exon is unresolved (chytrid report §Gene model).
- The other four chytrid proteins were not checked for the same problem (domain report §9).

## 3. The HAD-like domain

**A HAD-like fold was found in 46 of 87 selected proteins (53%), not in all** (domain report §10).

| Group | Called HAD-like | No reference hit |
|---|---|---|
| Mucoromycotina (61) | 43 | 18 |
| Mortierellomycotina (20) | 0 | 20 |
| Chytridiomycotina (5) | 3 | 2 |
| Kickxellomycotina (1) | 0 | 1 |

- The criterion is a Foldseek TM-score ≥ 0.5 (normalised by the 300-aa window) and E ≤ 1e-3 to one of three HAD enzymes, in either C-terminal window. None of the 84 linker control windows hit (best control TM 0.16).
- A sequence search with 11 Pfam HAD profiles found a hit in 26 of 87 proteins (last 800 aa) and in 6 of 87 (full length). The database had 87 sequences, so these E-values are lenient (domain report §7).
- The 41 proteins with no hit have lower model confidence (median window pLDDT 0.49 versus 0.78) and are shorter (median 2,802 aa versus 6,351 aa). The result for them is "no HAD-like fold in the last 350 aa of the model". Truncated gene models were not ruled out.
- 13 of the 20 Mortierellomycotina windows have a PARP/ARTD-like structure as their best PDB hit. This was not examined further.
- In the two-protein comparison, both proteins keep the motif I Asp. The chytrid keeps 1 of 6 reference-conserved polar positions and *Mucor* 2 of 6. The report makes no claim about catalytic activity (chytrid report §C-terminal HAD-like domain).

## 4. The di-phenylalanine motif

Nguyen et al. 2021 report that two phenylalanines (F124, F125) in the *Mucor* GllA-1 domain are needed for membrane localisation in yeast. In the profile alignment the pair is at match columns 113–114 (domain report §8).

- **Domain 1 has F-F in 59 of 61 Mucoromycotina proteins, 2 of 5 chytrid proteins and 0 of 20 Mortierellomycotina proteins.**
- The two chytrid proteins with F-F are the *Nowakowskiella* proteins. The *C. replicatum* domains have L-F.
- In all 20 Mortierellomycotina proteins, domain 1 has no residue at those columns. This is an alignment call. The loops were not inspected by structure.
- Domain 2 has a different di-aromatic pair in 56 of 86 proteins and F-F in 1.
- The reports did not test membrane binding. They did not score the second motif that the paper describes in Gll-6.

## 5. Domain numbers and the Gll domain tree

The domain number is the order of the Gll hits along the protein (d1 is nearest the N-terminus). The test asks whether the nearest domain in the tree, in a different protein, has the same number (domain report §9).

| Neighbours allowed | Same number | Shuffled numbers: median (95th percentile) |
|---|---|---|
| Any other protein | 599 of 678 (88.3%) | 77 (94) |
| Other genera only | 566 of 678 (83.5%) | 75 (92) |

- The agreement is high for d1–d5 (72–84 of 84–86 domains) and lower for d6–d9 (25–61 of 39–79). For d10 it is 0 of 10.
- **The numbers are a useful label across genera for d1–d5. They do not show one-to-one orthology of every position.**
- **A tree built on a structure alignment gives no clearer chytrid placement.** I folded all 401 domains (ESMFold), aligned the models with FoldMason (303 columns, gap fraction 0.51; 154 columns and 0.13 after removing columns with more than 50 % gaps) and built an IQ-TREE tree with the same model (Figure 9; REPORT.md §Alignment improvement). Mucor positions G1–G9 are clades (UFBoot 86–100); G10 is 47. Chytrid domains mostly pair with each other (d4 with d6, d1 with d5, d7 with dX). None joins a Mucor position above UFBoot 53. The tree differs from the hmmalign tree B by a normalised Robinson–Foulds distance of 0.38 (n = 398 splits); trees A and B differ by 0.34. I did not run an AU test on it. I did not test whether the chytrid–chytrid pairing is real or comes from similar-looking ESMFold models.
- **Chytrid domains of the same number pair across proteins and genera.** I built a 111-domain tree (6 Mucorales proteins, 2 Mortierellomycota proteins, 27 chytrid domains from *C. replicatum* `013580`, `002675` and `011026` and from two *Nowakowskiella* proteins; REPORT.md §Trimmed tree with four chytrid proteins). I built it twice, on a FoldMason structure alignment and on an `hmmalign` alignment. Same-number domains are sisters at UFBoot 84–100 in both trees (for example `013580` d1 with `002675` d1 at 100 and 100, and d3 at 100 and 96). No chytrid group joins a Mucor position with support. The smallest clade that holds most chytrid domains and Mucor domains has UFBoot 52 (FoldMason) and 25 (`hmmalign`). The one exception is *Nowakowskiella* JEL0078 d2 with G2 (UFBoot 96 in the FoldMason tree and 65 in the `hmmalign` tree). The pairing is not specific to the structure models, because the sequence-based tree shows it too. It does not show that the chytrid domains are closer to each other than to Mucor domains. I ran no AU test, I did not check the gene models of the four proteins against RNA-seq, and the domain boundaries come from HMM hits.
- **More Mucorales species do not raise support for G1, G3, G6 or the chytrid placements.** I subsampled the 401-domain set to 4, 6, 8 and 12 Mucorales species (3 random draws each) and all 16 species (one run), 13 trees in all (REPORT.md §Mucorales sampling and position support). G2, G4, G5, G7, G8, G9 and G10 are at UFBoot 98–100 in all 13 trees. G1 is 81–97 and never an exact clade. G3 is 62–100 and G6 is 40–95. The support of the chytrid placements (3–87) shows no trend with the number of species. Six Mucorales species is therefore enough for this question. The limits are three draws per size, the `hmmalign` alignment only, and no re-trimming of columns per subset.
- Within Mucorales, per-position profiles (G1–G10) placed 10 of 10 *Mucor* domains correctly. The same test fails for Mortierellomycota domains, so it cannot assign positions beyond Mucorales (chytrid report §Position assignment).

### Chytrid domains do not follow the rule

**In the 678-domain tree, only 7 of 24 chytrid domains join non-chytrid domains at UFBoot ≥ 95** (domain report §9, check dated 2026-12-20; [`chytrid_placement.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/tree/chytrid_placement.tsv)).

- The 7 are four domain-1 domains (one group with one non-chytrid d1; UFBoot 97), *Nowakowskiella* `F8CE6C00_006403` domain 2 (97), and the last domain of two *Cladochytrium* proteins (98).
- The other 17 of 24 join at UFBoot 44–72. These placements are not resolved.
- The nearest non-chytrid domain has the same number as the chytrid domain in 9 of 24 cases. For all 678 domains the figure is 599 (88.3%).
- Chytrid terminal branches have a median of 0.28 substitutions per site (range 0.11–1.67). The median for all other domains is 0.02. Long-branch attraction is possible for every chytrid placement.
- An earlier version of the domain report said that chytrid domains sit next to Mucoromycotina clusters of the same number. The tree does not support that statement. **This page does not assign any chytrid domain to a specific Mucoromycotina position.**

The 401-domain tree of the chytrid report gives the same answer for `F3B19FD7_013580`. Its d1 joins the Mucorales G1 clade at UFBoot 90. The other domains join at UFBoot 28–54 (chytrid report §Gene tree, table). An earlier 293-domain run placed d1 at UFBoot 49, so the d1 support depends on the sampling. The domain report also reads the tree9 AU tests as not rejecting 4 of 10 alternative positions for d1, 8 of 10 for d2 and 10 of 10 for d5 (domain report §9). None of the four reports describes the tree9 methods; the files are linked below.

### Two sets of domain labels for the same chytrid protein

The labels for `F3B19FD7_013580` differ between the reports. Do not compare a "dN" across them.

| | Chytrid report (REPORT.md) | 678-domain tree (domain report) |
|---|---|---|
| Labels | d1–d7 by position, plus dX at residues 227–355 | Order of the hits at i-E ≤ 1e-3 |
| Number of domains | 7 plus dX | 5 |
| Last domain | d7 (1535–1672 in BFD; 1425–1562 in the corrected protein) | "d5" (1535–1672 in BFD) |
| Weak d6 (E 0.029) | Included | Not included (above the cutoff) |
| Outgroup | 9 non-gellin ricin-B repeats | None; midpoint root for display only |

## 6. Divergent gellins outside the known lineages

The scan cut 42,230 proteins ≥ 2,000 aa (406 genomes outside Mucoromycotina, Mortierellomycotina, Microsporidiomycotina and Dikarya) into 1,536,626 windows. It scored each window by ESM2 embedding similarity to 917 reference Gll domains. The threshold was 0.9897. A candidate needed ≥ 3 separated windows (family report §5).

- 67 of 1,536,626 windows reached the threshold, in 44 proteins.
- 4 proteins had ≥ 3 windows. All 4 are known chytrid gellin-like proteins. The fifth known chytrid protein had 2 windows.
- **The scan found no new gellin-like array. It also failed to recover *Linderina* `F43C8248_006593`, the one known protein with no Gll profile hit** (best window 0.9644). Its sensitivity to profile-negative members is 0 of 1.
- At a lower threshold (0.985), two more proteins have ≥ 3 windows: *Zoophagus* `F9A17E9D_006175` and *Hyaloraphidium* `F5655B54_000038`. Windows in that range cannot be told from generic ricin-B domains, so these are not calls.
- Dikarya, Microsporidia and all proteins < 2,000 aa were not scanned.

## 7. The Gll profile

The profile (`NAME Gll`, 149 match states) was built from 7 *Mucor* domains. The build command is not recorded (GLL_HMM.md).

- **Accuracy is not measured.** No structure-based truth set exists for these domains (domain report §6).
- Agreement with other aligners: F1 0.83–0.90 against five aligners over the 678 domains. This is agreement, not accuracy.
- Q-x-W motifs: 98% of the 1,512 motifs fall in three match columns (42, 86, 134). Every aligner gives the same result, so this check is weak.
- The alignment check is circular. The 678 domains were found by the same profile that aligns them.
- Detection is weaker in chytrids. The weakest *C. replicatum* domain calls reach E 4.3e-5 and 0.029 (chytrid report §Question and answer).
- **The reports differ on a version 2.** The domain report §6 says no check showed a case that needs one. The family report, the domain report ("What would change these conclusions") and GLL_HMM.md all name a profile rebuilt from Mucoromycotina, Mortierellomycotina and chytrid domains, with a non-gellin ricin-B negative set, as work that would settle the single-domain hits and the weak chytrid domains. No version 2 exists.

## Figures

![Figure 1. Domain architecture of the *Mucor* and *C. replicatum* proteins.](figures/out/fig1_architecture.png)

*Source: chytrid report, Figure 1. **Evidence that the order Gll array → linker → HAD-like domain is the same in both proteins.** It is not evidence that the chytrid protein has ten domains: its 7 calls include two weak ones (d2, d5) and one marginal one (d6, E = 0.029). Coordinates are those of the BFD protein, which keeps the 330-bp intron. [PDF](figures/out/fig1_architecture.pdf)*

![Figure 5. The 401-domain Gll tree, with position and phylum rings.](figures/out/fig5_gll_ggtree_circular.png)

*Source: chytrid report, Figure 5. Rooted on 9 non-gellin ricin-B repeats. Black dots: UFBoot ≥ 95. **Evidence that the Mucorales position blocks are contiguous (G6 breaks into several blocks) and that all eight chytrid tips sit on long terminal branches (1.00–2.37 substitutions per site; Mucorales median 0.18).** It is not evidence for the chytrid placements, whose supports are low. [PDF](figures/out/fig5_gll_ggtree_circular.pdf)*

![Figure 5b. The same 401-domain tree with every tip labelled.](figures/out/fig5b_gll_ggtree_rect.png)

*Source: chytrid report, Figure 5b. Same tree and rooting as Figure 5. **Use it to look up one tip, not to read placements.** Chytrid tips are labelled d1–d7 and dX. [PDF](figures/out/fig5b_gll_ggtree_rect.pdf)*

![Figure 9. The 401-domain Gll tree built on a FoldMason structure alignment.](figures/out/fig9_fm401_ggtree_circular.png)

*Source: gellin structure report (REPORT.md), tree on a FoldMason alignment; script `bin/fm401_ggtree.R`. Same domains, rings and rooting as Figure 5; chytrid tips on neighbouring branches share one label. Black dots: UFBoot ≥ 95. **Evidence that a structure-based alignment does not give the chytrid domains a better-supported position: no chytrid domain joins a Mucor position above UFBoot 53, and chytrid domains tend to pair with each other.** It is not evidence that the chytrid domains are related to each other more closely than to Mucor domains, because I did not test whether the models cause the pairing. [PDF](figures/out/fig9_fm401_ggtree_circular.pdf)*

![Figure 6. Motif positions on the two proteins.](figures/out/fig6_architecture_motifs.png)

*No source report has a caption for this figure; this caption describes what the figure draws (script `bin/motif_figs.py`, commit f958a63 of the other gellin session). It shows the* Mucor *protein (5,174 aa) and the corrected chytrid protein (4,965 aa; labels d1–d7 and dX by position, as in REPORT.md). Red diamonds mark the F-F site of Nguyen et al. 2021 (GllA-1 F124/F125, in the stretch SFFARR); triangles mark Q-x-W motifs; purple bars mark structure-mapped HAD sites. **Evidence for where the motifs lie along each protein.** A filled symbol means the full motif is present, an open symbol that only part of it is. At the F-F site, *Mucor* domain G1 has F-F (filled) and G2 has one F (open). The chytrid d1 and d3 each have one F (open: LF and FA). Calls come from one profile alignment and were not checked by structure. An earlier version of this figure boxed the N-terminal WFFIK pair instead of the Nguyen site; it was replaced. [PDF](figures/out/fig6_architecture_motifs.pdf)*

![Figure 7. Gll domains of five proteins aligned to the Gll profile.](figures/out/fig7_gll_alignment.png)

*No source report has a caption for this figure; this caption describes what the figure draws. Rows: the 8 corrected* C. replicatum *domains, 10 domains from each of two* Nowakowskiella *proteins (`F8CE6C00_006403`, `F58B3FB2_008053`), the 10* Mucor *domains and 6* Entomortierella parvispora *domains, at the profile match columns. Boxes mark three Q-x-W sites and the F-F site of Nguyen et al. 2021 (red box, columns 112–113 in this figure's numbering). **Evidence that the Q-x-W columns line up across most domains of the five proteins, that the SFFARR stretch of* Mucor *G1 sits in the red box, and that short chytrid domains (dX, d5, d6) do not cover the whole profile.** At the red box, *Mucor* G1 reads F-F, *C. replicatum* d1 reads L-F and d3 reads F-A, and domain 1 of both *Nowakowskiella* proteins reads F-F. All 6 *E. parvispora* domains have a gap there. It is not evidence that the alignment is correct: there is no truth set (section 7). **Column numbers differ by one between this figure and the domain report.** This figure puts SFFARR at columns 111–116, so F-F is at 112–113. The domain report puts F-F at 113–114 in its own 678-domain alignment (SFFARR starts at column 112 in 10 of 10 domains that contain it). The other gellin session attributes the shift to different profiles, but `bfd/gll.hmm` and `all_ZZF/gll_bfd_wide/gll.hmm` are byte-identical (`cmp`), so that is not the cause. The cause is not found. The residues are the same. The four reports do not name the* E. parvispora *protein shown. [PDF](figures/out/fig7_gll_alignment.pdf)*

![Figure 8. Residues at four reference HAD sites.](figures/out/fig8_had_sites.png)

*No source report has a caption for this figure; this caption describes what the figure draws. One row per protein (47 tails: 33 Mucorales, 9 Mortierellomycota, 5 chytrid; the two *Nowakowskiella* tails, marked *, have no HAD-like structure match, so their residues are not HAD sites; REPORT.md §HAD motif conservation); columns are four sites of the 8wbk reference enzyme (motif I Asp 8, motif I Thr/Ser 12, D183, S223). Green = same residue as the reference. **Evidence for which reference residues each protein has at structure-mapped positions.** It is not evidence for or against catalytic activity. The residues come from predicted models, so an alignment register error would change them. The reports give no counts for this figure, so this page gives none. [PDF](figures/out/fig8_had_sites.pdf)*

![Figure 10. Ring view of the 678-domain Gll tree.](all_ZZF/figures/gll_domain_tree/A_ring_678_domains.png)

*Source: domain report §9. Rings, inside to outside: subphylum, domain number, F-F call at match columns 113–114; the legend lists them in the reverse order, outer ring first. **Evidence that domains group by number and not by genus, and that F-F sits almost only in the d1 group.** The tree has no outgroup. The midpoint root is for display only. [PDF](all_ZZF/figures/gll_domain_tree/A_ring_678_domains.pdf)*

![Figure 11. Unrooted view of the 678-domain Gll tree.](all_ZZF/figures/gll_domain_tree/B_unrooted_678_domains.png)

*Source: domain report §9. Tip colour is domain number, shape is subphylum, red ring is F-F. Chytrid tips are labelled; open black squares mark the 11 *Nowakowskiella* domains. **Evidence that the 24 chytrid domains are scattered over the tree and sit on long branches.** It is not evidence for where each one belongs: 17 of 24 join other domains at UFBoot 44–72. [PDF](all_ZZF/figures/gll_domain_tree/B_unrooted_678_domains.pdf)*

![Figure 12. The 111-domain trimmed tree on a FoldMason structure alignment.](figures/out/fig12_fm_small_foldmason.png)

*Script `bin/fm_small_ggtree.R`; tree `fm_small/fm.contree`. Midpoint root, for display only (the 9 outgroup repeats are not a clade). Black dots: UFBoot ≥ 95. Chytrid labels are bold and coloured by protein; tip fill is the Mucor position. **Evidence that same-number chytrid domains from different proteins and genera group together (for example the `013580` and `002675` d3 domains, and both *Nowakowskiella* d1 domains with the *Cladochytrium* d1 domains).** It is not evidence for where the chytrid groups belong relative to the Mucor positions: the clade holding most of them also holds G4, G5 and G9 at UFBoot 52, and *Nowakowskiella* JEL0078 d2 beside G2 (UFBoot 96) is the one supported link. [PNG](figures/out/fig12_fm_small_foldmason.png), [PDF](figures/out/fig12_fm_small_foldmason.pdf)*

![Figure 13. The same 111 domains on an hmmalign alignment.](figures/out/fig13_fm_small_hmmalign.png)

*Script `bin/fm_small_ggtree.R`; tree `fm_small/hm.contree`. Same domains, rooting and colours as Figure 12. **Evidence that the chytrid pairing in Figure 12 does not depend on the structure models.** Here the group containing most chytrid domains has UFBoot 25 and JEL0078 d2 sits beside G2 at UFBoot 65, so this tree supports the Mucor placement less than Figure 12 does. [PNG](figures/out/fig13_fm_small_hmmalign.png), [PDF](figures/out/fig13_fm_small_hmmalign.pdf)*

Linked, not embedded:

- [Architecture of all 87 proteins, one panel per genus](all_ZZF/figures/gellin_architecture_by_genus.pdf) (51 genera, 9 pages). The scale is common to a page, not to the file. A hatched box means "no HAD-like hit in the model", not "no domain".
- Zoomed views of the 678-domain tree with every tip labelled: [Chytridiomycotina (24 domains)](all_ZZF/figures/gll_domain_tree/C_rect_Chytridiomycotina.pdf), [Mortierellomycotina (123)](all_ZZF/figures/gll_domain_tree/C_rect_Mortierellomycotina.pdf), Mucoromycotina (531) in three parts: [1](all_ZZF/figures/gll_domain_tree/C_rect_Mucoromycotina_part1of3.pdf), [2](all_ZZF/figures/gll_domain_tree/C_rect_Mucoromycotina_part2of3.pdf), [3](all_ZZF/figures/gll_domain_tree/C_rect_Mucoromycotina_part3of3.pdf). Each zoom is a sub-tree cut from the midpoint-rooted tree.

## Trees and data files

| What | File |
|---|---|
| 678-domain tree (IQ-TREE, Q.YEAST+R7, 149 columns, no outgroup) | [`gll_domains.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/tree/gll_domains.treefile), [`gll_domains.contree`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/tree/gll_domains.contree) |
| Tip labels and domain numbers for that tree | [`domain_index.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/tree/domain_index.tsv) |
| Chytrid placements in that tree (24 rows) | [`chytrid_placement.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/tree/chytrid_placement.tsv) |
| 87-protein full-length tree (1,676 columns, no outgroup) | [`gappy02.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/alignment/tree/gappy02.treefile), [`gappy02.contree`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/alignment/tree/gappy02.contree) |
| 401-domain tree (26 species, rooted on non-gellin ricin-B repeats) | [`tree8/gll8.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tree8/gll8.treefile) |
| 401-domain tree on a FoldMason structure alignment (154 columns) | [`fm401/fm401.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/fm401/fm401.treefile), [`fm401/fm401.contree`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/fm401/fm401.contree) (tip ids: `fm401/id_map.tsv`) |
| 111-domain trimmed trees with four chytrid proteins: FoldMason and `hmmalign` | [`fm_small/fm.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/fm_small/fm.treefile), [`fm_small/fm.contree`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/fm_small/fm.contree), [`fm_small/hm.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/fm_small/hm.treefile), [`fm_small/hm.contree`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/fm_small/hm.contree); alignments [`fm_trim.aln`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/fm_small/fm_trim.aln), [`hm_trim.aln`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/fm_small/hm_trim.aln) |
| Rarefaction trees (13) and support tables | [`rarefy/t1.treefile` to `t13.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/rarefy/), [`rarefy/support_by_k.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/rarefy/support_by_k.tsv), [`rarefy/chytrid_by_k.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/rarefy/chytrid_by_k.tsv), [`rarefy/tasks.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/rarefy/tasks.tsv) |
| tree9 (rebuild with the corrected d6; two alignments, A and B) | [`gll9A.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tree9/gll9A.treefile), [`gll9A.contree`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tree9/gll9A.contree), [`gll9B.treefile`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tree9/gll9B.treefile), [`gll9B.contree`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tree9/gll9B.contree) |
| tree9 AU tests of chytrid placements | [`auB_placement_au.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tree9/auB_placement_au.tsv) |
| Gll profile HMM (frozen copy used for the BFD-wide search) | [`all_ZZF/gll_bfd_wide/gll.hmm`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/gll_bfd_wide/gll.hmm); original [`bfd/gll.hmm`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bfd/gll.hmm) |
| Genome search: call for each of 170 genomes, and all loci | [`genome_calls.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tblastn_fn/genome_calls.tsv), [`loci.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tblastn_fn/loci.tsv) |
| Gll hits over all of BFD | [`gll_proteins_annot.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/gll_bfd_wide/gll_proteins_annot.tsv), [`gll_domains_all.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/gll_bfd_wide/gll_domains_all.tsv) |
| The 87 selected proteins | [`alignment/selected.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/alignment/selected.tsv) |
| 678-domain alignment (profile alignment; 149 match columns) | [`gll_domains_87.hmmalign.sto`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/gll_domains_87.hmmalign.sto), [`gll_domains_87.match.afa`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/gll_domains_87.match.afa); folder [`domain_alignment/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/gellin_structure/all_ZZF/domain_alignment) |
| Full-length alignment trim used for the 87-protein tree | [`clipkit/gappy02.faa`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/alignment/clipkit/gappy02.faa) |
| Di-phenylalanine calls | [`diphe_scores.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/diphe_scores.tsv) (per domain), [`diphe_by_protein.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/domain_alignment/diphe_by_protein.tsv) |
| HAD-like calls by structure | [`had_window_scores.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/had_structure/had_window_scores.tsv), [`had_summary.txt`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/had_structure/had_summary.txt) |
| HAD profile search | [`had_check/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/gellin_structure/all_ZZF/had_check) |
| Divergent-gellin scan candidates (threshold 0.985) | [`candidates_ge_0.985.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/divergent_scan/candidates_ge_0.985.tsv) |
| phmmer family hits (6,839 rows) | [`phmmer_hits_annot.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/phmmer_hits_annot.tsv) |

## Negative results

1. **Pfam ricin-B does not mark the family.** 41% of the 724 gellin-like proteins have no Pfam ricin-B hit, and 4 of the 5 chytrid proteins have none (family report §2, §4).
2. **No homologue in the *C. tenue* proteome.** 0 hits for three queries (family report §3). The genome search also gave no hit; it is inconclusive because BUSCO complete + fragmented is 69.9 % (genome-search report).
3. **No new gellin-like array in the divergent scan,** and the scan missed the one known profile-negative protein (family report §5).
4. **No HAD-like hit in 41 of 87 proteins,** including all 20 Mortierellomycotina proteins. This is a result on models, not proof of absence (domain report §10).
5. **The HAD profile search misses about half of the structure calls:** 26 of 87 against 46 of 87 (domain report §7, §10).
6. **No F-F pair in Mortierellomycotina domain 1** (0 of 20) (domain report §8).
7. **Chytrid domain placements are not resolved.** 17 of 24 join at UFBoot 44–72 in the 678-domain tree (domain report §9).
8. **Predicted structure does not separate Gll domains from other ricin-B repeats.** Non-gellin ricin-B units score a median TM of 0.73 against the *Mucor* domains (n = 30), against 0.79 for *Mucor* paralogs (n = 45) (chytrid report §Negative results).
9. **Position assignment (G1–G10) fails beyond Mucorales** (chytrid report §Position assignment).
10. **The aligners do not differ in a way that matters here.** Agreement with the profile is 0.883–0.898 for the top three (domain report §5).
11. **The BFD gene model of `F3B19FD7_013580` has one error** (the 330-bp intron) (chytrid report §Gene model).
12. **No missed gellin in 102 chytrid and blastoclad genomes.** 77 absences are supported and 25 are inconclusive (genome-search report).

## Numbers that differ between reports

- **Mortierellomycotina genomes with a gellin: 95 of 100, or all 100.** 95 counts annotated proteins with ≥ 3 Gll domains. The genome search found gellin-like sequence in the other 5 (4 arrays, 1 set of possible fragments).
- **Chytrid genomes with a gellin-like protein: 3 of 83.** The chytrid report said 1 of 83 (criteria: length ≥ 3,000 aa and ≥ 4 Gll hits). It now cites the family report: 5 proteins in 3 genomes (≥ 3 Gll hits, no length rule). The family report is the later and wider search.
- **Gll domains in `F3B19FD7_013580`: 7 plus dX, or 5.** The chytrid report counts 6 hits at E ≤ 4.3e-5, plus d6 at E = 0.029, plus dX from a gap scan. The family and domain reports count 5 hits at i-E ≤ 1e-3. The two searches used different database sizes for the E-value (9.5 M proteins and 253,877,499), so the same domain has a different E-value in each.
- **HAD-like: 46 of 87, 26 of 87 and 6 of 87.** These are three methods on the same proteins: structure, profile search of the last 800 aa, and profile search of the full length. The domain report §7 once said the structure call was made for 2 proteins only. That sentence is corrected (2026-12-20); §10 covers all 87.
- **HAD score counts add to 88, not 87.** "43 at 0.6 or higher, 4 at 0.5–0.6, 41 with no hit" includes the *Mucor* control protein (domain report §10).
- **Divergent scan: 4 or 5 chytrid proteins with ≥ 3 windows.** At the threshold 0.9897 it is 4; at 0.985 it is 5 (family report §5). The summary table of the family report is corrected to say 4 of 5 (2026-12-20).
- **Chytrid support in the 401-domain tree: 28–54.** The chytrid report text said 28–58. Its table shows 28, 33, 45 and 54, and the text now says 28–54.
- **Size of BFD.** The chytrid report says 23,680 genomes. The Gll search used 23,412 proteomes. The Pfam census counts 24,354 genomes. The reports do not explain the differences.
- **Mortierellomycotina genomes with a member: 42 or 95 of 100.** 42 is from phmmer, a stricter filter. 95 is from the Gll profile. The family report says to use the profile count.
- **Taxon names.** The chytrid report uses phylum names (Mucoromycota, Mortierellomycota). The other reports use subphylum names (Mucoromycotina, Mortierellomycotina). The groups meant are the same in these reports.

## What would change these conclusions

- **A search of the raw reads, or a better assembly, for the 25 inconclusive genomes,** first *C. tenue* (`GCA_026954515.1`). A hit would mean the assembly lost the gene.
- **A rebuilt Gll profile** from Mucoromycotina, Mortierellomycotina and chytrid domains, with a non-gellin ricin-B negative set. It would settle the single-domain hits and the weak chytrid domains.
- **Gene-model checks of the 41 proteins with no HAD-like hit,** and folding of their whole C-terminal region. Truncated models would lower the count of true absences.
- **A rooted domain tree with more taxa and a second outgroup,** with UFBoot ≥ 95 for the chytrid domains. Present supports are 28–54 (401-domain tree) and 44–72 for 17 of 24 domains (678-domain tree).
- **A truth set of divergent gellins** for the embedding scan. The only test case today is one protein, and the scan missed it.
- **Contig-level checks of the two *Penicillium* sp. W3 proteins** (read coverage, neighbouring genes, GC).
- **A structure-based alignment check** (models of selected domains superposed on a ricin-B structure) to measure the accuracy of the profile alignment.
- **Long-read transcript evidence across the 6.5-kb exon** of `F3B19FD7_013580`, to rule out a fusion of two genes in the linker.

## Not done here

- No bench work.
- No full-length or inter-domain structure model.
- No RNA-seq check of any gene model except `F3B19FD7_013580`. The other four chytrid proteins are unchecked.
- No rebuild of the 678-domain tree with the corrected `F3B19FD7_013580` protein.
- No AU placement test on the FoldMason tree, the trimmed trees or the rarefaction trees. The chytrid–chytrid pairing is seen in a sequence-based tree too, but I did not test whether the chytrid domains are closer to each other than to Mucor domains.
- No test of horizontal transfer, contamination or rate differences for the chytrid proteins or the *Penicillium* proteins.
- No search of sequencing reads, and no new gene models for the loci found in the genome search.
- No scan of Dikarya, Microsporidia or proteins < 2,000 aa for divergent gellins.
- No Glomeromycotina protein among the 87.
- No scoring of the Gll-6 hydrophobic motif from the paper.
- No membrane-binding or HAD activity test.
- No version 2 of the Gll profile and no negative set for it.
- No written description, in the working reports, of Figures 6–8 or of the tree9 methods.

## Reports behind this page

| Report | Question it answers |
|---|---|
| [`REPORT.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/REPORT.md) ("chytrid report") | Does the *C. replicatum* protein `F3B19FD7_013580` share the architecture, domain structure and a supported gene model with the *Mucor lusitanicus* gellin? |
| [`all_ZZF/REPORT_gellin_family_distribution.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/REPORT_gellin_family_distribution.md) ("family report") | Which BFD genomes have gellin-like proteins, is Pfam ricin-B a marker, and are there divergent members elsewhere? |
| [`all_ZZF/REPORT_gellin_gll_domains_alignment_tree_motif_had.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/all_ZZF/REPORT_gellin_gll_domains_alignment_tree_motif_had.md) ("domain report") | How do the 678 Gll domains of 87 proteins align and group, is the F-F motif conserved, and which proteins have the HAD-like domain? |
| [`tblastn_fn/REPORT_tblastn_false_negatives.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tblastn_fn/REPORT_tblastn_false_negatives.md) ("genome-search report") | Are gellins missing from chytrid and blastoclad genomes, or only from their gene models? |
| [`GLL_HMM.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/GLL_HMM.md) | What is the Gll profile, what does it detect, and where does it stop being reliable? |
