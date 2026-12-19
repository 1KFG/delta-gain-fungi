---
title: "Gellin-like proteins across zoosporic and zygomycete fungi in BFD"
subtitle: "Phmmer family search, a Pfam ricin-B census, a Dikarya control and a BFD-wide Gll profile search"
date: 2026-12-18
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

::: {.callout-note}
## What this is, and where it stops being reliable

A computational survey of one protein family (the giant ricin-B-like "gellin" proteins, see [`../REPORT.md`](../REPORT.md) and
[`../GLL_HMM.md`](../GLL_HMM.md)) over the BFD proteomes. Nothing here was tested at the bench, and no gene model was inspected.
Three limits matter. (1) The Gll profile was built from 7 domains of one Mucor protein, has no negative set and no cutoff,
so only proteins with **three or more** domains are treated as gellin-like. (2) The phmmer family search used four query
proteins and an E-value computed with a fixed database size (`-Z 1e7`), so its E-values are comparable between genomes but not to a normal
BLAST. (3) An absent protein in a genome means absent from the BFD gene models, not shown absent from the genome. The full-length alignment (87 proteins) is built but is **not a validated homology alignment** (see [section 5](#5-full-length-alignment)).
:::

## Question and answer

| Question | Answer | Evidence | Strength |
|---|---|---|---|
| Is Pfam ricin-B a good marker for gellins? | No | 49,688 BFD proteins carry it; 41 % of the 724 proteins with ≥ 3 Gll domains lack it | Strong |
| Which genomes have gellin-like proteins? | Mucoromycotina and Mortierellomycotina overwhelmingly; chytrids only in Cladochytriales | Gll profile: 612 + 105 of 724 proteins; 5 chytrid proteins in 3 genomes | Strong for counts, moderate for "only" (annotated proteomes) |
| Does *Cladochytrium tenue* have one? | Not in its proteome | 0 hits for three queries in BFD and NCBI copies; no Gll domain in any F2B5954F protein | Moderate (genome not searched) |
| Do Dikarya ricin proteins match the gellins? | Only through short single-domain proteins, plus two *Penicillium* sp. W3 proteins | 42,227 proteins searched; 0 hits at ≥ 2,000 aa outside *Penicillium* W3 | Moderate |

## 1. Pfam ricin-B is common and not specific

I counted `Ricin_B_lectin` (PF00652) and `RicinB_lectin_2` (PF14200) in the BFD Pfam table at domain i-E ≤ 1e-5
([`bin/01_ricin_census.sh`](bin/01_ricin_census.sh)).

| | Domains | Proteins |
|---|---|---|
| `Ricin_B_lectin` | 32,643 | 27,994 |
| `RicinB_lectin_2` | 53,631 | 36,779 |
| Either | | **49,688 proteins in 12,089 of 24,354 genomes** (49.6 %) |

Copy number is low: 33,012 proteins have one domain (median length 210 aa), 16,225 have 2–3, 448 have 4–7 and **3 have 8 or more**, one of
which is *Entomortierella parvispora* `FC41EFBB_001843` (13 copies, 4,029 aa). Proteins ≥ 3,000 aa with ≥ 5 copies: 1.
Large ricin proteins (≥ 2,000 aa) number 484 in 373 genomes, concentrated in the zygomycetes:

| Subphylum | Proteins ≥ 2,000 aa | Genomes with one / in subphylum |
|---|---|---|
| Mucoromycotina | 353 | 254 / 301 |
| Mortierellomycotina | 65 | 59 / 100 |
| Glomeromycotina | 27 | 27 / 62 |
| Neocallimastigomycotina | 17 | 11 / 26 |
| Chytridiomycotina | 9 | 9 / 90 |
| Agaricomycotina | 11 | 11 / 2,557 |
| Pezizomycotina | 2 | 2 / 13,542 |

Files: `ricin_domains.parquet`, `ricin_proteins_annot.parquet`.

## 2. Phmmer family search, 796 genomes

Queries ([`queries.faa`](queries.faa)): *Cladochytrium replicatum* `F3B19FD7_013580` (5,075 aa), `_002675` (2,824 aa), `_011026` (2,288 aa) and *Nowakowskiella* JEL0078
`F8CE6C00_006403` (2,064 aa; the one with a Pfam ricin hit). Targets ([`targets.tsv`](targets.tsv)): every BFD genome with a protein set in Mucoromycotina (292), Mortierellomycotina (100),
Glomeromycotina (59), Kickxellomycotina (177), Zoopagomycotina (11), Entomophthoromycotina (9), Basidiobolomycotina (18), Chytridiomycotina (83),
Blastocladiomycotina (14), Neocallimastigomycotina (25), Monoblepharidomycotina (2), plus 6 single or paired genomes of other early lineages. 45 genomes of these groups have no protein set and
were skipped. Job 33310896; `phmmer --noali -Z 1e7 -E 1e-3`, one genome per task ([`search_family.py`](search_family.py)). Result: [`phmmer_hits_annot.tsv`](phmmer_hits_annot.tsv)
(6,839 rows, one per query–protein hit).

Hits with E ≤ 1e-5 per query: 942 (`_002675`), 651 (`_011026`), 1,087 (`_013580`) and 2,184 (`F8CE6C00_006403`); about 445–529 of each are ≥ 2,000 aa.
Taking the union of proteins ≥ 2,000 aa at E ≤ 1e-10:

| Subphylum | Proteins | Genomes | Without a Pfam ricin hit |
|---|---|---|---|
| Mucoromycotina | 513 | 248 of 292 searched | 225 (43.9 %) |
| Mortierellomycotina | 42 | 42 of 100 | 0 (0 %) |
| Chytridiomycotina | 5 | 3 of 83 | 4 (80 %) |
| Kickxellomycotina | 1 | 1 of 177 | 1 |
| Glomeromycotina, others | 0 | 0 | |
| **Total** | **561** | **294** | |

The chytrid members are the three *C. replicatum* queries and two *Nowakowskiella* proteins (`F8CE6C00_006403`, `F58B3FB2_008053`). The single Kickxellomycotina hit is *Linderina
pennispora* `F43C8248_006593` (4,401 aa, E 2.8e-13, found by one query only), which I did not examine further.

::: {.callout-important}
## Reading trap: 42 Mortierellomycotina genomes here, 95 in the Gll search

Section 4 finds gellin-like proteins in 95 of 100 Mortierellomycotina genomes; this section finds them in 42. The difference is the method, not the data.
Phmmer with a chytrid or Mucor query at E ≤ 1e-10 and ≥ 2,000 aa is a stricter, less sensitive filter than a family profile. Use section 4 for counts. Phmmer is the better tool for *which proteins are close to the query*.
:::

## 3. *Cladochytrium tenue* and the Dikarya control

**C. tenue** (`GCA_026954515.1`, BFD `F2B5954F`; NCBI 15,890 proteins, BFD 15,563): the three *C. replicatum* candidates found **nothing** in either copy at E ≤ 1e-3
(diamond `--very-sensitive`, 0 hits; phmmer for `_013580`, 0 hits). At E ≤ 10, diamond `--ultra-sensitive` gives four matches of 26–29 % identity over 52–116 aa (E 0.96–7.8), which I treat as noise.
The same query finds the other family members in *C. replicatum* and *Nowakowskiella* (E 0 to 2.3e-16), so the search works ([`bin/02_ctenue_search.sh`](bin/02_ctenue_search.sh); files in [`../GCA_026954515/`](../GCA_026954515/)).

**Dikarya.** Queries: *Mucor lusitanicus* `KAF1799416.1`, *Podila verticillata* `KFH74046.1`, *E. parvispora* `F8E71BEC_003075` and `F3B19FD7_013580`. Targets: the 42,227 Agaricomycotina and Pezizomycotina proteins with a Pfam ricin hit that I could extract (of 44,024; 1,797 were not extracted and I have not found out why).
`phmmer -E 10`, no `-Z` (database 42,227 sequences) ([`bin/04_dikarya_ricin_phmmer.sh`](bin/04_dikarya_ricin_phmmer.sh)):

| Query | Hits E ≤ 1e-5 | Genomes | Of which ≥ 2,000 aa |
|---|---|---|---|
| *Mucor* `KAF1799416.1` | 298 | 215 | 1 |
| *Podila* `KFH74046.1` | 182 | 93 | 1 |
| *Entomortierella* `F8E71BEC_003075` | 163 | 78 | 1 |
| *Cladochytrium* `_013580` | 127 | 87 | 1 |

Apart from one protein, the best hits are 145–167 aa single-ricin proteins of puffballs and relatives (Lycoperdon, Podaxis, Chlorophyllum), E 9.8e-21 to 8.9e-14. The
exception is `FEC17BD2_006398` in *Penicillium* sp. W3 (Pezizomycotina; 2,941 aa), which matches the *Mucor* gellin at **E = 0, 3,971 bits**; the Gll profile finds 10 domains in it, and 8 in a second protein from the same genome (`FEC17BD2_002046`, 6,109 aa).
Contig gene lists for both proteins already exist in [`gellin_a_20261211`](/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/gellin_a_20261211/); I did not check whether this is contamination, horizontal transfer or a mis-assigned genome.

## 4. The Gll profile over all of BFD

`hmmsearch` of [`gll_bfd_wide/gll.hmm`](gll_bfd_wide/gll.hmm) over 23,412 proteomes (job 33311600; 160 shards; `-Z = --domZ = 253,877,499`; i-E ≤ 1e-3).
10,505 domain rows → 5,398 proteins with ≥ 1 domain (1,029 genomes) → **724 proteins with ≥ 3 domains in 373 genomes**.

| Subphylum | Proteins ≥ 3 Gll domains | Genomes | Longest (aa) | Most domains |
|---|---|---|---|---|
| Mucoromycotina | 612 | 274 | 14,459 | 10 |
| Mortierellomycotina | 105 | 95 | 9,581 | 8 |
| Chytridiomycotina | 5 | 3 | 5,075 | 6 |
| Pezizomycotina | 2 | 1 (*Penicillium* sp. W3) | 6,109 | 10 |

All five chytrid proteins are the *Cladochytrium replicatum* and *Nowakowskiella* family: `F3B19FD7_013580` (5 domains), `_002675` (5), `_011026` (3), `F8CE6C00_006403` (6),
`F58B3FB2_008053` (5). *C. tenue* has no protein with a Gll hit. 428 of the 724 (59 %) also carry a Pfam ricin-B hit. Files: `gll_domains_all.tsv`, `gll_proteins_annot.tsv`.

## 5. Full-length alignment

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

### Inspection with clipkit 1.3.0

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

### Gll-domain alignment with the profile HMM

The MAFFT alignment above is a **full-length protein alignment**. A second alignment uses only the Gll domains. `domain_alignment/` holds it:
the 678 domains (hmmsearch i-E ≤ 1e-3) in the 87 proteins were cut out (`extract_align_domains.py`) and aligned to `gll.hmm` with
`hmmalign --trim` (HMMER 3.4). The HMM has 149 match states. The file `gll_domains_87.hmmalign.sto` has 402 columns: 149 match and 253 insert columns.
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

### Full-protein tree (IQ-TREE 3.0.1, job 33336737)

Input: `gappy -g 0.2` trim, 87 sequences × 1,676 columns, 1,620 parsimony-informative sites. ModelFinder chose Q.YEAST+F+R5 (BIC). UFBoot 1000, SH-aLRT 1000.
Files: `alignment/tree/gappy02.{treefile,contree,iqtree}`. The tree is unrooted; there is no outgroup.
Of 84 internal nodes in the consensus tree, 66 have UFBoot ≥ 95 and 76 have ≥ 70 (median 100).
All 20 Mortierellomycotina proteins form one clade (support 100) and all 61 Mucoromycotina proteins form one clade (support 96).
The 5 chytrid proteins and the Linderina protein do not form a clade with each other in this tree, and they sit outside the Mucoromycotina and Mortierellomycotina clades.
Without an outgroup I cannot say where the root is, so I make no claim about the order of the lineages.

### Aligner comparison on the 678 Gll domains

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

### Is the HMM alignment accurate? What can and cannot be checked

No structure-based truth set exists for these domains, so accuracy is not measured here. Two indirect checks were made.

1. **Agreement with other aligners.** `hmmalign` agrees with the five aligners at F1 0.83–0.90. The aligners agree with each other at 0.84–0.94. `hmmalign` is not an outlier, and it agrees most with MUSCLE PPP (0.898). The aligners do not agree perfectly with each other either, so none can serve as truth.
2. **Q-x-W motifs.** Ricin-B domains carry up to three Q-x-W motifs. In the 678 domains, 1,512 Q-x-W motifs fall in three columns of the `hmmalign` match columns (42, 86, 134 of 149; 98% of all motifs). These columns hold the motif in 617 (91%), 541 (80%) and 330 (49%) of the domains. Every other aligner also puts 98% of the motifs into three columns, with the same counts (615/541/334 ±3). The spacing (44 and 48 columns) fits three repeated lobes. This check is weak: a strong motif is easy for any aligner. It says nothing about the less conserved columns.

Not done: structure-based comparison (for example AlphaFold models of selected domains superposed on a ricin-B structure), and a held-out profile test. I did not build a v2 HMM, because none of the above showed a case that needs one.

### HAD-like domain in the 87 full-length proteins

The BFD Pfam table has **no** HAD-family hit for any of the 87 proteins (i-E ≤ 1e-3; 72 of 87 have some Pfam row). A direct search with 11 Pfam HAD-superfamily profiles (`had_check/`, HMMER 3.4, `-E 1e-3`) gave:

| Search | Proteins with a hit at E ≤ 1e-3 |
|---|---|
| Full-length sequences | 6 of 87 (Hydrolase 5, Hydrolase_like 1) |
| Last 800 aa of each protein | 26 of 87 (Hydrolase 25, Hydrolase_like 2; best i-E 8e-9) |

The searched database has 87 sequences, so these E-values are lenient: at BFD size (about 2.5 × 10⁸ proteins) most would not be significant. The C-terminal hits lie about 70–270 residues from the protein end, which matches where the earlier report placed the HAD-like domain. The full-length search found fewer proteins because the whole-sequence score is diluted by the 3,000-aa linker.
**Answer: a HAD profile hit exists in at most 26 of 87 proteins (30%); for the other 61 the profiles detect nothing at this threshold. This does not show that the other 61 lack the domain.** The earlier report found the domain by Foldseek on ESMFold windows, because sequence profiles are weak here. That structure-based call has been made for 2 proteins only.
Not done: ESMFold and Foldseek on the C-terminal window of all 87 proteins.

### Di-phenylalanine motif (Nguyen et al. 2021)

Nguyen et al. (Curr Biol 31:271) report two phenylalanines, F124 and F125, in the loop between β10 and β11 of the Mucor GllA-1 domain. Replacing them with alanine abolishes membrane localization in yeast. The paper states that this di-aromatic motif is conserved in Gll-1 domains, that a closely related motif is present in Gll-2 domains, and that a similar hydrophobic motif lies in the β7–β8 loop of Gll-6 domains. I checked the numbering against the supplement (`suppl_nguyen2021/MMC.pdf`, GllA-1 alignment): the F-F pair is the "ESFFARRE" stretch; counting from the initial Met it is residues 125–126, so the paper numbers without the Met.
In `gll_domains_87.match.afa` the pair is at **match columns 113–114** (1-based). I confirmed this on the 10 domains that contain "SFFARR" (all have S at 112 and F at 113).
Scoring (`bin/07_score_diphe.py`; output `domain_alignment/diphe_scores.tsv`, `diphe_by_protein.tsv`): *FF* (strict), *di-aromatic* ([FYW][FYW]), *partial* (one aromatic), *none*, *deleted* (the domain spans the columns but has no residue in one or both) and *truncated* (the domain call ends before column 114).

| Domain number | n | FF | di-aromatic (not FF) | partial | none | deleted | truncated |
|---|---|---|---|---|---|---|---|
| d1 | 86 | 61 | 0 | 3 | 0 | 20 | 2 |
| d2 | 86 | 1 | 56 | 3 | 2 | 21 | 3 |
| d3 | 86 | 0 | 1 | 3 | 36 | 44 | 2 |
| d4–d10 | 405 | 0 | 0 | 2 | 189 | 191 | 23 |

Domain 1 by subphylum: Mucoromycotina 59 of 61 have F-F; Chytridiomycotina 2 of 5 (the two *Nowakowskiella* proteins; the *C. replicatum* domains have L-F); Mortierellomycotina 0 of 20, all 20 *deleted*. In the Mortierellomycotina d1 loop the two aromatic residues are absent (the loop reads D-G-D-[gap]-A-T-R) and no other aromatic sits nearby.
By protein, 62 of 86 have at least one F-F or di-aromatic domain, and all 62 have F-F in domain 1 (61) or in domain 2 (1). All 20 Mortierellomycotina and 3 of 5 chytrid proteins have none; 1 of 61 Mucoromycotina has none.
Reading limits. (1) "Deleted" is an alignment call against a profile built from Mucor domains; I have not inspected the Mortierellomycotina loops by structure. (2) The domain number is the order along the protein among hmmsearch hits; the tree test supports it as meaningful but it was done on a preliminary tree. (3) I scored only the β10–β11 motif. The Gll-6 β7–β8 motif is not defined in the text, so I did not score it. A candidate di-aromatic pair at columns 88–89 in domain 6 (23 of 79 domains) is unverified. (4) I did not test membrane binding; the paper did, for Mucor GllA-1 only.

### Gll-domain tree and the domain-number test

IQ-TREE 3.0.1 (job 33336994, 1 h 35 min) on the 149 match columns of 678 domains (146 parsimony-informative sites; model Q.YEAST+R7; 1000 UFBoot + 1000 SH-aLRT). Files: `domain_alignment/tree/gll_domains.{treefile,contree,iqtree}`; tip labels with domain numbers are in `domain_index.tsv`. The tree is unrooted. Of 674 internal nodes, 480 have UFBoot ≥ 95 and 599 have ≥ 70. With only 149 columns, deep nodes are weakly informed, so I did not read the backbone.
**Does the domain number (order along the protein) predict the nearest neighbour?** For each domain, I took the nearest domain (patristic distance) in a different protein and asked whether it has the same domain number (`tree/domain_number_test.py`; null: 1,000 shuffles of the numbers).

| Neighbours allowed | Same N-terminal number | Null median (95th pct) |
|---|---|---|
| Any other protein | 599 of 678 (88.3%) | 77 (94); 0 of 1000 shuffles reached 599 |
| Other genera only | 566 of 678 (83.5%) | 75 (92); 0 of 1000 shuffles reached 566 |

By domain number (other genera only), the fraction with a same-number neighbour is high for d1–d5 (72–84 of 84–86) and lower for d6–d9 (25–61 of 39–79); d10 is 0 of 10. Counting the position from the C-terminal end gives 67% for other genera only, lower than 83.5%, so the N-terminal order fits better.
Reading. The numbers are a meaningful label across genera: domain 1 of one genus is usually closest to domain 1 of another. This supports using "d1 … d10" for the diagram. It does not show one-to-one orthology of every position: d6–d10 are less consistent, protein-level duplications could mimic the pattern, and proteins with fewer than 10 domains cannot be placed against G1–G10. The earlier report found that G1–G10 assignment fails outside the Mucorales; that is a different question (a profile per position), and I did not repeat it.

### HAD-like domain by structure (ESMFold + Foldseek, 87 proteins)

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

### Embedding pilot: do ESM2 embeddings separate Gll domains from other ricin-B domains?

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

### Whole-protein diagrams (one panel per genus)

[`figures/gellin_architecture_by_genus.pdf`](figures/gellin_architecture_by_genus.pdf): 51 genera on 9 pages, 87 proteins (`bin/08_architecture_pdf.py`). Each row is one protein, drawn to scale (the scale is common to a page, not to the whole file). Boxes are the Gll domains in order (d1, d2, …); circles above d1 and d2 give the di-phenylalanine call (red = F-F, orange = other di-aromatic, open = no residue at the motif columns); the green box is the HAD-like region from the Foldseek alignment to the reference HAD enzymes; a hatched box marks the last 300 aa when no HAD-like hit was found. A hatched box means "no hit in the model", not "no domain" (§HAD-like domain by structure). The "one Gll count" printed at the right is the number of hmmsearch domains at i-E ≤ 1e-3. Circles show only F-F, other di-aromatic and "deleted" calls; "partial" and "none" calls are not drawn.

### Search for divergent gellins outside the Mucoromycotina and Mortierellomycotina (in progress)

Question: are there gellin-like proteins in other lineages with no profile hit? Design (`divergent_scan/`; job 33340156):
1. Pool: all 42,230 proteins ≥ 2,000 aa from 406 genomes in lineages other than Mucoromycotina, Mortierellomycotina, Microsporidiomycotina and Dikarya (Kickxellomycotina 12,381; Chytridiomycotina 10,537; Neocallimastigomycotina 7,448; Glomeromycotina 6,777; others). 37 genomes have no protein file. I did not scan Dikarya (1.64 million proteins ≥ 2,000 aa) or Microsporidia, or any protein < 2,000 aa.
2. Each protein is cut into 150-aa windows (step 75), embedded with ESM2-650M, and each window is scored by its highest cosine similarity to the 917 reference Gll domains from other genera.
3. The 87 known gellins are scanned the same way (leave-genus-out) to calibrate a threshold and to check recall, including the *Linderina* protein that has no Gll-profile hit.
4. Candidates will be proteins with several well-separated windows above the threshold that are not already known (Gll ≥ 3 domains or phmmer E ≤ 1e-10). Results will be added here.

## Negative results

1. **No homologue in *C. tenue*.** Zero hits for three queries against the BFD and NCBI proteomes (section 3).
2. **Pfam ricin-B does not mark the chytrid family.** Four of the five chytrid family members have no Pfam ricin hit; 225 of 513 Mucoromycotina family members have none (section 2).
3. **Dikarya ricin proteins are not gellins.** No protein ≥ 2,000 aa matched outside *Penicillium* sp. W3 (section 3).
4. **A single Gll hit is not informative.** 4,573 proteins have exactly one domain; their median length is 181 aa (section 4 and [`../GLL_HMM.md`](../GLL_HMM.md)).

## What would change these conclusions

- A `tblastn` of `F3B19FD7_013580` against the *C. tenue* genome (`GCA_026954515.1`). A hit would mean the gene was missed by annotation; no hit would support a true absence or an assembly gap.
- A Gll profile rebuilt from Mucor, Mortierellomycotina and chytrid domains with a non-gellin ricin-B negative set; it would settle the single-domain cases and the weak chytrid domains.
- Contig-level checks of `FEC17BD2_006398` and `_002046` (read coverage, neighbouring genes, GC) to decide whether they are *Penicillium*.
- Finding why 1,797 of 44,024 Dikarya ricin proteins were not extracted.

## Not done here

- Alignment quality checks beyond column occupancy (no manual inspection, no comparison with a structure-based or domain-anchored alignment, no Glomeromycotina sequences).
- A phylogeny of the family.
- Gene-model checks of any member. The earlier report found one wrong BFD intron in `F3B19FD7_013580`; the other members are unchecked.
- Position assignment (G1–G10) beyond Mucorales; the earlier report found it fails there.

## Corrections to what I said earlier in this session

- I called `FC41EFBB_001843` the "Ento gellin" and "*Entomophthora*". It is an *Entomortierella parvispora* protein with no Gll profile hit; the earlier report uses it as a **non-gellin** ricin-B control ([`../REPORT.md`](../REPORT.md), caveats).
- I first described the *C. replicatum* candidates as unannotated with no demonstrated link to gellins. The Gll profile gives them 3–5 domains each, and the earlier report had already compared `_013580` with the *Mucor* gellin.

## Files and how they were made

| File | Content | Made by |
|---|---|---|
| [`queries.faa`](queries.faa), [`targets.tsv`](targets.tsv) | family-search queries and 796 target genomes | session; selected with duckdb on `species.parquet` |
| [`search_family.py`](search_family.py), [`search_family.sbatch`](search_family.sbatch) | phmmer job | job 33310896 |
| `tbl/` (796 files), `phmmer_hits_raw.tsv`, [`phmmer_hits_annot.tsv`](phmmer_hits_annot.tsv) | per-genome tables and the annotated hit table | [`bin/03_annotate_family_hits.sh`](bin/03_annotate_family_hits.sh) |
| `ricin_domains.parquet`, `ricin_proteins_annot.parquet` | Pfam ricin census | [`bin/01_ricin_census.sh`](bin/01_ricin_census.sh) |
| [`dikarya_ricin/`](dikarya_ricin/) | Dikarya control (`ph.tbl`, `ph_hits_annot.tsv`) | [`bin/04_dikarya_ricin_phmmer.sh`](bin/04_dikarya_ricin_phmmer.sh) |
| [`gll_bfd_wide/`](gll_bfd_wide/) | Gll search (`shards/`, `gll_domains_all.tsv`, `gll_proteins_annot.tsv`) | job 33311600; [`bin/05_gll_extract.sh`](bin/05_gll_extract.sh) |
| [`alignment/`](alignment/) | MAFFT job script, selected set, full and trimmed alignments | job 33312707; [`bin/06_trim_alignment.py`](bin/06_trim_alignment.py) |
| [`../GCA_026954515/`](../GCA_026954515/) | *C. tenue* searches | [`bin/02_ctenue_search.sh`](bin/02_ctenue_search.sh) |

Steps 1, 2 and 4 were run interactively and saved as scripts without being rerun; steps 3 and 5 are the submitted jobs ([`bin/README.md`](bin/README.md)).
`analysis/gellin_structure/` is untracked in git at the time of writing; nothing has been committed.
