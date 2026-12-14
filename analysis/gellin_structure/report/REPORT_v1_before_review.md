---
title: "Gellin of Cladochytrium replicatum versus Mucor lusitanicus"
subtitle: "Domain architecture, sequence and predicted structure: is the chytrid protein a Gellin homolog?"
date: 2026-12-14
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

::: {.callout-note}
## What this is, and where it stops being reliable

A working computational comparison of two proteins: `F3B19FD7_013580-T1` (*Cladochytrium replicatum* JEL 714, Chytridiomycota, 5,075 aa) and `F750FE6D_010098-T1` (*Mucor lusitanicus* CBS 277.49, Mucoromycota, 5,174 aa; identical to KAF1799416.1 over its first 2,300 aa). Nothing here was tested at the bench. All structures are single-sequence ESMFold predictions of individual domains and 300-aa windows. **No full-length or inter-domain model was made**, and the Boltz-2 multi-repeat models from earlier runs (pTM 0.23–0.47) are not used as evidence.

**Short answer.** The two proteins share the same ordered architecture: an N-terminal array of ricin-B-like Gll domains, a ~3,000-aa low-complexity linker, and a C-terminal HAD-like domain. That supports homology at the family and architecture level. It does not establish that the chytrid Gll domains are position-for-position orthologs of Mucor G1–G10: only chytrid domain 1 is placed confidently (as G1). Predicted structure alone cannot separate Gellin Gll domains from other ricin-B repeats (§[Negative results](#negative-results)).
:::

## Question and answer

| Question | Answer | Evidence | Strength |
|---|---|---|---|
| Is the chytrid N-terminal repeat a Gll (ricin-B-like) domain family member? | Yes, for 6 of 7 domains | Gll profile E-values 1.1e-16 to 4.3e-5 for 6 domains; domain 6 is E = 0.029 and is not counted. All 7 model at pLDDT 0.72–0.89 and align to Mucor Gll domains at TM 0.33–0.86 | Strong for fold and family |
| Does it have the same architecture? | Yes | Gll array 7–1672, linker 1673–4817, HAD-like 4818–5038 (chytrid); Gll array 7–1958, linker 1959–4934, HAD-like 4935–5131 (Mucor) | Strong, but the HAD calls rest on windows (§[C-terminal HAD-like domain](#c-terminal-had-like-domain)) |
| Are the chytrid Gll domains orthologous to Mucor G1–G10 by position? | Only domain 1 (as G1) | Profile, tree and identity agree for d1; d2–d7 do not map one-to-one (§[Position assignment](#position-assignment)) | Weak for d2–d7 |
| Does structure alone separate Gellin domains from other ricin-B repeats? | No | Chytrid–Mucor TM overlaps within-Mucor paralog TM and non-gellin ricin controls (Fig. 3) | Negative result |

## Domain architecture

![Figure 1. Domain architecture of the two proteins.](figures/out/fig1_architecture.png)

*Gll boxes are hmmsearch hits of a Gll profile built from 7 Mucor domains (`bfd/gll.hmm`); the label under each box is the best-scoring position profile (§[Position assignment](#position-assignment)). Pale blue = best profile score below 50 bits. The HAD-like box is placed from Foldseek hits of 300-aa windows, not from Pfam, which finds nothing in either tail even at E < 1. The green line is 60-aa Shannon entropy: both linkers are low-complexity, the Mucor one more strongly. **This figure shows that the order Gll → linker → HAD-like is the same, not that the chytrid has ten domains**; its 7 include two weak calls (d2, d5) and one marginal one (d6, E = 0.029). [PDF](figures/out/fig1_architecture.pdf)*

| Feature | Mucor `F750FE6D_010098-T1` | Chytrid `F3B19FD7_013580-T1` |
|---|---|---|
| Length | 5,174 aa | 5,075 aa |
| Gll domains (hmmsearch, i-E ≤ 1e-3 unless noted) | 10, residues 7–1958; E 1.7e-13 to 3.4e-53 | 6 at E ≤ 4.3e-5, plus d6 at E = 0.029; residues 7–1672 |
| Linker | 1959–4934 (2,976 aa); mean 60-aa entropy 3.22; top residues T 17 %, S 14 %, V 12 %, E 11 % | 1673–4817 (3,145 aa); mean entropy 3.00; V 24 %, E 22 %, T 16 % |
| HAD-like domain | ~4935–5131 (197 aa) | ~4818–5038 (221 aa) |
| Gene | 12 CDS exons; CDS GC 46.1 % (genome 46.5 ± 2.9 %) | 18 CDS exons; CDS GC 53.7 % (genome 52.7 ± 3.4 %) |

Both linkers are low-complexity and rich in Thr/Glu/Val, with different dominant residues. The linkers share a character, not a sequence. The Mucor KAF1799416.1 record (4,336 aa) is a different gene model with a different tail (§[Reading traps](#reading-traps)).

## Sequence evidence

### Position assignment

I built one profile HMM per Gll position (G1–G10) from 67 species with 10-domain Gellins, **leaving out every *Mucor* species**, then scored each domain against all ten (`bin/position_profiles.sh`, `report/pos_scan.dom`).

- **Control:** the 10 Mucor domains, which were not in the profiles, were placed at the correct position 10/10. The best score beat the second-best by 65 to 171 bits (`report/pos_scan.dom`). The method can recover position when the domains are orthologous.
- **Chytrid:** the 7 domains were placed at G1, G3, G6, G3, G4, G1, G4. Scores were 27–80 bits, against 146–252 bits for the Mucor domains.

| Chytrid domain | Residues | hmmsearch E | Best position (bits) | Second (bits) | Nearest tree neighbours (position) | Best Mucor domain by sequence (identity) |
|---|---|---|---|---|---|---|
| d1 | 7–150 | 8.6e-12 | **G1 (80)** | G3 (56) | G1 ×5 | d1 (36 %, 133 aa) |
| d2 | 394–486 | 1.3e-6 | G3 (47) | G4 (36) | Mortierellomycota ×5 | d3 (43 %, 67 aa) |
| d3 | 623–782 | 1.1e-16 | G6 (78) | G1 (72) | G3 ×5 | d6 (33 %, 144 aa) |
| d4 | 866–972 | 2.1e-11 | G3 (59) | G4 (54) | G3 ×5 | d3 (30 %, 103 aa) |
| d5 | 1094–1182 | 4.3e-5 | G4 (42) | G10 (33) | G4, G6 ×4 | d4 (39 %, 70 aa) |
| d6 | 1257–1316 | **0.029** | G1 (27) | G3 (22) | G3 ×5 | d7 (35 %, 60 aa) |
| d7 | 1535–1672 | 9.9e-10 | G4 (64) | G3 (46) | Mortierellomycota ×5 | d4 (34 %, 86 aa) |

**Only d1 is confidently a G1 ortholog.** It is the only chytrid domain whose profile score, tree neighbours and best sequence match all agree. The margin for d3 (78 vs 72 bits) and d4 (59 vs 54) is too small to call. d2, d5 and d7 are short, low-scoring or distant in the tree.

### Identity baselines

| Pair | n | Median identity (range) |
|---|---|---|
| Mucor Gi vs Gj, i ≠ j (paralogs) | 45 | 34 % (24–46 %) |
| Mucor vs *Rhizopus microsporus*, same position (orthologs) | 10 | 74 % (61–82 %) |
| Chytrid domain vs its best Mucor domain | 7 | 30–43 % (aligned lengths 60–144 aa) |

Chytrid-to-Mucor identity sits inside the range of Mucor paralogs. Identity does not say which Mucor position a chytrid domain belongs to.

### Where chytrid d1 sits

The chytrid d1 domain is closer to Mucorales G1 domains than to Mortierellomycota G1 domains. This is unexpected for an outgroup.

| Comparison (Smith–Waterman score, BLOSUM62) | n | Median | Max |
|---|---|---|---|
| Chytrid d1 vs Mucoromycota (Mucorales) G1 | 88 | 155 | 206 (*Absidia repens*, 41 % identity) |
| Chytrid d1 vs Mortierellomycota G1 | 14 | 75 | 99 |
| Five Mucorales G1 domains vs Mortierellomycota G1 | 14 each | 108–151 | 144–164 |

Under vertical descent from an ancestor older than both groups I would expect the chytrid to be about equally distant from both. It is not. This fits horizontal transfer from a Mucorales-like donor, or a faster-evolving Mortierellomycota lineage, or contamination. **None of these is tested here.** The gene itself looks native: CDS GC is 0.29 SD above the genome mean, there are 18 exons, and it lies on contig `JAHLKD010000102.1` (74,920–91,250) among other predicted genes. I did not classify the neighbouring genes by taxon.

Only 1 of the Chytridiomycota genomes in BFD (90 in the species table) has a gellin-like protein by the criteria in §[Not done here](#not-done-here).

## Predicted structure

ESMFold (single-sequence, exfab ada6000; job 33025106) was run on each Gll domain and on overlapping 300-aa windows over the last 1,400 aa of each protein.

| Check | Result |
|---|---|
| Method validation | Mucor Gll-1 prediction vs experimental NMR structure 6LCI (chain A, model 1): TM 0.87 (longer-chain normalised), 100 % sequence identity ([`report/fs_pair_allvall.tsv`](report/fs_pair_allvall.tsv), Mucor d1 vs `REF_6LCI_A`) |
| Domain confidence, chytrid d1–d7 | pLDDT 0.86, 0.80, 0.80, 0.72, 0.81, 0.89, 0.80 |
| Domain confidence, Mucor d1–d10 | pLDDT 0.83, 0.89, 0.91, 0.84, 0.82, 0.90, 0.82, 0.85, 0.79, 0.87 |

![Figure 2. TM-scores between chytrid Gll domains and Mucor G1–G10.](figures/out/fig2_tm_heatmap.png)

*Foldseek TM-score normalised by the longer chain (`report/fs_pair_allvall.tsv`). **Read the short domains with care:** d2, d4, d5 and d6 (60–107 aa) score high only against the shortest Mucor domain (G5, 107 aa), because the longer-chain normalisation rewards similar length. This is a length effect, not evidence that they are G5. The three long chytrid domains (d1, d3, d7; 138–160 aa) score 0.71–0.86 against every Mucor domain with no position preference: d1 scores 0.82 against G1 and 0.85 against G2 and G3. [PDF](figures/out/fig2_tm_heatmap.pdf)*

### C-terminal HAD-like domain

Pfam finds no `Hydrolase` or HAD hit in the last 1,400 aa of either protein even at E < 1. Foldseek finds the fold.

| Window (residues) | pLDDT | Best PDB hit (alignment TM / query-normalised TM) | CATH |
|---|---|---|---|
| Chytrid 4726–5025 (T8) | 0.78 | 8wbk, *cis*-epoxysuccinate hydrolase (0.92 / 0.65) | 3.40.50.1000 (HAD-like), AF model Q7T012 |
| Chytrid 4776–5075 (last 300) | 0.87 | 8wbk (0.92 / 0.68) | 3qnmA01 |
| Mucor 4825–5124 (T8) | 0.65 | 3qnm, HAD-family dehalogenase (0.84 / 0.55); 1zrm, L-2-haloacid dehalogenase (0.83 / 0.54) | 1zrmA01 |
| Mucor 4875–5174 (last 300) | 0.71 | 3qnm (0.84 / 0.56) | 1zrmA01 |

The HAD-like call is firm for the chytrid and moderate for Mucor (pLDDT 0.65–0.71 over the window). Chytrid and Mucor last-300 windows align to each other at TM 0.63 (T8 vs T8: 0.61), above the 0.5 same-fold threshold. In both proteins the first motif region reads F-D-V-V-D-T (Mucor) and F-D-V-L-S-V (chytrid) where a catalytic HAD motif I would read DxDx(T/V): the first Asp is present, the second is not. This is compatible with a HAD-like domain that lacks catalytic residues, as described for Gellins, but I did not align motifs II–IV or test activity.

## Negative results {#negative-results}

1. **Predicted structure does not separate Gellin Gll domains from other ricin-B repeats.** Non-gellin ricin units from *Entomortierella parvispora* `FC41EFBB_001843-T1` (a protein with no Gll profile hit) score a median TM of 0.73 against the Mucor domains (n = 30), against 0.79 for Mucor paralogs (n = 45) and 0.65 for chytrid–Mucor pairs (n = 70; 0.80 for the three long chytrid domains, n = 30). The difference between 0.80 and 0.73 is small, the pairs are not independent, and I ran no test on it.
2. **Domain position is not recoverable from structure.** Within Mucor, G1–G10 score TM 0.59–0.92 against one another. A chytrid domain can match any of them equally well.
3. **Chytrid d2–d7 do not map one-to-one onto G2–G10.** Profile scores are close between positions, tree neighbours are mixed, and d2 and d7 sit nearest Mortierellomycota domains. The simplest reading is independent duplication or strong divergence in the chytrid, not conserved positions. I did not test this.
4. **Chytrid d1 does not behave like an outgroup.** See §[Where chytrid d1 sits](#where-chytrid-d1-sits): it is closer to Mucorales than Mucorales are to Mortierellomycota, which a simple species-tree expectation does not predict, and I could not resolve why.

![Figure 3. Structural similarity of chytrid–Mucor domain pairs against baselines.](figures/out/fig3_tm_baselines.png)

*TM-scores normalised by the longer chain. **This figure is evidence that fold similarity alone is uninformative here:** the chytrid–Mucor distribution (median 0.65, n = 70) overlaps the within-Mucor paralog distribution (0.79, n = 45) and the non-gellin ricin controls (0.73, n = 30). The lower median for all 7 chytrid domains reflects short domains (see Fig. 2), not a different fold: restricted to the three long domains the median is 0.80. Points are not independent (each chytrid domain appears against all ten Mucor domains). [PDF](figures/out/fig3_tm_baselines.pdf)*

## Reading traps {#reading-traps}

- **KAF1799416.1 versus `F750FE6D_010098-T1`.** The NCBI record (4,336 aa) and the BFD protein (5,174 aa) are identical over the first 2,300 aa but differ at the C-terminus; the NCBI tail reads like mis-translated sequence and has no HAD-like fold at pLDDT 0.47. All Mucor results here use the BFD protein.
- **"Ento_Gellin" is not Entomophthora and not a gellin.** `FC41EFBB_001843-T1` is *Entomortierella parvispora* (Mortierellomycota) and has no Gll profile hit. It is used only as a non-gellin ricin control, labelled `EparNG_` in the files.
- **Two TM normalisations.** Earlier tables in `analysis/gellin_structure/` used the larger of the query- and target-normalised TM, which is more generous. This report uses the longer-chain normalisation, i.e. the smaller of the two.
- **Gll counts depend on the cutoff.** The Mucor protein has 10 domains at E ≤ 1e-3, but three are weak by Pfam (it finds 9 `Ricin_B_lectin` hits at relaxed threshold). The chytrid count of 7 includes d6 at E = 0.029.
- **GellinA/B.** The two Mucor Gellins in the source table cannot be mapped to BFD proteins: the JGI Mucci2 ids (182800, 158559) are not in BFD or in the JGI site. `F750FE6D_010098-T1` and its paralog `F750FE6D_006640-T1` (46 % identical over 2,300 aa) are the likely pair, but which is A and which is B is not known.

## What would change this conclusion

- **A second chytrid gellin.** More Chytridiomycota genomes with this architecture would favour vertical descent over a single transfer. None other was found among the genomes searched, but a fragmented gene model would be missed by the ≥ 3,000 aa filter.
- **Neighbouring genes.** If the genes flanking `F3B19FD7_013580` are all fungal and chytrid-like and intron positions in the gellin differ from the Mucor gene, a contig-level contamination becomes less likely. Matching intron positions would instead argue for descent.
- **A species tree with the gellin tree reconciled.** Placing chytrid d1 inside Mucorales on the domain tree with high support would favour transfer.
- **AlphaFold 3 on the full Gll array with MSAs.** If inter-domain packing in the chytrid matches Mucor, that is evidence beyond single-domain folds.
- **Motifs II–IV of the HAD-like domain.** A conserved loss of catalytic residues in both would be a shared derived feature.

## Not done here {#not-done-here}

- No full-length or inter-domain model. Boltz-2 models of 3-repeat segments (job 32969563) are low confidence (pTM 0.23–0.47) and are not used.
- No bootstrap on the Gll tree, and no test that each position forms a clade (only a nearest-neighbour check, 860/880 = 98 % agreement in the earlier analysis).
- No test of the HGT, contamination or rate hypotheses for d1.
- The BFD search covered Mucoromycota, Mortierellomycota, Glomeromycota, Kickxellomycota, Entomophthoromycota, Zoopagomycota, Basidiobolomycota, Blastocladiomycota, Chytridiomycota and unassigned genomes. It did not cover Ascomycota or Basidiomycota. Criteria: length ≥ 3,000 aa and ≥ 4 Gll profile hits at E ≤ 1e-3. 39 genomes in that set had no protein file.
- No motif alignment of the HAD-like domain beyond motif I.
- No bench work.
- ESMFold on the ada6000 was accepted through a local patch (`bin/esmfold_batch_sm89.py`) on evidence from one probe protein and the 6LCI comparison. It is not validated on all card types.

## Reproduce

| Step | File |
|---|---|
| Gll profile and BFD search | [`bfd/`](bfd/) (`gll.hmm`, `targets_gll.dom`, `gellin_candidates.tsv`, `species_gll_counts.tsv`) |
| Per-position profiles and scoring | [`bin/position_profiles.sh`](bin/position_profiles.sh) |
| Domain sequences and boundaries | [`report/gll_domains_pair.tsv`](report/gll_domains_pair.tsv), [`report/gll_domains_pair.fa`](report/gll_domains_pair.fa) |
| Sequence identity baselines | [`report/seq_compare.py`](report/seq_compare.py), [`report/seq_compare.tsv`](report/seq_compare.tsv) |
| Tree placement | [`bin/tree_placement.py`](bin/tree_placement.py), [`report/rep_plus_crep.nwk`](report/rep_plus_crep.nwk) |
| Structure job (ESMFold, Foldseek) | [`report/pair_fold.sh`](report/pair_fold.sh), job 33025106 (exfab, 4 min 13 s) |
| Gene context | [`bin/gene_context.py`](bin/gene_context.py) |
| Figures | [`bin/make_figs.py`](bin/make_figs.py) |
