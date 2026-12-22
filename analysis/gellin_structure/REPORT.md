# Gellin of Cladochytrium replicatum versus Mucor lusitanicus

::: {.callout-note}
## What this is, and where it stops being reliable

A working computational comparison of two proteins. **Terms.** *Gellin*: a very large Mucoromycota protein (4,135–9,414 aa) with ten N-terminal ricin-B-like "Gll" domains, a long repetitive linker and a C-terminal HAD-like domain, as described in the source paper excerpt supplied to this project. *BFD*: the lab's database of 23,680 fungal genomes. *pLDDT*: ESMFold's per-residue confidence, here on a 0–1 scale. *TM-score*: structural similarity; above 0.5 means the same fold. The proteins compared are `F3B19FD7_013580-T1` (*Cladochytrium replicatum* JEL 714, Chytridiomycota, 5,075 aa) and `F750FE6D_010098-T1` (*Mucor lusitanicus* CBS 277.49, Mucoromycota, 5,174 aa; identical to KAF1799416.1 over its first 2,300 aa). This chytrid protein is one of 5 chytrid proteins with at least 3 Gll domains. They occur in 3 of the 83 Chytridiomycota genomes searched (family report); only this one is compared here, and its evolutionary origin is not tested here. Nothing here was tested at the bench. All structures are single-sequence ESMFold predictions of individual domains and 300-aa windows. **No full-length or inter-domain model was made**, and the Boltz-2 multi-repeat models from earlier runs (pTM 0.23–0.47) are not used as evidence.

**Short answer.** The two proteins share the same ordered architecture: an N-terminal array of ricin-B-like Gll domains, a ~3,000-aa low-complexity linker, and a C-terminal HAD-like domain. That supports homology at the family and architecture level. It does not establish that the chytrid Gll domains are position-for-position orthologs of Mucor G1–G10: only chytrid domain 1 is placed confidently (as G1). Predicted structure alone cannot separate Gellin Gll domains from other ricin-B repeats, and the position test loses power at large evolutionary distance (§[Negative results](#negative-results)).

**Checks added after the first version.** (1) *Transcript check:* public RNA-seq from the same strain supports the chytrid gene (all 17 shared introns have spliced reads), but the BFD model keeps a 330-bp intron that the reads splice out, so the BFD protein carries about 110 extra residues between d6 and d7 (§[Gene model](#gene-model)). (2) *Gap scan:* one extra, degenerate Gll domain lies at residues 227–355; the other 11 gaps hold none. (3) *HAD motifs:* both proteins keep the motif I Asp; the chytrid keeps 1 of 6 reference-conserved polar positions and Mucor 2 of 6. (4) *Gene tree:* in a 401-domain maximum-likelihood tree, chytrid d1 joins the Mucorales G1 clade at UFBoot 90; no other chytrid domain is placed above UFBoot 54 (§[Gene tree](#gene-tree)). (5) *Internal exon:* the 6.5-kb exon (protein residues 1827–3988) is a tandem repeat with a 702-bp unit; its spliced-read calls look like repeat mis-mapping, so whether it is one exon stays unresolved without long reads (§[The 6.5-kb internal exon](#exon65)).
:::

## Question and answer

| Question | Answer | Evidence | Strength |
|---|---|---|---|
| Is the chytrid N-terminal repeat a Gll (ricin-B-like) domain family member? | Yes for d1, d3, d4, d7 (E 1.1e-16 to 9.9e-10); weaker for d2 and d5 (E 1.3e-6, 4.3e-5); no for d6 (E 0.029) | The Gll profile was built from 7 Mucor domains and has no null set from non-gellin ricin-B proteins, so E-values for d2 and d5 are not calibrated. The 4 best domains are 138–160 aa or 107 aa and model at pLDDT 0.72–0.86 | Good for d1, d3, d7; unproven for d2, d5 |
| Does it have the same architecture? | Yes | Gll array 7–1672, linker 1673–4817, HAD-like 4818–5038 (chytrid); Gll array 7–1958, linker 1959–4934, HAD-like 4935–5131 (Mucor) | Good for the chytrid (HAD-region pLDDT 0.89–0.92); moderate for Mucor (0.74–0.82). Calls rest on windows (§[C-terminal HAD-like domain](#c-terminal-had-like-domain)). The chytrid gene model is supported by RNA-seq except for one 330-bp intron (§[Gene model](#gene-model)) |
| Are the chytrid Gll domains orthologous to Mucor G1–G10 by position? | Only domain 1 (as G1) | Profile, sequence search and the 401-domain tree agree for d1 (tree: UFBoot 90). d2–d7 and the extra domain do not map one-to-one (best UFBoot 28–54), but the profile test also fails for Mortierellomycota domains (§[Position assignment](#position-assignment), §[Gene tree](#gene-tree)) | d1: moderate. d2–d7: unresolved |
| Is the chytrid gene model real and complete? | The gene is transcribed; the BFD model is wrong in one place | RNA-seq (113 M read pairs, strain JEL 714): all 17 BFD introns shared with JGI have exact-junction reads (49–646); one 330-bp intron (79,423–79,752) is spliced in 307 reads but kept as coding by BFD (§[Gene model](#gene-model)) | Good for the 17 introns; the 6.5-kb internal exon is unresolved |
| Does structure alone separate Gellin domains from other ricin-B repeats? | No | Chytrid–Mucor TM overlaps within-Mucor paralog TM and non-gellin ricin controls (Fig. 3) | Negative result |

## Domain architecture

![Figure 1. Domain architecture of the two proteins.](figures/out/fig1_architecture.png)

*Gll boxes are hmmsearch hits of a Gll profile built from 7 Mucor domains (`bfd/gll.hmm`); the label under each box is the best-scoring position profile (§[Position assignment](#position-assignment)). Pale blue = best profile score below 50 bits. The HAD-like box is placed from Foldseek hits of 300-aa windows, not from Pfam, which finds no HAD or `Hydrolase` hit in either tail even at E < 1. The green line is 60-aa Shannon entropy: both linkers are low-complexity, the chytrid one slightly more (mean 3.00 versus 3.22). **This figure shows that the order Gll → linker → HAD-like is the same, not that the chytrid has ten domains**; its 7 include two weak calls (d2, d5) and one marginal one (d6, E = 0.029). [PDF](figures/out/fig1_architecture.pdf)*

| Feature | Mucor `F750FE6D_010098-T1` | Chytrid `F3B19FD7_013580-T1` |
|---|---|---|
| Length | 5,174 aa | 5,075 aa |
| Gll domains (hmmsearch, i-E ≤ 1e-3 unless noted) | 10, residues 7–1958; E 1.7e-13 to 3.4e-53 | 6 at E ≤ 4.3e-5, plus d6 at E = 0.029; residues 7–1672. A degenerate 8th domain lies at 227–355 (12.5 bits; §[Gap scan](#gap-scan)). On the corrected protein d6 is 1257–1346 and d7 is 1425–1562 (§[Corrected protein](#corrected-folds)) |
| Linker | 1959–4934 (2,976 aa); mean 60-aa entropy 3.22; top residues T 17 %, S 14 %, V 12 %, E 11 % | 1673–4817 (3,145 aa); mean entropy 3.00; V 24 %, E 22 %, T 16 % |
| HAD-like domain | ~4935–5131 (197 aa) | ~4818–5038 (221 aa) |
| Gene | 12 CDS exons; CDS GC 46.1 % (genome 46.5 ± 2.9 %) | 18 CDS exons; CDS GC 53.7 % (genome 52.7 ± 3.4 %). RNA-seq splices out 110 residues the model keeps (§[Gene model](#gene-model)) |

Both linkers are low-complexity and rich in Thr/Glu/Val, with different dominant residues. The linkers share a character, not a sequence. The Mucor KAF1799416.1 record (4,336 aa) is a different gene model with a different tail (§[Reading traps](#reading-traps)).

## Sequence evidence

### Position assignment

I built one profile HMM per Gll position (G1–G10) from 67 species with 10-domain Gellins, **all of them Mucoromycota (Mucorales), with every *Mucor* species left out**. No Mortierellomycota or chytrid sequence is in the profiles. I then scored each domain against all ten (`bin/position_profiles.sh`, `report/pos_scan.dom`).

- **Control:** the 10 Mucor domains, which were not in the profiles, were placed at the correct position 10/10. The best score beat the second-best by 65 to 171 bits (`report/pos_scan.dom`). This shows that the method recovers position within Mucorales, where Mucor and *Rhizopus* domains are 74 % identical (see §[Identity baselines](#identity-baselines)). It does not show that the method works at chytrid distance.
- **Control at larger distance: it fails.** I scored the 112 domains of the 14 eight-domain Mortierellomycota Gellins against the same profiles (`report/pos_scan_mort.dom`). Their domains 2–5 all land on G3 (14/14 each), domain 8 lands on G2 (14/14), and only domain 1 reaches G1 in 3 of 14 (the other 11 land on G3). The expected positions are not known for these proteins (they have 8 domains, not 10), but a position-specific signal would not put four different domains on the same profile. **The profile test cannot assign positions beyond Mucorales.**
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

**Only d1 is confidently a G1 ortholog.** It is the only chytrid domain whose profile score, tree neighbours and best sequence match all agree. The margin for d3 (78 vs 72 bits) and d4 (59 vs 54) is too small to call. d2, d5 and d7 are short, low-scoring or distant in the tree. Given the Mortierellomycota control, the failure of d2–d7 to map is what the method would do even if they were true orthologs.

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
| All 88 Mucoromycota G1 vs all 14 Mortierellomycota G1 | 1,232 | 114 | 167 |

"Mortierellomycota G1" means domain 1 of the 8-domain proteins. If rates were equal, I would expect the chytrid to be about equally distant from both groups. It is closer to Mucorales (median 155) than Mucorales are to Mortierellomycota (114). This fits horizontal transfer from a Mucorales-like donor, but it also fits a faster-evolving Mortierellomycota lineage, which would push Mortierellomycota away from both. Contamination is a third option. **None of these is tested here.** One observation works against transfer of the whole protein: d2 and d7 sit nearest Mortierellomycota domains in the tree, though these are long branches. The gene itself looks native. CDS GC is 53.7 %, 0.29 SD above the chytrid genome mean and about 2.5 SD above the Mucor genome mean (46.5 ± 2.9 %), which argues against a Mucorales contaminant contig. There are 18 exons, and the gene lies on contig `JAHLKD010000102.1` (74,920–91,250) among other predicted genes. I did not classify the neighbouring genes by taxon.

The family report finds 5 proteins with at least 3 Gll domains in 3 of the 83 Chytridiomycota genomes searched (all in *Cladochytrium* and *Nowakowskiella*). BFD holds 90 chytrid genomes; 7 had no protein file. Only `F3B19FD7_013580` is analysed in this report.

### Gene tree of sampled Gll domains {#gene-tree}

![Figure 4. Maximum-likelihood tree of 401 Gll domains.](figures/out/fig4_gll_tree.png)

*Rooted on 9 non-gellin ricin-B repeats from `FC41EFBB_001843-T1` (a monophyletic group on a long branch, about 3.2 substitutions per site; the root is weakly informed). Orange bold = chytrid; grey = Mucorales; green = Mortierellomycota; blue = outgroup. Tip labels read phylum, species, protein number, domain order/domains in protein. **This figure is evidence for how well position clades are recovered and where the chytrid domains fall, not for orthology of d2–d7.** [Tree file](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tree8/gll8.treefile)*

**Sampling.** The first tree (999 leaves, one gellin per species, FastTree) was too large to read and had no outgroup. This tree has 401 domains from 26 species. Mucorales: 13 genera (one species each, all gellin-like proteins from that species' best genome, so both copies where present), plus *Mucor mucedo*, *Backusella tuberculispora*, *Phycomyces nitens*, *Radiomyces spectabilis*, *Gongronella butleri* and *Cokeromyces recurvatus*. Mortierellomycota: 7 species. Chytrid: all 8 domains. I added the 9 extra species after a sequence search of the chytrid domains against all 992 earlier domains (phmmer, `bin/tree8_neighbours.py`) showed they scored as high as or higher than the sampled species. The genera were chosen by hand, not from a species tree. Alignment: mafft L-INS-i. Tree: IQ-TREE 2.2.2.6, model Q.yeast+R7 chosen by BIC, 1,000 ultrafast bootstraps, one run, seed 20261215 (job 33117915). An earlier 293-domain run with 17 species (`tree8_v1_293/`) put d1 next to the G1 and G2 clades at UFBoot 49, so the d1 support depends on the sampling.

![Figure 5. The same tree in ggtree, with position and phylum rings.](figures/out/fig5_gll_ggtree_circular.png)

*Same tree and rooting as Figure 4, drawn with ggtree. Inner ring: phylum. Outer ring: position G1–G10 for the 10-domain Mucorales proteins (grey = 9-domain proteins, whose position is not known; blank = not a Mucorales protein). Black dots: UFBoot ≥ 95. Chytrid tips are labelled d1–d7 and dX. **This figure is evidence that the Mucorales position blocks are contiguous (G6 breaks into several blocks) and that all eight chytrid tips sit on long terminal branches (1.00–2.37 substitutions per site, each longer than all 323 Mucorales terminal branches; Mucorales median 0.18).** It is not evidence for the chytrid placements, whose supports are low. Tip names do not fit on a circle: the version with every tip labelled is [Figure 5b (PNG)](figures/out/fig5b_gll_ggtree_rect.png), [PDF](figures/out/fig5b_gll_ggtree_rect.pdf). The four adjacent chytrid tips d2, d4, d6 and d7 are labelled close together. [PDF](figures/out/fig5_gll_ggtree_circular.pdf)*

**Mucorales positions.** Among the 26 ten-domain proteins, nine of ten positions each form a clade that holds no leaf of another position. G6 does not: it splits into four clades (15, 6, 3 and 2 leaves).

| Position | Clade of all 26 leaves: size (UFBoot) | Largest clade free of other positions (UFBoot) |
|---|---|---|
| G1 | 32 (76) | 26 (90) |
| G2 | 33 (99) | 26 (33) |
| G3 | 33 (93) | 26 (93) |
| G4 | 31 (20) | 26 (100) |
| G5 | 33 (100) | 26 (100) |
| G6 | 392 (30) | 15 (53), plus clades of 6, 3 and 2 |
| G7 | 33 (100) | 26 (100) |
| G8 | 32 (98) | 26 (98) |
| G9 | 29 (100) | 26 (100) |
| G10 | 33 (98) | 26 (98) |

The two columns differ because 9-domain proteins (positions unknown) fall among the 10-domain leaves; they are counted in the first column and ignored in the second. G2 and G4 swap between high and low support depending on the column, so I treat those two as unsettled.

**Chytrid domains.** The table gives the smallest clade that joins each chytrid domain to non-chytrid leaves, and the best sequence match by phmmer against the 992 earlier domains.

| Chytrid domain | Tree: joins | UFBoot | Best phmmer hit (bits) |
|---|---|---|---|
| d1 | the G1 clade (not inside it) | **90** | Mucorales G1 (58–68) |
| d2, d4, d6, d7 | one clade of G4, G5, G9 leaves (95 leaves) | 54 | d2: G3 (42–50); d4: Mortierellomycota G2 (51–55); d6: weak (22–27); d7: mixed (41–42) |
| d3 | the G2 clade | 33 | Mucorales G6 (54–57) |
| d5 | a clade of G7 and G10 leaves | 28 | weak (30–32) |
| dX (227–355) | a 127-leaf clade of G4, G5, G8, G9 leaves | 45 | Mucorales G3, weak (15–24) |

**Reading.** Chytrid d1 is the only domain placed at a supported node (90), and it agrees with the profile test and with the sequence search. d1 lies outside the clade of the 26 Mucorales G1 leaves, not inside a Mucorales subgroup. That does not look like a transfer from one Mucorales lineage, but with one species per genus and no species tree I cannot test it. The d1 branch is long (1.00 substitutions per site, against a Mucorales median of 0.18), as are all other chytrid branches (up to 2.37), so long-branch attraction is possible for every chytrid placement. For d2–d7 and dX the supports are 28–54 and the tree disagrees with the sequence search (d2: tree G4/G5/G9, search G3; d3: tree G2, search G6; d4: tree G4/G5/G9, search Mortierellomycota). **These placements are not resolved.** 6LCI (the NMR structure) falls inside the G1 clade, so it is Gll-like and is not a valid outgroup; I left it out of the rooting.

## Gene model: transcript check {#gene-model}

BFD holds no RNA-seq evidence for this genome, so I checked the model against public reads. NCBI lists the same assembly (`GCA_025526935.1`, JGI Clarep1, strain JEL 714). ENA has one RNA-seq run for the strain, `SRR11555543` (113,003,163 read pairs). I mapped it to the BFD scaffolds with HISAT2 (job 33071339; 90.6 % overall alignment; both mates matched the ENA count). Files: `transcript_check/`.

| Check | Result |
|---|---|
| JGI's annotation of the same locus | `KAI8801330.1`: 4,921 aa, 20 CDS exons, same span (74,920–91,250, + strand). BFD: 5,075 aa, 18 exons. The sequences differ. 16 of 20 JGI exons and 17 of 19 JGI introns are identical to BFD's |
| BFD introns with spliced reads | 17 of 17, 49–646 reads each (exact junction). Mean coverage 206–712× per exon |
| Intron BFD keeps as coding | 79,423–79,752 (330 bp, GT…AG): 307 spliced reads. JGI's version of it (79,423–79,755, 333 bp, GT…AG) has 12. The 330-bp intron is in frame, so the BFD protein has about **110 extra residues at 1319–1428**, in the d6–d7 gap. Residue numbers after it (d7, linker, HAD-like) are about 110 too high in this report |
| Intron only JGI has | 80,487–80,615 (129 bp): 31 spliced reads against about 272× coverage. Mostly retained, so BFD is better supported here |
| 6.5-kb internal exon (81,327–87,812) | Even coverage (362–550×), but 13 % of its reads (3,312 of 25,463) are spliced with many different junctions about 700 bp apart. This looks like mis-mapping in the repeat, but I did not show that. Both gene models leave this exon unspliced |

**What this shows.** The gene is expressed, and the Gll array, linker and HAD-like region lie on one gene model supported by reads at the introns. It does not rule out a fusion of two genes in the linker, because the 6.5-kb exon is unresolved. **What it does not show:** that the protein sequence is right in the linker. Domains d1–d6 lie upstream of the corrected intron, so their coordinates and sequences stand. d7 and the HAD-like domain are downstream, so their numbering shifts by about 110. The corrected protein equals JGI's protein except for 43 aa (corrected residues 1525–1567) and 1 aa at the junction, so the only other difference between the two gene models lies inside d7 (next subsection). I refolded the affected regions; I did not fold the full-length protein. One RNA-seq run from one culture condition is all I used.

### Corrected protein: domain calls and folds {#corrected-folds}

I built the corrected protein by removing the 330-bp intron from the BFD coding sequence (`bin/corrected_chytrid.py`). It has 4,965 aa and no stop codon. Translating the unedited coding sequence gives exactly the BFD protein used in this report. Aligned to JGI `KAI8801330.1` (4,921 aa), the corrected protein is identical at every aligned residue. It has two extra stretches: 1 aa at residue 1319 (JGI's intron there is 333 bp, not 330) and 43 aa at residues 1525–1567 (the JGI-only intron of 129 bp).

**Gll profile on the corrected protein** (bit scores; E-values are not comparable, because the earlier search used 9.5 M proteins and this one a single protein). d1–d5 are unchanged (54.1, 37.2, 70.0, 52.8 and 32.3 bits, against 54.0, 37.2, 69.9, 52.8 and 32.3). **d6 grows** from 1257–1316 (23.1 bits) to 1257–1346 (25.6 bits): the 110 inserted residues had cut it off. It is still a weak call. d7 moves to 1425–1562 with the same score (47.4 against 47.3 bits) and the same sequence. The HAD-like last 300 aa are also unchanged.

I folded the affected units with ESMFold and compared them with Foldseek (jobs 33208233 and 33208258, partition `exfab`; `corrected_fold/`).

| Unit | aa | Mean pLDDT (share of residues ≥ 0.7) | Comparison |
|---|---|---|---|
| d6, corrected (1257–1346) | 90 | 0.85 (92 %) | Median TM 0.54 to the 10 Mucor domains; best non-self hit chytrid d2, TM 0.82 |
| d6, old fragment (1257–1316) | 60 | 0.89 (100 %) | Median TM 0.37 to the 10 Mucor domains |
| d7, BFD and corrected (1425–1562) | 138 | 0.80 (85 %) | Median TM 0.80 to the 10 Mucor domains; best PDB hit an earthworm R-type lectin (2zqo), TM 0.80 |
| d7 as JGI models it (first 100 aa) | 100 | 0.73 (63 %) | Median TM 0.58 to the 10 Mucor domains; TM 0.68 to the 138-aa d7 |
| JGI 138-aa window (100 aa of d7 plus the next 38 aa of JGI sequence) | 138 | 0.67 (52 %) | TM 0.93 to the 138-aa BFD d7 |
| 43-aa BFD-only segment (1525–1567), alone | 43 | 0.52 (0 %) | No fold; best TM 0.24 |
| 110-aa removed block, alone | 110 | 0.51 | No Gll-like fold; best TM 0.18 |
| Corrected gap (1317–1424), alone | 108 | 0.31 | Disordered |

All TM values are normalised by the longer chain (the smaller Foldseek value). The three junction windows (corrected 311 aa, BFD 423 aa, JGI 274 aa) have mean pLDDT 0.75, 0.77 and 0.75, and all three match botulinum hemagglutinin HA33 (a ricin-B-like fold) as their best PDB hit (TM 0.39–0.55, normalised by the window).

**What this shows.** (1) The 30 residues that join d6 are predicted with confidence (pLDDT 0.80 in the window, 0.85 for the 90-aa domain), so a longer d6 is plausible. It is still shorter than the 138–160 aa Gll domains, and its median TM to Mucor domains rises from 0.37 to 0.54 partly because the longer piece scores higher. (2) JGI's model removes 38 aa from d7. ESMFold gives the 100-aa version lower confidence (0.73) than the 138-aa domain (0.80). **It does not settle which model is right:** a 138-aa JGI window folds like the BFD d7 (TM 0.93) at lower confidence (0.67), although its last 38 residues share only 7 of 38 residues with the BFD sequence (alignment score −4, inside the range of shuffled sequences, whose maximum was 20 in 500 shuffles). RNA-seq is the stronger evidence here: 31 spliced reads against about 272× coverage, so most transcripts keep the 43 aa. (3) The removed block and the corrected gap are disordered or low-confidence, so no Gll domain is lost when the 110 aa are removed.

**Limits.** These are single-sequence ESMFold models of pieces. A confident fold does not show that a domain is a Gellin Gll domain (§[Negative results](#negative-results)). I did not fold the full-length corrected protein, and I did not rebuild the tree with the 90-aa d6 (its placement was unresolved at UFBoot 54).

## Predicted structure

ESMFold (single-sequence; job 33025106, see §[Reproduce](#reproduce)) was run on each Gll domain and on overlapping 300-aa windows over the last 1,400 aa of each protein.

| Check | Result |
|---|---|
| Method validation | Mucor Gll-1 prediction vs experimental NMR structure 6LCI (chain A, model 1): TM 0.87 (longer-chain normalised); the sequences are identical over 158 aa by direct alignment (Foldseek's structure-based identity is 0.88) ([`report/fs_pair_allvall.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/report/fs_pair_allvall.tsv), Mucor d1 vs `REF_6LCI_A`). **6LCI was deposited on 19 November 2019, so it may be in ESMFold's training data; the check is probably optimistic.** |
| Domain confidence, chytrid d1–d7 | pLDDT 0.86, 0.80, 0.80, 0.72, 0.81, 0.89, 0.80 |
| Domain confidence, Mucor d1–d10 | pLDDT 0.83, 0.89, 0.91, 0.84, 0.82, 0.90, 0.82, 0.85, 0.79, 0.87 |

![Figure 2. TM-scores between chytrid Gll domains and Mucor G1–G10.](figures/out/fig2_tm_heatmap.png)

*Foldseek TM-score normalised by the longer chain (`report/fs_pair_allvall.tsv`). **Read the short domains with care:** d2, d4, d5 and d6 (60–107 aa) score high only against the shortest Mucor domain (G5, 107 aa), because the longer-chain normalisation rewards similar length. This is a length effect, not evidence that they are G5. The three long chytrid domains (d1, d3, d7; 138–160 aa) score 0.63–0.86 against every Mucor domain, lowest against G5, with no position preference: d1 scores 0.82 against G1 and 0.85 against G2 and G3. d2, d5 and d6 (60–93 aa) are too short to hold a full beta-trefoil fold, so their TM-scores describe fragments. [PDF](figures/out/fig2_tm_heatmap.pdf)*

### Gap scan {#gap-scan}

The BFD search found 7 chytrid Gll domains, so I scanned the gaps for a missed one. I took the 12 gaps of at least 40 aa between domains (6 per protein) and scored them against the Gll profile. As a null, I scored 74 windows of 150 aa from the linkers (`gap_scan/null_windows.fa`). I then folded the gaps with ESMFold and compared them with the Gll domains, PDB and CATH with Foldseek (job 33067973; `gap_scan/`).

| Window | Result |
|---|---|
| Null (74 linker windows) | Best profile score 2.6 bits; 95th percentile 1.5 |
| Chytrid gap 151–393 (243 aa) | 12.5 bits (E 6.7e-5) at gap positions 77–205, which is residues 227–355 |
| Residues 227–355 (129 aa) | pLDDT 0.81. TM 0.79 to Mucor d4 (longer-chain normalised). Best PDB hit: a CBM42 ricin-B-like structure (3kmv; TM 0.71) |
| The other 11 gaps (5 chytrid, 6 Mucor) | Profile score at most 1.1 bits; pLDDT 0.31–0.55; best TM to any Gll domain 0.18–0.49 |

One extra domain, `dX`, is probably a degenerate Gll domain. The chytrid protein then has 8 Gll-like domains. **Limits:** I chose the 227–355 window after seeing the profile hit, so it is a post hoc call; a TM of 0.79 supports a ricin-B fold, not Gll identity (§[Negative results](#negative-results)); and its placement in the tree is unresolved (UFBoot 45). The 1317–1534 gap contains the 110 residues that RNA-seq removes (§[Gene model](#gene-model)). It scored 0 bits and folded at pLDDT 0.43, so the removal does not change that result.

### C-terminal HAD-like domain

Pfam finds no `Hydrolase` or HAD hit in the last 1,400 aa of either protein even at E < 1. Foldseek finds the fold.

Windows are the last 300 aa (`Tlast`) and the window before it that starts 50 aa earlier (`T8`; chytrid starts at residue 4726, Mucor at 4825). The PDB table gives two TM-scores per hit: the TM over the aligned residues only, and the TM normalised by the 300-aa query. The first is the more generous. "Best" is ranked by aligned-residue TM.

| Window (residues) | pLDDT, whole window (HAD region only) | Best PDB hit (alignment TM / query-normalised TM) | CATH |
|---|---|---|---|
| Chytrid 4726–5025 (T8) | 0.78 (0.89) | 8wbk, *cis*-epoxysuccinate hydrolase (0.92 / 0.65) | 3.40.50.1000 (HAD-like), AF model Q7T012 |
| Chytrid 4776–5075 (last 300) | 0.87 (0.92) | 8wbk (0.92 / 0.68) | 3qnmA01 |
| Mucor 4825–5124 (T8) | 0.65 (0.74) | 3qnm, HAD-family dehalogenase (0.84 / 0.55); 1zrm, L-2-haloacid dehalogenase (0.83 / 0.54) | 1zrmA01 |
| Mucor 4875–5174 (last 300) | 0.71 (0.82) | 3qnm (0.84 / 0.56) | 1zrmA01 |

The HAD-like call is firm for the chytrid and moderate for Mucor. The whole-window pLDDT includes linker; over the HAD region alone it is 0.89–0.92 (chytrid) and 0.74–0.82 (Mucor). Chytrid and Mucor last-300 windows align to each other at TM 0.63 (T8 vs T8: 0.61), above the 0.5 same-fold threshold. **Motif alignment.** I aligned the Tlast and T8 windows of both proteins to three active HAD enzymes (8wbk, 1zrm, 3qnm) by structure (Foldseek, `bin/had_motifs.py`, `had_motifs/motif_table.txt`). Six positions in 8wbk carry the same polar or charged residue in all three references. The table reads the residue each gellin window has at those positions.

| 8wbk position (role) | References (8wbk, 1zrm, 3qnm) | Chytrid | Mucor |
|---|---|---|---|
| 8 (motif I Asp) | D, D, D | D | D |
| 12 (motif I Thr) | T, T, T | S | T |
| 124 | N, N, N | D | H |
| 154 | K, K, K | A | S |
| 183 | D, D, D | S | I |
| 223 | S, S, S | G | G |

The chytrid keeps 1 of 6 and Mucor 2 of 6. In both proteins the motif I region reads F-D-V-…: the first Asp is present, the second Asp of a classical DxDx(T/V) is not. Of the three references only 3qnm has an Asp at that position (8wbk has Gln, 1zrm Tyr). Positions 124, 154 and 183 are not conserved in either gellin. **This is consistent with a HAD-like fold without the usual catalytic residues in both proteins, but it is weak evidence:** three references define "conserved", the residues come from ESMFold models aligned by structure so a register error would change them, and I did not align motifs II–IV against Pfam PF00702 with a sequence alignment. I make no claim about catalytic activity.

## Follow-up checks: exon, tree, alignment, motifs {#followup}

::: {.callout-warning}
## Limits of this section

Every result here comes from sequence, one ML tree per alignment and ESMFold models. Nothing was tested at the bench. The tree has 401 domains from 26 species, one outgroup protein and one model (Q.yeast+R7). The FoldMason test uses 22 structures. UFBoot and p-AU values do not come from independent data.
:::

### The 6.5-kb internal exon {#exon65}

The BFD model has one exon of 6,486 bp (scaffold JAHLKD010000102.1, 81,327–87,812; protein residues 1827–3988). I asked whether short reads can show that it is one exon (`bin/exon65.py`).

- **It is a tandem repeat.** DNA self-identity peaks at a lag of 702 bp (0.339; random about 0.27). Protein self-identity peaks at 234 aa (0.298; next peak 0.24). About 25 % of the exon is soft-masked, against 3 % upstream. GC is 53.4 %, the same as the gene (53.3 %). GC3 is 26.9 % against 55.5 % in the rest of the CDS; I have no explanation for that.
- **Reads show spliced calls, but the calls look like mis-mapping.** 25,463 reads overlap the exon. 51 distinct junctions fall inside it (2,446 reads). The strongest junctions lie exactly 702 bp, or a multiple of it, apart. They have near-identical 30-bp flanks (identity 0.9–1.0; flanks of real introns 0.07–0.47). 43 % of the spliced reads have MAPQ ≤ 1.
- **The reference introns behave differently.** At the strongest donors only 14–51 % of the spanning reads are spliced. The 17 introns shared with JGI are 94–100 % spliced (pooled 0.97, MAPQ 60). The 330-bp intron is 93 % spliced at MAPQ 60. The JGI-only 129-bp intron is 17 % spliced at MAPQ 1.

**Reading.** The data fit one unspliced exon with repeat mis-mapping better than a set of real introns. They do not prove it, because short reads cannot resolve a 702-bp repeat unit. Long reads or a full-length transcript would settle it. The exon stays "unresolved" in the answer table.

### Tree rebuild with the corrected 90-aa d6 {#tree9}

I rebuilt the 401-domain tree with the corrected chytrid d6 (90 aa, RNA-seq-corrected protein), under Q.yeast+R7 with 1,000 UFBoot, on two alignments (`tree9/`).

| Alignment | Method | Columns | Gap fraction |
|---|---|---|---|
| A | mafft `--localpair` | 272 | 0.46 |
| B | `hmmalign --trim` to the Gll profile, trimal `-gt 0.5` | 143 | 0.10 |

The log-likelihoods (A −60,470; B −54,022) are not comparable, because the data differ. In both trees G2, G3, G5, G7, G8, G9 and G10 are clean clades (UFBoot 99–100; G4 is 99 in A and 43 in B). G6 holds together in B (97) and not in A (51). G1 is a clade only on the side that holds six non-G1 leaves (UFBoot 97–98). The consensus tree has no usable root: the outgroup domains are not a clade, and the *E. parvispora* domains sit inside the G6 clade.

Chytrid d2, d4, d5, d6 and d7 fall in the same G4+G5+G7+G9+G10 neighbourhood in B (UFBoot 52 for the shared clade). In A, d5 is separate (UFBoot 25). d1 pairs with G8 in B (55). d3 pairs with G6 and dX with G8 in both. Chytrid terminal branches stay long (0.8–2.6 substitutions per site).

### Placement tests (AU) {#placement-au}

For each chytrid domain I removed it from the ML tree and regrafted it on the stem of G1–G10 and on the stem of the smallest clade that holds all Mortierellomycota leaves ("Mort" below). I then ran an approximately-unbiased test on the 12 trees (`bin/placement_au.py`; branch lengths re-optimised, model fixed). The outgroup is not tested, because it is not a clade.

| Domain | Positions not rejected (p-AU ≥ 0.05), tree B | Same, tree A |
|---|---|---|
| d1 | 5 of 12 (ML 0.75, G8 0.61, G1 0.35, G2 0.27, G3 0.07) | 6 of 12 |
| d2 | 9 of 12 | 8 of 12 |
| d3 | 7 of 12 (ML 0.66, G2 0.64, G6 0.51) | 9 of 12 |
| d4 | 4 of 12 (ML 0.84, G7 0.37, Mort 0.23, G10 0.09) | 3 of 12 |
| d5 | 12 of 12 | 9 of 12 |
| d6 | 5 of 12 (ML 0.95) | 8 of 12 |
| d7 | 5 of 12 (ML 0.97) | 5 of 12 |
| dX | 9 of 12 (ML 0.76, G8 0.74) | 12 of 12 |

**What this supports.** No chytrid domain is placed at one Mucorales position by either alignment. d4 is the most constrained. For d1, d3 and dX, other positions fit as well as the ML position. This agrees with the UFBoot values and with the negative result on position.

**Caveats.** Each alternative is one manual regraft, not a tree search. **"Mort" is not a Mortierellomycota position.** The Mortierellomycota domains do not form a clade in tree B. The smallest clade that holds all of them has 239 leaves from four groups (Chytridiomycota, Mortierellomycota, Mucoromycota, outgroup). For d2, grafting on that stem gives the same log-likelihood as the ML tree (−54,023.32 in both), so it is a near-ML position and says nothing about Mortierellomycota. The first version of the script used a larger clade (267 leaves) and gave p-AU 0.14; the second gave 0.87. The change is explained by the stem choice, not by a bug in the test. Read the "Mort" rows as "broad mixed clade". The first version of the test could not graft onto G1, because the tree has no root there; the fix re-roots on the opposite clade. Jobs 33358360 and 33358361; results in `tree9/auA_placement_au.tsv` and `auB_placement_au.tsv`.

### Alignment improvement {#alignment-improvement}

The mafft alignment is 46 % gaps and the trimmed profile alignment is 10 %. Both give the same coarse picture. What I did:

1. **Profile-anchored alignment (hmmalign) plus trimming.** Done (alignment B).
2. **Structure-based alignment (FoldMason).** Tested on 22 structures only (below).
3. **Not done:** a second outgroup, more taxa, per-position partitions and a model-sensitivity test.

**FoldMason.** FoldMason aligns many structures at once. It converts each structure to a string in the 3Di structural alphabet, builds a guide tree and aligns all strings together (`foldmason easy-msa <structure folder> <prefix> <tmp>`; `--report-mode 1` adds a per-column LDDT report). I ran version 4.dd3c235 on 22 ESMFold domain models: chytrid d1–d7 and dX, Mucor G1–G10, three *E. parvispora* domains and 6LCI_A (`foldmason/`). The run took 4 s. The alignment has 224 columns and a gap fraction of 0.39. That is higher than the profile alignment, because the *E. parvispora* and 6LCI models carry long N-terminal tails. The three conserved Q-x-W columns come out in the same place as in the profile alignment. I do not claim that FoldMason improves the tree.

**FoldMason versus hmmalign.** I realigned the 22 sequences to the Gll profile with `hmmalign` and compared residue pairs (two residues in one column). FoldMason has 25,649 aligned pairs, hmmalign has 23,082, and 14,094 are shared (F1 0.58 over all pairs). Per sequence pair, the median F1 is 0.70 (range 0.00–0.93; n = 231); chytrid–Mucor pairs have a median of 0.74 (n = 80) and Mucor–Mucor pairs 0.79 (n = 45). At the Nguyen FF site, the two methods put the same residue opposite Mucor F124 for 13 of 21 other domains and for F125 for 13 of 21. They differ for chytrid d1 (FoldMason: T and G; hmmalign: L and F) and d7, for Mucor G3, G7 and G8, and for the three *E. parvispora* domains. Neither method gives FF to any chytrid domain. The two alignments disagree on about 40 % of aligned pairs, so a tree on the FoldMason alignment could differ. I did not test which alignment is more correct.

**Tree on a FoldMason alignment of all 401 domains.** To test whether a structure-based alignment changes the tree, I folded all 401 domains with ESMFold (68–174 aa; 401 of 401 folded; job 33415187), aligned the 401 models with FoldMason `easy-msa` (303 columns, gap fraction 0.51), trimmed columns with more than 50 % gaps (154 columns, gap fraction 0.13) and built the tree with the same model as before (Q.yeast+R7, 1,000 UFBoot; job 33415212; `fm401/`). The log-likelihood is −56,236; it is not comparable with trees A and B, because the alignments differ.

- **Mucor positions.** G1–G9 are clades at UFBoot 95, 99, 99, 100, 100, 86 (G6), 100, 100 and 100; G10 is 47. Tree B had G4 at 43 and G6 at 97.
- **Distance from the sequence-based trees.** The normalised Robinson–Foulds distance (n = 398 splits per tree) between this tree and tree B is 0.38. Between my two sequence-based trees, A and B, it is 0.34.
- **Chytrid domains.** In this tree most chytrid domains pair with each other, not with a Mucor position: d4 with d6, d2 with d4 and d6, d1 with d5, and d7 with dX (sister UFBoot 62–98). The first clade that holds a Mucor domain has 34–36 leaves: d1, d5, d7 and dX join G8 (UFBoot 53), d2, d4 and d6 join G7 (48), and d3 joins G2 (50). No chytrid placement is above UFBoot 53.

**Reading.** The structure-based alignment gives a tree no more resolved than tree B for the chytrid domains. It differs from tree B by about as much as tree A does. The pairing of chytrid domains with each other could be real, or it could come from the models: ESMFold models of divergent domains from one protein may look alike. I have not tested the two explanations apart, and I have not run the AU test on this tree.

### Trimmed tree with four chytrid proteins {#fm-small}

To test the chytrid placements with more chytrid sequences and fewer Mucorales, I built a 111-domain data set (`fm_small/`): 6 Mucorales proteins (*Mucor lusitanicus* `F750FE6D_010098`, *Absidia cylindrospora*, *Lichtheimia corymbifera*, *Cunninghamella bertholletiae*, *Apophysomyces elegans*, *Cokeromyces recurvatus*; one 10-domain protein per species), 2 Mortierellomycota proteins (*Linnemannia hyalina*, *Actinomortierella ambigua*), 27 chytrid domains, the 9 outgroup repeats and 6LCI. The chytrid domains are the 8 of *C. replicatum* `F3B19FD7_013580` and 19 new ones from `F3B19FD7_002675` (5), `F3B19FD7_011026` (3), *Nowakowskiella* sp. JEL0078 `F8CE6C00_006403` (6) and JEL0407 `F58B3FB2_008053` (5). The new domains use the HMM-hit coordinates of the 87-protein domain table (not corrected for gene-model errors; none of the four proteins was checked against RNA-seq). I folded the 19 new domains with ESMFold on CPU (job 33442891; 19 of 19 folded) and reused the other models from `fm401/`. I built two trees with the same model and trimming (Q.yeast+R7, 1,000 UFBoot, `trimal -gt 0.5`; job 33442892): one on a FoldMason alignment (238 columns, gap fraction 0.42; 139 columns and 0.15 after trimming; lnL −20,753) and one on an `hmmalign` alignment as a control (149 columns; 140 and 0.16 after trimming; lnL −21,174). The lnL values are not comparable.

| Position | FoldMason tree | hmmalign tree |
|---|---|---|
| G2, G3, G4, G5, G7, G9, G10 | 98–100, exact clades | 98–100, exact clades |
| G6 | 93 | 97 |
| G8 | 71 (not exact) | 98 |
| G1 | 80 (not exact) | 92 (not exact) |

- **Chytrid domains pair by domain number across proteins.** The same-number domains of `013580` and `002675` are sisters at UFBoot 100 (d1), 99 (d2), 100 (d3) and 93 (d4) in the FoldMason tree, and at 100, 100, 96 and 84 in the hmmalign tree. `013580` d7 pairs with `002675` d5 (100 and 99). `011026` d1–d3 pair with the d2–d4 pairs (UFBoot 83–100). The two *Nowakowskiella* proteins pair with each other (d1 with d1, 70–87; d3 of JEL0078 with d2 of JEL0407, 100), and a clade with *Nowakowskiella* d3 (JEL0407) and the *Cladochytrium* d3 domains holds them at 96 (FoldMason) and 93 (hmmalign). The pairing is present in the sequence-based tree, so it does not depend on the ESMFold models.
- **No chytrid group joins a Mucor position with support.** The smallest clade that holds a Mucor domain together with most chytrid domains has 38 leaves (UFBoot 52; G4, G5, G9 and 20 chytrid domains) in the FoldMason tree and 47 leaves (UFBoot 25; the same positions plus the outgroup) in the hmmalign tree. Two exceptions: JEL0078 d2 pairs with G2 (UFBoot 96 in the FoldMason tree, 65 in the hmmalign tree), and `013580` d5 and dX sit next to G7 (UFBoot 53 and 39 in the FoldMason tree, 29 and 28 in the hmmalign tree).
- **Reading.** Chytrid domains of the same number in different proteins and in two genera form pairs at UFBoot 84–100 in both trees. This is consistent with these chytrid domains arising by duplication in the chytrid lineage before the *Cladochytrium*–*Nowakowskiella* split, or by gene conversion; I did not test which. It does not show that the chytrid domains are closer to each other than to Mucor domains, because the clade with 20 chytrid domains also holds G4, G5 and G9 at UFBoot 25–52. The one supported link to a Mucor position, JEL0078 d2 with G2, appears in one of two alignments.

![Figure 12. The 111-domain trimmed tree on a FoldMason structure alignment.](figures/out/fig12_fm_small_foldmason.png)

*Script `bin/fm_small_ggtree.R`; tree `fm_small/fm.contree`. Midpoint root, for display only (the 9 outgroup repeats are not a clade). Black dots: UFBoot ≥ 95. Chytrid labels are bold and coloured by protein; tip fill is the Mucor position. **Evidence that same-number chytrid domains from different proteins and genera group together (for example the `013580` and `002675` d3 domains, and both *Nowakowskiella* d1 domains with the *Cladochytrium* d1 domains).** It is not evidence for where the chytrid groups belong relative to the Mucor positions: the clade holding most of them also holds G4, G5 and G9 at UFBoot 52, and *Nowakowskiella* JEL0078 d2 beside G2 (UFBoot 96) is the one supported link. [PNG](figures/out/fig12_fm_small_foldmason.png), [PDF](figures/out/fig12_fm_small_foldmason.pdf)*

![Figure 13. The same 111 domains on an hmmalign alignment.](figures/out/fig13_fm_small_hmmalign.png)

*Script `bin/fm_small_ggtree.R`; tree `fm_small/hm.contree`. Same domains, rooting and colours as Figure 12. **Evidence that the chytrid pairing in Figure 12 does not depend on the structure models.** Here the group containing most chytrid domains has UFBoot 25 and JEL0078 d2 sits beside G2 at UFBoot 65, so this tree supports the Mucor placement less than Figure 12 does. [PNG](figures/out/fig13_fm_small_hmmalign.png), [PDF](figures/out/fig13_fm_small_hmmalign.pdf)*

**Limits.** 6 Mucorales species is a small sample; the rarefaction below shows that it does not lower support for most positions. Domain boundaries come from HMM hits. I ran no AU placement test on these trees. FoldMason gives G8 less support than `hmmalign` (71 against 98), so the structure alignment is not better here.

### Mucorales sampling and position support {#rarefaction}

I asked whether more Mucorales species would raise the support for the G1–G10 positions. I subsampled the 401-domain data set (tree B alignment, 143 columns, not re-trimmed per subset; Q.yeast+R7, 1,000 UFBoot) to *k* = 4, 6, 8 and 12 Mucorales species, 3 random draws each, plus all 16 species once (13 trees; one 10-domain protein per species, the lowest protein id). Every tree also holds 2 Mortierellomycota proteins, the 8 *C. replicatum* `013580` domains, the outgroup repeats and 6LCI (`bin/rarefy_prep.py`, `rarefy/run.sh`, `bin/rarefy_summary.py`, `bin/rarefy_chytrid.py`).

| Position | UFBoot range over the 13 trees | Exact clade in |
|---|---|---|
| G2, G4, G5, G7, G8, G9, G10 | 98–100 in all 13 trees | all 13 |
| G1 | 81–97 at *k* = 4–12; 84 at *k* = 16 | 0 of 13 |
| G3 | 62–100; 66 at *k* = 16 | 9 of 13 |
| G6 | 40–95; 93 at *k* = 16 | 8 of 13 |

- **Seven positions are already at 98–100 with 4 species.** More species adds nothing for them.
- **G1, G3 and G6 do not improve with more species.** G1 is highest at 4–6 species (81–97) and 84–91 at 12–16. It is never an exact clade; its smallest split always holds other leaves, as in the dense tree. G3 and G6 vary between draws at every *k*.
- **Chytrid placement does not improve either.** For each of the 8 *C. replicatum* domains, I took the smallest clade that holds a Mucor G leaf. Its UFBoot is 3–87 across all 13 trees (largest: d3, 87 at one *k* = 4 draw) and has no trend with *k* (`rarefy/chytrid_by_k.tsv`).
- **Reading.** In the range 4–16 species, the Mucorales sampling is not what limits support for G1, G3, G6 or the chytrid placements. The alignment (143 short columns) and the chytrid sequences are more likely limits. I did not test that.

**Limits.** Three draws per *k* give a rough spread (for example G6 at *k* = 4: 40, 88, 59). The *k* = 16 row is one run. These trees use the hmmalign alignment, not the FoldMason alignment. I did not test more than 16 species or other taxon groups.

### Di-phenylalanine and Q-x-W {#diphe}

**Which motif.** Nguyen et al. 2021 (Curr Biol 31:271) describe a di-phenylalanine pair (GllA-1 F124/F125) in a loop of the Gll-1 domain. Alanine substitutions abolish membrane localisation in yeast. The Gll-tree session found it in the alignment as the `SFFARR` stretch (§8 of `all_ZZF/REPORT_gellin_gll_domains_alignment_tree_motif_had.md`). **My first scan marked a different FF pair**, the N-terminal WFFIK pair at profile columns 7–8. My first FF counts were therefore wrong, and I withdrew them. The figures here use the paper's site: profile columns 112–113 in the Fig. 7 alignment, and 113–114 in the other session's `gll_domains_87.match.afa`. Both alignments show `SFFARR` for the same domain, but the alignment paths differ by one column; I could not find the cause.

**Result at the paper's site** (Fig. 7; 391 non-outgroup domains):

| Group | n | FF | Other calls |
|---|---|---|---|
| Mucor G1 | 26 | 26 | `SFFARR` |
| Mucor G2 | 26 | 0 | 23 di-aromatic, 2 one aromatic, 1 none |
| Mucor G3–G10 | 208 | 0 | gapped or no aromatic pair |
| Mucoromycota, other proteins | 63 | 5 | 7 di-aromatic |
| Chytridiomycota (all 8 domains here) | 8 | 0 | d1 LF, d3 FA, d7 SL; 5 gapped |
| Mortierellomycota | 60 | 0 | 59 gapped, 1 with one aromatic |

In total 31 of 391 domains have FF at this site. **No *C. replicatum* domain has the pair.** The Gll-tree session found it in domain 1 of two *Nowakowskiella* proteins. A missing FF pair does not show that the chytrid protein cannot bind membranes, because other residues can serve the same role.

**Q-x-W.** I added Q-x-W myself; it is not from the paper. Three profile columns (42–44, 86–88, 135–137) carry Q-x-W in most domains. Chytrid d1 has the first and third; d2, d3, d4, d5, d6 and d7 have the first; dX has the third.

![Figure 6. Domains of the Mucor and corrected chytrid gellins, with motif icons.](figures/out/fig6_architecture_motifs.png)

*Blue boxes are Gll domains and the orange box is the HAD-like domain. A red diamond marks the Nguyen et al. FF pair (filled: FF; open: one F). Blue triangles are Q-x-W (filled: both Q and W). Purple bars are six HAD sites from 8WBK. **This figure is evidence that only Mucor G1 has FF at the paper's site and that chytrid d1 and d3 have one F.** It shows alignment calls, not function. Gapped domains have no icon.*

![Figure 7. Colour alignment of the Gll domains.](figures/out/fig7_gll_alignment.png)

*hmmalign to the Gll profile (match columns), coloured by residue class. The red box marks the FF site and the blue boxes mark the three Q-x-W sites. **This figure is evidence for where each domain stands at the two motif sites,** not for orthology. Read d5 and d6 with their long gaps in mind. The two* Nowakowskiella *proteins (`F8CE6C00_006403` and `F58B3FB2_008053`, 10 domains each) were added on 2026-12-21. Domain 1 of both reads F-F at the red box; domain 1 of* C. replicatum *reads L-F. Their domain limits come from the 678-domain profile (`tblastn_fn/profiles/GllWide.hmm`). They are not in the 401-domain tree set, so the 391-domain counts and the identity bars above do not include them.* [PDF](figures/out/fig7_gll_alignment.pdf)

### HAD motif conservation {#had-conservation}

I mapped the four 8WBK structure-derived sites that share an alignment column in the chytrid and Mucor tails onto the last 300 aa of 43 gellins (33 Mucorales, 9 Mortierellomycota, 1 chytrid; `bin/had_propagate.py`). Motif I Asp (site 8): D in 24 of 33 Mucorales tails and in the chytrid; 0 of 9 Mortierellomycota. Motif I Thr/Ser (site 12): T in 24 of 33 Mucorales and 7 of 9 Mortierellomycota; the chytrid has S. D183 (reference D): 0 of 33 Mucorales; the chytrid has S. S223: the chytrid has G; Mucorales are mostly G (20 of 33). The tail alignment is uncertain, so the counts are suggestive. Two further reference sites (124, 154) do not share a column and are excluded.

**Four more chytrid tails (added).** I added the last 300 aa of four more chytrid proteins to the same alignment with `mafft --add --keeplength` (`bin/had_add_tails.py`). The 43 existing rows and columns stay unchanged (the script checks that it reproduces the 43-row table). Two *C. replicatum* tails have a HAD-like structure match (`F3B19FD7_002675`: TM-score 0.65, E = 5.7e-17; `F3B19FD7_011026`: 0.64, E = 2.5e-13; `all_ZZF/had_structure/had_window_scores.tsv`). `002675` has D at motif I Asp and does not match the other three sites (A, A, K). `011026` has D at motif I Asp, C at motif I Thr/Ser, D at D183 and S at S223, so it matches three of the four reference residues. The two *Nowakowskiella* tails have **no** HAD-like structure match (TM-score 0.02–0.03; pLDDT 0.26 and 0.55), so their residues in Figure 8 are not HAD sites. They are marked with an asterisk. They match none of the four residues (JEL0078 `F8CE6C00_006403`: gap, gap, I, D; JEL0407 `F58B3FB2_008053`: V, V, gap, gap). `--keeplength` drops inserted residues, so 295 and 258 of 300 residues are kept for the *Nowakowskiella* tails. Figure 8 now shows 47 tails: 33 Mucorales, 9 Mortierellomycota, 5 chytrid. The counts in the first paragraph still refer to the original 43.

![Figure 8. HAD sites across 47 gellin tails.](figures/out/fig8_had_sites.png)

*Green: the residue matches the 8WBK reference; red: it differs; grey: gap. **This figure is evidence for how conserved the putative active-site residues are among gellins,** not for activity.*

### Gll domains across species: the 678-domain tree {#species-tree}

The Gll-tree session built a second tree from 678 Gll domains of 87 gellins (51 genera), by `hmmalign` to the same Gll profile and IQ-TREE. This is a different data set from the 401-domain tree above; the two trees were made independently and are not merged here. The figures below come from that session's report (`all_ZZF/REPORT_gellin_gll_domains_alignment_tree_motif_had.md`, §9), and its summary is on the [Gellins summary page](https://dgf.fungalgenomes.org/reports/gellin_family/). Its F-F call uses columns 113–114 of its own alignment, which is the same `SFFARR` site as the one marked in Figures 6 and 7 here (112–113 in my alignment; the one-column difference is unexplained).

![Figure 10. Ring view of the 678-domain Gll tree.](all_ZZF/figures/gll_domain_tree/A_ring_678_domains.png)

*Rings, inside to outside: subphylum, domain number, F-F call; the legend lists them in the reverse order, outer ring first. **This figure is evidence that domains group by number and not by genus, and that F-F sits almost only in the d1 group.** The tree has no outgroup. The midpoint root is for display only. [PDF](all_ZZF/figures/gll_domain_tree/A_ring_678_domains.pdf)*

![Figure 11. Unrooted view of the 678-domain Gll tree.](all_ZZF/figures/gll_domain_tree/B_unrooted_678_domains.png)

*Tip colour is domain number, shape is subphylum, and a red ring marks F-F. Chytrid tips are labelled; open black squares mark the 11 *Nowakowskiella* domains. **This figure is evidence that the 24 chytrid domains are scattered over the tree and sit on long branches.** It is not evidence for where each one belongs: 17 of 24 join other domains at UFBoot 44–72. [PDF](all_ZZF/figures/gll_domain_tree/B_unrooted_678_domains.pdf)*

More views of the same tree, linked and not embedded: the rectangular trees per subphylum ([Chytridiomycotina](all_ZZF/figures/gll_domain_tree/C_rect_Chytridiomycotina.pdf), [Mortierellomycotina](all_ZZF/figures/gll_domain_tree/C_rect_Mortierellomycotina.pdf), Mucoromycotina in three parts: [1](all_ZZF/figures/gll_domain_tree/C_rect_Mucoromycotina_part1of3.pdf), [2](all_ZZF/figures/gll_domain_tree/C_rect_Mucoromycotina_part2of3.pdf), [3](all_ZZF/figures/gll_domain_tree/C_rect_Mucoromycotina_part3of3.pdf)) and the [architecture of all 87 proteins, one panel per genus](all_ZZF/figures/gellin_architecture_by_genus.pdf) (51 genera, 9 pages; a hatched box means "no HAD-like hit in the model", not "no domain").

## Negative results {#negative-results}

1. **Predicted structure does not separate Gellin Gll domains from other ricin-B repeats.** Non-gellin ricin units from *Entomortierella parvispora* `FC41EFBB_001843-T1` (a protein with no Gll profile hit) score a median TM of 0.73 against the Mucor domains (n = 30), against 0.79 for Mucor paralogs (n = 45) and 0.65 for chytrid–Mucor pairs (n = 70; 0.80 for the three long chytrid domains, n = 30). The difference between 0.80 and 0.73 is small, the pairs are not independent, and I ran no test on it.
2. **Domain position is not recoverable from structure.** Within Mucor, G1–G10 score TM 0.59–0.92 against one another. A chytrid domain can match any of them equally well.
3. **The position test has no power beyond Mucorales, and the tree does not fix this.** Chytrid d2–d7 do not map one-to-one onto G2–G10: profile scores are close between positions, and in the 401-domain tree their supports are 28–54 and disagree with the sequence search for d2, d3 and d4 (§[Gene tree](#gene-tree)). Mortierellomycota domains fail the same profile test (§[Position assignment](#position-assignment)). So the data cannot tell conserved positions from independent duplication in the chytrid.
4. **No gap holds a second hidden domain.** Of 12 gaps scanned, only chytrid residues 227–355 scored above the linker null; the other 11 have no Gll-like fold (§[Gap scan](#gap-scan)).
5. **The BFD gene model is not fully right.** RNA-seq splices out a 330-bp intron the model keeps (§[Gene model](#gene-model)).
6. **Chytrid d1 is more similar to Mucorales G1 than Mortierellomycota domain 1 is** (median score 155 versus 114). This is unexpected if evolutionary rates are equal. I could not resolve why (§[Where chytrid d1 sits](#where-chytrid-d1-sits)).

![Figure 3. Structural similarity of chytrid–Mucor domain pairs against baselines.](figures/out/fig3_tm_baselines.png)

*TM-scores normalised by the longer chain. **This figure is evidence that fold similarity alone is uninformative here:** the chytrid–Mucor distribution (median 0.65, n = 70) overlaps the within-Mucor paralog distribution (0.79, n = 45) and the non-gellin ricin controls (0.73, n = 30). The lower median for all 7 chytrid domains reflects short, partial domains (see Fig. 2): restricted to the three long domains the median is 0.80. The ricin controls are 3 units from one Mortierellomycota protein; no ricin-B protein from an unrelated lineage is included. Points are not independent (each chytrid domain appears against all ten Mucor domains). [PDF](figures/out/fig3_tm_baselines.pdf)*

## Reading traps {#reading-traps}

- **KAF1799416.1 versus `F750FE6D_010098-T1`.** The NCBI record (4,336 aa) and the BFD protein (5,174 aa) are identical over the first 2,300 aa but differ at the C-terminus; the NCBI tail reads like mis-translated sequence and has no HAD-like fold at pLDDT 0.47. All Mucor results here use the BFD protein.
- **"Ento_Gellin" is not Entomophthora and not a gellin.** `FC41EFBB_001843-T1` is *Entomortierella parvispora* (Mortierellomycota) and has no Gll profile hit. It is used only as a non-gellin ricin control, labelled `EparNG_` in the files.
- **Three TM-scores.** Figures 2 and 3 and the negative results use TM normalised by the longer chain (the smaller of the two Foldseek values). The HAD table uses the aligned-residue TM and the query-normalised TM, which are higher and lower respectively. Earlier tables in `analysis/gellin_structure/` used the larger of the query- and target-normalised values. Do not compare numbers across these without checking which one is meant.
- **Self-hit E-values.** The Gll profile came from Mucor domains, so the Mucor E-values (down to 3.4e-53) are self-hits. They cannot be compared with the chytrid E-values.
- **Window names.** `T8` and `Tlast` are defined in §[C-terminal HAD-like domain](#c-terminal-had-like-domain); `d1`–`d10` are Gll domains in order along the protein, and `G1`–`G10` are the Mucor position profiles.
- **Gll counts depend on the cutoff.** The Mucor protein has 10 domains at E ≤ 1e-3, but three are weak by Pfam (it finds 9 `Ricin_B_lectin` hits at relaxed threshold). The chytrid count of 7 includes d6 at E = 0.029.
- **Two chytrid numberings.** `d1`–`d7` are the 7 profile hits in order. The extra domain at 227–355 is called `dX` so that `d2`–`d7` keep their names; in protein order it is the second domain. Residue numbers after 1319 in the BFD protein are about 110 higher than in the RNA-seq-corrected protein.
- **Two position-clade columns.** The tree table counts 9-domain Mucorales proteins in one column and ignores them in the other (§[Gene tree](#gene-tree)). Support values for G2 and G4 differ between them.
- **GellinA/B.** The two Mucor Gellins in the source table cannot be mapped to BFD proteins: the JGI Mucci2 ids (182800, 158559) are not in BFD or in the JGI site. `F750FE6D_010098-T1` and its paralog `F750FE6D_006640-T1` (46 % identical over 2,300 aa) are the likely pair, but which is A and which is B is not known.

## What would change this conclusion

- **A second chytrid gellin.** More Chytridiomycota genomes with this architecture would favour vertical descent over a single transfer. None other was found among the genomes searched, but a fragmented gene model would be missed by the ≥ 3,000 aa filter.
- **Neighbouring genes.** If the genes flanking `F3B19FD7_013580` are all fungal and chytrid-like and intron positions in the gellin differ from the Mucor gene, a contig-level contamination becomes less likely. Matching intron positions would instead argue for descent.
- **A reconciled gellin and species tree.** Placing chytrid d1 inside one Mucorales lineage on the domain tree with high support would favour transfer. Today d1 is sister to the whole G1 clade at UFBoot 90.
- **AlphaFold 3 on the full Gll array with MSAs.** If inter-domain packing in the chytrid matches Mucor, that is evidence beyond single-domain folds.
- **A sequence alignment of both HAD-like domains to Pfam PF00702** for motifs II–IV, with more reference HADs. The present call rests on three references and a structure alignment.
- **Long-read or spliced-read evidence across the 6.5-kb exon.** The short reads show spliced reads there that I could not resolve. A full-length transcript would settle whether the Gll array, linker and HAD-like domain lie on one transcript and rule out a fusion.
- **A tree with more taxa, both gellin copies in every species and a second outgroup, with bootstrap support above 95 for d2–d7.** Alternatively, an approximately-unbiased test of d2–d7 at their alternative placements. The present supports are 28–54.
- **A species tree.** The Mucorales genera were chosen by hand; a species tree would let me test whether d1 is nested in a Mucorales lineage or sister to the whole G1 clade.

## Not done here {#not-done-here}

- No full-length or inter-domain model. Boltz-2 models of 3-repeat segments (job 32969563) are low confidence (pTM 0.23–0.47) and are not used.
- No null set for the Gll profile from non-gellin ricin-B proteins.
- The tree has 401 domains from 26 species (13 Mucorales genera plus 6 species chosen from chytrid neighbours, 7 Mortierellomycota species), one IQ-TREE run, one outgroup protein, and no alignment-trimming or model-sensitivity test. UFBoot values are not independent of each other.
- No test of the HGT, contamination or rate hypotheses for d1.
- The rarefaction (4–16 Mucorales species) uses the hmmalign alignment only, 3 draws per *k*, and no re-trimming per subset.
- The trimmed tree with four chytrid proteins (`fm_small/`) has no AU placement test, no gene-model check for `002675`, `011026` or the two *Nowakowskiella* proteins, and uses HMM-hit domain boundaries.
- The FoldMason tree (401 domains) has no AU placement test, and I did not test whether the chytrid–chytrid pairing comes from the structure models. The FoldMason and hmmalign alignments agree on 58 % of residue pairs (22-structure test; F1); I did not test which is more correct. The AU placement test skips the outgroup and uses one manual regraft per position. Its "Mort" candidate is a broad mixed clade.
- The one-column offset between the Fig. 7 alignment and the other session's `gll_domains_87.match.afa` at the FF site is unexplained.
- The BFD search covered Mucoromycota, Mortierellomycota, Glomeromycota, Kickxellomycota, Entomophthoromycota, Zoopagomycota, Basidiobolomycota, Blastocladiomycota, Chytridiomycota and unassigned genomes. It did not cover Ascomycota or Basidiomycota. Criteria: length ≥ 3,000 aa and ≥ 4 Gll profile hits at E ≤ 1e-3. 39 genomes in that set had no protein file.
- No sequence-level motif alignment of the HAD-like domain; motifs were read from structure alignments to three references.
- No full-length structure of the RNA-seq-corrected chytrid protein (windows and domains only), and no resolution of the 6.5-kb internal exon (§[Follow-up checks](#followup)).
- RNA-seq came from one run (`SRR11555543`); I did not check which condition or tissue it covers.
- No bench work.
- ESMFold ran on an RTX 6000 Ada GPU (compute capability 8.9) through a local patch (`bin/esmfold_batch_sm89.py`), on evidence from one probe protein and the 6LCI comparison. It is not validated on all GPU types.

## Reproduce {#reproduce}

| Step | File |
|---|---|
| Gll profile and BFD search | [`bfd/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/gellin_structure/bfd) (`gll.hmm`, `targets_gll.dom`, `gellin_candidates.tsv`, `species_gll_counts.tsv`) |
| Per-position profiles and scoring | [`bin/position_profiles.sh`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/position_profiles.sh) |
| Domain sequences and boundaries | [`report/gll_domains_pair.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/report/gll_domains_pair.tsv), [`report/gll_domains_pair.fa`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/report/gll_domains_pair.fa) |
| Sequence identity baselines | [`report/seq_compare.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/report/seq_compare.py), [`report/seq_compare.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/report/seq_compare.tsv) |
| Tree placement | [`bin/tree_placement.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/tree_placement.py), [`report/rep_plus_crep.nwk`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/report/rep_plus_crep.nwk) |
| Structure job (ESMFold, Foldseek) | [`report/pair_fold.sh`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/report/pair_fold.sh), job 33025106 (partition `exfab`, 4 min 13 s) |
| Mortierellomycota position control | `report/mort_domains.fa`, `report/pos_scan_mort.dom` (hmmscan against `bfd/pos/allG.hmm`) |
| Gene context | [`bin/gene_context.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/gene_context.py) |
| Transcript check | [`transcript_check/rnaseq_map.sh`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/transcript_check/rnaseq_map.sh), job 33071339 (HISAT2); outputs `flagstat.txt`, `hisat2_summary.txt`, `idxstats.txt`, `locus.bam` |
| Gap scan | [`bin/gap_scan.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/gap_scan.py), [`gap_scan/gap_fold.sh`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/gap_scan/gap_fold.sh), job 33067973; results `gap_scan/gap_scan.tsv`, `fs_vs_gll.tsv`, `fs_vs_pdb.tsv` |
| HAD motifs | [`bin/had_motifs.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/had_motifs.py); `had_motifs/motif_table.txt` |
| Corrected protein | [`bin/corrected_chytrid.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/corrected_chytrid.py), [`corrected_fold/fold.sh`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/corrected_fold/fold.sh) (job 33208233), [`corrected_fold/domain_fold.sh`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/corrected_fold/domain_fold.sh) (job 33208258); `corrected_fold/Crep_corrected.faa` |
| Gene tree | [`bin/tree8_ggtree.R`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/tree8_ggtree.R) (Figures 5 and 5b), [`bin/tree8_select.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/tree8_select.py), [`tree8/run_tree.sh`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/tree8/run_tree.sh) (job 33117915), [`bin/tree8_neighbours.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/tree8_neighbours.py), [`bin/tree8_plot.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/tree8_plot.py); `tree8/gll8.treefile`, `tree8/domains.tsv`, `tree8/position_monophyly.tsv`, `tree8/neighbours.txt` |
| 6.5-kb exon | `bin/exon65.py` |
| Tree rebuild (corrected d6) | `tree9/run_tree.sh`, `tree9/hmm_to_fasta.py`; alignments `tree9/A.aln`, `B.aln`; trees `tree9/gll9A.treefile`, `gll9B.treefile` (jobs 33266839, 33266840) |
| AU placement tests | `bin/placement_au.py`, `bin/placement_au_A.sbatch`, `bin/placement_au_B.sbatch`; `tree9/auA_placement_au.tsv`, `auB_placement_au.tsv` |
| Trimmed tree, four chytrid proteins (111 domains) | `bin/fm_small_prep.py`, `fm_small/fold_cpu.sh`, `fm_small/msa_tree.sh` (jobs 33442891, 33442892), `bin/fm_small_summary.py`, `bin/fm_small_ggtree.R` (Figures 12, 13); `fm_small/fm_trim.aln`, `fm.treefile`, `fm.contree`, `hm_trim.aln`, `hm.treefile`, `hm.contree` |
| Rarefaction of Mucorales sampling | `bin/rarefy_prep.py`, `rarefy/run.sh` (array 33443029), `bin/rarefy_summary.py`, `bin/rarefy_chytrid.py`; `rarefy/*.tsv` |
| FoldMason tree, all 401 domains | `fm401/fold.sh`, `fm401/msa_tree.sh` (jobs 33415187, 33415212); `fm401/fm401_aa.fa`, `fm401_trim.aln`, `fm401.treefile`, `fm401.contree`, `fm401/id_map.tsv` |
| FoldMason | `bin/foldmason_vs_hmmalign.py` (comparison; input `foldmason/fm_hmmalign.sto`), `foldmason/run.sh` (`foldmason easy-msa`, version 4.dd3c235, job 33267354), `foldmason/fm_aa.fa` |
| FF, Q-x-W and HAD figures | `bin/motif_figs.py` (Figures 6–8), `bin/difphe_scan.py`, `bin/had_propagate.py`; `motif_figs/gll_motifs.tsv` |
| Figures | [`bin/make_figs.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/gellin_structure/bin/make_figs.py) |
