---
title: "Gellin-like proteins across zoosporic and zygomycete fungi in BFD: family search, ricin-B census and divergent-gellin scan"
subtitle: "Phmmer family search, a Pfam ricin-B census, a Dikarya control, a BFD-wide Gll profile search and a divergent-gellin embedding scan"
date: 2026-12-18
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

::: {.callout-note}
## What this is, and where it stops being reliable

A computational survey of one protein family (the giant ricin-B-like "gellin" proteins, see [`../REPORT_chytrid_vs_mucor_gellin_architecture.md`](../REPORT_chytrid_vs_mucor_gellin_architecture.md) and
[`../GLL_HMM.md`](../GLL_HMM.md)) over the BFD proteomes. Nothing here was tested at the bench, and no gene model was inspected.
Three limits matter. (1) The Gll profile was built from 7 domains of one Mucor protein, has no negative set and no cutoff,
so only proteins with **three or more** domains are treated as gellin-like. (2) The phmmer family search used four query
proteins and an E-value computed with a fixed database size (`-Z 1e7`), so its E-values are comparable between genomes but not to a normal
BLAST. (3) An absent protein in a genome means absent from the BFD gene models, not shown absent from the genome. The alignments, trees, motif and HAD checks on the 87 selected proteins are in [`REPORT_gellin_gll_domains_alignment_tree_motif_had.md`](REPORT_gellin_gll_domains_alignment_tree_motif_had.md).
:::

## Question and answer

| Question | Answer | Evidence | Strength |
|---|---|---|---|
| Is Pfam ricin-B a good marker for gellins? | No | 49,688 BFD proteins carry it; 41 % of the 724 proteins with ≥ 3 Gll domains lack it | Strong |
| Which genomes have gellin-like proteins? | Mucoromycotina and Mortierellomycotina overwhelmingly; chytrids only in Cladochytriales | Gll profile: 612 + 105 of 724 proteins; 5 chytrid proteins in 3 genomes | Strong for counts, moderate for "only" (annotated proteomes) |
| Does *Cladochytrium tenue* have one? | Not in its proteome | 0 hits for three queries in BFD and NCBI copies; no Gll domain in any F2B5954F protein | Moderate (genome not searched) |
| Do Dikarya ricin proteins match the gellins? | Only through short single-domain proteins, plus two *Penicillium* sp. W3 proteins | 42,227 proteins searched; 0 hits at ≥ 2,000 aa outside *Penicillium* W3 | Moderate |
| Are there divergent gellins in other lineages with no profile hit? | None found, but the method missed the one known divergent member | Embedding scan of 42,230 proteins ≥ 2,000 aa: only the 5 known chytrid proteins have ≥ 3 windows; *Linderina* (profile-negative) not recovered (section 5) | Weak |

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

## 5. Search for divergent gellins outside the Mucoromycotina and Mortierellomycotina

Question: are there gellin-like proteins in other lineages that the Gll profile does not detect? Method (`divergent_scan/`; job 33340156, 1 h 26 min on one GPU; scripts `build_targets.py`, `scan_windows.py`, `analyse_scan.py`).

1. Pool: all 42,230 proteins ≥ 2,000 aa from 406 genomes in lineages other than Mucoromycotina, Mortierellomycotina, Microsporidiomycotina and Dikarya (Kickxellomycotina 12,381; Chytridiomycotina 10,537; Neocallimastigomycotina 7,448; Glomeromycotina 6,777; others). 37 genomes have no protein file. Not scanned: Dikarya (1.64 million proteins ≥ 2,000 aa), Microsporidia, and every protein < 2,000 aa.
2. Each protein was cut into 150-aa windows (step 75; 1,536,626 windows), embedded with ESM2-650M and scored by the highest cosine similarity to 917 reference Gll domains from other genera.
3. Calibration on the 87 known gellins, with their own genus left out. 673 of their 678 Gll domains overlap a window by ≥ 75 aa. The threshold is the 5th percentile of the best-window score of those domains: **0.9897**, so recall is about 95% by construction. None of 3,940 linker windows of the known gellins (≥ 300 aa past the last Gll domain) reaches it (99th percentile 0.9775, maximum 0.9829).
4. A candidate needs ≥ 3 windows at least 150 aa apart at or above the threshold.

| Result | Number |
|---|---|
| Windows at or above 0.9897 | 67 of 1,536,626 (0.004%), in 44 proteins |
| Proteins with ≥ 3 separated windows | 4, all chytrid proteins already known (Nowakowskiella F8CE6C00_006403 and F58B3FB2_008053; Cladochytrium F3B19FD7_013580 and _011026). The fifth known chytrid, F3B19FD7_002675, has 2 windows (5 at 0.985) |
| Other proteins with a window ≥ 0.9897 | 39: 38 with one window, all Glomeromycotina (35 with one Gll hit, 3 with none), and one with two windows |
| The protein with two windows | *Rhizophagus* F9C71CB2_013137, 8,025 aa: two N-terminal ricin-B/Gll domains (3–155, 201–320), then three C2 domains (334–428, 779–871, 1233–1330). This is not a gellin architecture (no array, no linker) |

**Reading.** No gellin-like array was found outside the known chytrid proteins. The result is limited in two ways.
- **The method did not recover the one known divergent member.** *Linderina pennispora* F43C8248_006593 (4,401 aa; phmmer E 2.8e-13; no Gll profile hit) has a best window of 0.9644, which is below the linker 99th percentile (0.9775). So the scan's sensitivity to profile-negative members is 0 of 1 in the only test available, and a negative scan result does not show that divergent gellins are absent.
- **A single high window is weak evidence.** Generic ricin-B domains from proteins with no Gll hit reach 0.9892 at their 99th percentile and 0.9911 at their maximum (embedding pilot, set A). Windows between about 0.985 and 0.99 cannot be told from generic ricin-B domains. At 0.985, 123 proteins have a window and 7 have ≥ 3 (5 known; two new, both with no Pfam ricin hit: *Zoophagus* F9A17E9D_006175, 2,175 aa, max 0.9873; *Hyaloraphidium* F5655B54_000038, 4,875 aa, max 0.9868). At 0.98, 428 proteins have ≥ 3, which is not informative. I found no principled threshold between these.
The scan added nothing the Gll profile had not already found in these lineages. Tables: `divergent_scan/candidates_ge_0.985.tsv`, `analyse_scan_output.txt`, `candidates_summary.txt`.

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

- A phylogeny of the whole family (trees of the 87 selected proteins and their domains are in the companion report).
- Gene-model checks of any member. The earlier report found one wrong BFD intron in `F3B19FD7_013580`; the other members are unchecked.
- Position assignment (G1–G10) beyond Mucorales; the earlier report found it fails there.

## Corrections to what I said earlier in this session

- I called `FC41EFBB_001843` the "Ento gellin" and "*Entomophthora*". It is an *Entomortierella parvispora* protein with no Gll profile hit; the earlier report uses it as a **non-gellin** ricin-B control ([`../REPORT_chytrid_vs_mucor_gellin_architecture.md`](../REPORT_chytrid_vs_mucor_gellin_architecture.md), caveats).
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
| [`divergent_scan/`](divergent_scan/) | embedding scan scripts, calibration output, candidate tables (window scores, 1.5 million rows, not committed) | job 33340156 |
| [`alignment/selected.tsv`](alignment/selected.tsv) | the 87 proteins chosen for the alignment | session; see the companion report |
| [`../GCA_026954515/`](../GCA_026954515/) | *C. tenue* searches | [`bin/02_ctenue_search.sh`](bin/02_ctenue_search.sh) |

Steps 1, 2 and 4 were run interactively and saved as scripts without being rerun; steps 3 and 5 are the submitted jobs ([`bin/README.md`](bin/README.md)).
`The Gll-domain work (alignments, trees, motif, HAD, embedding pilot) is in the companion report.
