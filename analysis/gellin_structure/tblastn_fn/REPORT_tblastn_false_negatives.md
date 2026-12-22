---
title: "Are gellins really missing from chytrid and blastoclad genomes?"
subtitle: "TBLASTN and six-frame profile search of 170 raw assemblies"
date: 2026-12-21
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

::: {.callout-note}
## What this is, and where it stops being reliable

A computational search of genome assemblies, not of gene models. Nothing was tested at the bench. Three limits matter.
(1) A search cannot find sequence that is not in the assembly. 25 of the 102 focal genomes are therefore **inconclusive**.
(2) "Absence supported" means that no Gll **array** (≥ 3 domains) was found with these queries. A gellin too divergent for every query and for the Gll profile would be missed.
(3) BUSCO was computed by BFD, not here. The 80 % cutoff is a working choice, not a calibrated one.
:::

## Answer

**No missed gellin was found in Chytridiomycota or Blastocladiomycota.** None of the 102 focal genomes without an annotated gellin has a Gll array. The absence is supported in 77 and inconclusive in 25.

| Group | Searched | Gellin annotated | Array, not or partly annotated | Possible fragments | Absence supported | Inconclusive |
|---|---|---|---|---|---|---|
| Chytridiomycota | 90 | 3 | 0 | 0 | 69 | 18 |
| Blastocladiomycota | 15 | 0 | 0 | 0 | 8 | 7 |
| Mortierellomycota (sample) | 18 | 13 | **4** | 1 | 0 | 0 |
| Glomeromycota (sample) | 16 | 0 | 0 | 1 | 12 | 3 |
| Kickxellomycota (sample) | 15 | 0 | 0 | 0 | 13 | 2 |
| Zoopagomycota (sample) | 8 | 0 | 0 | 0 | 3 | 5 |
| Entomophthoromycota (sample) | 7 | 0 | 0 | 0 | 5 | 2 |
| Basidiobolomycota (sample) | 1 | 0 | 0 | 0 | 1 | 0 |

The three positive chytrids are *Cladochytrium replicatum* (3 loci) and two *Nowakowskiella* genomes (1 locus each). All 5 known loci were recovered.

**Missed gellins do occur elsewhere.** All 5 Mortierellomycotina genomes that had no annotated gellin contain gellin-like sequence: 4 have an array and *Podila clonocystis* has possible fragments. The method therefore can find genes that annotation missed.

## Method

- **Genomes.** All 105 focal genomes, plus one genome per genus (highest BUSCO, then N50) for the other groups, plus all 5 Mortierellomycotina without an annotated gellin. BFD splits the older, broad Zoopagomycota into four phyla; all four are sampled.
- **Assemblies.** Raw NCBI files, not the BFD cleaned files.
- **Queries, round 1.** *Mucor* `F750FE6D_010098`, *Phycomyces* `F888095F_003152`, corrected *C. replicatum* `F3B19FD7_013580`, *Nowakowskiella* `F8CE6C00_006403` and `F58B3FB2_008053`. TBLASTN 2.17.0+, E ≤ 1e-3, fixed `-dbsize 5e7`, `-seg yes`.
- **Queries, round 2** (focal genomes and *Linderina*). *C. replicatum* `_002675` and `_011026`, *E. parvispora* `F8E71BEC_003075`, seven ORFs of the unannotated *E. parvispora* array, and *Linderina* `F43C8248_006593`.
- **Profile cross-check.** Six-frame ORFs ≥ 30 aa searched with the *Mucor* Gll profile and a new profile built from 678 domains of 87 gellins (`profiles/GllWide.hmm`); i-E ≤ 1e-3 at fixed `-Z 1e6`.
- **Loci.** Hits on one strand with gaps ≤ 10 kb. An array has ≥ 3 Gll domains and scores higher for Gll than for Pfam ricin-B.
- **Calls.** Absence is supported if BUSCO complete + fragmented ≥ 80 %. Otherwise, or with no BUSCO value, it is inconclusive.

## Controls

| Control | Result |
|---|---|
| Known chytrid loci, queries from the genome itself excluded | 5 of 5 found. *Mucor*/*Phycomyces* alone: E 1e-9 to 3e-14. Chytrid queries: 3e-36 or lower |
| Reversed queries | 0 hits at E ≤ 1e-3 in 170 genomes; the best was 0.036 |
| Known loci cut into contigs like those of the focal genomes, source genus excluded | TBLASTN found the chytrid loci in 500 of 500 trials |
| Same, array (≥ 3 domains) still on one contig, focal N50 < 5 kb | 79 of 100 trials |

Short contigs alone therefore do not explain the negatives. Missing sequence can, and the cutting test does not model it.

## Weak hits in focal genomes

Eight focal genomes without a gellin have one isolated Gll-type domain. None has an array.

- *Spizellomyces punctatus* and *S.* sp. *palustris* have the strongest (score 63). It lies in annotated proteins of 447 and 452 aa, far shorter than a gellin.
- *Blyttiomyces helicus* has two 2-domain loci, but they score 70–73 for Pfam ricin-B and about 31 for Gll. The best domain in every known array scores at least 62 for Gll and at most 47 for ricin-B. These are ordinary ricin-B domains.
- Round 2 added no array.

## *Cladochytrium tenue*

No query matched at E ≤ 1e-3 and no Gll domain was found. The call is still **inconclusive**: BUSCO complete + fragmented is 69.9 %. This does the `tblastn` that earlier reports listed as open, but it does not settle the question.

## A cause that is not gene prediction: assembly cleaning

*Entomortierella parvispora* `FC41EFBB` has a 10-domain array on `OY752144.1` (2,047,948–2,053,394). BFD has no gene model there because **the whole 3.05-Mb chromosome is absent from the BFD cleaned assembly**. Cleaning removed 5 contigs, 12.5 Mb, 29.8 % of the assembly. The gene aligns over all 8,303 aa of the gellin of another strain (`F8E71BEC_003075`) at 72 % identity, with one frameshift (miniprot).

::: {.callout-important}
## This affects more than gellins

Cleaning removed at least one contig ≥ 100 kb in 6 of the 168 genomes that have a cleaned file: *Siphonaria* sp. JEL0065 (90 % of the assembly removed), *E. parvispora* (30 %), *Irineochytrium annulatum* (13 %), *Entrophospora* sp. SA101 (11 %), *Glomus cerebriforme* (9 %) and *Allomyces macrogynus* (4 %). I did not find out why; some removals may be correct (contaminants or duplicates). Any "gene absent" result from BFD proteomes of these genomes needs a check against the raw assembly. Only these 170 genomes were compared. Table: `clean_vs_raw.tsv`.
:::

The other Mortierellomycotina cases look like assembly breaks: every array or fragment lies within 1 kb of a contig end, and some are on short contigs that cleaning removed.

## Negative results

- *Linderina pennispora* `F43C8248_006593`, the one proposed divergent member, was **not** found by the round 1 queries or the Gll profiles. It has no detectable Gll domain, so it may not be a gellin. If it is one, this search misses that kind.
- No array was found in the sampled Glomeromycota, Kickxellomycota, Zoopagomycota, Entomophthoromycota or Basidiobolomycota. Many Glomeromycota have loci with 1–2 domains. *Dentiscutata erythropus* is listed as possible fragments because 5 domains lie near contig ends.

## What would change this

- Better assemblies, or a search of the raw reads, for the 25 inconclusive genomes. *C. tenue* comes first, because its genus has a gellin.
- An intron-rich gellin could be split below detection. The *E. parvispora* alignment has about 30 introns and all 10 domains were still found, so this is not a general failure.

## Not done here

- No search of sequencing reads.
- No new gene models were made for the missed loci, and no BFD table was changed.
- Not every genome of the added groups was searched, only the sample.
- BUSCO was not recomputed on the raw assemblies.

## Reproduce

Run inside an 8-CPU job. `D` is this folder.

| Step | Script | Output |
|---|---|---|
| Select genomes | `bin/01_select_targets.sh $D` | `targets.tsv` |
| Search, about 11 min | `bin/03_run_all.sh $D` (calls `02_search_genome.sh`) | `hits/` (43 MB, not in git) |
| Call loci | `bin/04_call_loci.py $D` | `loci.tsv` |
| Cutting test | `bin/05_fragment_test.py $D` | `fragment_test.tsv` |
| Round 2 | `bin/06_round2.sh $D` | `round2/` (not in git) |
| Call genomes | `bin/07_calls.py $D` | `genome_calls.tsv` |
| Raw vs cleaned | `bin/08_clean_vs_raw.py $D` | `clean_vs_raw.tsv` |
