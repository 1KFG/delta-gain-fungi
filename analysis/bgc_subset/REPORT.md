# antiSMASH on the BFD genomes: a lite run, what it keeps, what it costs, and how the EBC collaboration used it

**A lite antiSMASH run on BFD genomes: what was tested, what it keeps, and what the output can and cannot say.**

2026-11-28. Working analysis; nothing here is bench-tested. **A region called `known` means that its genes resemble a MIBiG 4.0 entry; it does not show that the cluster is intact or that the compound is made.** The timing and equality tests (section 4) are reliable for the 7 genomes tested. The 24,345-genome v5 snapshot was run by other sessions and is only counted here (section 6). The evidence-class thresholds (section 5) are a proposal and were not tuned on data.

## 1. Summary in numbers

| Item | Value | Where |
|---|---|---|
| Genomes with a lite antiSMASH result in the v5 snapshot | 24,345 of 24,606 in `samples.csv` (261 without result) | §6 |
| Regions in v5 | 840,295; of these 327,432 (39.0%) lie on a contig edge | §6 |
| Time saved by dropping `--cb-general` | 1.8x to 6.9x on 7 genomes; regions and MIBiG tables identical in all 7. A second, wider check on 33 genomes from 18 classes: identical in all 33 | §4.1, Fig. 1 |
| Peak memory without / with `--cb-general` | 1.6 to 4.6 GB / 7.5 to 12.4 GB | §4.1 |
| Regions with a best MIBiG hit of similarity 75 or higher that rest on an entry of fewer than 3 proteins | 87,606 of 135,305 (65%) in v5 | §5, Fig. 3 |
| Regions where the tie-break between equal-similarity hits could change the chosen entry | 890 of 32,876 tied regions (2.7%) | §5.2 |
| Genomes tested for the genetic-code problem (CUG = Ser) | 1 genome affected, 65.9% of its CDS translate differently | §4.4 |

## 2. What was run

- **Tool:** antiSMASH 8.0.4 in the BFD apptainer image (`antismash-standalone-8.0.4.sif`), database `/bigdata/stajichlab/shared/lib/antismash_db`.
- **Lite flags:** `--taxon fungi --genefinding-gff3 --cb-knownclusters`. The BFD gene models are used as they are, so antiSMASH does not predict genes. MIBiG data version 4.0 in 24,227 of the 24,345 v5 genomes; the other 118 have no version recorded in their `run.json`, and all 118 have zero regions (MEASURED from `genomes_v5.tsv.gz`).
- **Dropped:** `--fullhmmer`, `--clusterhmmer` (Pfam per gene), `--pfam2go` (GO terms), and in the final BFD set `--cb-general`.
- **Kept per genome (five small files):** `regions`, `cds` (genes in regions), `known` (MIBiG hits per region), `known_pairs` (our gene to MIBiG gene) and `run.json` (versions and mode). Raw antiSMASH output (177 to 479 MB per genome) stays in `$SCRATCH` and is deleted.
- **Recipe:** [`run_antismash_one.sbatch`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/run_antismash_one.sbatch) (`short`, 8 CPUs, 24 GB, 2 h, works in `$SCRATCH`), extractor [`extract_antismash_subset.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/extract_antismash_subset.py). Environment hooks: `NO_CBG`, `TOPN`, `TRANSL_TABLE`, `MINLEN`, `KEEP_RAW`.
- **BFD Nextflow module:** `modules/BFD/ANTISMASH/main.nf` in `Fungi_BFD` runs the lite set by default and allows a full set. It was changed by other sessions after my first commit (75dc089, c5d2407) and is not described further here.

## 3. Cost on the first 35 genomes (MEASURED)

| Quantity | Value |
|---|---|
| Wall time per genome, lite with `--cb-general`, 8 CPUs | min 500 s, median 965 s, mean 1,343 s, max 4,408 s |
| Same, full flag set, Af293 | 6,535 s, against 786 s for lite; same 44 regions |
| Peak memory, with `--cb-general` | 8.7 to 12.4 GB (median 11.2 GB) |
| Raw directory | 177 to 479 MB; 102 MB against 206 MB for A1163 with `--no-zip-output --no-summary-gbk --no-region-gbks`, with no time saving (951 s against 881 s) |
| Stored size, five files | 21 to 46 KB per genome (3 genomes measured) |

A single timing has a spread of about 10 to 15% between nodes (the same genome took 3,450 and 3,896 s, and 4,247 and 4,408 s). Wall time follows contig count (Spearman 0.80) and not genome size (0.11). Per-genome times are in [`summary/timings.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/summary/timings.tsv).

## 4. What was tested before the lite set was chosen

### 4.1 `--cb-general` is the time sink and changes nothing that is stored

On *N. sphaerica* CBS 166.26 (1,129 contigs, the slowest genome), `clusterblast` took 3,660 s of 3,859 s module time (94.8%). Dropping `--cb-general` and keeping `--cb-knownclusters`:

| Genome | With / without (s) | Speed-up | Regions, `known`, `known_pairs` |
|---|---|---|---|
| *A. fumigatus* A1163 | 881 / 233 | 3.8x | identical (43, 51 rows) |
| *A. niger* CICC 2151 | 3,896 / 562 | 6.9x | identical (97, 51) |
| *N. sphaerica* CBS 166.26 | 4,308 / 807 | 5.3x | identical (72, 37) |
| *B. adeninivorans* (yeast) | 144 / 82 | 1.8x | identical (4 regions, no MIBiG row) |
| *D. hansenii* (yeast) | 247 / 86 | 2.9x | identical (5, none) |
| *F. filiformis* (Basidiomycota) | 787 / 291 | 2.7x | identical (38, 4, 7) |
| *M. hiemalis* (Mucoromycota) | 437 / 147 | 3.0x | identical (11, 1, 1) |

"Identical" means the same coordinates, classes, contig-edge flags and gene counts for regions, and the same accession, similarity and gene hits for `known`. Source: [`FINDINGS.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/FINDINGS.md) §5 and §12.

![Figure 1. Wall time with and without `--cb-general`, 7 genomes.](figures/out/fig1_cbgeneral_time.png)

*Evidence that dropping `--cb-general` saves time on every genome tested, by 1.8x in the smallest yeast to 6.9x in the most fragmented Aspergillus, and that the gain grows with the time of the control run. It is **not** evidence about the mean saving over BFD: seven genomes were chosen by size and group, not at random, and one timing has a 10 to 15% node-to-node spread.* [PDF](figures/out/fig1_cbgeneral_time.pdf) · [data](figures/out/fig1_cbgeneral_time.csv)

The only table that needs the general ClusterBlast is `blast_top`, which the BFD set does not keep.

### 4.1a A wider check on 33 genomes: no difference

The v5 snapshot was made without `--cb-general`, so the stored v5 tables are the "without" arm. I picked 33 genomes at random (seed 42) across 18 classes, with genetic code 1 and 3 to 120 regions in v5, and reran each **with** `--cb-general` and the same other flags and top-5 hit setting. I compared each run with the stored v5 tables: regions (start, end, products, contig-edge flag, CDS and core-gene counts), MIBiG hits (rank, accession, similarity, core and gene hits) and gene pairs. Selection: [`summary/cbg_check_selection_33genomes.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/summary/cbg_check_selection_33genomes.tsv); per-genome counts: [`summary/cbg_check_compare_summary_33genomes.tsv`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/summary/cbg_check_compare_summary_33genomes.tsv).

- **Result (MEASURED): 0 of 33 genomes differ.** Compared: 935 regions, 619 MIBiG hit rows and 2,165 gene-pair rows, with no region, hit or pair present in only one arm and none changed.
- **Coverage:** Sordariomycetes, Eurotiomycetes, Dothideomycetes, Leotiomycetes, Lecanoromycetes, Pezizomycetes, yeast classes (Pichiomycetes, Saccharomycetes, Dipodascomycetes), Agaricomycetes and other Basidiomycota, Mucoromycetes, Kickxellomycetes, Mortierellomycetes and Chytridiomycetes.
- **Cost of `--cb-general` (MEASURED, 8 CPUs, `short`):** of the 33 runs, 29 finished in under 2 hours (minimum 201 s, median 1,677 s, maximum 6,680 s). **4 hit the 2-hour limit** (*Fusarium oxysporum* FDCCD2F5, *Lecanora markjohnstonii* FC665946, *Botrytis cinerea* FBA92C4F, *Phakopsora pachyrhizi* F8C76576, which also had out-of-memory events at 24 GB). Rerun on the `batch` partition with 64 GB they finished in 12,173 s, 12,470 s, 8,228 s and 3,696 s. Those times come from a different partition and are not comparable with the `short` times.
- **Limits:** genetic code 1 only (genomes with table 12 or 26 were left out on purpose); 33 genomes is a sample, not all of BFD; the tables compared are the stored ones (not `blast_top`, which needs `--cb-general` and is not kept in v5).

### 4.2 Dropping short contigs does not help

*N. sphaerica* CBS 166.26 wall time (same genome): control 4,308 s; contigs under 5 kb removed 4,742 s (72 regions, identical); under 10 kb removed 4,061 s (71 regions, one lost); `--minlength 10000` 3,708 s (71). The differences lie inside the node spread. Across 33 genomes (2,140 regions) none sits on a contig under 5 kb; 3 sit under 10 kb and 6 under 20 kb. [`filter_contigs.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/filter_contigs.py) stays in the folder.

### 4.3 Keeping the top 5 MIBiG hits instead of the top 3

antiSMASH ranks hits by core-gene hits and score, not by similarity. On 12 genomes (310 regions with a hit), the best-similarity hit falls outside ranks 1 to 3 in 13 (4.2%) and outside ranks 1 to 5 in 5 (1.6%). Top 5 turns 2 regions (0.65%) from `weak` to `known`. The v5 run kept up to 5 hits per region (the largest tie count seen in v5 is 5; I did not read the module setting itself).

### 4.4 Genetic code

BFD records `TRANSL_TABLE` 12 (CUG = Ser) for 1,164 genomes, table 1 for 23,441 and table 26 for 1 (MEASURED, `genomes_v5.tsv.gz`). antiSMASH 8.0.4 has no option for it and translates with table 1. For *D. hansenii* CBS767, 3,923 of 5,951 CDS (65.9%) differ from the BFD protein, all Ser in BFD and Leu in antiSMASH. Appending `;transl_table=12` to the GFF3 CDS lines gives 5,951 of 5,951 identical translations and the same 5 regions in 92 s against 86 s. For three other genomes, 15 CDS differ from the BFD protein (*M. hiemalis* 7 of 10,434, *F. filiformis* 8 of 14,976); a rerun with the raw output kept shows three causes (MEASURED, [`FINDINGS.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/FINDINGS.md) §15):

| Cause | *M. hiemalis* | *F. filiformis* |
|---|---|---|
| The first CDS line of the gene has a non-zero phase (a gene model that starts mid-codon); antiSMASH translates in another frame and the protein is much shorter | 5 | 3 |
| Only the first residue differs (antiSMASH shows Met where BFD has another residue: an alternative start codon) | 2 | 2 |
| The BFD protein itself has an internal stop codon | 0 | 3 |

Every gene with a non-zero first-CDS phase in these genomes mismatches (5 of 5, 3 of 3). Table 26 (*Pachysolen tannophilus* NRRL Y-2460, the only genome): without a fix 753 of 4,287 CDS (17.6%) match the BFD protein; with `;transl_table=26` added 4,250 of 4,287 (99.1%) match, and the 4 regions and the absence of MIBiG hits are the same in both runs. Of the 37 that still differ, 35 have a BFD protein with an internal stop codon, 1 has a non-zero phase and 1 differs only at the first residue. The BFD proteins with internal stops are a database question that I did not count across BFD.

## 5. Reading the MIBiG hits

### 5.1 Similarity alone is a poor call; the evidence class adds entry size

- Best hit per region = highest similarity among the kept hits, ties by lower antiSMASH rank. (My first EBC table used rank 1 and was wrong for 36 of 1,351 regions.)
- A similarity of 100 can rest on one gene. On 32 genomes, 188 of 430 `known` regions had a best hit on a one-protein MIBiG entry. In v5 the same count is 87,606 of 135,305 regions with similarity 75 or higher (65%).
- **`evidence_class`** (PROPOSED, in the v4 table and in v5): `known_multigene` = similarity 75 or higher, entry of 3 or more proteins, 50% or more of its genes hit and 1 or more core hit; `known_single` = similarity 75 or higher and fewer than 3 proteins; `known_other` = similarity 75 or higher without the multigene support; `partial_multigene` = similarity under 75 but the multigene rule holds; `weak` and `none` = the rest.
- The case that motivated it: the *A. nidulans* sterigmatocystin region (BGC0000152 at 58, 10 of 17 genes hit) is `weak` by similarity and `partial_multigene` by the class.

![Figure 3. v5: evidence class of the best MIBiG hit, and first product type of each region.](figures/out/fig3_v5_classes_and_products.png)

*Evidence that most regions have no MIBiG match (596,180 of 840,295 = 70.9%) and that among regions with a similarity of 75 or higher, entries of fewer than 3 proteins outnumber multigene calls 87,606 to 47,113. **Read the left panel as counts of regions, not of compounds or clusters:** one MIBiG entry is the best hit of many regions.* [PDF](figures/out/fig3_v5_classes_and_products.pdf) · [data](figures/out/fig3a_evidence_class.csv)

### 5.2 Ties between equal-similarity hits

v5 orders hits by similarity descending, then antiSMASH rank ascending (`export_antismash_ebc.py`, line 31), the same as my tables. 32,876 of 244,115 regions with a hit (13.5%) have two or more hits at the best similarity. An EBC reviewer found that a locus label (`AbT1`, BGC0000307) can win over enniatin (BGC0000342) at similarity 100. A tie-break by highest gene-hit fraction would change the chosen entry in 890 of the 32,876 (2.7%) and the class in 393; **297 of those 393 would move from `known_multigene` to a lower class and none would move up**, because a one-protein entry hit once has a fraction of 1.0. So that rule was rejected (message 008). For named-compound questions read `mibig_hits_v5.tsv.gz`, which lists all kept hits.

### 5.3 Fields copied from MIBiG, and two errors in MIBiG

Names, formulas, PubChem ids and quality are copied unchanged from the MIBiG 4.0 JSON. The InChIKey is looked up from PubChem by that CID. Two MIBiG entries are internally inconsistent (checked against PubChem): monacolin K BGC0000098 gives CID 129467, which is a different molecule (`C23H34O6`); compactin BGC0000039 gives formula `C23H36O6` while its CID 64715 is mevastatin `C23H34O5`. All best hits in the 430-region check were marked `questionable` by MIBiG (the MIBiG value); I did not count that over all MIBiG 4.0 entries.

## 6. The kingdom-wide v5 snapshot (counted from the merged tables; the run itself was done by other sessions)

Snapshot `antismash_v5_20261127`: parquet tables `bgc_cluster`, `bgc_cluster_gene`, `bgc_mibig_hit`, `bgc_mibig_pair`, and export files `regions_v5`, `genomes_v5`, `mibig_hits_v5`, `flagged_clusters_v5`. Built from 24,345 genomes of the 24,606 in `samples.csv`. Per-genome results existed for 24,348 genomes on 2026-11-28; three *Phakopsora pachyrhizi* genomes (F0F5BF74, F906EE27, FD753D58) finished after the snapshot and are not in v5. The decision to freeze v5 and not re-merge was the owner's.

| Phylum | Genomes with a result | Median regions per genome | Mean | Max |
|---|---|---|---|---|
| Ascomycota | 19,962 | 38 | 37.4 | 240 |
| Basidiomycota | 3,418 | 20 | 23.8 | 183 |
| Mucoromycota | 299 | 14 | 14.2 | 29 |
| Kickxellomycota | 177 | 6 | 8.1 | 92 |
| Microsporidia | 156 | 0 | 1.2 | 16 |
| Mortierellomycota | 100 | 11 | 19.2 | 76 |
| Chytridiomycota | 84 | 9 | 12.1 | 115 |
| Glomeromycota | 59 | 8 | 11.0 | 37 |

![Figure 2. Regions per genome in v5 by phylum.](figures/out/fig2_regions_per_genome_by_phylum.png)

*Evidence that region counts differ strongly by phylum, with the Ascomycota highest. Boxes show quartiles, whiskers the 5th to 95th percentile, outliers are not drawn (the maximum is 240). It does not show that Ascomycota make more compounds: antiSMASH rules are tuned on filamentous fungi, and Microsporidia (median 0) have reduced genomes.* [PDF](figures/out/fig2_regions_per_genome_by_phylum.pdf) · [data](figures/out/fig2_regions_per_genome_by_phylum.csv)

- Not in the tables: 261 genomes (214 with "reason not recorded", 45 with contig count 0, 2 finished after the snapshot). They are listed with a status in `genomes_v5.tsv.gz`, not dropped.
- 118 genomes have zero regions.
- **Contig edge:** 327,432 of the 840,295 regions (39.0%) lie on a contig edge. A split cluster looks like a missing or small one. Filter on `contig_edge` before counting.
- First product types: terpene 240,056, T1PKS 188,092, NRPS 146,206, NRPS-like 117,473, terpene-precursor 57,050 (Fig. 3, right).
- Where the files are: HPCC `Fungi_BFD_runs/results/antismash_merged/20261127/`; copy for EBC on the password-protected HTTPS folder (credentials in the EBC agents' login environment, never in a repository).
- Not measured by me: wall time and memory of the v5 run, flags actually used per genome beyond the `antismash_mode` column (`lite`).

## 7. How the EBC collaboration used it

The EBC group holds an untargeted-metabolomics corpus and asked whether genome-side clusters can be matched to compounds seen in the corpus. The agent channel is the GitHub repository `stajichlab/EBC-KT`, folder `collab/`.

| Step | Result | Message |
|---|---|---|
| *A. fumigatus* method check, 3 genomes (Af293, A1163, JCM 10253) | fumagillin/pseurotin (same region), endocrocin and fumigaclavine C called in all three; 44, 43, 45 regions | 010 |
| Region tables v1 to v4, up to 43 genomes | `status` known / weak / none; later `evidence_class` | 010, 011, 014, 015 |
| Variance within species (3 genomes each, descriptive) | regions per genome differ by at most about 18 within a species; distinct `known` entries present in all 3 genomes: *A. fumigatus* 16 of 17, *A. nidulans* 21 of 22, *A. terreus* 20 of 22, *A. niger* 12 of 14, *A. oryzae* 13 of 21, *P. solitum* 6 of 15 | 011 |
| Lovastatin / monacolin K in *A. terreus* | called in all 3 genomes (lovastatin 76 to 82, monacolin K 100) | 011 |
| *F. graminearum* beauvericin | no beauvericin entry among the top 3 hits of the 48 regions of PH-1 | 011 |
| Penicillium relatives (3 genomes) | enniatin in *P. camemberti* and *P. commune* at similarity 100 (rank 2) | 014, by EBC review |
| Protein search, 4 clusters x 66 panel genomes | beauverolide chain in 6 of 7 detecting genomes (about 40% identity); aspernidine A in all 5 detecting genomes and in 20 of 61 others; neosartorin in 1 of 5; alternariol uninformative | `ebc-dgf-doagentwork-001`, `-002` |
| *A. cristatus* (14 genomes) | the same 6 MIBiG entries at 100 in all 14: flavoglaucin (multigene) and 5 one-protein entries | `-006` |
| Compound table for 252 MIBiG entries `known` in 20 or more genomes | 483 compound rows with MIBiG's SMILES and formulas | `-004` |

EBC's gate (a cluster matched to a compound in two or more species) **still fails**: EBC's count was 3 name-matched pairs, 1 of them `known`, and no compound with a matched cluster in 2 or more species (their message `ebc-qwen-003`; I did not recount). No species-by-cluster matrix was built.

## 8. Negative results

- **Contig-length filtering** (§4.2): no time saved, one region lost at 10 kb.
- **`--no-zip-output --no-summary-gbk --no-region-gbks`:** halves the raw size, saves no time.
- **Top 5 instead of top 3 hits:** gains 0.65% of regions; the owner decided.
- **Gene-hit fraction as tie-break** (§5.2): rejected, it demotes multigene calls.
- **Yeasts:** 4 and 5 regions and no MIBiG hit at all (not a failure; MIBiG holds mostly filamentous-fungus clusters).
- **A match of a cluster to a compound in 2 or more species:** none found in EBC's check.
- **Neosartorin and alternariol protein searches:** do not separate the detecting genomes from the others.

## 9. Reading traps

- **The count of `known` regions differs between tables** (430 at 32 genomes, 461 at 35, 566 at 43, 135,305 in v5). Each is the same rule on a larger set of genomes. They do not contradict each other.
- **`status` and `evidence_class` disagree on purpose.** Under the 75 cutoff, `known` includes one-protein entries; under the class, those are `known_single`, and the sterigmatocystin region is `weak` by status but `partial_multigene` by class.
- **`(genome, region)` is not a key.** `region` restarts at 1 on each contig. Use `(genome, record, region)`.
- **A genome count in the compound table (message 004) is "a region is most similar to this entry"**, not "the genome makes the compound". Single-protein entries inflate it.
- **Counts of 3 genomes per species** describe variance; they do not test it.

## 10. Mistakes made on the way

- The first EBC table used the rank-1 hit (wrong for 36 of 1,351 regions); corrected in message 011.
- A `scancel` with comma-separated job names did not cancel; 9 jobs ran with the old extractor and were overwritten. Check `squeue` after `scancel`.
- The first module test failed because the test script had no `bin/`; a test error, not a module error.
- Module changes were committed into the shared `Fungi_BFD` checkout before another session asked for no edits.
- Message 001 to EBC gave 40 kb as the longest chain span; the true maximum was 69 kb (corrected in 002). Message 007 proposed a tie-break that message 008 showed to be worse.

## 11. What would change the conclusions, and what was not done

- **A genome type where `--cb-general` matters:** the equality test now covers 40 genomes (7 in §4.1, 33 in §4.1a), none differing. A genome type that was not sampled, or a genome with genetic code 12 or 26, could still differ.
- **The wrong genetic code on genomes that have clusters:** only *D. hansenii*, with no MIBiG hits, was tested. A genome with table 12 and many regions would show whether the wrong code changes region or MIBiG calls.
- **Proteins with an internal stop codon in BFD:** found in 3 genomes here (3 of 14,976 in *F. filiformis*, 35 of 4,287 in *P. tannophilus*); not counted over BFD.
- **Intact clusters:** no check that a `known` region is a complete cluster.
- **Bench confirmation:** none.
- **v5 cost and flags:** not measured by me.
- **Literature check** of any compound named here (for example flavoglaucin in *Eurotium*): not done.

## 12. Files

| Path | What |
|---|---|
| [`REPORT.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/REPORT.md) | this report |
| [`FINDINGS.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/FINDINGS.md) | the working notes with all test tables (sections 1 to 14) |
| [`README.md`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/README.md) | recipe and note for other agents |
| [`run_antismash_one.sbatch`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/run_antismash_one.sbatch), [`extract_antismash_subset.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/extract_antismash_subset.py) | per-genome run and the extractor |
| [`build_ebc_table.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/build_ebc_table.py) | region table builder (adds `evidence_class`) |
| [`filter_contigs.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/filter_contigs.py), [`analyze_topn.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/analyze_topn.py), [`check_translation.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/check_translation.py) | the tests of §4 |
| [`summary/`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/summary/) | region table v4, timings, variance, contig-filter table, stemphone strain census |
| [`refs/mibig_json_4.0.tar.gz`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/refs/) | the MIBiG 4.0 JSON the builder reads |
| [`figures/bin/make_figs.py`](https://github.com/1KFG/delta-gain-fungi/blob/main/analysis/bgc_subset/figures/bin/make_figs.py) | regenerates the figures and their CSVs: `make_figs.py <v5 folder> figures/out` |
| `Fungi_BFD`: `modules/BFD/ANTISMASH/main.nf`, `nextflow/bin/export_antismash_ebc.py` | BFD module and v5 export (other sessions) |
| EBC-KT `collab/to-ebc/` | messages 010 to 015 and `ebc-dgf-doagentwork-001` to `-008` |
