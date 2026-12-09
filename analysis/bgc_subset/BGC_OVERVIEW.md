# Biosynthetic gene clusters in the BFD genomes: overview

**What the project does with biosynthetic gene clusters (BGCs), how the pieces fit, and where to read each.**

2026-11-30. Working analyses; nothing is bench-tested. A region is a stretch of a genome that antiSMASH calls a candidate cluster. **A match to a MIBiG entry means similar genes; it does not show that the cluster is intact or that its compound is made.** The reports below are linked in the order of the workflow.

## 1. Why the project has a BGC section
Fungal secondary metabolism is encoded by clusters of genes. The BFD collection (24,606 fungal genomes in the sample sheet) lets us ask how many clusters there are, which resemble characterised ones, and how widely each type is shared across species. A second use came from the EBC collaboration, which holds an untargeted-metabolomics corpus and asks whether a genome-side cluster can be matched to a compound seen across strains. The work below serves both.

## 2. The workflow and its reports
| Step | What | Report |
|---|---|---|
| 1. Detect clusters | antiSMASH 8.0.4 in a "lite" form (no general ClusterBlast, no Pfam annotation) on each genome; five small tables kept per genome | [antiSMASH on the BFD genomes](https://dgf.fungalgenomes.org/reports/antismash_lite/index.html) |
| 2. Check the lite choice | same regions and MIBiG hits with and without the expensive flag on 40 genomes; contig filtering, top-5 hits, genetic code tested | same page, section 4 |
| 3. Snapshot v5 | 24,345 genomes, 840,295 regions merged into parquet tables | same page, section 6 |
| 4. Read the hits | evidence class that separates multigene calls from one-protein matches; tie-break between equal hits | same page, section 5 |
| 5. Describe the regions | how many sit on a contig edge; what the 596,180 regions without a MIBiG hit look like by taxon, product type and size | [Contig-edge and unannotated regions](https://dgf.fungalgenomes.org/reports/antismash_regions/index.html) |
| 6. Group regions into families | BiG-SCAPE 2.0.3 families of the regions of 67 panel genomes and of 125 *A. niger* genomes at four cut-offs | [Gene-cluster families of the 67 panel genomes](https://dgf.fungalgenomes.org/reports/antismash_gcf/index.html) |
| 7. Find seed regions the MIBiG hits miss | protein search of 16 reference clusters in the 67 panel genomes, with five controls that already work through MIBiG hits, then the anchors across all of BFD and a chain test of three clusters in 901 genomes | [Protein search of the validated clusters](https://dgf.fungalgenomes.org/reports/antismash_validated/index.html) |
| 8. Measure how widely clusters are shared | shared and single-species MIBiG matches and core-protein families across 24,345 genomes, rarefaction by order, and sharing against taxonomic rank (no tree), UpSet plots among orders and among genera inside four orders, and a plain-word glossary of the four identity types | [Shared and unique clusters](https://dgf.fungalgenomes.org/reports/antismash_sharing/index.html) |

## 3. Key numbers and where they come from
- **39.0% of the v5 regions** lie on a contig edge, and **70.9%** have no MIBiG hit (84.1% of those have one core gene): see the regions page.
- Dropping `--cb-general` saved 1.8x to 6.9x on seven genomes, and 40 genomes gave identical regions and MIBiG tables with and without it: see the antiSMASH page, sections 4.1 and 4.1a.
- **65% of regions at similarity 75 or higher** rest on a MIBiG entry of fewer than 3 proteins, which is why the evidence class exists: see the antiSMASH page, section 5.
- **The protein search recovers every MIBiG-seed genome of its five controls**; of the ten pairs without a seed, none reaches the cluster class for griseofulvin, notoamide or mycophenolic acid: see the validated-cluster page.
- **75 to 81% of the BiG-SCAPE families** of the 67-genome set are singletons, against 33 to 35% in the 125-genome *A. niger* set: see the families page.
- **62% of 21,532 core-protein families occur in one species unit, but they hold only 5.2% of the regions**; sharing falls from a median Jaccard of 0.15 within a genus to 0.05 within an order and 0 between phyla: in four orders, 74% to 88% of the enzyme families seen in 8 species per genus occur in one genus only; see the sharing page.

## 4. Data and code
- Per-genome tables and the v5 snapshot: HPCC `Fungi_BFD_runs/results/function/antismash/` and `results/antismash_merged/20261127/`. A copy for the EBC collaboration is on the password-protected HTTPS share (credentials are not in any repository).
- Code: [`analysis/bgc_subset/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/bgc_subset) in the repository; the working notes with every test table are in `FINDINGS.md` there.
- The BFD Nextflow module that runs antiSMASH is in the separate `Fungi_BFD` repository and was changed by other sessions; it is not described here.

## 5. Limits that apply to every page in this section
- The v5 run was done by other sessions; these pages count its tables and give no run cost for it.
- Region counts depend on assembly quality: 39.0% of regions touch a contig edge, and the share ranges from 17% to over 80% by taxon.
- "No MIBiG hit" is not "novel": MIBiG covers few clusters of most fungal clades.
- Families from 67 genomes of many genera are mostly singletons; a singleton here can have relatives elsewhere in BFD.

## 6. What is not done
- Distance above genus for shared clusters (needs a tree), ANI species units, families over the whole v5 snapshot with BiG-SCAPE, a sequence-level measure of how unique a region is, and a protein-family census of the unannotated enzymes (proposed, not run).
- Any bench confirmation of a cluster-to-compound link.
