# Terpene synthase clusters across the BFD fungi: questions, data and a plan

Status: plan, revised 2026-12-02 after the Opus review of §8b (see §8c). Original draft 2026-12-01 is kept as `PLAN_2026-12-01_before_review.md`.
Labels: MEASURED (I counted it from a file), REPORTED (from a source I read or searched, not checked in full), PROPOSED (a plan item, not tested), UNVERIFIED (I did not check it).

## 0. Scope

A terpene region is an antiSMASH region whose product list contains the exact token `terpene`. Products are `;`-separated. Products such as `terpene-precursor` do not count. This definition is used in every count in this plan (see §8c, point 1).

This plan covers:

1. What the lite antiSMASH run (v5 snapshot) says about terpene clusters.
2. The questions about enzyme evolution, structure, a sequence model and metabolomics matching.
3. What the literature says and what is missing.
4. A staged plan with decision gates and test outcomes.

It does not claim any compound is made. A `known` call means a MIBiG resemblance, not a confirmed product.

## 1. What the data shows now

Source: `EBC_share/antismash_v5_20261127/` (frozen v5 snapshot). Script: `scripts/v5_terpene_counts.py`. Output: `results/v5_terpene_counts.txt`.

| Quantity | Value | Status |
|---|---|---|
| Regions in v5 | 840,295 | MEASURED |
| Regions whose product list contains `terpene` (exact token) | 262,413 (31.2%) | MEASURED |
| Regions whose product is exactly `terpene` | 231,255 | MEASURED |
| Terpene regions on a contig edge | 92,675 (35.3%) | MEASURED |
| Genomes with at least one terpene region | 24,126 of 24,345 with a result | MEASURED |
| Terpene regions per terpene genome: median, mean, max | 8, 10.9, 130 | MEASURED |
| Terpene regions by MIBiG status: none / known / weak | 190,077 / 43,160 / 29,176 | MEASURED |
| Share of regions that are terpene, Basidiomycota | 57.8% (46,950 of 81,264) | MEASURED |
| Share of regions that are terpene, Ascomycota | 28.4% (211,755 of 746,610) | MEASURED |
| Share of regions that are terpene, Mucoromycota | 40.1% (1,700 of 4,239) | MEASURED |
| Terpene regions, Microsporidia | 0 of 183 | MEASURED |
| MIBiG hit rows on terpene regions | 117,962, of which 84,930 are MIBiG class `terpene` | MEASURED |
| Distinct MIBiG `terpene` entries hit | 74 | MEASURED |

Top MIBiG terpene entries by hit-row count (hit rows, not genomes): clavaric acid (BGC0001248.3, 19,535), squalestatin S1 (BGC0001839.3, 11,205), (+)-δ-cadinol (BGC0002708.2, 3,786), T-2 toxin (BGC0001278.4, 3,040), PR-toxin (BGC0000667.3, 2,771), koraiol (BGC0001642.3, 2,741).

Caveats that limit these numbers:

- **Rule-based calls.** antiSMASH calls `terpene` from its rules. I have not checked that each region holds a terpene synthase (TPS) domain. The lite run dropped per-gene Pfam, so the export cannot show this.
- **Region counts, not cluster counts.** One real cluster can split across contigs. 35% of terpene regions sit on a contig edge.
- **Hit rows, not compounds.** One MIBiG entry is the best hit for many regions across many genomes. Counts of hit rows for one entry say nothing about how many genomes make it.
- **Status depends on entry size.** 65% of regions with similarity 75 or higher rest on one-protein MIBiG entries (REPORT.md §5). Use `evidence_class` before counting "known" terpenes.
- **Yeast and Microsporidia are under-called.** MIBiG holds mostly filamentous-fungus clusters (REPORT.md §8).
- **Genetic code.** 1,164 genomes use table 12 (CUG = Ser). All 1,164 are class Pichiomycetes, order Serinales (MEASURED, `genomes_v5.tsv.gz`). 1,143 of them have terpene regions (3,012 regions in total). antiSMASH translates them with table 1. A 10-genome pilot found no change in region calls (§8a D1). The other genomes are not checked.

## 2. Questions, grouped

### Q1. Diversity and number

- Q1a. How many distinct terpene cluster architectures exist? Define an architecture by the set of gene families in the region (TPS, prenyltransferase, P450, transporter, transcription factor), not by antiSMASH label.
- Q1b. How many terpene regions per genome, and how does that vary by phylum, class and lifestyle? Control for genome size and contig count (REPORT.md §3 shows wall time follows contig count; region count may also).
- Q1c. How many regions are real, complete clusters? A region needs a TPS gene, and it should not sit on a contig edge.
- Q1d. Which terpene regions have no MIBiG match at all (`none`, 72% of terpene regions)? These may be new architectures or missed calls. This is the most interesting group for the question "what is new".

### Q2. Enzyme evolution

- Q2a. Which TPS families are present? Split by fold and motif: class I (DDXXD and NSE/DTE motifs), class II (DxDD, protonation-initiated), bifunctional class I/II, and chimeric enzymes with a fused prenyltransferase.
- Q2b. Did chimeric TPS-prenyltransferase enzymes arise once or several times? Phylogeny of the TPS domain and the prenyltransferase domain separately, then compare topologies.
- Q2c. Is there evidence of horizontal transfer or gene-family expansion? Compare TPS trees with the species tree (duplication/transfer reconciliation).
- Q2d. Do TPS clades track product classes in MIBiG? Test whether clades group by MIBiG `mibig_class` or by compound.

### Q3. Structure

- Q3a. For each terpene gene, does a solved structure or a close model exist? Check PDB (structure search) and AlphaFold DB (by UniProt accession, once mapped).
- Q3b. Which genes can be folded here? Use a structure predictor on the subset that has no database model. The subset size and runtime are not measured yet.
- Q3c. Does a predicted fold have the metal-binding motifs? A model with no motif (for example FlvF in REPORTED literature) is a repurposed enzyme, not a TPS. Structure is needed to tell these apart.

### Q4. A transformer for the "language of terpenes"

Two different models answer two different questions. Keep them apart.

- Model A, protein level: a pretrained protein language model turns each TPS sequence into an embedding. Use this to cluster TPS sequences and to predict product class. Train no new base model at first.
- Model B, cluster level: a sequence model reads a region as tokens (gene family, strand, order, gap). Use this to ask whether region grammar predicts product class. This is the only option that tests "language" in the cluster sense.

Open question: is Model B needed? A plain gene-family-count baseline may already match it. Measure the baseline first.

### Q5. Link to the metabolomics corpus (quant_v6 and the EBC work)

- Q5a. Which terpene product classes can LC-MS even see? Many terpenes ionize poorly or fragment to common ions. Check the instrument and method in the quant metadata before any matching. (UNVERIFIED: I have not checked the instrument types across the usable groups in quant_v6.)
- Q5b. Can a terpene-class feature be matched to a genome-side cluster? The EBC gate asks for a cluster matched to a compound in 2 or more species. The gate still failed in the 2026-11 check for the BGC set REPORT.md §7 covers (EBC count: 3 name-matched pairs, 1 known, none in 2 or more species). PROPOSED: terpenes are unlikely to pass it without class-level matching, but this is not tested.
- Q5c. Does a metabolite class (not one compound) predict a cluster family? Use class-level labels (for example sesquiterpene skeleton) and a phylogeny-controlled test.

Corpus facts for this plan use quant_v6 only (D4). From `/bigdata/stajichlab/shared/projects/BFD/EBC-KT/QUANT_V6_PARQUET_SCHEMA.md` (REPORTED by the EBC build notes, 2026-11-25): 13,183 groups with features (919 million features); 8,826 groups with accepted formulas; 8,250 groups with library hits. v6 feature IDs are not v5 feature IDs. The index is on the EBC host (`/home/user/quant_v6_index/`), so its MS/MS fraction and top-1 library-hit rate are not measured here. Ask the EBC agent for them before any claim about detectability. The quant_v5 figures (16.2% MS/MS, 0.64% library hits) are not used in this plan.

## 2b. Model: comparing terpene evolution across Kingdom Fungi (PROPOSED, 2026-12-02)

**Why a new trait is needed.** Presence of any terpene region is not informative across the kingdom. Measured in v5 (exact token), the share of genomes with at least one terpene region is 87% or more in most classes with 100 or more genomes, and 100% in some (Ustilaginomycetes, Agaricomycetes 98%). Microsporidia have none (0 of 167). So "has a terpene region" does not separate clades. The comparison must use counts and TPS-type genes.

**Unit and trait.**
- Unit: the genome (24,606 genomes in the v5 export; 7,594 species; 1,699 genera).
- Trait A: count of TPS-type Pfam genes per genome (Terpene_syn_C_2 and Terpene_synth_C). Count separately the SQHop_cyclase domains (squalene-hopene and oxidosqualene cyclases), which are primary metabolism and are not TPS. Caveat: as of 2026-12-03 (after the BFD remerge), 254 v5 genomes have no rows in BFD `gene_info`, so Trait A is undercounted for them (§8d item 2; the earlier 977 figure is superseded). Restrict Trait A to genomes that have BFD Pfam rows, or use Trait B for all genomes.
- Trait B: count of exact-token terpene regions per genome (antiSMASH view; circular with the rules, use as a second check).
- Trait C: architecture per region, using the domain set (§4 Stage 1), counted per species after rarefaction.
- Trait D (for a subset): presence of a TPS gene in a tree tip. Gain and loss events come from this, not from region counts.

**Normalization.** Counts depend on contig count and gene count. Use an offset (log contig count, or log gene count from `gene_info`). Report raw and offset-adjusted values side by side.

**Observation model (PROPOSED).** Counts per genome follow a negative binomial model:
- log(mean) = class effect + offset + species random effect (grouped by species so near-identical strains do not inflate significance).
- Phylogeny enters as a second random effect, for the tree subset only.
- Fit the same model with class labels shuffled within clades (phylogeny-matched null) to get a null distribution for each class contrast.

**Phylogenetic gain and loss (reuse, do not rebuild).** The pathway census already has a tree-aware gain and loss framework in `analysis/pathway_census/bin/` (`gainloss_lib.R`, `gainloss_null_lib.R`, `run_gainloss.R`) and a tree of about 1,600 tips (`results/gainloss/tree.noMicrosporidia.nwk`, MEASURED as present). Apply it with the TPS-gene trait (Trait D). Compare gain and loss rates between clades. Check the tip coverage of this tree against the 24,606 genomes before any claim (UNVERIFIED).

**Sampling bias.** Species sampling is uneven. For example, *S. cerevisiae* has 1,322 genomes and *Candidozyma auris* 1,257 (MEASURED). Use one genome per species, or weight by species, for every cross-clade comparison. Report both.

**Code-12 clades.** Pichiomycetes use CUG = Ser (1,164 genomes). Their TPS counts can be biased by the antiSMASH table-1 setting. The pilot found no region change (§8a D1). Keep Pichiomycetes as a sensitivity check: run the model with and without them.

**Tests (PROPOSED; thresholds set before the run).**
- K1. TPS-gene count per genome differs by class after the offset and species grouping. Null: phylogeny-matched shuffle.
- K2. Gain rate of TPS genes differs between Basidiomycota and Ascomycota on the tree subset. Null: the pathway census tree-aware null.
- K3. Architecture frequencies differ by class after one-genome-per-species rarefaction.
- Gate: no cross-clade claim without the offset, the species grouping, and the null. Report negative results in full.

**Open for this model.** The tree tip coverage; the 6% of biosynthetic genes with no BFD protein row (§8c point 5); the motif check of the 395 terpene-specific Pfam candidates outside terpene regions (§8d item 3; the pre-remerge set was 655); and whether Trait A (Pfam) is circular with antiSMASH rules (§7).

## 3. What the literature says (REPORTED, from search snippets; not checked in full text)

- Fungal chimeric TPS with a C-terminal prenyltransferase and an N-terminal class I domain occur only in Dikarya in a systematic genome search. The phylogeny suggests several origins (PNAS per the search snippet, PMID 34257153; year and journal not checked).
- Some fungal TPS genes look bacterial and may come from horizontal transfer. A 2019 Scientific Reports paper names the group BTPSL (bacterial terpene synthase-like) (doi 10.1038/s41598-019-45532-1).
- Isoprenyl diphosphate synthases in *Melampsora* spp. give putative TPS-like genes. The 2020 Scientific Reports paper argues TPS evolved several times from prenyl synthases (doi 10.1038/s41598-020-71219-z).
- Structures: trichodiene synthase (*Fusarium sporotrichioides*, class I) and aristolochene synthase (*Aspergillus terreus*, PMID 17261032, 2.2 Å, class I fold, tetramer, metal bound in one subunit). Copu9 (*Coniophora puteana*) is the first Basidiomycota class I sesquiterpene synthase structure in the search results. FlvF (*A. flavus*) has the class I fold without the canonical motifs.
- Machine learning: TpsGPT (arXiv 2512.08772, NeurIPS 2025 workshop) fine-tunes ProtGPT2 on about 79k TPS sequences to generate candidates. Its training size differs between arXiv v1 and v2. A bioRxiv preprint (10.1101/2024.01.29.577750) uses structure plus a protein language model to predict TPS activity and substrate. Both are preprints. Neither was tested on BFD.

- Heterologous expression at scale: Yuan et al., Nature Catalysis 2022, doi 10.1038/s41929-022-00762-x (Deng Z, Liu T and colleagues). Abstract read only (via Paperpile metadata, 2026-12-11). The publisher page needs a login, and Paperpile has no PDF for it (crawl status ACCESS_RESTRICTED). The abstract reports an automated, high-throughput biofoundry workflow with *Aspergillus oryzae* as the host. It refactored 39 fungal terpenoid BGCs into 208 engineered strains and obtained 185 distinct terpenoids. It names the sesterterpenoid mangicol J from an anti-inflammatory screen, and an optimized mevalonate pathway in the host. See §3b for how this could map onto the BFD work.

What I did not find: a genome-wide survey of fungal class I/class II bifunctional enzymes in one pass; a dataset that links fungal TPS sequences to measured products with structures; any published use of a cluster-level language model on fungal regions. These are gaps to check with a targeted search before a claim of novelty.

**State of the field (REPORTED and PROPOSED, not MEASURED):** fungal TPS structures are few, mostly class I and mostly from ascomycetes. Most fungal product assignments come from heterologous expression of single genes. Cluster-level evidence (a region plus its product) is rare. That rarity is the main limit on any learned model.

### 3b. Yuan et al. 2022 as a product-verified set for BFD (PROPOSED, 2026-12-11)

**Basis and limit.** Only the abstract was read. The abstract does not give the 39 BGC identifiers, source species, TPS types, or accessions. Every mapping below is PROPOSED and depends on the paper's supplementary tables, which I have not seen. I do not know whether they list protein or genomic accessions.

Why it matters here: REPORT.md §7 lists "a product-verified TPS seed set" as the first thing needed. The current seeds are EC-annotated UniProt entries, and the seed-derived motif rule holds in only 58 of 124 well-covered seeds. A set of 39 BGCs with measured products would address that gap, if the supplement gives sequences.

| Link | What to do | What a result would mean | What it would not show |
|---|---|---|---|
| L1. Seeds (Q2a, REPORT §2.3) | Pull the TPS proteins of the 39 BGCs. Re-run the motif rule and the DDxx[DE] check on them. | Sensitivity of the rule on product-verified fungal TPS, replacing the EC-annotated 58/124 | Sensitivity on TPS types the 39 BGCs do not cover. The type mix is unknown to me. |
| L2. Leads (REPORT §2.5, §3) | Add the 39 TPS to the focused tree (`scripts/tps_focused_phylogeny.py`). Record patristic distance from each of the 5 leads to the nearest of them. | A lead within a small distance of a product-verified TPS gets a product hypothesis for assay. The 0.31 lead (F9AA3594) is the first to test. | Product identity. Three leads are 2.4 to 3.8 substitutions per site from any seed, so a near neighbour is unlikely for them. |
| L3. BGC architecture (Q1a, Q1d) | Take each of the 39 clusters' gene-family set (TPS, prenyltransferase, P450, others). Search the 262,413 terpene regions for the same set. | How many BFD regions share an architecture with a cluster of known products | That the BFD region makes the same compound. Same architecture is not same product. |
| L4. Clade-to-product (Q2d) | Group the 185 products by skeleton class. Test whether TPS clades track product class. | A direct test of Q2d with measured products, in place of MIBiG labels | Anything outside the 39 clusters. n is small, so state intervals. |
| L5. Metabolomics (Q5c) | Use the 185 products as class labels for the EBC feature work. | Class-level labels backed by expression data | A compound match. Mass alone is never a match (project rule). |

Checks before any of this:

1. Obtain the paper through institutional access. Read the supplement for BGC and TPS identifiers and the host species of each cluster.
2. Check whether the source genomes are in BFD. A cluster from a species absent from BFD cannot be looked up by genome. It can still be searched by sequence.
3. Check redundancy with MIBiG (the 74 `terpene` entries hit so far). Overlap would mean the set adds fewer new labels than 39.
4. *A. oryzae* expression can give products that differ from the native host. State this wherever a product is attached to a BFD gene.

Not done: none of L1 to L5 has been run.

## 4. Plan

Each stage has an input, a method, a test, and a gate. Stop at a failed gate and report, do not move on.

### Stage 0. Lock the inputs (no new compute)

- Build a TPS gene table from the v5 regions: one row per terpene gene, with region key, genome, taxonomy, MIBiG status, evidence class, contig-edge flag, and BFD protein ID.
- Map each region to its gene IDs using `bgc_cluster_gene.parquet`.
- Genetic code: the 10-genome pilot is done and passed (§8a D1). The other table-12 genomes with terpene regions (1,133 genomes) are not checked. Flag them in the table; re-run only if a larger check fails.
- Output: `results/tps_gene_table.tsv.zst` (compressed, per project rule).
- Gate: row count equals the sum of gene IDs per terpene region. Fail on mismatch.

### Stage 1. Architecture census (answers Q1)

- Annotate Pfam on terpene-region proteins only (the cloci pilot already has Pfam output for one Aspergillaceae set; reuse where it covers). BFD `pfam.parquet` already covers 93.8% of the biosynthetic genes in terpene regions (§8a D2); the census uses it.
- Define architectures by domain set. Count distinct architectures and their frequency by phylum.
- Test: does the architecture count per genome track contig count after a regression? If yes, Q1b uses a corrected count.
- Gate: the Pfam coverage is at least 95% of terpene genes. Current coverage is 93.8% of biosynthetic genes (a narrower denominator than "terpene genes"), which is below the gate. Report the gap by gene kind (core 90.8%, additional 95.6%) and check the 6% before Stage 1 (§8c, point 2).

### Stage 2. TPS family and motif classification (answers Q2a)

- Align TPS domains. Score the class I motifs (DDXXD, NSE/DTE) and class II motif (DxDD).
- Report counts by class and by phylum. Report genes with no motif as a separate group.
- Test (PROPOSED threshold; the basis for 90% is not yet stated): the motif call agrees with the antiSMASH label for at least 90% of regions where both exist. Report the disagreements by hand.

### Stage 3. Trees and evolution (answers Q2b–Q2d)

- Build a TPS domain tree and a prenyltransferase tree per chimeric architecture.
- Compare the two trees. Discordance is evidence for fusion events.
- Reconcile TPS trees with the species tree to count duplications and transfers. The tool choice is open (UNVERIFIED which tools are installed on HPCC).
- Test (Dikarya claim): chimeric architectures occur only in Dikarya in BFD. Compare with the literature finding. A non-Dikarya chimera is a result to check, not a result to report.
- Gate: tree support and alignment quality reported per clade. Clades with low support are not interpreted.

### Stage 4. Structure coverage (answers Q3)

- Coverage pass: for each TPS protein, look for a UniProt accession (via the BFD protein sequences) and then an AlphaFold DB model. Count hits. The mapping rate is not measured. Most BFD gene models are BFD's own predictions, so expect a low rate. Measure it on a sample first.
- Structural search, in this order (see §8c, point 6):
  1. Sequence search of each TPS protein against PDB SEQRES (MMseqs2 or BLAST). Cheap, and it does not need a structure.
  2. For proteins with no hit, fold a capped subset with ESMFold (weights at `/srv/projects/db/esm/esmfold2_weights`), or derive 3Di with Foldseek ProstT5 mode (UNVERIFIED that the ProstT5 weights are installed).
  3. Foldseek search of those structures against the PDB database (`/srv/projects/db/foldseek/pdb`). Foldseek is installed as module `foldseek/10-941cd33` (CPU) and `foldseek/10-941cd33-gpu` (MEASURED).
  4. Do not use the `afproteome` database for the "close model" question unless it holds fungal TPS. It is the AlphaFold model-organism set and is UNVERIFIED for this use.
- Folding pass: fold only the proteins that have no AlphaFold model and a high-scoring TPS domain. Use the structure predictor that the lab has tested (ESMFold or AF3; check which is installed; the `ProteinStructureTools` home is planned, not built, per memory).
- Test: for each folded model, check the motif geometry (the metal-binding residues within a set distance). Report the fraction that pass.
- Gate: the folding pass covers a stated subset with a stated runtime. Do not extrapolate to all genes without measuring.

### Stage 5. Sequence models (answers Q4)

- Baseline first: a gene-family-count or Pfam-profile classifier of product class. Target: the compound class from MIBiG entries (§8c, point 3), not the antiSMASH product or subtype. Features: Pfam counts only. `functions` (antiSMASH rule labels) is an ablation, reported separately.
- Cross-validation (see §8c, point 5): group by genus as the main estimate. Report species grouping beside it. Keep one genome per species, or down-weight genomes, so that a few large species do not dominate the score. Also group by MIBiG reference entry for the label-based test, so that test regions point to entries unseen in training.
- Model A: embeddings from a pretrained protein language model. Compare clustering and classification against the baseline using the same split.
- Model B (only if Model A is not enough): a small transformer over region tokens. Compare with the same baseline.
- Test: the model must beat the baseline on a held-out species set by a margin fixed before the run. Set the margin before training. Report the baseline score even when a model wins. The margin is not yet set (PROPOSED: set it in the Stage 5 run record).
- Gate: if no model beats the baseline, say so and do not present the model as learned grammar.

### Stage 6. Metabolomics link (answers Q5)

- Stage 6a: list the instrument and method for each usable quant_v6 group (D4). Report what fraction could see small terpenes. Count only; no matching yet.
- Stage 6b: define terpene product classes from MIBiG compound structures (for example by carbon count and skeleton class). Build a feature list from quant_v6 with class labels, using the blocklist of contaminants first.
- Stage 6c: species-level test. For each class, count species with a terpene cluster family and with a feature of that class. Compare with a phylogeny-matched null (shuffle class labels within clades).
- Test: enrichment beyond the null, with a fixed threshold. Report negative results in full.
- Gate: no compound-level claims. Class-level only. Mass alone is never a match (project rule, EBC agreement).

## 5. Testable outcomes (summary)

| ID | Claim to test | Pass means | Stage |
|---|---|---|---|
| T1 | Terpene region count per genome is not explained by contig count | Regression residual variance explained by taxonomy | 1 |
| T2 | Most `none` terpene regions carry a TPS domain | At least 80% have a TPS motif call (PROPOSED threshold; basis not yet stated) | 2 |
| T3 | Chimeric TPS-prenyltransferase genes occur only in Dikarya | No chimera outside Dikarya in BFD (claim from search snippets) | 3 |
| T4 | TPS fusion topology is discordant with the species tree | Significant tree discordance | 3 |
| T5 | Known-status clusters have higher structural match than none | Odds ratio above 1 with a confidence interval. Known status depends on the gene being characterized, so this test is weak (§8c, point 3) | 4 |
| T6 | Model A beats the family-count baseline on held-out species | Margin set before training | 5 |
| T7 | Terpene classes show enrichment against a phylogeny-matched null | Enrichment above the null at the fixed threshold | 6 |

Each test needs its data, the denominator, and the null, written before the run.

## 6. Dataset and compute needs

| Need | Have it | Source |
|---|---|---|
| v5 regions, genes, MIBiG hits | yes | `EBC_share/antismash_v5_20261127/` |
| Protein sequences for BFD genes | yes (BFD seqdb; check the path in the BFD layout memory) | BFD |
| Pfam per terpene gene | yes for biosynthetic genes (93.8%); `analysis/cloci_gene_clusters` pilot is older | BFD `tables/pfam.parquet` |
| Genetic code per genome | yes | `genomes_v5.tsv.gz` (column `transl_table`, BFD's recorded code) |
| AlphaFold DB and PDB lookups | PDB Foldseek database present (`/srv/projects/db/foldseek/pdb`); AlphaFold copy `afproteome` present, fit not checked | `/srv/projects/db/foldseek` |
| Structure predictor and PDB search tool on HPCC | Foldseek modules present; ESMFold weights present at `/srv/projects/db/esm/esmfold2_weights`; ProstT5 weights not checked | HPCC modules and `/srv/projects/db` |
| Tree tools, reconciliation tool | not checked | to do |
| Protein language model weights | not checked | to do |
| quant_v6 corpus and metadata | index on the EBC host; read via the EBC agent (D4) | `EBC-KT/QUANT_V6_PARQUET_SCHEMA.md` |
| Instrument and method per quant group | not checked | to do |

Compute classes: Stage 1–3 are CPU jobs. Stage 4 folding and Stage 5 embeddings need GPU; the GPU queue limits are not checked here.

## 7. Risks and limits

- Circularity: antiSMASH rules define `terpene`, so a model trained on those labels learns the rules. Use TPS motifs and structure as the check. The Pfam domains may also encode the same rules (for example, Terpene_syn_C_2 may be one of the antiSMASH rule profiles). This is UNVERIFIED: I have not checked the antiSMASH 8.0.4 rule files against the Pfam list.
- Phylogenetic confounding: strains of one species share clusters. Every test uses grouped splits and phylogeny-matched nulls.
- Detectability: many terpenes are not seen by LC-MS. A negative metabolomics result may mean "not detectable", not "absent".
- Preprints: the ML literature here is recent and not peer-reviewed in the sources I found.
- Scale: 262k terpene regions is far larger than any curated TPS set. Labels for most of them do not exist.
- Sample size: the code-12 pilot covers 10 genomes (§8a D1). It rules out large per-genome effects only.

## 8. Points for Opus to check

Answered in §8c. The original six questions are §8b.

## 8a. Decisions

**D1. Genetic code 12 (CUG = Ser). Test before any rerun. Status: pilot done and passed (2026-12-02).**

- Fact (MEASURED): 1,164 genomes use table 12 in BFD (`genomes_v5.tsv.gz`, `transl_table` = 12). All 1,164 are class Pichiomycetes, order Serinales. 1,143 of them have terpene regions (exact token): 3,012 terpene regions in total. (The earlier figure of 5,186 used the substring match `LIKE '%terpene%'`. It is retired.)
- Fact (REPORTED, REPORT.md §4.4): one genome (*D. hansenii*, no MIBiG hits) had 65.9% of CDS translated differently. Its region calls did not change. Adding `;transl_table=12` to the CDS lines of the GFF3 fixed the translations. antiSMASH 8.0.4 translates with table 1 and has no option for table 12.
- Effect on Pfam: none. The BFD protein sequences already use table 12. BFD Pfam rows are the right input.
- Pilot (done): 10 genomes (`pilot_genomes.tsv`), not 20 (user decision, 2026-12-01). Run with `scripts/run_cug_pilot.sbatch`, same flags as v5 (no `--cb-general`), plus `transl_table=12` on the CDS lines. Jobs 32621588 to 32621597, all COMPLETED with exit 0.
- Result (MEASURED, `scripts/compare_cug_pilot_v5.py`, output `cug_pilot/compare/`):
  - Regions: 77 of 77 match v5 on record, coordinates, product list and contig-edge flag.
  - Genes: 1,172 of 1,172 match on gene ID and gene kind. Subtype labels (`functions`) match for all of them.
  - MIBiG hits: 25 of 25 match. The pilot writes the top 3 hits per region, so the v5 side is capped at antiSMASH rank 3 for the comparison (the v5 export keeps up to 5).
  - Translation check: the 4 biosynthetic proteins of F8541374 in the pilot output are identical to the BFD protein (table 12). This is a small check. It shows the pilot translation is the table-12 protein, not table 1.
- Gate result: passed. No genome shows a difference in region calls, product lists, subtype labels or MIBiG hits. Per the gate, the other 1,133 table-12 genomes with terpene regions are not rerun.
- Limit: 10 genomes. With 0 changes in 10, the 95% upper bound on the per-genome change rate is 26%. With 20 genomes it would be 14%. This sample does not rule out a rare change. If that matters, the owner decides whether to run a larger check.
- Cost (MEASURED, pilot timings `cug_pilot/results/timings.tsv`): wall time 69 to 877 s per genome. Median 176 s, mean 244 s. The 877 s genome (F0004BF1) has 1,920 records and only 4.6 s of antiSMASH module time, so contig count drives its wall time. A full rerun of 1,143 genomes would take about 77 wall-hours, or about 620 CPU-hours at 8 CPUs. This cost is not incurred, because the gate passed. The earlier D1 range (60 to 170 CPU-hours) was too low. The measured mean gives about 620 CPU-hours (§8c, point 2).
- Reference timings: `analysis/bgc_subset/summary/timings.tsv` covers 36 runs of filamentous Ascomycota with `--cb-general`. It is not the right reference for Pichiomycetes (§8c).

**D2. Pfam and synthetase picking: no antiSMASH rerun.**

- Definition: terpene region = product list contains the exact token `terpene` (§0). Recounted 2026-12-02 (`scripts/terpene_gene_pfam_join.sql`, output `results/terpene_gene_pfam_join.txt`). The earlier substring output is kept as `results/terpene_gene_pfam_join.substring_LIKE_v1.txt`.
- Fact (MEASURED 2026-12-08, exact token, antiSMASH store 8.0.4; `scripts/store_subtype_and_gap_check.py`, `scripts/store_terpene_biosynthetic_genes.py`): 262,443 terpene regions in the store. 3,046,326 distinct genes lie in terpene regions. Of 886,918 biosynthetic genes (kind `biosynthetic` or `biosynthetic-additional`), 860,281 (97.0%) have a BFD Pfam row and 26,637 (3.0%) have a protein row but no Pfam row. Genomes with at least one gene lacking a Pfam row: 10,980.
  - SUPERSEDED (v5 snapshot, 2026-12-02 and 2026-12-03): 262,413 regions; 3,046,110 gene rows; 886,872 biosynthetic genes; 831,794 (93.8%) with a Pfam row (pre-remerge); 860,235 (97.0%) with a Pfam row after the remerge. The v5 figures are kept here for the record.
- Fact (MEASURED 2026-12-02, v5 snapshot, pre-remerge; SUPERSEDED for counts, not recomputed on the store): join rate by gene kind, `biosynthetic` (core) 303,989 of 334,805 (90.8%); `biosynthetic-additional` 527,805 of 552,067 (95.6%). Not recomputed on the store by gene kind.
- Fact (MEASURED, Pfam hits in those genes, exact token): Terpene_syn_C_2 103,989 genes; SQHop_cyclase_C 33,439; SQHop_cyclase_N 32,823; polyprenyl_synt 28,902; Terpene_synth_C 13,100; Prenyltrans 9,727; Trp_DMAT 3,203; Lycopene_cycl 805.
- Fact (MEASURED 2026-12-08, exact token, store; `results/store_subtype_counts.tsv`): antiSMASH subtype labels on the 886,918 biosynthetic genes: T1TS 138,680; T2TS 58,126; phytoene_synt 42,080; PT_phytoene_like 39,479; PT_FPPS_like 29,267; TS_UbiA 23,690; TS_Pyr4 18,363; Lycopene_cycl_fung 10,676; T1TS_KS 6,104; Lycopene_cycl 4. Compared with the v5 snapshot, these change by +2 (T1TS), +11 (T2TS), +23 (phytoene_synt), +23 (PT_phytoene_like) and +3 (Lycopene_cycl_fung); the other labels are unchanged.
  - SUPERSEDED (v5 snapshot, `results/subtype_counts_exact.txt`): T1TS 138,678; T2TS 58,115; phytoene_synt 42,057; PT_phytoene_like 39,456; PT_FPPS_like 29,267; TS_UbiA 23,690; TS_Pyr4 18,363; Lycopene_cycl_fung 10,673; T1TS_KS 6,104; Lycopene_cycl 4, on 886,872 genes. The v1 (substring) count for PT_FPPS_like was 90,334. Of the genes in substring-only regions, 60,530 carry PT_FPPS_like (MEASURED). So the change comes from precursor-only regions, which the exact token excludes.
- Caveat: a Pfam hit is a domain hit. It is not a terpene synthase call. Treat Terpene_syn_C_2 and polyprenyl_synt as candidates until motif checks in Stage 2.
- Decision: use the BFD Pfam table and the existing subtype labels. Rerun antiSMASH only if a later check requires it. The D1 pilot did not.

**D3. Baseline first.** Stage 5's family-count classifier is the first model. It uses only D2 inputs. Model A and Model B wait for its score.

**D4. Metabolomics uses quant_v6, not v5.** Summaries and any EBC request use the v6 index (`EBC-KT/QUANT_V6_PARQUET_SCHEMA.md`). The v6 index is on the EBC host, so the EBC agent runs those queries. Questions go to the EBC agent through the collab channel only after the data steps in §4 are done, and only as counts and small tables (project rule). The quant_v5 figures in §2 are context only.

**D5. Questions for Opus.** Answered in §8c. The questions are in §8b.

## 8b. Brief for Opus review

The six questions below were sent to Opus on 2026-12-02. The answers are in §8c.

1. Is the D1 pilot size (10 genomes) enough to show that CUG does not change terpene calls, given about 1,143 genomes with terpene regions? State the detection limit.
2. Is a 93.8% Pfam join rate on biosynthetic genes enough to build the family-count baseline, or should the 6% without Pfam be checked for a systematic cause (contig edge, gene model, or phase)?
3. Is `functions` (antiSMASH subtype) a fair baseline feature, or is it circular with the product label we want to predict? Propose a split that avoids this.
4. Compare the cost estimates in D1 with the timing data in `analysis/bgc_subset/summary/timings.tsv`. Are the bundle sizes right?
5. For the family-count baseline, which grouping for cross-validation (genome, species, genus) gives an honest estimate without leaking near-identical strains?
6. Is Foldseek the right first structure step, and what is the minimum database it needs on HPCC?

## 8c. Opus review of §8b (2026-12-02) and what changed

The review was run as a subagent on the Opus model with the plan and the data files as its brief. It read the files and made no edits. Its claims were checked against the files before any change was made. Two of its claims were wrong and are corrected below (point 2 median; the `v5_genes.tsv` header-only claim, which was true of an earlier file and is not true now).

**1. Two definitions of "terpene region" (fixed).** `v5_terpene_counts.py` used the exact token. The join SQL used `LIKE '%terpene%'`. The two gave 262,413 and 321,601 regions. The plan now uses the exact token everywhere (§0). The join was rerun (D2). The table-12 figure changed from 5,186 to 3,012 regions (1,143 genomes).

**2. D1 cost unit error (fixed).** The old estimate gave wall time as CPU time. The pilot median is 176 s (the review gave 188 s; the file says 176 s). A full rerun would be about 77 wall-hours, or about 620 CPU-hours at 8 CPUs. The rerun is not planned because the gate passed. The pilot size is 10, not 20.

**3. Circularity and the target label (plan changed, not yet run).** The plan now says: the baseline target is the MIBiG compound class, not the antiSMASH label. Features are Pfam counts only. `functions` is an ablation. Splits are grouped by MIBiG entry (§4 Stage 5). Open: whether the Pfam list also encodes antiSMASH rules is UNVERIFIED (§7). Only 74 distinct MIBiG terpene entries are hit (§1), so expect few positives per class. The review also says T5 is weak, because known status depends on the gene being characterized. T5 is marked as weak in §5.

**4. Pilot sample and detection limit (answered).** The pilot passed on all 10 genomes (§8a D1). The detection limit is 26% per genome at 95% confidence (n = 10), or 14% (n = 20). The review says the pilot is not random: all 1,164 table-12 genomes are Pichiomycetes. The review proposes a census of all table-12 genomes instead of a sample. This is an option for the owner, not a plan item yet.

**5. Pfam join rate (answered in part).** The join rate is 93.8% overall, 90.8% for core `biosynthetic` genes, and 95.6% for `biosynthetic-additional`. The systematic-cause check on the 6% (protein-ID mismatch, no Pfam, or a gene model problem) is not done. It is a Stage 1 gate item (§4 Stage 1).

**6. Structure and cross-validation (plan changed).**
- Cross-validation: group by genus as the main estimate. Report species grouping beside it. Keep one genome per species, or down-weight genomes. Add a MIBiG-entry grouping for the label test (§4 Stage 5).
- Foldseek: the plan said "not verified on HPCC". That is wrong. The Foldseek modules and the `pdb`, `afproteome` and `cath` databases are present (MEASURED, §4 Stage 4 and §6). ESMFold weights are present. The first step is now a cheaper sequence search against PDB, then ESMFold or ProstT5 for the subset without a hit, then Foldseek against `pdb`. ProstT5 weights are UNVERIFIED.
- Mapping BFD proteins to UniProt: the review expects a low mapping rate, because most BFD gene models are BFD's own predictions. This is not measured. Measure it on a sample first (§4 Stage 4).

**7. Smaller points (plan changed).**
- The 631 TPS-specific Pfam hits outside terpene regions are mostly SQHop (squalene-hopene cyclase) domains. The Pfam output lists SQHop_cyclase_C with 342 gene hits and SQHop_cyclase_N with 102. Some of these may be oxidosqualene (sterol) cyclases, which belong to primary metabolism. The plan keeps SQHop candidates separate from TPS candidates. This is a judgment, not checked by sequence.
- T2 (80%) and Stage 2 (90%) thresholds have no stated basis. Both are marked PROPOSED.
- T3 rests on a snippet-level claim. It is marked as such in §5.

**Status of the review questions.** Q1 (pilot size): answered, §8a D1. Q2 (Pfam join): answered in part, §8c point 5. Q3 (`functions` circularity): plan changed, not run. Q4 (cost and bundle sizes): corrected, §8a D1. The bundle plan is open: pack jobs by `n_records` from `genomes_v5.tsv.gz`, because wall time follows contig count. Q5 (grouping): plan changed, §4 Stage 5. Q6 (Foldseek): corrected, §4 Stage 4.

**Owner's decisions open after this review:**
- Whether to run a larger genetic-code check (the census option in point 4) or accept the 10-genome pilot.
- Whether to build the systematic-cause check on the 6% without Pfam (point 5) before Stage 1.
- Whether to recount the v1 subtype label counts on the exact token (§8a D2).

## 8d. Open questions: status (2026-12-02, goal run)

1. **Larger code-12 run (done, 2026-12-03).** All 75 bundles completed; 1,123 of 1,123 genomes finished with no failures. Compared with v5 (`cug_full/compare/gate_summary.txt`, `compare_by_genome.tsv`): 5,177 regions, all matched on record, coordinates, product list and contig-edge flag (0 differences); 66,789 genes, all matched on gene ID, gene kind and subtype labels (0 differences); 38 MIBiG hits (top 3 per region), all matched (0 differences). Gate passed for the full set: no genome changes its region calls with code 12, so no rerun is needed. Limits: antiSMASH's translation of the pilot's CDS was checked on 4 proteins only; the comparison is on region and gene calls, not on protein sequences. Run history below kept for the record.
   - Earlier status (2026-12-02): 1,123 table-12 genomes with exact-token terpene regions, in 75 bundles of up to 15 genomes (`cug_full/manifest.tsv`, `cug_full/bundles.tsv`). Submitted as SLURM array 32676263 (tasks 0 to 74, 20 at a time). Status: PENDING with AssocGrpCpuLimit (account CPU cap). Not run: 10 table-12 genomes with terpene regions have no seqdb folder, so they cannot be run (`F002D76B`, `F109B87E`, `F1244869`, `F5BA64D1`, `F6C38A93`, `F8987ACC`, `F98C771D`, `FB43573D`, `FCD5E568`, `FDC55C1F`). Estimate (fit on the 10 pilot runs, MEASURED): wall time about 76 s per genome plus 0.41 s per contig. Sum over the run: about 59 wall-hours, about 470 CPU-hours at 8 CPUs. Largest bundle about 47 min, within the 2 h limit. Compare when done: `scripts/export_v5_subset.sh cug_full/manifest.tsv cug_full/compare`, then `scripts/compare_cug_pilot_v5.py --manifest cug_full/manifest.tsv --results cug_full/results --out cug_full/compare`. Failures go to `cug_full/failed.tsv`.
2. **The 6% without Pfam (answered in part, MEASURED, `results/pfam_gap_check.txt`, run 2026-12-02 before the BFD remerge).** Of 886,872 biosynthetic genes in exact-token terpene regions: 831,794 (93.8%) have a Pfam row; 28,537 (3.2%) have no BFD gene-protein row at all; 26,541 (3.0%) have a protein row but no Pfam hit. Cause of the no-protein group (MEASURED, `scripts/noprotein_genes_check.sql`, pre-remerge): whole genomes were missing from the BFD gene tables. Of the 28,537 genes, only 26 appeared in `gene_info.parquet`. The 28,511 others belonged to 977 genomes that had no rows in `gene_info` at all (example: F1070589, 1,536 v5 region genes). **Updated 2026-12-03 after the BFD remerge (MEASURED, `results/genome_table.tsv`, `build_genome_table.sql`):** the 977 figure is out of date. Of 24,606 genomes in the v5 table, 24,352 have rows in BFD `gene_info` (`has_bfd_genes = true`) and 254 do not. F1070589 now has 13,086 `gene_info` rows. The gap is now 254 genomes, not 977. **Post-remerge gap check (MEASURED 2026-12-03, `results/pfam_gap_check_postremerge_2026-12-03.txt`, `results/noprotein_genes_check_postremerge_2026-12-03.txt`):** of 886,872 biosynthetic genes in terpene regions, 860,235 (97.0%) have a Pfam row and 26,637 (3.0%) have a protein row but no Pfam hit. The no-protein group is now 0 (was 28,537). `pfam.parquet` and `gene_info.parquet` cover the same 24,354 genomes, with no genome in one table and not the other. So the Pfam table did not need a rebuild for genome coverage. The 3% with protein but no Pfam hit is unchanged in size and is not a coverage gap; whether those are true no-hit proteins was not checked. Consequence for the model: the 254 genomes without `gene_info` rows still have no Pfam rows, so Trait A undercounts them. Motif-screen candidates show the same gap: 26 candidate genes have no matching proteome header (§8d item 3). The preliminary class fit (`scripts/kingdom_nb_class_fit.py`, `results/kingdom_nb_class_fit_PRELIMINARY.txt`) uses only the 24,352 genomes with `gene_info` rows.
3. **Outside-region TPS candidates (updated 2026-12-03, after the BFD remerge; MEASURED, exact token).** Rerun of `scripts/pfam_vs_antismash_terpene.sql` on the current `pfam.parquet`: 395 terpene-specific Pfam genes sit outside terpene regions, in 364 genomes. The pre-remerge set was 655 genes in 428 genomes (kept as `results/tps_candidates_outside_terpene_regions_pre_remerge_2026-12-02.tsv`). Of the 655, 375 are in the new set, 280 dropped out, and 20 are new. Of the 135 pre-remerge motif candidates, 67 no longer carry the Pfam name they were listed under, and 24 have no Pfam row now. 14 of the current candidate genes are in genomes with zero v5 regions.
   - Regex screen (`scripts/tps_candidate_motif_check.py`, `results/tps_candidate_motifs.tsv`, PROPOSED regex, not an alignment): 70 class I/II candidates (54 class I, 16 class II), 315 with no motif, 10 with no protein; 10 genomes have no proteome path. The pre-remerge counts (58/33/182 for Terpene_syn-type and 35/9/312 for SQHop-type, and the 91 class I/II hits) are superseded.
   - Profile check (`scripts/tps_hmm_column_check.py`, `results/tps_hmm_column_check.tsv`, MEASURED): Pfam 38.2 from `/srv/projects/db/pfam/current/`, profiles Terpene_syn_C_2 (PF19086) and Terpene_synth_C (PF03936). Each protein is aligned to the profile with hmmalign, and the residues at the motif nodes are read. Control: the profile consensus shows DDIYD and DDTYD at the reported nodes. Six proteins carry the motif at those nodes. Four have a TPS domain with coverage 0.88 to 0.99 (coverage = aligned profile positions / profile length): `F9AA3594_007059` (DDPFD, 0.99), `FE07DE89_001247` (DDDAD, 0.97), `F1A56572_007291` (DDDAD, 0.96), `F030C0CF_010588` (DDTID, 0.88). In all four the motif starts 6 to 9 residues after the domain start. Two are SQHop-type and are not TPS: `FAED2092_002849` (coverage 0.15) and `FB31CF16_005506` (coverage 0.08). `FD4608DA_007363`, a pre-remerge hit, has no Pfam call now and is dropped.
   - Class II (DxDD), checked 2026-12-03 against SQHop_cyclase_C (PF13243), whose consensus has DxDD at node 67 (`DVDD`). The TPS profiles have no DxDD node. Six candidates carry DxDD at node 67: three regex class II (`F3EA82B5_008912` DFDD, `F5D8BF46_010444` DIDD, `FE45FB16_001720` DIDD) and three regex class I (`F06578CB_002574`, `F1A69A01_000127`, `F44DC4E3_000130`, all DNDD). None is a TPS call. The three regex class II hits are SQHop-type, 80 to 188 aa, with SQHop_C coverage 0.22 to 0.43. The three class I hits are 1,173-aa peptidase M16 proteins with a SQHop_C fragment (coverage 0.28), so the DxDD sits inside a peptidase domain. Results: `results/tps_hmm_column_check.tsv`.
   - Correction (MEASURED 2026-12-08): the antiSMASH store (8.0.4, 2026-11-24 to 2026-12-02) has runs for FE07DE89 and F1A56572. Both TPS genes lie inside `terpene` regions. They are removed from the outside-region set. Rebuilt set: 382 genes in 355 genomes (`scripts/tps_candidates_store.py`; `scripts/ebc068_gene_calls_store.py` for the 034 table, 61 gene rows change region category). The earlier caveat below is superseded. Old text: (MEASURED 2026-12-03): `FE07DE89_001247` (*Paracoccidioides lutzii* Pb01) and `F1A56572_007291` (*P. brasiliensis* Pb18) are in BFD but not in the v5 snapshot, so they have no antiSMASH result. Their in_no_region status means "no antiSMASH run", not "antiSMASH found no region". Four candidate genes in two genomes are in this position. The other two leads (*Grosmannia penicillata*, *Pyricularia oryzae*) are in genomes with v5 results.
   - Class I without a profile motif: 45 (the 48 in the earlier draft included 3 DxDD peptidase hits, which are counted under class II above).
   - Seed control (MEASURED 2026-12-03, `refs/seed/fungal_tps_reviewed_ec4232.fasta`): 260 reviewed fungal sequences with EC 4.2.3.* (UniProt, public). Aligned to the profiles with hmmalign; well-covered means profile coverage of at least 0.5. Terpene_syn_C_2: 124 well-covered seeds; DD..D in the sequence for 66; DD..D within 3 residues of node 10 for 41; 58 have no DD..D at all. Terpene_synth_C: 27 well-covered; DD..D within 3 residues of node 50 for 3. Reading: the node rule is specific to its alignment position, but it is not sensitive. Most real fungal cyclases in this set do not show DDxxD at the node, so the 45 class I candidates without a motif are not evidence against TPS identity. Class II: 82 reviewed EC 5.4.99.* seeds; 19 well-covered on SQHop_cyclase_C; 5 carry DxDD at node 67 (squalene-hopene type, e.g. `SHC1_SCHJY`, `EFUA_HORCR`). The rest are lanosterol or oxidosqualene synthases with a different motif.
   - Seed-derived rule (MEASURED 2026-12-03, `scripts/tps_seed_motif_rule.py`, `results/tps_seed_rule_check.tsv`): the seeds were aligned to the Terpene_syn_C_2 profile, and the well-covered ones (124) were used to derive the motif. DD at nodes 10-11 with D or E at node 14 (DDxx[DE]) holds in 58 of 124 seeds (47 D, 11 E). The fixed DDxxD rule holds in 41. Applied to the 54 class I regex candidates, the rule passes six. Five are TPS-domain leads (`F9AA3594_007059` DDPFD, `FE07DE89_001247` DDDAD, `F1A56572_007291` DDDAD, `F030C0CF_010588` DDTID, and new `F761510C_008657` DDAVE, coverage 0.82). The sixth, `FAED2092_002849` (DDDVD), is SQHop-type with coverage 0.15 and is dropped. `F761510C_008657` is in *Dothideomycetes* sp. NU332, which has no v5 antiSMASH result, so its region status carries the same caveat as the two *Paracoccidioides* genes.
   - The seed set has no product data and is not a sequence-complete TPS alignment. Terpene_synth_C has too few well-covered seeds (27, with 3 at node 50) to derive a rule. Class I candidates that fail the rule (48) are not shown to be non-TPS; the seed set is not sensitive enough to say.
   - Still open: product-verified seeds, if EBC or the literature supply them; and an update of the lead list to EBC (message 033 lists four leads; the current list is five, with the sixth dropped).
   - Seed cleanup and focused phylogeny (MEASURED 2026-12-05). The EC 4.2.3 seed download held 69 non-terpene class I entries (pentafunctional AROM, chorismate synthase, threonine synthase, CBF5, RIB2) and 8 non-terpene class II entries. All were removed (`refs/phylo/removed_nonterpene_seeds.tsv`). Class I seeds: 260 to 191. Class II seeds: 82 to 74. The 124 well-covered class I seeds are unchanged, because all 69 removed seeds have coverage below 0.5. The seed rule (58 of 124, DDxx[DE]) and the seed logo are unchanged. Tree: 335 sequences (70 candidates, 191 class I seeds, 74 class II seeds), MAFFT `--auto`, IQ-TREE 2.2.2.6 with `Q.pfam+R6` fixed and 1,000 ultrafast bootstraps (job 32745928, 1 h 4 min). Earlier run with ModelFinder used 11.7 h on model selection and timed out before the bootstraps, so the fixed model was used. Nearest reviewed seed to each lead (patristic distance, substitutions per site; support at the joining branch): F9AA3594 to S0ECT9 "Terpene cyclase 4" (0.31, 100%); FE07DE89 to P9WER0 "Terpene cyclase braA" (2.39, 100%); F1A56572 to P9WER0 (2.40, 100%); F030C0CF to Q2U0K2 "Sesquiterpene cyclase hepA" (2.72, 100%); F761510C to A0A0A2JP58 "(+)-bicyclogermacrene synthase TS4" (3.84, 48%). The two *Paracoccidioides* leads are each other's nearest tips (0.014, 100%). F761510C's nearest tip is class II candidate F4EFA2BF (0.25, 100%), which conflicts with its class I motif call. Results: `results/phylo/tps_focused.treefile`, `results/phylo/lead_placement.tsv`. Written up in REPORT §2.5. Scripts: `scripts/tps_focused_phylogeny.py`, `scripts/tps_lead_placement.py`, `refs/phylo/run_tps_focused_phylogeny.sbatch`.
   - Motif position fix (2026-12-05). F030C0CF_010588 has a stop symbol (`*`) at residue 58. hmmalign drops it, so every later profile-to-residue index was one too low. The motif is DDTID at residues 82 to 86, not 81 to 85. `scripts/tps_hmm_column_check.py` now writes `*` as `X`. Only F030C0CF and FE4FB096_011397 contain `*`. Motif letters, the seed rule and the candidate calls did not change. The old outputs are in `results/pre_star_fix_2026-12-05/`.
   - Structure of the five leads (MEASURED 2026-12-05; REPORT §2.6). Boltz-2 with the ColabFold MSA server, five samples per lead, job 32712576. Top-sample confidence 0.78 to 0.94. Motif Cα distances and carboxylate-oxygen distances from `scripts/boltz_motif_geometry.py`. Foldseek (job 32748517) of each top model against PDB and AFDB proteome. Best qTM to experimental structure: F9AA3594 0.96 (8h6u, BCBOT2 class I sesquiterpene synthase); F1A56572 0.85 and FE07DE89 0.79 (7w5g, trichobrasilenol synthase TaTC6); F030C0CF 0.74 (7w5g); F761510C 0.58 (7ofl), above the usual 0.5 same-fold threshold by only a small margin. The two *Paracoccidioides* leads match AFDB entry AF-C1H4R6 at 99% identity. AlphaFold 3 (job array 32748580, completed 2026-12-05; `scripts/af3_motif_geometry.py`; REPORT §2.6): five samples per lead, same ColabFold MSA as Boltz (not independent). The cores agree between AF3 and Boltz (core Cα RMSD 0.47 to 1.10 Å). The motif Cα distances agree for four leads; F761510C does not (Boltz motif pLDDT 72, AF3 91), so its motif geometry is undetermined. Reference-residue comparison (MEASURED 2026-12-07; REPORT §2.6): Foldseek alignments with positions (job 32790863) map the motif onto the best PDB hit of each model. The Asp residues map to Asp residues in 8h6u and 7w5g, and their distances lie within the range of both lead models. F761510C maps to 4zq8 in AF3 (Asn at node 11), so its motif is not conserved in that reference. Not checked: which reference residues are catalytic.
   - Reply to EBC 068 (sent 2026-12-03, message 034): per-gene and per-species terpene synthase and prenyltransferase calls for all BFD genomes. 429,099 genes in 24,237 genomes. Gene-level table on the HTTPS share (`EBC_share/bfd_hpcc_068/`, SHA256 listed); species summary in the collab repo.
4. **Subtype label recount on the exact token (done).** `scripts/subtype_counts_exact.sql`, `results/subtype_counts_exact.txt`. Only PT_FPPS_like changes (90,334 in v1 to 29,267); the cause is precursor-only regions (60,530 genes; MEASURED). §8a D2 now shows the exact-token counts.
5. **Kingdom-wide comparison model (PROPOSED, §2b).** Written. Its main finding: presence of a terpene region is saturated (87% or more of genomes in most classes), so the comparison uses TPS-gene counts, architectures and gain or loss on the existing pathway-census tree. Open: tree tip coverage against the 24,606 genomes.

## 9. Not done here

- The motif was compared with reference residues from Foldseek hits (§8d item 3). The reference residues were not checked against published catalytic residues, and no metabolomics match was run. A focused sequence tree, Boltz-2 and AlphaFold 3 structures (sharing one MSA), and Foldseek hits on the Boltz models were done (§8d item 3; REPORT §2.5 and §2.6). None is an ortholog test against product-verified TPS.
- The literature section uses search snippets. Full texts were not read.
- No cluster was confirmed as making a compound.
- Counts in §1 are region and hit-row counts from the frozen v5 snapshot. They were not checked against the raw antiSMASH output.
- The subtype label counts in D2 (v1) are not recounted on the exact token.
- The outside-region candidates (395 genes, 2026-12-03 rerun; see §8d item 3) are checked by regex and by Pfam profile for DDxxD (TPS profiles) and DxDD (SQHop_cyclase_C profile). No class II candidate has a TPS-domain DxDD call. Genome status is checked only as the count of genomes with zero v5 regions.
