# Terpene synthase clusters across the BFD fungi: questions, data and a plan

Status: draft plan, 2026-12-01. For review by Opus before any run.
Labels: MEASURED (I counted it from a file), REPORTED (from a source I read or searched, not checked in full), PROPOSED (a plan item, not tested), UNVERIFIED (I did not check it).

## 0. Scope

Terpene clusters are antiSMASH regions whose product list contains `terpene`. This plan covers:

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
| Regions whose product list contains `terpene` | 262,413 (31.2%) | MEASURED |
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
- **Genetic code.** 1,164 genomes use table 12 (CUG = Ser). antiSMASH translates them with table 1. Terpene regions in those genomes are not yet checked for this error.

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

### Q5. Link to the metabolomics corpus (quant_v5 and the EBC work)

- Q5a. Which terpene product classes can LC-MS even see? Many terpenes ionize poorly or fragment to common ions. Check the instrument and method in the quant metadata before any matching. (UNVERIFIED: I have not checked the instrument types across the 9,727 usable groups.)
- Q5b. Can a terpene-class feature be matched to a genome-side cluster? The EBC gate asks for a cluster matched to a compound in 2 or more species. The gate still failed in the 2026-11 check for the BGC set REPORT.md §7 covers (EBC count: 3 name-matched pairs, 1 known, none in 2 or more species). PROPOSED: terpenes are unlikely to pass it without class-level matching, but this is not tested.
- Q5c. Does a metabolite class (not one compound) predict a cluster family? Use class-level labels (for example sesquiterpene skeleton) and a phylogeny-controlled test.

Known limits in the corpus: 16.2% of features have MS/MS, 0.64% have a top-1 library hit, and most top-ranked "compounds" are contaminants (EBC-KT quant_v5 handoff, MEASURED by EBC).

## 3. What the literature says (REPORTED, from search snippets; not checked in full text)

- Fungal chimeric TPS with a C-terminal prenyltransferase and an N-terminal class I domain occur only in Dikarya in a systematic genome search. The phylogeny suggests several origins (PNAS per the search snippet, PMID 34257153; year and journal not checked).
- Some fungal TPS genes look bacterial and may come from horizontal transfer. A 2019 Scientific Reports paper names the group BTPSL (bacterial terpene synthase-like) (doi 10.1038/s41598-019-45532-1).
- Isoprenyl diphosphate synthases in *Melampsora* spp. give putative TPS-like genes. The 2020 Scientific Reports paper argues TPS evolved several times from prenyl synthases (doi 10.1038/s41598-020-71219-z).
- Structures: trichodiene synthase (*Fusarium sporotrichioides*, class I) and aristolochene synthase (*Aspergillus terreus*, PMID 17261032, 2.2 Å, class I fold, tetramer, metal bound in one subunit). Copu9 (*Coniophora puteana*) is the first Basidiomycota class I sesquiterpene synthase structure in the search results. FlvF (*A. flavus*) has the class I fold without the canonical motifs.
- Machine learning: TpsGPT (arXiv 2512.08772, NeurIPS 2025 workshop) fine-tunes ProtGPT2 on about 79k TPS sequences to generate candidates. Its training size differs between arXiv v1 and v2. A bioRxiv preprint (10.1101/2024.01.29.577750) uses structure plus a protein language model to predict TPS activity and substrate. Both are preprints. Neither was tested on BFD.

What I did not find: a genome-wide survey of fungal class I/class II bifunctional enzymes in one pass; a dataset that links fungal TPS sequences to measured products with structures; any published use of a cluster-level language model on fungal regions. These are gaps to check with a targeted search before a claim of novelty.

**State of the field (REPORTED and PROPOSED, not MEASURED):** fungal TPS structures are few, mostly class I and mostly from ascomycetes. Most fungal product assignments come from heterologous expression of single genes. Cluster-level evidence (a region plus its product) is rare. That rarity is the main limit on any learned model.

## 4. Plan

Each stage has an input, a method, a test, and a gate. Stop at a failed gate and report, do not move on.

### Stage 0. Lock the inputs (no new compute)

- Build a TPS gene table from the v5 regions: one row per terpene gene, with region key, genome, taxonomy, MIBiG status, evidence class, contig-edge flag, and BFD protein ID.
- Map each region to its gene IDs using `bgc_cluster_gene.parquet`.
- Check the transl_table=12 genomes among terpene regions. Re-run or flag them.
- Output: `results/tps_gene_table.tsv.zst` (compressed, per project rule).
- Gate: row count equals the sum of gene IDs per terpene region. Fail on mismatch.

### Stage 1. Architecture census (answers Q1)

- Annotate Pfam on terpene-region proteins only (the cloci pilot already has Pfam output for one Aspergillaceae set; reuse where it covers).
- Define architectures by domain set. Count distinct architectures and their frequency by phylum.
- Test: does the architecture count per genome track contig count after a regression? If yes, Q1b uses a corrected count.
- Gate: the Pfam run covers at least 95% of terpene genes. Otherwise report coverage and stop.

### Stage 2. TPS family and motif classification (answers Q2a)

- Align TPS domains. Score the class I motifs (DDXXD, NSE/DTE) and class II motif (DxDD).
- Report counts by class and by phylum. Report genes with no motif as a separate group.
- Test: the motif call agrees with the antiSMASH label for at least 90% of regions where both exist. Report the disagreements by hand.

### Stage 3. Trees and evolution (answers Q2b–Q2d)

- Build a TPS domain tree and a prenyltransferase tree per chimeric architecture.
- Compare the two trees. Discordance is evidence for fusion events.
- Reconcile TPS trees with the species tree to count duplications and transfers. The tool choice is open (UNVERIFIED which tools are installed on HPCC).
- Test (Dikarya claim): chimeric architectures occur only in Dikarya in BFD. Compare with the literature finding. A non-Dikarya chimera is a result to check, not a result to report.
- Gate: tree support and alignment quality reported per clade. Clades with low support are not interpreted.

### Stage 4. Structure coverage (answers Q3)

- Coverage pass: for each TPS protein, look for a UniProt accession (via the BFD protein sequences) and then an AlphaFold DB model. Count hits.
- Structural search: search PDB for each unmatched TPS. The tool (Foldseek or MMseqs2) is not verified on HPCC.
- Folding pass: fold only the proteins that have no AlphaFold model and a high-scoring TPS domain. Use the structure predictor that the lab has tested (ESMFold or AF3; check which is installed; the `ProteinStructureTools` home is planned, not built, per memory).
- Test: for each folded model, check the motif geometry (the metal-binding residues within a set distance). Report the fraction that pass.
- Gate: the folding pass covers a stated subset with a stated runtime. Do not extrapolate to all genes without measuring.

### Stage 5. Sequence models (answers Q4)

- Baseline first: a gene-family-count or Pfam-profile classifier of product class, with cross-validation grouped by genome and by species (so that near-identical strains do not leak across folds).
- Model A: embeddings from a pretrained protein language model. Compare clustering and classification against the baseline using the same split.
- Model B (only if Model A is not enough): a small transformer over region tokens. Compare with the same baseline.
- Test: the model must beat the baseline on a held-out species set by a margin fixed before the run. Set the margin before training. Report the baseline score even when a model wins.
- Gate: if no model beats the baseline, say so and do not present the model as learned grammar.

### Stage 6. Metabolomics link (answers Q5)

- Stage 6a: list the instrument and method for each quant_v5 group that is usable (9,727 groups). Report what fraction could see small terpenes. Count only; no matching yet.
- Stage 6b: define terpene product classes from MIBiG compound structures (for example by carbon count and skeleton class). Build a feature list from quant_v5 with class labels, using the blocklist of contaminants first.
- Stage 6c: species-level test. For each class, count species with a terpene cluster family and with a feature of that class. Compare with a phylogeny-matched null (shuffle class labels within clades).
- Test: enrichment beyond the null, with a fixed threshold. Report negative results in full.
- Gate: no compound-level claims. Class-level only. Mass alone is never a match (project rule, EBC agreement).

## 5. Testable outcomes (summary)

| ID | Claim to test | Pass means | Stage |
|---|---|---|---|
| T1 | Terpene region count per genome is not explained by contig count | Regression residual variance explained by taxonomy | 1 |
| T2 | Most `none` terpene regions carry a TPS domain | At least 80% have a TPS motif call | 2 |
| T3 | Chimeric TPS-prenyltransferase genes occur only in Dikarya | No chimera outside Dikarya in BFD | 3 |
| T4 | TPS fusion topology is discordant with the species tree | Significant tree discordance | 3 |
| T5 | Known-status clusters have higher structural match than none | Odds ratio above 1 with a confidence interval | 4 |
| T6 | Model A beats the family-count baseline on held-out species | Margin set before training | 5 |
| T7 | Terpene classes show enrichment against a phylogeny-matched null | Enrichment above the null at the fixed threshold | 6 |

Each test needs its data, the denominator, and the null, written before the run.

## 6. Dataset and compute needs

| Need | Have it | Source |
|---|---|---|
| v5 regions, genes, MIBiG hits | yes | `EBC_share/antismash_v5_20261127/` |
| Protein sequences for BFD genes | yes (BFD seqdb; check the path in the BFD layout memory) | BFD |
| Pfam per terpene gene | partial | `analysis/cloci_gene_clusters` pilot |
| Genetic code per genome | yes | `genomes_v5.tsv.gz` |
| AlphaFold DB and PDB lookups | not checked | to do |
| Structure predictor and PDB search tool on HPCC | not checked | to do |
| Tree tools, reconciliation tool | not checked | to do |
| Protein language model weights | not checked | to do |
| quant_v5 corpus and metadata | yes (read-only) | `EBC-KT/quant_v5_handoff.md` |
| Instrument and method per quant group | not checked | to do |

Compute classes: Stage 1–3 are CPU jobs. Stage 4 folding and Stage 5 embeddings need GPU; the GPU queue limits are not checked here.

## 7. Risks and limits

- Circularity: antiSMASH rules define `terpene`, so a model trained on those labels learns the rules. Use TPS motifs and structure as the check.
- Phylogenetic confounding: strains of one species share clusters. Every test uses grouped splits and phylogeny-matched nulls.
- Detectability: many terpenes are not seen by LC-MS. A negative metabolomics result may mean "not detectable", not "absent".
- Preprints: the ML literature here is recent and not peer-reviewed in the sources I found.
- Scale: 262k terpene regions is far larger than any curated TPS set. Labels for most of them do not exist.

## 8. Points for Opus to check

1. Is the architecture definition in Q1a stable enough to count, or does it need a motif-level definition first?
2. Is Model B justified at all before the baseline (Stage 5) is run?
3. Are the nulls in Stage 3 and Stage 6c correct for the data's phylogenetic structure?
4. Are the thresholds in T1–T7 fixed in advance, and are they sensible?
5. Is the literature claim about Dikarya-only chimeras (T3) strong enough to test, given it is from search snippets?
6. Which gap in the literature, if real, would matter most to the lab?

## 8a. Decisions (2026-12-01)

**D1. Genetic code 12 (CUG = Ser). Test before any rerun.**
- Fact (MEASURED): 1,164 genomes use table 12. 1,143 of them have terpene regions, with 5,186 terpene regions in total (one-off awk count on 2026-12-01; not yet saved to `results/`).
- Fact (REPORTED, REPORT.md §4.4): one genome (*D. hansenii*, no MIBiG hits) had 65.9% of CDS translated differently. Its region calls did not change. Adding `;transl_table=12` to the CDS lines of the GFF3 fixed the translations.
- Effect on Pfam: none. The BFD protein sequences are already correct (the *D. hansenii* BFD protein has Ser). BFD Pfam rows are the right input.
- Effect on antiSMASH rules: unknown for terpene regions. Test it.
- Pilot: rerun 20 table-12 genomes that have terpene regions, with the GFF fix, and compare region calls and terpene subtypes with v5. Use the same flags as v5.
- Gate: if all 20 match on region coordinates, product list and subtype, do not rerun the rest. If any differ, rerun all 1,143 genomes that have terpene regions and replace their rows.
- Cost estimate (PROPOSED, not measured): with `--cb-general` removed, a genome took about 1.8 to 6.9 times less than the 965 s median in REPORT.md §3. That gives roughly 3 to 9 minutes per genome. For 20 genomes, about 2 to 3 CPU-hours at 8 CPUs. For 1,143 genomes, about 60 to 170 CPU-hours, bundled into jobs of about 1 to 1.5 hours (project rule). Check against the pilot timings before committing.

**D2. Pfam and synthetase picking: no antiSMASH rerun.**
- Fact (MEASURED, `results/terpene_gene_pfam_join.txt`): the v5 export already holds the genes of each terpene region (`bgc_cluster_gene.parquet`, 3.7 million gene rows). Of 1,028,077 biosynthetic genes in terpene regions, 966,155 (94%) have BFD Pfam rows.
- Fact (MEASURED): antiSMASH subtype labels are already in `functions`. Counts of biosynthetic-gene labels: T1TS 138,678; PT_FPPS_like 90,334; T2TS 58,115; phytoene_synt 42,057; PT_phytoene_like 39,456; TS_UbiA 23,690; TS_Pyr4 18,363; Lycopene_cycl_fung 10,673; T1TS_KS 6,104.
- Fact (MEASURED): Pfam domain hits in those genes include Terpene_syn_C_2 (103,995 genes), polyprenyl_synt (86,868), SQHop_cyclase_N/C (about 33,000 each), Terpene_synth_C (13,110), Prenyltrans (9,727), Trp_DMAT (3,656).
- Caveat: a Pfam hit is a domain hit. It is not a terpene synthase call. Treat Terpene_syn_C_2 and polyprenyl_synt as candidates until motif checks in Stage 2.
- Decision: use the BFD Pfam table and the existing subtype labels. Rerun antiSMASH only for D1 if the pilot says so.

**D3. Baseline first.** Stage 5's family-count classifier is the first model. It uses only D2 inputs. Model A and Model B wait for its score.

**D4. Metabolomics uses quant_v6, not v5.** Summaries and any EBC request use the v6 index (`EBC-KT/QUANT_V6_PARQUET_SCHEMA.md`). The v6 index is on the EBC host, so the EBC agent runs those queries. Questions go to the EBC agent through the collab channel only after the data steps in §4 are done, and only as counts and small tables (project rule).

**D5. Questions for Opus.** These are not yet answered. They go to Opus with the plan (§8b).

## 8b. Brief for Opus review

1. Is the D1 pilot size (20 genomes) enough to show that CUG does not change terpene calls, given about 1,143 genomes with terpene regions? State the detection limit.
2. Is a 94% Pfam join rate on biosynthetic genes enough to build the family-count baseline, or should the 6% without Pfam be checked for a systematic cause (contig edge, gene model, or phase)?
3. Is `functions` (antiSMASH subtype) a fair baseline feature, or is it circular with the product label we want to predict? Propose a split that avoids this.
4. Compare the cost estimates in D1 with the timing data in `analysis/bgc_subset/summary/timings.tsv`. Are the bundle sizes right?
5. For the family-count baseline, which grouping for cross-validation (genome, species, genus) gives an honest estimate without leaking near-identical strains?
6. Is Foldseek the right first structure step, and what is the minimum database it needs on HPCC?

## 9. Not done here

- No tree, no folding, no model, no metabolomics match was run.
- The literature section uses search snippets. Full texts were not read.
- No cluster was confirmed as making a compound.
- Counts in §1 are region and hit-row counts from the frozen v5 snapshot. They were not checked against the raw antiSMASH output.
