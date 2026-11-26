---
title: "IDEA: clustering PKS and NRPS families across BFD, with antiSMASH, CLOCI and MIBiG"
subtitle: "Diversity of folds, domains and modular architectures; a design note for a future analysis (not a result)"
date: 2026-11-26
---

::: {.callout-important}
## Status and limits

- This is an IDEA note. Nothing here was run. No PKS or NRPS result is claimed.
- Labels: MEASURED is something I read from a file or tool result in this session and name. REPORTED is taken from a named document without re-counting. PROPOSED is a design choice. UNVERIFIED is not checked.
- **Data availability is UNVERIFIED.** A collaboration message (`EBC-KT/collab/to-ebc/2026-11-23-bfd-hpcc-master-019-...md`) says antiSMASH 8.0.4 was running on all ~24,000 BFD genomes and that BGC tables would arrive about 2026-11-24 (REPORTED). A listing of `Fungi_BFD/tables/` on 2026-11-26 shows no BGC or antiSMASH table (MEASURED: `ls`). I did not check where the run output sits. Check this first.
- The CLOCI workspace (`analysis/cloci_gene_clusters/`) holds a pilot manifest and an agent brief. I did not check whether it has results (`analysis/cloci_gene_clusters/README.md` says "Scaffolding complete; Pilot manifest generated", REPORTED).
- The MIBiG release, its fungal subset size and how its entries map to enzyme classes were not checked. Every count of MIBiG content below is UNVERIFIED and left out.
- The one paper named by the owner is read from its PubMed abstract only (section 5). No full text was read.
:::

## 1. Question

How diverse are fungal PKS and NRPS megasynthases across the 23,376 BFD genomes in three respects?

1. **Family and fold:** which enzyme-class families (for example non-reducing, partially reducing and highly reducing PKS; hybrid PKS-NRPS; NRPS and NRPS-like; type III PKS) occur, and how are they distributed over taxa?
2. **Domain content:** which catalytic and tailoring domains do they carry (KS, AT, DH, MT, ER, KR, ACP, SAT, TE or R, C, A, T, E, and so on)?
3. **Modular architecture:** which ordered domain combinations occur, and how many distinct architectures per family?

Later use: compare the composition of these families with the pigment pathways, ROS, metal and DNA repair sets, and with taxonomy. The census design (steps, HMMs, placement, gain and loss) already exists for pigments and the three new topics. This note asks whether the same design fits megasynthases, or whether a different unit is needed.

## 2. Why the census steps do not fit these enzymes as they are

- **A megasynthase is not one domain.** The melanin work already cut PKS references to a domain (the KS domain tree for `thn_synthase`, `hexaketide_pks`, `heptaketide_pks`) and the metal work cut NRPS references to the adenylation (A) domain. A KS or A domain tree says which KS or A domain a protein carries. It does not say which architecture the whole protein has. Both views are needed.
- **The unit can be a domain, a protein or a cluster.** A KS tree has one leaf per KS domain (a PKS can carry one, an NRPS none). An NRPS has several A domains per protein. A cluster has several megasynthases. Each unit answers a different question (section 4).
- **The melanin PKS tree is a warning.** The joint tree at identity 0.8 gave a heptaketide target that includes the Alb1/AlbA/wA clade, with "sampling not yet adequate" and NNI-only support (`2026-11-24-melanin-myco-pks-placement.md`, Update 2026-11-25). A kingdom-wide KS tree needs a stated sampling plan and an outgroup rule before it is read as a classification. The PKS outgroup is still an open owner item.

## 3. Data sources

| Source | What it gives | State |
|---|---|---|
| antiSMASH 8.0.4 on BFD genomes | Regions, core biosynthetic genes, per-gene domain annotation (including NRPS/PKS domain order), MIBiG known-cluster similarity | Run reported as in progress on 2026-11-23 (REPORTED); location of output UNVERIFIED |
| antiSMASH pilot tables | `regions_with_mibig.tsv.gz`, 1,351 regions in 23 genomes, with MIBiG hits | In `EBC-KT/collab/to-ebc/2026-11-22-bfd-hpcc-master-010-...` (REPORTED) |
| CLOCI gene clusters | Function-agnostic clusters from unexpected shared synteny; finds clusters that antiSMASH misses (Konkel, Kubatko and Slot 2024, NAR 52(16):e75, per `analysis/cloci_gene_clusters/README.md`) | Workspace and pilot manifest only (REPORTED) |
| MIBiG | Curated clusters with known products and core-enzyme class labels | Not yet fetched (UNVERIFIED) |
| BFD `pfam.parquet`, `gene_proteins.parquet`, `gene_info.parquet` | Pfam domain hits and proteins per gene across all genomes | Present in `Fungi_BFD/tables/` (MEASURED: `ls`) |
| Census step HMMs and trees | KS and A-domain references and joint trees from melanin and metal work | On branches `pathway-census-melanin-myco` and `pathway-census-metal` |

## 4. Proposed design

### 4.1 Unit 1: protein architecture (domain strings)

1. From antiSMASH per-gene domain annotation (or from Pfam hits in `pfam.parquet` as a cross-check), write one ordered domain string per core megasynthase, for example `SAT-KS-AT-PT-ACP-ACP-TE`.
2. Define the architecture alphabet and the collapse rules before counting: whether repeated ACPs count as one, whether a domain below a score cutoff is dropped, whether a truncated gene is kept (a flag, not silent).
3. Tabulate architectures per class and per taxon. Report the number of distinct architectures against the number of proteins, and the share of proteins in the top architectures.
4. Cross-check against MIBiG: for every architecture shared with a MIBiG core enzyme, report what MIBiG says (product class), and flag architectures with no MIBiG match as "unlabelled", not "novel".

### 4.2 Unit 2: domain families (fold-level trees)

1. For KS and A domains (and optionally C, AT, KR, DH, ER, TE and R), cut domains from antiSMASH or HMM-defined regions, cluster them (mmseqs2 at several identities, as in step 5), and place representatives on a tree with MIBiG-labelled references.
2. Use MIBiG to label clades by enzyme class and product type, as the census labels steps by reference.
3. State the clade rule in advance (smallest clade of references, or largest side). Do not tune it by looking at one clade.
4. Report fold diversity as the number of clades and their taxonomic spread, with the sampling label and a bootstrap that is stated (standard or NNI).

### 4.3 Unit 3: gene-cluster families

1. Use antiSMASH regions and CLOCI clusters as two independent cluster definitions.
2. Cluster the regions by shared core-enzyme domain architecture and by shared flanking genes (the approach of the type III PKS paper, section 5; BiG-SCAPE-style similarity is the field standard but its use here is PROPOSED and UNVERIFIED).
3. Compare antiSMASH regions against CLOCI clusters where both call the same core gene. Report agreement and disagreement counts. Do not treat either as ground truth.

### 4.4 Joining to the census

- Carry the existing census calls (step presence per genome) as covariates: pigment steps, ROS, metal and DNA repair step calls, taxon, genome quality.
- The analysis of correlations with those pathways is a later stage. This note defines the PKS and NRPS tables that would feed it.

## 5. The type III PKS paper (owner pointer)

According to PubMed, Navarro-Muñoz and Collemare (2019), "Evolutionary Histories of Type III Polyketide Synthases in Fungi", Front Microbiol 10:3018, [DOI](https://doi.org/10.3389/fmicb.2019.03018) (PMID 32038517, PMC6985275). I read the abstract only. The abstract states:

- 522 type III PKSs from 1,193 fungal genomes were analysed by phylogeny and reconciliation.
- The histories show massive gene duplications and losses, which the authors give as the reason for a discontinuous distribution across fungi.
- Horizontal gene transfer from bacteria to fungi, and less often between fungi, was inferred.
- Ancestral duplications gave eight clades. Two clades show ancestral linkage and co-evolution between a type III PKS and a reducing PKS gene.
- Domain occurrence in predicted type III PKS gene clusters shows diverse pathways. Type III PKS genes sit most often next to cytochrome P450, MFS transporter and transcription factor genes, which the authors call ancestral core gene clusters.

Why it is "weak but useful" as an example (my reading, PROPOSED): it uses the three units of section 4 in a small form (a domain-family tree, a gene-cluster neighbourhood analysis, and a reducing PKS co-occurrence). Its scale (1,193 genomes) is about 5% of BFD. Whether its clades can be reproduced on BFD, and how its gene-cluster prediction was made, was not read (UNVERIFIED; full text needed). It is also a starting set of type III PKS references and a checklist of questions: duplication and loss, horizontal transfer, linkage to reducing PKS.

## 6. Risks and open questions

1. **Domain annotation depends on antiSMASH.** A gene split by gene-prediction error shows a false truncated architecture. Flag truncated genes and use the metal-set practice: keep full-length provenance.
2. **MIBiG is biased** toward characterised Ascomycota clusters. Clades without a MIBiG member are unlabelled, not absent from nature.
3. **Sampling and outgroup** are unsolved for PKS (the melanin tree). A kingdom-wide KS tree multiplies the problem.
4. **Cluster definitions disagree.** antiSMASH and CLOCI are built on different logic, so some disagreement is expected. Plan for it.
5. **Scale.** BFD has about 23,376 genomes and a core megasynthase count per genome that could reach hundreds of thousands of domains (UNVERIFIED; no count made). The cost of an all-versus-all search and of a tree needs a pilot.
6. **Type III PKS are small proteins** with one KS-like domain and no ACP. They need their own family definition, not the modular scheme.
7. **Unit choice for gain and loss.** Architectures change by domain gain, loss and fusion. A gain and loss model on presence of a whole architecture hides that. A model on domain presence would not.

## 7. Suggested first steps (not started)

1. Find the antiSMASH output and its table layout. Confirm domain-level annotation is in it. This decides everything else.
2. Pilot on one well-sampled genus with known clusters (for example *Aspergillus*, 416 *A. fumigatus* genomes are reported as being in BFD, REPORTED in message 019) and compare antiSMASH regions with the CLOCI pilot manifest.
3. Fetch the current MIBiG release and write the mapping from MIBiG core-enzyme labels to the class names used in section 1.
4. Define the architecture alphabet and collapse rules, with a test on MIBiG-labelled examples.
5. Review the type III PKS paper's full text and its supplementary clade assignments.
6. Decide the KS-tree outgroup and sampling rule together with the open PKS outgroup question from the melanin work.

## 8. Not done here

- No data was read beyond a directory listing and one PubMed abstract.
- No count of PKS or NRPS genes, domains, architectures or clusters in BFD.
- No MIBiG download or mapping.
- No test of how antiSMASH and CLOCI agree.
- No design review by the owner.
