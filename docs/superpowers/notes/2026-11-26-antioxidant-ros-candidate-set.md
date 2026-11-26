---
title: "Antioxidant and ROS metabolism: candidate gene set for the pathway census (review packet)"
subtitle: "36 proposed steps, 154 reference proteins, 134 decoy rows. No HMM built, no search run."
date: 2026-11-26
---

::: {.callout-warning}
## What this is, what it is not, and where it stops being reliable

- This is a **candidate step set for the owner's review gate**. It is a working document. Nothing was tested at the bench.
- **No HMM was built and no genome was searched.** Every statement on what a step will detect, on copy number, and on whether tree placement can separate two subfamilies is PROPOSED.
- The set comes from UniProt annotation and from PubMed abstracts. **No full text was read.** The evidence level of a reference is UniProt's own label, not the curator's reading of the paper.
- **The references are narrow.** 142 of 154 reference proteins are Ascomycota. 26 of 36 steps have references from Ascomycota only. Three references are outside Dikarya. A census of 23,000 genomes will test these profiles far outside the lineages that define them.
- The subfamily of each reference (for example L1 or L2 catalase) is the curator's assignment from the gene name and the UniProt description. No tree was made.
- `verified: true` in the YAML is a rule applied by a script. It never means that a person checked the entry.
- Labels: MEASURED = counted from a file or an API response of 2026-11-26. PROPOSED = a design choice. UNVERIFIED = not checked.
:::

## 1. Result in one paragraph

The proposed definition `analysis/pathway_census/pathways/antioxidant_ros.yaml` has **36 steps in 9 functional systems** (MEASURED; `validate()` gives 0 errors). It is a set of enzyme families, not a linear pathway. The steps are cut at the subfamily level, because most of these families are expected in nearly every fungus and presence alone will carry little signal. **26 of 36 steps need tree placement** to assign a protein to the step (PROPOSED); 7 are expected to work from the profile search; 3 use a two-domain rule first. Of 154 reference rows, 81 are `verified: true` and 73 are not (MEASURED). The glutathione transferase part, thioredoxin and the NADPH oxidase regulator are the weakest parts of the design.

## 2. Bounding rule (PROPOSED)

A step is in the set when the protein does one of three things, and two conditions hold.

1. It acts directly on superoxide, hydrogen peroxide, an organic hydroperoxide or nitric oxide. Or it makes superoxide as its main reaction (NADPH oxidase).
2. It supplies or recycles the thiol carrier those enzymes need (thioredoxin, glutaredoxin, glutathione). Or it repairs a residue that ROS oxidised (methionine sulfoxide, hyperoxidised peroxiredoxin).
3. It makes a low-molecular-weight antioxidant of fungi (glutathione, erythroascorbate, ergothioneine).

Conditions: a UniProt entry of a fungus exists for the protein, and the protein has a Pfam family.

Not in the set by this rule: transcription factors and kinases of the oxidative stress response, NADPH supply, metal handling (the sibling topic), secreted lignin-type peroxidases, and secondary metabolism. Section 7 lists each excluded item with its reason.

## 3. The proposed steps

Source of every number in this table: `analysis/pathway_census/refs/antioxidant_ros/step_summary.tsv` (MEASURED). The columns `copies` and `assignment` are PROPOSED.

- `refs (verified)`: reference proteins, and how many pass the `verified` rule of section 4.
- `evidence B/M/F/A`: references by evidence level: biochemical / mutant phenotype / function cited / annotation only.
- `assignment`: `tree` = tree placement is needed to assign a protein to the step. `no tree` = the profile search is expected to be enough. `domain rule` = a two-domain architecture rule first, a tree only as a fallback.

| step | system (route) | refs (verified) | evidence B/M/F/A | reference phyla | decoys | copies | assignment |
|---|---|---|---|---|---|---|---|
| `sod_cuzn` | superoxide_removal | 6 (3) | 3/0/0/3 | Asco, Basidio | 4 | single | tree |
| `sod_cu_only` | superoxide_removal | 4 (2) | 1/0/1/2 | Asco | 4 | multi | tree |
| `ccs` | superoxide_removal | 6 (3) | 1/1/1/3 | Asco | 3 | single | tree |
| `sod_mn` | superoxide_removal | 6 (4) | 4/0/0/2 | Asco, Basidio | 6 | single | tree |
| `sod_mn_cyto` | superoxide_removal | 1 (0) | 0/0/0/1 | Asco | 5 | single | tree |
| `cat_small` | h2o2_haem | 8 (2) | 1/0/1/6 | Asco | 6 | multi | tree |
| `cat_large_l1` | h2o2_haem | 3 (1) | 1/0/0/2 | Asco | 5 | single | tree |
| `cat_large_l2` | h2o2_haem | 5 (2) | 2/0/0/3 | Asco | 5 | multi | tree |
| `katg` | h2o2_haem | 7 (5) | 4/1/0/2 | Asco, Basidio | 5 | multi | tree |
| `ccp` | h2o2_haem | 7 (2) | 1/0/1/5 | Asco, Basidio | 7 | single | tree |
| `gpx` | thiol_peroxidase | 6 (5) | 4/1/0/1 | Asco, Microsp | 4 | multi | no tree |
| `prx_typical_2cys` | thiol_peroxidase | 5 (5) | 3/2/0/0 | Asco | 5 | multi | tree |
| `prx_1cys` | thiol_peroxidase | 2 (1) | 1/0/0/1 | Asco | 4 | single | tree |
| `prx_q` | thiol_peroxidase | 2 (2) | 1/0/1/0 | Asco | 4 | single | tree |
| `prx5` | thiol_peroxidase | 7 (5) | 5/0/0/2 | Asco, Basidio | 4 | multi | tree |
| `srx` | thiol_peroxidase | 2 (2) | 2/0/0/0 | Asco | 2 | single | no tree |
| `trx` | thioredoxin_system | 8 (5) | 4/1/0/3 | Asco, Basidio | 5 | multi | tree |
| `trr` | thioredoxin_system | 7 (3) | 2/0/1/4 | Asco | 3 | single | tree |
| `grx_dithiol` | glutathione_system | 5 (3) | 2/0/1/2 | Asco, Glomero | 7 | multi | tree |
| `gsh1` | glutathione_system | 4 (2) | 2/0/0/2 | Asco | 0 | single | no tree |
| `gsh2` | glutathione_system | 2 (1) | 1/0/0/1 | Asco | 0 | single | no tree |
| `glr` | glutathione_system | 5 (2) | 2/0/0/3 | Asco | 4 | single | tree |
| `gst_omega` | glutathione_system | 4 (3) | 3/0/0/1 | Asco | 4 | multi | tree |
| `gst_ure2` | glutathione_system | 4 (1) | 1/0/0/3 | Asco | 4 | multi | tree |
| `gst_gtt1` | glutathione_system | 1 (1) | 1/0/0/0 | Asco | 5 | multi | tree |
| `gst_gtt2` | glutathione_system | 1 (1) | 1/0/0/0 | Asco | 5 | multi | tree |
| `msra` | oxidised_protein_repair | 2 (1) | 1/0/0/1 | Asco | 0 | single | no tree |
| `msrb` | oxidised_protein_repair | 2 (1) | 1/0/0/1 | Asco | 0 | single | no tree |
| `frmsr` | oxidised_protein_repair | 1 (1) | 1/0/0/0 | Asco | 2 | single | tree |
| `alo1` | low_mw_antioxidant | 4 (2) | 2/0/0/2 | Asco | 3 | single | domain rule |
| `egt1` | low_mw_antioxidant | 4 (4) | 1/2/1/0 | Asco | 4 | single | domain rule |
| `aox` | respiratory_bypass_no | 7 (1) | 0/1/0/6 | Asco, Basidio, Chytrid | 1 | single | no tree |
| `yhb1` | respiratory_bypass_no | 5 (3) | 3/0/0/2 | Asco, Basidio | 3 | single | domain rule |
| `nox_a` | ros_source | 4 (1) | 0/1/0/3 | Asco | 5 | single | tree |
| `nox_b` | ros_source | 3 (1) | 0/1/0/2 | Asco | 4 | single | tree |
| `noxr` | ros_source | 4 (0) | 0/0/0/4 | Asco | 2 | single | tree |

Totals (MEASURED): 154 reference rows, each a different accession. 140 are reviewed (Swiss-Prot) entries and 14 are unreviewed. 134 decoy rows from 101 accessions. 21 steps are `optional: true`; 2 steps are `role: auxiliary` (`ccs`, `noxr`); 13 steps are `copy_expect: multi`.

For each step, the YAML field `lineage_note` gives four things: the observable, how a protein is assigned to the step, how a fused or multi-domain protein is cut, and the risks.

### 3a. The design choice: steps at the subfamily level, joint trees per family (PROPOSED)

Eight families hold more than one step. For each, one joint tree with every step's references and decoys is proposed, the same design as the joint PKS tree of the melanin census. A step's neighbour in the tree is a decoy of that step (decoy kind `neighbour_subfamily`).

| joint tree | steps | Pfam ids shared | closest non-target relatives in the decoys |
|---|---|---|---|
| Cu/Zn SOD fold | `sod_cuzn`, `sod_cu_only`, `ccs` | PF00080 | each other; ATX1 for the HMA domain of CCS |
| Fe/Mn SOD family | `sod_mn`, `sod_mn_cyto` | PF00081, PF02777 | mitochondrial ribosomal proteins mS42 and mS43; *E. coli* Fe SOD |
| catalase core | `cat_small`, `cat_large_l1`, `cat_large_l2` | PF00199 | easC-type catalase-fold enzymes of alkaloid clusters |
| peroxidase-catalase superfamily | `katg`, `ccp` | PF00141 | "putative haem-binding peroxidases", lignin and manganese peroxidases |
| peroxiredoxins | `prx_typical_2cys`, `prx_1cys`, `prx_q`, `prx5` | PF00578, PF10417, PF08534 | each other; *S. pombe* but1; *E. coli* Tpx |
| flavoprotein disulfide reductases | `trr`, `glr` | PF07992 | gliT, dihydrolipoyl dehydrogenase, IRC15 |
| glutathione transferases | `gst_omega`, `gst_ure2`, `gst_gtt1`, `gst_gtt2` | PF02798, PF00043, PF13409, PF13410 | maleylacetoacetate isomerase, EF1-gamma, cluster GSTs (gliG, sirG) |
| NOX and ferric reductases | `nox_a`, `nox_b` | PF01794, PF08022, PF08030 | FRE1, frp1, CFL1, AIM14 |

`grx_dithiol` and `trx` each need a tree of their own (monothiol glutaredoxins; protein disulfide isomerases).

## 4. Evidence for the steps

### 4a. Where the references come from (MEASURED)

- `curation_scripts/antioxidant_ros/survey.py` checked 37 GO ids in QuickGO and 53 Pfam ids in InterPro, and retrieved every reviewed fungal (taxonomy 4751) UniProt entry with one of them: **1,294 entries** (783 by a GO term, 868 by a Pfam id, 357 by both). Output: `curation_scripts/antioxidant_ros/survey/`.
- 140 of the 154 references are in that table. The other 14 are unreviewed entries found by a search on gene name and organism.
- `curation_scripts/antioxidant_ros/build.py` fetched each of the 216 distinct proteins (154 references, 62 decoy-only) from UniProt and **stopped if the gene name in the record did not match the name the curator expected**. All 216 matched.

### 4b. The `verified` rule and the evidence level (rule PROPOSED; counts MEASURED)

A reference is `verified: true` when all of these hold: the entry is reviewed; UniProt gives experimental evidence for the function (level below); the entry carries an EC number or GO term of the step; PubMed returns a record for the PMID.

| evidence level | rule (from the UniProt record) | reference rows |
|---|---|---|
| biochemical | a cited paper has an activity, kinetics, cofactor or structure scope, or a catalytic-activity comment has an experimental tag | 62 |
| mutant_phenotype | else: a disruption phenotype or mutagenesis scope or tag | 11 |
| function_cited | else: a function scope or tag | 8 |
| annotation_only | else, and every unreviewed entry | 73 |

**81 of 154 references are verified; 73 are not.** Of the 73, 59 are reviewed entries for which UniProt holds no experimental tag, and 14 are unreviewed entries.

::: {.callout-note}
## Reading trap: `annotation_only` does not mean "no experiment exists"

The level says what UniProt recorded, not what the literature holds. Example: yeast SOD2 (P00447) and yeast catalase T (P06115, CTT1) are both `annotation_only`. UniProt annotates the SOD2 function by similarity to another entry, and the CTT1 catalytic activity by a PROSITE rule; the papers these two entries cite are sequence papers. Both are textbook enzymes. A curator who reads the papers would raise many of the 59 reviewed `annotation_only` rows. That reading was not done (question Q9).
:::

### 4c. What the literature abstracts support (abstracts read; full text not read)

`curation_scripts/antioxidant_ros/literature.py` ran 54 PubMed queries. 50 gave a usable record and 4 gave none (section 6). The 59 PMIDs are in `survey/literature.tsv`. The abstract text is written to `survey/abstracts.txt`, which is git-ignored (publisher text is not put in the repository); `literature.py` writes it again. The statements below are from the abstracts.

| design choice | supported by | what the abstract states |
|---|---|---|
| Catalases as three steps (small subunit, large L1, large L2) | PMID 22698962 | Pezizomycotina have L1 and L2 large-subunit catalases and one to four small-subunit catalases. Saccharomycotina have no large-subunit catalase. Mucorales have only L2. Basidiomycetes have only L1. All L2 had a signal peptide. |
| `katg` as an optional step with two groups | PMID 19614592 | Two groups of fungal catalase-peroxidases differ in localisation. The gene came from bacteria by lateral transfer. |
| `sod_cu_only` separate from `sod_cuzn` | PMID 24711423 | SOD5-like proteins are widespread in fungi; SOD5 is a monomeric copper-only enzyme without the zinc site. |
| Peroxiredoxin subfamilies need more than a similarity search | PMID 21287625 | Active-site profiles classify Prx subfamilies more accurately than PSI-BLAST. |
| No selenocysteine GPx step | PMID 30742068 | Selenoproteins occur in nine early-branching fungal species; the trait was lost at the base of Dikarya. |
| NOX as three subfamilies with a patchy distribution | PMID 17560148 | Fungi have NoxA, NoxB and NoxC. Nox genes were absent from hemiascomycete yeasts, unicellular Basidiomycetes and Zygomycetes in the genomes of 2007. |
| GST family not resolved by classic classes | PMID 15621414, 19662500 | Five clusters (1, 2, EF1Bgamma, Ure2p, MAK16); later a GTE class and two omega subclasses. Most fungal GSTs do not fit the classic classes. |
| ParB as the decoy of `srx` | PMID 15917647 | Sulfiredoxin evolved from the bacterial ParB protein by truncation. |
| PTOX as the decoy of `aox` | PMID 20483267 | AOX and PTOX are related but distinct quinol oxidases; PTOX is limited to oxygenic phototrophs. |
| Mitochondrial and cytosolic Mn SOD | PMID 16055318 | Both are named for several pathogenic fungi. The abstract gives no tree result. |

One check against UniProt features (MEASURED, `refs/antioxidant_ros/reference_details.tsv`): UniProt annotates a signal peptide on 0 of the 3 `cat_large_l1` references and on 4 of the 5 `cat_large_l2` references (not on Q9Y7C2). For `katg`, 1 of 7 references has a signal peptide (A4QUT2, KATG2 of *Pyricularia oryzae*). This agrees with the two abstracts. It is 8 and 7 proteins, so it shows the labels are consistent with the papers, not that the subfamilies separate in a tree.

### 4d. Decoys (MEASURED counts; the kind is the curator's label)

| kind | meaning | decoy rows |
|---|---|---|
| neighbour_subfamily | same reaction class, the subfamily beside the target; usually a reference of the next step | 54 |
| other_function | same family or fold, another reaction | 67 |
| domain_only | carries one domain of a multi-domain target | 13 |

133 of 134 decoy rows are reviewed entries. 39 of the 101 decoy proteins are also a reference of another step. Five decoys are not fungal: *E. coli* sodB and tpx, two bacterial ParB proteins, and *Arabidopsis* PTOX.

::: {.callout-note}
## Reading trap: a decoy here can do the same reaction as the step

In the pigment pathways a decoy was a family member with another function. Here 54 decoy rows are `neighbour_subfamily`: SOD5 is a decoy of `sod_cuzn` and both are superoxide dismutases. `refs/antioxidant_ros/UNVERIFIED.md` lists all 80 decoy rows that carry an EC number or GO term of their step. 50 of the 80 are `neighbour_subfamily`, where that is expected. **The other 30 rows are decoys of another kind that still carry a step EC or GO term in UniProt**: the easC-type cluster enzymes carry GO:0004096 (catalase activity; 6 rows), the mitochondrial ribosomal proteins mS42 and mS43 carry GO:0004784 (4 rows), the cluster GSTs carry EC 2.5.1.18, gliT carries GO:0004791, protein disulfide isomerases carry GO:0015035, PTOX carries EC 1.10.3.11, and AIM14 carries GO:0016175 (question Q5). So a GO-based or EC-based definition of these steps would not separate target from decoy. For these 30 rows the label "another function" rests on the protein name and the gene-cluster context in UniProt. It was not checked against an assay (UNVERIFIED).
:::

## 5. GO terms checked

Every id and name is from QuickGO, 2026-11-26. The count is the number of reviewed fungal UniProtKB entries annotated with the term or a descendant (`X-Total-Results` of the UniProt search). For all 37 terms the number of rows retrieved equals the count. Source: `curation_scripts/antioxidant_ros/survey/go_terms.tsv`.

| GO id | name (QuickGO) | aspect | reviewed fungal entries |
|---|---|---|---|
| GO:0004784 | superoxide dismutase activity | molecular function | 55 |
| GO:0004096 | catalase activity | molecular function | 48 |
| GO:0004601 | peroxidase activity | molecular function | 162 |
| GO:0004602 | glutathione peroxidase activity | molecular function | 12 |
| GO:0051920 | peroxiredoxin activity | molecular function | 27 |
| GO:0015035 | protein-disulfide reductase activity | molecular function | 74 |
| GO:0004791 | thioredoxin-disulfide reductase (NADPH) activity | molecular function | 14 |
| GO:0004362 | glutathione-disulfide reductase (NADPH) activity | molecular function | 11 |
| GO:0004364 | glutathione transferase activity | molecular function | 33 |
| GO:0006979 | response to oxidative stress | biological process | 593 |
| GO:0034599 | cellular response to oxidative stress | biological process | 481 |
| GO:0098869 | cellular oxidant detoxification | biological process | 256 |
| GO:0008113 | peptide-methionine (S)-S-oxide reductase activity | molecular function | 2 |
| GO:0033743 | peptide-methionine (R)-S-oxide reductase activity | molecular function | 2 |
| GO:0004130 | cytochrome-c peroxidase activity | molecular function | 16 |
| GO:0009916 | alternative oxidase activity | molecular function | 19 |
| GO:0016175 | superoxide-generating NAD(P)H oxidase activity | molecular function | 6 |
| GO:0008941 | nitric oxide dioxygenase [NAD(P)H] activity | molecular function | 5 |
| GO:0004357 | glutamate-cysteine ligase activity | molecular function | 4 |
| GO:0004363 | glutathione synthase activity | molecular function | 2 |
| GO:0032542 | sulfiredoxin activity | molecular function | 2 |
| GO:0003885 | D-arabinono-1,4-lactone oxidase activity | molecular function | 8 |
| GO:0016532 | superoxide dismutase copper chaperone activity | molecular function | 6 |
| GO:0008379 | obsolete thioredoxin peroxidase activity | molecular function | 23 |
| GO:0052699 | ergothioneine biosynthetic process | biological process | 8 |
| GO:0047066 | phospholipid-hydroperoxide glutathione peroxidase activity | molecular function | 5 |
| GO:0033744 | L-methionine (S)-S-oxide reductase activity | molecular function | 2 |
| GO:0016209 | antioxidant activity | molecular function | 248 |
| GO:0006801 | superoxide metabolic process | biological process | 76 |
| GO:0042744 | hydrogen peroxide catabolic process | biological process | 118 |
| GO:0006749 | glutathione metabolic process | biological process | 48 |
| GO:0045454 | cell redox homeostasis | biological process | 73 |
| GO:0008785 | obsolete alkyl hydroperoxide reductase activity | molecular function | 0 |
| GO:0050136 | NADH dehydrogenase (quinone) (non-electrogenic) activity | molecular function | 7 |
| GO:0015038 | glutathione disulfide oxidoreductase activity | molecular function | 23 |
| GO:0033745 | L-methionine (R)-S-oxide reductase activity | molecular function | 1 |
| GO:0016176 | superoxide-generating NADPH oxidase activator activity | molecular function | 0 |

Notes on this table.

- The first 12 ids are the ones named in the task. All 12 exist with the names given there, and none is obsolete.
- Two ids the curator added are **obsolete in QuickGO**: GO:0008379 (UniProt entries still carry it; 23) and GO:0008785 (0 entries). GO:0008379 is used in the `verified` rule for the peroxiredoxin steps for that reason, and it is flagged.
- GO:0050136 was added by mistake (it is an NADH dehydrogenase term, not relevant). It stays in the table because it was checked.
- **Reading trap:** the counts are entries, not families and not candidate genes. GO:0004601 (162) includes lignin and manganese peroxidases. The three broad process terms (593, 481, 256) include transcription factors, kinases and chaperones. The 1,294 entries of the survey are a search space, not the gene set. 216 proteins were chosen from it.

## 6. Negative results

Each item cost a query, and each is why something is not in the set.

1. **Nickel SOD: no fungal entry.** Pfam PF09055 (Sod_Ni) has 0 reviewed fungal entries and 2 reviewed entries in all of UniProt. No step.
2. **Fe SOD: no reviewed fungal reference.** Of the 55 reviewed fungal entries with GO:0004784, none is named Fe SOD; one 13-residue fragment is named Mn/Fe. The Fe type is represented by one bacterial decoy (*E. coli* sodB, P0AGD3). Unreviewed fungal entries named Fe SOD exist (seen in a name search); none was used.
3. **NoxC: no usable reference.** A UniProt search for gene `noxC` in fungi gave 0 entries. A search for gene `NOX3` gave 6 unreviewed entries and none cites a paper. One unreviewed chytrid entry (A0A507DX98, 1,664 residues) has an EF-hand domain with the three NOX domains; it was not used. So the third fungal NOX subfamily of PMID 17560148 has no step.
4. **OsmC/Ohr, MAPEG and bacterial-type glutathione synthetase: no reviewed fungal entry.** PF02566: 0 of 38. PF01124: 0 of 37. PF02955 and PF02951: 0 of 53 each. No steps.
5. **NADPH oxidase activator term is empty.** GO:0016176 has 0 reviewed fungal entries. All 4 `noxr` references are unreviewed, and `noxr` has 0 verified references.
6. **Cytosolic Mn SOD: one unreviewed reference.** The only entry found by gene name is *Candida albicans* SOD3 (A0A1D8PQH5). A search for `sod3` in *Aspergillus fumigatus* gave 0 entries.
7. **Evidence is thinner than the fame of these enzymes suggests.** 59 of 140 reviewed references have no experimental tag in UniProt (section 4b).
8. **Four literature queries gave no record** (`lambou2010_afum_sods`, `luikenhuis1998_grx`, `garrido2002_gto`, `lee2002_ahp1`). The papers the curator had in mind were not found by these queries, so they are not cited anywhere. In the first run most queries were exact-title phrases and gave 0 records; they were rewritten with an author and title words.
9. **The first build run failed.** UniProt answered HTTP 429 (too many requests) partway through the fetches. The script now waits 1 s between fetches and retries after 15 s or more; the next run completed. Fetched records are cached, so a failed run loses nothing.
10. **Three references have no PMID** in UniProt (P55304, Q9HF78, F4P6T0). They pass `validate()` because they have an accession.

## 7. Considered and excluded

| item | why it is not a step | status |
|---|---|---|
| Monothiol (CGFS) glutaredoxins Grx3, Grx4, Grx5 | iron-sulfur cluster handling and iron sensing: sibling metal topic. They are decoys of `grx_dithiol`. | question Q4 |
| Glutaredoxins Grx6, Grx7, Grx8 | reviewed entries exist for *S. cerevisiae* only (3 entries); decoys of `grx_dithiol`. | PROPOSED |
| "Putative haem-binding peroxidases" (CCP2 type) and hybrid-type B peroxidases | function not shown in the UniProt entries; decoys of `ccp` and `katg`. | question Q6 |
| Lignin, manganese and versatile peroxidases (class II) | lignin degradation, not defence; decoys. | by the bounding rule |
| Dye-decolorising and unspecific peroxygenases | another project covers UPO; not antioxidant enzymes. | by the bounding rule |
| AIM14 (YNO1) | UniProt name "probable metalloreductase" but GO:0016175; decoy of `nox_a` and `nox_b`. | question Q5 |
| Ferric reductases (FRE family) | metal topic; decoys of the NOX steps. | coordinate, Q10 |
| D-arabinose dehydrogenase ARA2 | aldo-keto reductase PF00248: 89 reviewed fungal entries. Not separable by profile. | PROPOSED |
| Egt2 (second ergothioneine enzyme) | aminotransferase class V PF00266: 55 reviewed fungal entries. Not separable by profile. | PROPOSED |
| *S. pombe* gst1, gst2, gst3 and other GSTs with no class | class not assigned; candidates for named tree leaves. | question Q3 |
| EF1-gamma, MAK16, maleylacetoacetate isomerase | GST fold, another function; decoys. | by the bounding rule |
| Transcription factors and kinases (Yap1, Skn7, Msn2/4, histidine kinases) | regulators; bZIP and kinase families are not a census step. | by the bounding rule |
| NADPH supply (pentose phosphate enzymes) | central metabolism. | by the bounding rule |
| Selenocysteine GPx | not visible in predicted proteins (section 8). | not done |
| Metallothioneins (CUP1 carries GO:0004784 in UniProt) | metal topic. | by the bounding rule |

## 8. Risks that matter for the analysis goal

- **Presence will be uninformative for the core steps.** `sod_cuzn`, `sod_mn`, `ccp`, `trx`, `trr`, `gsh1`, `gsh2`, `glr`, `msra`, `msrb` are expected in nearly every genome (PROPOSED; not measured). Their observable is copy number, or an absence that needs a check. The steps expected to vary are `sod_cu_only`, the three catalase types, `katg`, `srx`, `aox`, `egt1`, `alo1`, `yhb1` and the NOX steps.
- **Short proteins.** `sod_cuzn` (154 residues in all 6 references), `gpx`, the four peroxiredoxins, `trx`, `grx_dithiol` and `srx` (124 to 127) are short. Bit scores will be low and the margin to decoys may be small. A short gene is also missed more often by gene prediction, so an absence call is weak.
- **Promiscuous Pfam families** (reviewed fungal entries, MEASURED): PF00085 thioredoxin 39; PF07992 61; PF00175 118; PF00970 75; PF01565 108; PF08030 35 (2 are NADPH oxidases by name). The steps `trx`, `trr`, `glr`, `yhb1`, `alo1`, `nox_a`, `nox_b` depend on a tree or a domain rule for this reason.
- **Single-reference steps: 4** (`sod_mn_cyto`, `gst_gtt1`, `gst_gtt2`, `frmsr`). Under the owner's rule their `min_score` is the highest decoy score, and their target is a tree region, not an ortholog set.
- **Steps with no decoy: 4** (`gsh1`, `gsh2`, `msra`, `msrb`). No family member with another function was found. These are candidates for the "family present" label.
- **Decoys that share no Pfam id with the step: 2 steps** (`gpx`, `noxr`). Their decoys are expected to score near zero and will not bound the target.
- **Selenocysteine.** A Sec codon is read as a stop in gene prediction. A Sec-GPx in an early-diverging fungus will be truncated or missing in the protein set. The census cannot separate "Cys GPx", "Sec GPx" and "no GPx" in those lineages.
- **Lateral transfer and contamination.** PMID 19614592 and 22698962 report a bacterial origin for KatG and for large-subunit catalases. A bacterial contig in an assembly gives a hit that looks real.
- **Paralogues of one species as references.** `sod_cu_only` (3 of 4 from *Candida albicans*), `gst_omega` (3 of 4 from *S. cerevisiae*), `gst_ure2` (4 orthologues of one gene, all Saccharomycotina).

## 9. What would change this, and what was not done

**What would change the design**

- If step 2 (scoring references and decoys against each step HMM) shows that the `neighbour_subfamily` decoys score above the lowest reference, the search cannot separate the subfamilies and everything rests on the trees. The test: `bin/score_refs_decoys.py` on this YAML with `--provisional`; read `leave_one_out` against the top decoy score for each of the 32 steps with 2 or more references.
- If the joint catalase tree does not give L1, L2 and small-subunit clades free of each other's references, the three catalase steps collapse to one step with a copy number. The test: one tree of the 16 catalase references and the 4 easC-type decoys; the outcome is read from `clade_report.json`.
- If SOD5-type and SOD1-type proteins do not separate, `sod_cu_only` cannot be called and the informative SOD observable is lost.

**Not done here**

- No HMM build, no search, no SLURM job, no tree.
- No `kb/antioxidant_ros/` tables (compounds, reactions, evidence tiers with quoted sentences). `reactions: []` in every step. The evidence tiers T1 to T4 of the pigment pathways were not applied; the four-level label of section 4b is a substitute, taken from UniProt.
- No full text read. No domain coordinates set (`region` is empty for every reference).
- No reference from Mucoromycota, Zoopagomycota or Blastocladiomycota. 1 from Chytridiomycota, 1 from Glomeromycota, 1 from Microsporidia.
- No definition test under `tests/`. No code was added under `bin/` or `pathway_census/`. The full test suite was run on the branch: 887 passed, 2 skipped.
- `curation_scripts/antioxidant_ros/` has no README; the module docstrings of `survey.py`, `literature.py`, `plan.py` and `build.py` describe the run order.

## 10. Questions for the owner

Each answer changes the design.

1. **Step level.** Accept 36 subfamily steps with 8 joint trees (section 3a)? The alternative is about 15 family-level steps reported as copy number, with the subfamily read later from the same trees.
2. **Scope.** Keep the steps that are not ROS scavengers: `egt1` and `alo1` (antioxidant synthesis), `yhb1` (nitric oxide), `aox` (lowers ROS formation), `nox_a`, `nox_b`, `noxr` (ROS sources)?
3. **Glutathione transferases.** Four class steps as proposed (two are single-reference), or one "GST family size" observable, or leave GSTs out of the first run?
4. **Monothiol glutaredoxins** (Grx3, Grx4, Grx5): here, or in the metal topic, or in both with one shared tree?
5. **AIM14 (YNO1).** Decoy of the NOX steps (as now), or a step of its own?
6. **Class I peroxidases other than CCP1** ("putative haem-binding peroxidase", hybrid-type B): decoys (as now), or one more step with annotation-only references?
7. **Weak steps.** For `noxr` (0 verified references, repeat domains), `sod_mn_cyto` (one unreviewed reference) and `trx` (promiscuous Pfam): keep as steps, report as "family present", or drop?
8. **References outside Ascomycota.** 142 of 154 references are Ascomycota. May unreviewed orthologues from Basidiomycota, Mucoromycota and chytrids be added as named tree leaves (not as references), and by what rule are they chosen?
9. **The `verified` rule.** Accept the UniProt-based rule of section 4b? Or should a curator read the papers for the 59 reviewed `annotation_only` references before the gate?
10. **Shared families with the metal topic.** The NOX/ferric-reductase tree and the Cu/Zn-SOD-fold tree (CCS, ATX1) touch both topics. Should each be built once and used by both?
11. **Selenocysteine GPx.** Accept the blind spot, or plan a nucleotide-level side check on the early-diverging genomes?

## 11. Files

All paths are in the worktree `DeltaGain_Fungi_wt_ros`, branch `pathway-census-ros`.

| file | content |
|---|---|
| `analysis/pathway_census/pathways/antioxidant_ros.yaml` | the definition (generated; `verified: false`) |
| `analysis/pathway_census/refs/antioxidant_ros/<step>.faa` | 36 reference FASTA files |
| `analysis/pathway_census/refs/antioxidant_ros/decoys/<step>.faa` | 32 decoy FASTA files (4 steps have no decoy) |
| `analysis/pathway_census/refs/antioxidant_ros/provenance.tsv`, `decoys/provenance.tsv` | 9 columns, as the other pathways |
| `analysis/pathway_census/refs/antioxidant_ros/reference_details.tsv`, `decoys/decoy_details.tsv` | reviewed status, evidence level and basis, PubMed title, EC, Pfam, GO terms, signal peptide, phylum |
| `analysis/pathway_census/refs/antioxidant_ros/step_summary.tsv` | the counts of section 3 |
| `analysis/pathway_census/refs/antioxidant_ros/UNVERIFIED.md` | every unverified reference with the reason; single-reference steps; flagged decoys |
| `analysis/pathway_census/curation_scripts/antioxidant_ros/survey.py`, `literature.py`, `plan.py`, `build.py` | the reproducible scripts; `plan.py` holds every curator choice |
| `analysis/pathway_census/curation_scripts/antioxidant_ros/survey/` | GO and Pfam tables, the 1,294 reviewed fungal entries, PubMed records (abstract text is git-ignored) |
