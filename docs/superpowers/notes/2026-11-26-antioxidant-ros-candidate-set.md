---
title: "Antioxidant and ROS metabolism: candidate gene set for the pathway census (review packet)"
subtitle: "31 active steps and 7 parked steps after the owner decisions of 2026-11-26. 154 reference proteins, 117 decoy rows, 0 human-verified. No HMM built, no search run."
date: 2026-11-26
---

::: {.callout-warning}
## What this is, what it is not, and where it stops being reliable

- This is a **candidate step set**, revised after the owner's decisions of 2026-11-26 (section 2). It is a working document. Nothing was tested at the bench.
- **No HMM was built and no genome was searched.** Every statement on what a step will detect, on copy number, and on whether tree placement can separate two subfamilies is PROPOSED.
- **Two flags, and they mean different things.** `uniprot_checked: true` is a machine rule on the UniProt record; no paper was read (82 of 154 references). `verified: true` means that a person read the paper. **No person has read a paper for this set: 0 of 154 references and 0 of 117 decoy rows are `verified: true`.** For 19 proteins the curation agent read an abstract; they are listed as candidates for human reading (section 5c) and are not verified.
- **The references are narrow.** 142 of 154 reference proteins are Ascomycota (63 are Saccharomycotina). 21 of 31 steps have references from Ascomycota only. Three references are outside Dikarya. A census of 23,000 genomes will test these profiles far outside the lineages that define them.
- The subfamily of each reference (for example L1 or L2 catalase) is the curator's assignment from the gene name and the UniProt description. No tree was made.
- The candidate tree leaves of section 8 were picked by a mechanical rule. Their subfamily was not checked, and some are visibly wrong.
- Labels: MEASURED = counted from a file or an API response of 2026-11-26. PROPOSED = a design choice. UNVERIFIED = not checked.
:::

## 1. Result in one paragraph

The definition `analysis/pathway_census/pathways/antioxidant_ros.yaml` has **31 active steps in 9 functional systems** (MEASURED; `validate()` gives 0 errors). Seven more steps are parked in `analysis/pathway_census/refs/antioxidant_ros/parked/`. It is a set of enzyme families, not a linear pathway. The steps are cut at the subfamily level, because most of these families are expected in nearly every fungus and presence alone will carry little signal. 19 of 31 steps need tree placement to assign a protein to the step (PROPOSED); 7 are expected to work from the profile search; 3 use a two-domain rule first; 2 are reported at the family level (`trx` as "family present", `gst_family` as "GST family size"). **No active step blocks `make_min_scores`**: the one single-reference step (`frmsr`) has 2 decoys.

## 2. Owner decisions (2026-11-26)

Source: three messages of the coordinating session on 2026-11-26, which relay the owner's decisions and one consistency ruling. The owner said that all of them will be revisited in later iterations, so parked items are kept, not deleted. Every result that follows stays PROVISIONAL.

| item | decision | applied as |
|---|---|---|
| Name of the machine rule (was question 9) | The UniProt machine rule must not be called `verified`. In this repository `verified: true` means that the paper was read. Rename; do not read all papers first. | New optional key `uniprot_checked` on references and decoys (`pathway_census/defs.py`, README, tests). |
| Meaning of `verified` (consistency ruling for the three new topics) | `verified: true` means that a PERSON read the paper. An abstract read by an agent does not count. | `READ_ABSTRACT` in `plan.py` is empty; all 154 references and all decoys are `verified: false`. The 19 agent-read cases are kept as candidates for human reading (section 5c; `refs/antioxidant_ros/candidates_for_human_reading.tsv`). |
| CCS ownership (ruling) | The CCS reference set lives once, in the metal pathway `copper` (step `ccs1`). The ROS set refers to it by a note, with no duplicate step, unless that breaks the Cu/Zn-SOD-fold joint tree. | ROS step `ccs` parked. It does not break the tree: CCS proteins stay as decoys of `sod_cuzn` and `sod_cu_only` (section 9). |
| Q1 step level | Accept the subfamily steps with joint trees. A step whose placement later proves weak is reported as copy number at the family level ("family present", as for hppd and hmga). | Kept. Stated in section 4a. |
| Q2 scope | Keep the non-scavenger steps. | `egt1`, `alo1`, `yhb1`, `aox`, `nox_a`, `nox_b` stay. `noxr`: see Q7. |
| Q3 glutathione transferases | One "GST family size" observable. Park the four class steps. | New step `gst_family` (13 references). `gst_omega`, `gst_ure2`, `gst_gtt1`, `gst_gtt2` parked. |
| Q4 monothiol glutaredoxins | In the ROS set only, with a cross-reference note for the metal topic (the metal set leaves Grx3 and Grx4 out). | New step `grx_monothiol` (8 references). The cross-reference is in its `lineage_note` and in section 9. |
| Q5 AIM14 (YNO1) | Keep as a decoy of the NOX steps. | No change. |
| Q6 class I peroxidases other than CCP1 | Keep as decoys. | No change. |
| Q7 weak steps | Report `trx` as "family present". Park `noxr` and `sod_mn_cyto` until references are found. | `trx` stays a step and is labelled "family present" in the YAML. `noxr` and `sod_mn_cyto` parked. |
| Q8 leaves from other phyla | Unreviewed Basidiomycota, Mucoromycota and chytrid orthologues are allowed as named tree leaves only: never references, never score floors, at most one per phylum per step, each flagged in a table. No tree now. | Rule and candidate list in section 8; `refs/antioxidant_ros/candidate_tree_leaves.tsv`. |
| Q10 shared families | One shared joint tree each, with the metal topic, for NOX/ferric reductases and for the Cu/Zn-SOD fold (CCS, ATX1). | Section 9 names the reference sets to merge. The metal branch was not edited. |
| Q11 selenocysteine GPx | Accept the blind spot. A nucleotide-level side check on early-diverging genomes is a later item. | Stated in section 11 and in the `gpx` step. |

**Parked steps (7).** `refs/antioxidant_ros/parked/README.md` gives, for each, why it is parked and what would unpark it. The folder holds their FASTA files, provenance and a YAML fragment that no tool reads. To unpark a step, remove its id from `PARKED` in `curation_scripts/antioxidant_ros/plan.py` and run `build.py`.

## 3. Bounding rule (PROPOSED)

A step is in the set when the protein does one of three things, and two conditions hold.

1. It acts directly on superoxide, hydrogen peroxide, an organic hydroperoxide or nitric oxide. Or it makes superoxide as its main reaction (NADPH oxidase).
2. It supplies or recycles the thiol carrier those enzymes need (thioredoxin, glutaredoxin, glutathione). Or it repairs a residue that ROS oxidised (methionine sulfoxide, hyperoxidised peroxiredoxin).
3. It makes a low-molecular-weight antioxidant of fungi (glutathione, erythroascorbate, ergothioneine).

Conditions: a UniProt entry of a fungus exists for the protein, and the protein has a Pfam family.

Not in the set by this rule: transcription factors and kinases of the oxidative stress response, NADPH supply, metal handling (the sibling topic), secreted lignin-type peroxidases, and secondary metabolism. Section 10 lists each excluded item with its reason.

## 4. The active steps

Source of every number in this table: `analysis/pathway_census/refs/antioxidant_ros/step_summary.tsv` (MEASURED). The columns `copies` and `assignment` are PROPOSED.

- `UC`: references with `uniprot_checked: true` (machine rule, no paper read). `verified: true` is 0 in every step, so it has no column.
- `evidence B/M/F/A`: references by UniProt evidence level: biochemical / mutant phenotype / function cited / annotation only.
- `assignment`: `tree` = tree placement is needed. `no tree` = the profile search is expected to be enough. `domain rule` = a two-domain architecture rule first, a tree as a fallback. `family present` and `family size` = reported at the family level, no placed call (owner decisions Q7 and Q3).

| step | system (route) | refs | UC | evidence B/M/F/A | reference phyla | decoys | copies | assignment |
|---|---|---|---|---|---|---|---|---|
| `sod_cuzn` | superoxide_removal | 6 | 3 | 3/0/0/3 | Asco, Basidio | 4 | single | tree |
| `sod_cu_only` | superoxide_removal | 4 | 2 | 1/0/1/2 | Asco | 4 | multi | tree |
| `sod_mn` | superoxide_removal | 6 | 4 | 4/0/0/2 | Asco, Basidio | 6 | single | tree |
| `cat_small` | h2o2_haem | 8 | 2 | 1/0/1/6 | Asco | 6 | multi | tree |
| `cat_large_l1` | h2o2_haem | 3 | 1 | 1/0/0/2 | Asco | 5 | single | tree |
| `cat_large_l2` | h2o2_haem | 5 | 2 | 2/0/0/3 | Asco | 5 | multi | tree |
| `katg` | h2o2_haem | 7 | 5 | 4/1/0/2 | Asco, Basidio | 5 | multi | tree |
| `ccp` | h2o2_haem | 7 | 2 | 1/0/1/5 | Asco, Basidio | 7 | single | tree |
| `gpx` | thiol_peroxidase | 6 | 5 | 4/1/0/1 | Asco, Microsp | 4 | multi | no tree |
| `prx_typical_2cys` | thiol_peroxidase | 5 | 5 | 3/2/0/0 | Asco | 5 | multi | tree |
| `prx_1cys` | thiol_peroxidase | 2 | 1 | 1/0/0/1 | Asco | 4 | single | tree |
| `prx_q` | thiol_peroxidase | 2 | 2 | 1/0/1/0 | Asco | 4 | single | tree |
| `prx5` | thiol_peroxidase | 7 | 5 | 5/0/0/2 | Asco, Basidio | 4 | multi | tree |
| `srx` | thiol_peroxidase | 2 | 2 | 2/0/0/0 | Asco | 2 | single | no tree |
| `trx` | thioredoxin_system | 8 | 5 | 4/1/0/3 | Asco, Basidio | 5 | multi | family present |
| `trr` | thioredoxin_system | 7 | 3 | 2/0/1/4 | Asco | 3 | single | tree |
| `grx_dithiol` | glutathione_system | 5 | 3 | 2/0/1/2 | Asco, Glomero | 7 | multi | tree |
| `grx_monothiol` | glutathione_system | 8 | 2 | 2/1/2/3 | Asco | 6 | multi | tree |
| `gst_family` | glutathione_system | 13 | 8 | 6/0/2/5 | Asco | 5 | multi | family size |
| `gsh1` | glutathione_system | 4 | 2 | 2/0/0/2 | Asco | 0 | single | no tree |
| `gsh2` | glutathione_system | 2 | 1 | 1/0/0/1 | Asco | 0 | single | no tree |
| `glr` | glutathione_system | 5 | 2 | 2/0/0/3 | Asco | 4 | single | tree |
| `msra` | oxidised_protein_repair | 2 | 1 | 1/0/0/1 | Asco | 0 | single | no tree |
| `msrb` | oxidised_protein_repair | 2 | 1 | 1/0/0/1 | Asco | 0 | single | no tree |
| `frmsr` | oxidised_protein_repair | 1 | 1 | 1/0/0/0 | Asco | 2 | single | tree |
| `alo1` | low_mw_antioxidant | 4 | 2 | 2/0/0/2 | Asco | 3 | single | domain rule |
| `egt1` | low_mw_antioxidant | 4 | 4 | 1/2/1/0 | Asco | 4 | single | domain rule |
| `aox` | respiratory_bypass_no | 7 | 1 | 0/1/0/6 | Asco, Basidio, Chytrid | 1 | single | no tree |
| `yhb1` | respiratory_bypass_no | 5 | 3 | 3/0/0/2 | Asco, Basidio | 3 | single | domain rule |
| `nox_a` | ros_source | 4 | 1 | 0/1/0/3 | Asco | 5 | single | tree |
| `nox_b` | ros_source | 3 | 1 | 0/1/0/2 | Asco | 4 | single | tree |

Totals for the active steps (MEASURED): 154 reference rows, each a different accession; 145 are reviewed (Swiss-Prot) entries and 9 are unreviewed. 117 decoy rows from 89 accessions. 14 steps are `optional: true`; no step is `role: auxiliary` (the only one, `ccs`, is parked); 11 steps are `copy_expect: multi`. No reference is `verified: true`.

For each step, the YAML field `lineage_note` gives four things: the observable, how a protein is assigned to the step, how a fused or multi-domain protein is cut, and the risks.

::: {.callout-note}
## Reading trap: 36 steps before, 31 now, and 154 references both times

The first version of this note had 36 steps, 154 references and 134 decoy rows. The decisions parked 7 steps and added 2 (`gst_family`, `grx_monothiol`). The reference count is 154 again by coincidence: 11 proteins came in (8 for `grx_monothiol`, of which 4 were decoys before; 3 *S. pombe* GSTs for `gst_family`) and 11 went out (6 of `ccs`, 4 of `noxr`, 1 of `sod_mn_cyto`). The 10 references of the four parked GST class steps are all references of `gst_family`.
:::

### 4a. Steps at the subfamily level, joint trees per family (accepted by the owner, Q1; the trees are PROPOSED and not built)

Seven families hold more than one step (for the Cu/Zn SOD fold, the third step is `ccs1` of the metal topic). For each, one joint tree with every step's references and decoys is proposed, the same design as the joint PKS tree of the melanin census. A step's neighbour in the tree is a decoy of that step (decoy kind `neighbour_subfamily`). If the placement of a step proves weak, the step is reported as copy number at the family level ("family present"), by the owner's rule.

| joint tree | steps | Pfam ids shared | closest non-target relatives in the decoys |
|---|---|---|---|
| Cu/Zn SOD fold (shared with the metal topic, section 9) | `sod_cuzn`, `sod_cu_only`; and `ccs1` of the metal pathway `copper` | PF00080 | each other; CCS proteins are decoys of both ROS steps |
| catalase core | `cat_small`, `cat_large_l1`, `cat_large_l2` | PF00199 | easC-type catalase-fold enzymes of alkaloid clusters |
| peroxidase-catalase superfamily | `katg`, `ccp` | PF00141 | "putative haem-binding peroxidases", lignin and manganese peroxidases |
| peroxiredoxins | `prx_typical_2cys`, `prx_1cys`, `prx_q`, `prx5` | PF00578, PF10417, PF08534 | each other; *S. pombe* but1; *E. coli* Tpx |
| flavoprotein disulfide reductases | `trr`, `glr` | PF07992 | gliT, dihydrolipoyl dehydrogenase, IRC15 |
| glutaredoxins | `grx_dithiol`, `grx_monothiol` | PF00462 | each other; Grx6, Grx7, Grx8; thioredoxin for the Trx domain of Grx3/Grx4 |
| NOX and ferric reductases (shared with the metal topic, section 9) | `nox_a`, `nox_b` | PF01794, PF08022, PF08030 | FRE1, frp1, CFL1, AIM14 |

The first version listed eight joint trees. The GST tree is gone with the class steps (Q3). The Fe/Mn SOD tree now holds one step (`sod_mn`), with the mitochondrial ribosomal proteins mS42 and mS43, *E. coli* Fe SOD and the cytosolic Mn SOD of *Candida albicans* as decoys. The glutaredoxin tree is new (Q4).

## 5. Evidence for the steps

### 5a. Where the references come from (MEASURED)

- `curation_scripts/antioxidant_ros/survey.py` checked 37 GO ids in QuickGO and 53 Pfam ids in InterPro, and retrieved every reviewed fungal (taxonomy 4751) UniProt entry with one of them: **1,294 entries** (783 by a GO term, 868 by a Pfam id, 357 by both). Output: `curation_scripts/antioxidant_ros/survey/`.
- 145 of the 154 references are in that table. The other 9 are unreviewed entries found by a search on gene name and organism.
- `curation_scripts/antioxidant_ros/build.py` fetched each of the 222 distinct proteins of the active and parked steps from UniProt and **stopped if the gene name in the record did not match the name the curator expected**. All 222 matched.

### 5b. UniProt-checked (machine rule) and the UniProt evidence level (counts MEASURED)

**The machine rule, written out.** A reference is `uniprot_checked: true` when all of these hold on the day of retrieval:

1. the UniProt entry was fetched and the gene name the curator expected is a gene name of the record;
2. the entry is reviewed (Swiss-Prot);
3. UniProt gives experimental evidence for the function: a cited paper with a functional scope label, or an experimental evidence tag (ECO:0000269) on a function, catalytic activity, cofactor, biophysical or disruption-phenotype comment. A sequence paper alone does not count;
4. the entry carries an EC number or a GO term that `plan.py` expects for the step;
5. PubMed returns a record for that PMID.

A decoy is `uniprot_checked: true` when the entry was fetched, the gene name matched and the entry is reviewed. No paper is read for this flag.

| UniProt evidence level | rule (from the UniProt record) | reference rows |
|---|---|---|
| biochemical | a cited paper has an activity, kinetics, cofactor or structure scope, or a catalytic-activity comment has an experimental tag | 63 |
| mutant_phenotype | else: a disruption phenotype or mutagenesis scope or tag | 11 |
| function_cited | else: a function scope or tag | 11 |
| annotation_only | else, and every unreviewed entry | 69 |

**82 of 154 references are `uniprot_checked: true`; 72 are not.** Of the 72: 60 are reviewed entries with level `annotation_only`; 3 are reviewed entries with experimental evidence but without an expected EC or GO term (*S. cerevisiae* GRX3, GRX4, GRX5 in `grx_monothiol`); 9 are unreviewed entries. 116 of 117 decoy rows are `uniprot_checked: true`; the one that is not is the unreviewed cytosolic Mn SOD (A0A1D8PQH5), a decoy of `sod_mn`.

::: {.callout-note}
## Reading trap: `annotation_only` does not mean "no experiment exists"

The level says what UniProt recorded, not what the literature holds. Example: yeast SOD2 (P00447) and yeast catalase T (P06115, CTT1) are both `annotation_only`. UniProt annotates the SOD2 function by similarity to another entry, and the CTT1 catalytic activity by a PROSITE rule; the papers these two entries cite are sequence papers. Both are textbook enzymes. By the owner's decision the papers are not read first; the flag is named `uniprot_checked` so that it cannot be taken for a reading.
:::

### 5c. Human-verified: 0. Candidates for human reading: 19

**No reference is `verified: true`.** By the consistency ruling of 2026-11-26, `verified` needs a person who read the paper, and an abstract read by an agent does not count.

The table below is a work list for a person, not evidence of verification. For each of these 19 proteins the curation agent read the abstract on 2026-11-26 and found that it (1) names the gene by a name of the UniProt record, (2) names the organism, and (3) states an assay or a mutant result for this protein. `build.py` checks that the PMID is cited by the UniProt entry and that the gene name occurs in the abstract text. 16 PMIDs cover the 19 proteins. The same list, with the PubMed title and where each protein is used, is `analysis/pathway_census/refs/antioxidant_ros/candidates_for_human_reading.tsv` (column `human_confirmed` is `false` in every row). A person who reads the paper and agrees adds the pair to `READ_ABSTRACT` in `plan.py` and runs `build.py`; only then does the reference become `verified: true`.

18 of the 19 are references of an active step. P40202 (CCS1) is a decoy of `sod_cuzn` here and a reference of `ccs1` in the metal pathway `copper`. The column `UC` is the machine-rule flag of the protein in the step named.

| step | accession | gene, organism | PMID | what the abstract states (curator's paraphrase) | UC |
|---|---|---|---|---|---|
| `sod_cu_only` | Q5AD07 | SOD5, *Candida albicans* | 24711423 | structure; copper-only enzyme that disproportionates superoxide at a near diffusion-limited rate | true |
| metal `ccs1` (decoy of `sod_cuzn` here) | P40202 | CCS1 (abstract: LYS7), *S. cerevisiae* | 9295278 | the lys7 null mutant fails to put copper into SOD1 | true (as a decoy) |
| `cat_small` | Q9HDP7 | catC, *Aspergillus nidulans* | 11157957 | small-subunit monofunctional catalase; disruption removes a constitutive catalase activity | false |
| `cat_large_l1` | Q9C168 | cat-1, *Neurospora crassa* | 11728803 | purified; 88 kDa monomers; catalase kinetics; increases during asexual spore formation | true |
| `cat_large_l2` | P78619 | catB, *A. nidulans* | 9150225 | catB encodes catalase B (721 residues); activity accumulates during growth, not in conidia | false |
| `katg` | A4R5S9 | katG1, *Pyricularia oryzae* (abstract: *Magnaporthe grisea*) | 19000033 | intracellular KatG1; recombinant enzyme with catalase kcat and Km | true |
| `katg` | A4QUT2 | KATG2, *P. oryzae* (abstract: *M. grisea*) | 21971530 | secreted KatG2; recombinant catalase-peroxidase characterised | true |
| `gpx` | P36014 | GPX1, *S. cerevisiae* | 10480913 | named as a glutathione peroxidase homologue; the triple gpx mutant loses 93% of the activity; no phenotype of the single mutant | true |
| `gpx` | P38143 | GPX2, *S. cerevisiae* | 10480913 | as GPX1; expression induced by oxidative stress through Yap1p | true |
| `gpx` | P40581 | HYR1 (GPX3), *S. cerevisiae* | 10480913 | the gpx3 mutant is hypersensitive to peroxides and loses 57% of the glutathione peroxidase activity | true |
| `prx_1cys` | P34227 | PRX1, *S. cerevisiae* | 10821871 | mitochondrial 1-Cys peroxiredoxin with thioredoxin-dependent peroxide reductase activity in vitro | true |
| `gst_family` | P40582 | GTT1, *S. cerevisiae* | 9792709 | recombinant Gtt1p has GST activity with 1-chloro-2,4-dinitrobenzene | true |
| `gst_family` | Q12390 | GTT2, *S. cerevisiae* | 9792709 | recombinant Gtt2p has GST activity with 1-chloro-2,4-dinitrobenzene | true |
| `alo1` | P54783 | ALO1, *S. cerevisiae* | 10094636 | enzyme purified; alo1 mutants have no D-arabinono-1,4-lactone oxidase activity and no D-erythroascorbate | true |
| `egt1` | O94632 | egt1, *Schizosaccharomyces pombe* | 24828577 | the deletion mutant lacks ergothioneine and its precursors | true |
| `egt1` | Q7RX33 | egt-1 (abstract: NCU04343), *N. crassa* | 22209968 | the knockout does not produce ergothioneine | true |
| `aox` | O93853 | AOX1, *C. albicans* | 10383980 | expression gives cyanide-resistant respiration to *S. cerevisiae* | false |
| `yhb1` | P39676 | YHB1, *S. cerevisiae* | 10758168 | deletion abolishes the nitric-oxide-consuming activity of the cells | true |
| `nox_a` | Q8J0N4 | noxA, *A. nidulans* | 14622412 | NADPH oxidase gene; deletion blocks cleistothecia differentiation | false |

Limits of this table. For GPX1 and GPX2 the abstract gives no single-gene phenotype. For KatG1 and KatG2 the abstract uses the older organism name. Abstracts were read for more references than these 19; a protein was left out of the list when the abstract did not name the gene (for example sulfiredoxin, fRMsr, *C. albicans* ALO1), or named it in a form that could be read two ways (TSA1, TSA2, AHP1 and DOT5 in PMID 10681558), or was a review (thioredoxins).

### 5d. What the literature abstracts support for the design (abstracts read; full text not read)

`curation_scripts/antioxidant_ros/literature.py` ran 54 PubMed queries. 50 gave a usable record and 4 gave none (section 7). The 59 PMIDs are in `survey/literature.tsv`. The abstract text is written to `survey/abstracts.txt`, which is git-ignored (publisher text is not put in the repository); `literature.py` writes it again, and `build.py` needs it.

| design choice | supported by | what the abstract states |
|---|---|---|
| Catalases as three steps (small subunit, large L1, large L2) | PMID 22698962 | Pezizomycotina have L1 and L2 large-subunit catalases and one to four small-subunit catalases. Saccharomycotina have no large-subunit catalase. Mucorales have only L2. Basidiomycetes have only L1. All L2 had a signal peptide. |
| `katg` as an optional step with two groups | PMID 19614592 | Two groups of fungal catalase-peroxidases differ in localisation. The gene came from bacteria by lateral transfer. |
| `sod_cu_only` separate from `sod_cuzn` | PMID 24711423 | SOD5-like proteins are widespread in fungi; SOD5 is a monomeric copper-only enzyme without the zinc site. |
| Peroxiredoxin subfamilies need more than a similarity search | PMID 21287625 | Active-site profiles classify Prx subfamilies more accurately than PSI-BLAST. |
| No selenocysteine GPx step | PMID 30742068 | Selenoproteins occur in nine early-branching fungal species; the trait was lost at the base of Dikarya. |
| NOX subfamilies with a patchy distribution | PMID 17560148 | Fungi have NoxA, NoxB and NoxC. Nox genes were absent from hemiascomycete yeasts, unicellular Basidiomycetes and Zygomycetes in the genomes of 2007. |
| GST family not resolved by classic classes | PMID 15621414, 19662500 | Five clusters (1, 2, EF1Bgamma, Ure2p, MAK16); later a GTE class and two omega subclasses. Most fungal GSTs do not fit the classic classes. |
| ParB as the decoy of `srx` | PMID 15917647 | Sulfiredoxin evolved from the bacterial ParB protein by truncation. |
| PTOX as the decoy of `aox` | PMID 20483267 | AOX and PTOX are related but distinct quinol oxidases; PTOX is limited to oxygenic phototrophs. |
| Mitochondrial and cytosolic Mn SOD | PMID 16055318 | Both are named for several pathogenic fungi. The abstract gives no tree result. |

One check against UniProt features (MEASURED, `refs/antioxidant_ros/reference_details.tsv`): UniProt annotates a signal peptide on 0 of the 3 `cat_large_l1` references and on 4 of the 5 `cat_large_l2` references (not on Q9Y7C2). For `katg`, 1 of 7 references has a signal peptide (A4QUT2, KATG2 of *Pyricularia oryzae*). This agrees with the two abstracts. It is 8 and 7 proteins, so it shows the labels are consistent with the papers, not that the subfamilies separate in a tree.

### 5e. Decoys (MEASURED counts; the kind is the curator's label)

| kind | meaning | decoy rows |
|---|---|---|
| neighbour_subfamily | same reaction class, the subfamily beside the target; usually a reference of the next step | 46 |
| other_function | same family or fold, another reaction | 60 |
| domain_only | carries one domain of a multi-domain target | 11 |

32 of the 89 decoy proteins are also a reference of another step. Five decoys are not fungal: *E. coli* sodB and tpx, two bacterial ParB proteins, and *Arabidopsis* PTOX. No paper was read for a decoy; every decoy is `verified: false`.

::: {.callout-note}
## Reading trap: a decoy here can do the same reaction as the step

In the pigment pathways a decoy was a family member with another function. Here 46 decoy rows are `neighbour_subfamily`: SOD5 is a decoy of `sod_cuzn` and both are superoxide dismutases. `refs/antioxidant_ros/UNVERIFIED.md` lists all 68 decoy rows that carry an EC number or GO term of their step. 41 of the 68 are `neighbour_subfamily`, where that is expected. **The other 27 rows are decoys of another kind that still carry a step EC or GO term in UniProt**: the easC-type cluster enzymes carry GO:0004096 (catalase activity; 6 rows), the mitochondrial ribosomal proteins mS42 and mS43 carry GO:0004784 (4 rows), the cluster GSTs gliG and sirG carry EC 2.5.1.18, gliT carries GO:0004791, protein disulfide isomerases carry GO:0015035, PTOX carries EC 1.10.3.11, and AIM14 carries GO:0016175. So a GO-based or EC-based definition of these steps would not separate target from decoy. For these 27 rows the label "another function" rests on the protein name and the gene-cluster context in UniProt. It was not checked against an assay (UNVERIFIED).
:::

## 6. GO terms checked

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
- Two ids the curator added are **obsolete in QuickGO**: GO:0008379 (UniProt entries still carry it; 23) and GO:0008785 (0 entries). GO:0008379 is used in the `uniprot_checked` rule for the peroxiredoxin steps for that reason, and it is flagged.
- GO:0050136 was added by mistake (it is an NADH dehydrogenase term, not relevant). It stays in the table because it was checked.
- **Reading trap:** the counts are entries, not families and not candidate genes. GO:0004601 (162) includes lignin and manganese peroxidases. The three broad process terms (593, 481, 256) include transcription factors, kinases and chaperones. The 1,294 entries of the survey are a search space, not the gene set.

## 7. Negative results

Each item cost a query, and each is why something is not in the set.

1. **Nickel SOD: no fungal entry.** Pfam PF09055 (Sod_Ni) has 0 reviewed fungal entries and 2 reviewed entries in all of UniProt. No step.
2. **Fe SOD: no reviewed fungal reference.** Of the 55 reviewed fungal entries with GO:0004784, none is named Fe SOD; one 13-residue fragment is named Mn/Fe. The Fe type is represented by one bacterial decoy (*E. coli* sodB, P0AGD3). Unreviewed fungal entries named Fe SOD exist (seen in a name search); none was used.
3. **NoxC: no usable reference.** A UniProt search for gene `noxC` in fungi gave 0 entries. A search for gene `NOX3` gave 6 unreviewed entries and none cites a paper. One unreviewed chytrid entry (A0A507DX98, 1,664 residues) has an EF-hand domain with the three NOX domains; it was not used. So the third fungal NOX subfamily of PMID 17560148 has no step.
4. **OsmC/Ohr, MAPEG and bacterial-type glutathione synthetase: no reviewed fungal entry.** PF02566: 0 of 38. PF01124: 0 of 37. PF02955 and PF02951: 0 of 53 each. No steps.
5. **NADPH oxidase activator term is empty.** GO:0016176 has 0 reviewed fungal entries. All 4 `noxr` references are unreviewed and 0 pass the machine rule. The step is now parked (Q7).
6. **Cytosolic Mn SOD: one unreviewed reference.** The only entry found by gene name is *Candida albicans* SOD3 (A0A1D8PQH5). A search for `sod3` in *Aspergillus fumigatus* gave 0 entries. The step is now parked (Q7).
7. **Evidence is thinner than the fame of these enzymes suggests.** 60 of 145 reviewed references have no experimental tag in UniProt (section 5b).
8. **Four literature queries gave no record** (`lambou2010_afum_sods`, `luikenhuis1998_grx`, `garrido2002_gto`, `lee2002_ahp1`). The papers the curator had in mind were not found by these queries, so they are not cited anywhere. In the first run most queries were exact-title phrases and gave 0 records; they were rewritten with an author and title words.
9. **The first build run failed.** UniProt answered HTTP 429 (too many requests) partway through the fetches. The script now waits 1 s between fetches and retries after 15 s or more; the next run completed. Fetched records are cached, so a failed run loses nothing.
10. **Three references have no PMID** in UniProt (P55304, Q9HF78, F4P6T0). They pass `validate()` because they have an accession.
11. **The mechanical leaf rule picks wrong proteins in visible cases** (section 8): 4 of 84 searches found nothing, 9 proteins were picked for two steps each, and two picks have a protein name of another family.

## 8. Candidate tree leaves from other phyla (owner decision Q8; no tree built)

**Owner rule.** An unreviewed orthologue from Basidiomycota, Mucoromycota or Chytridiomycota may be added as a named tree leaf. It is never a reference and never enters a score floor. At most one per phylum per step. Each is flagged in a table with accession, taxon and why it was chosen.

**How the candidates were picked (MECHANICAL; `curation_scripts/antioxidant_ros/leaf_candidates.py`).** For each active step and each of the three phyla with no reference in the step: search UniProtKB for unreviewed, non-fragment entries of the phylum that carry the Pfam ids of the step and have a length between 0.8 times the shortest and 1.25 times the longest reference. First with the step EC number; if that gives nothing, without it. Take the first entry by annotation score. No sequence was fetched and no tree was built. The full table, with the organism, protein name, query, number of matching entries and the reason for each pick, is `analysis/pathway_census/refs/antioxidant_ros/candidate_tree_leaves.tsv` (93 rows = 31 steps x 3 phyla).

Result (MEASURED): 9 of 93 cells need no leaf (the step has a reference from that phylum). Of the 84 searches, **80 gave a candidate** and 4 gave none (`katg` and `yhb1` in Mucoromycota, `srx` and `yhb1` in Chytridiomycota). The 80 picks are 71 distinct proteins. 55 picks carry the step EC number; 25 do not. Candidates for CCS are not listed here: CCS belongs to the metal pathway `copper`.

| step | Basidiomycota | Mucoromycota | Chytridiomycota |
|---|---|---|---|
| `sod_cuzn` | (reference exists) | A0A0C9MSW7 | A0A0L0HHV4 |
| `sod_cu_only` | A0A067M5C9 | A0A0B7NQ85 | A0A0L0HUG3 |
| `sod_mn` | (reference exists) | A0A0B7N6H5 | A0A0L0HA13 |
| `cat_small` | A0A067MPF6 | A0A068SEU1 | A0ABQ8EUY8 |
| `cat_large_l1` | A0A165DKP1 | A0A068RUU1 | A0A0L0HHF4 |
| `cat_large_l2` | A0A165DKP1 | A0A068RUU1 | A0A0L0HHF4 |
| `katg` | (reference exists) | none found | A0A1Y2BEL0 |
| `ccp` | (reference exists) | A0A0B7NRY1 | A0A0L0HAY4 |
| `gpx` | A0A066VQF5 | A0A068RQL4 | A0A0L0HKM0 |
| `prx_typical_2cys` | A0A0K3CAW1 | A0A068RQ25 | A0ABR4NK15 |
| `prx_1cys` | A0A0K3CAW1 | A0A068RNI9 | A0ABR4NK15 |
| `prx_q` | A0A066VK44 | A0A068RNV0 | A0A0L0HPK3 |
| `prx5` | (reference exists) | A0A068RJ02 | A0A0L0H8N0 |
| `srx` | A0A095C4C0 | A0A068RVM7 | none found |
| `trx` | (reference exists) | A0A068RT22 | A0A0L0HMP6 |
| `trr` | A0A066W682 | A0A068RIX3 | A0A0L0HHL7 |
| `grx_dithiol` | A0A060SLR3 | A0A068SAU5 | A0A0L0HDT8 |
| `grx_monothiol` | A0A060S4L5 | A0A068SAU5 | A0A0L0H5F0 |
| `gst_family` | A0A8H6TP90 | A0A261Y4G8 | A0A0L0HEV4 |
| `gsh1` | A0A409VP54 | A0A0B7N9V7 | A0A0L0HC45 |
| `gsh2` | A0A067PDX4 | A0A068S3H9 | A0A0L0HKV1 |
| `glr` | A0A066VYG6 | A0A068RHM8 | A0A0L0HNF4 |
| `msra` | A0A060STC3 | A0A068RK31 | A0A0L0H564 |
| `msrb` | A0A060SGD4 | A0A068SC03 | A0A0L0HAH0 |
| `frmsr` | A0AAJ5YN41 | A0A8H7UMG8 | A0A0L0HTE0 |
| `alo1` | A0ABR2ZDV1 | I1CTN9 | A0ABQ8EZF5 |
| `egt1` | A0A060SRZ2 | A0A068S9E3 | A0A0L0HKZ9 |
| `aox` | (reference exists) | A0A068RYP6 | (reference exists) |
| `yhb1` | (reference exists) | none found | none found |
| `nox_a` | A0A060S2I1 | A0A0B7MUQ4 | A0A4P9X7L8 |
| `nox_b` | A0A060S2I1 | A0A0B7MUQ4 | A0A4P9X7L8 |

::: {.callout-warning}
## These are candidates to check, not leaves to use

A Pfam family can hold several steps, so a pick is a family member of the right size, not a shown member of the step. What the table already shows:

- **Nine proteins were picked for two steps each** (18 picks): all three picks of `cat_large_l1` equal those of `cat_large_l2`; all three of `nox_a` equal those of `nox_b`; two of `prx_typical_2cys` equal those of `prx_1cys`; the Mucoromycota pick of `grx_dithiol` equals that of `grx_monothiol`. The rule cannot tell these subfamilies apart. Only a tree can.
- **Two picks have a protein name of another family**: the Basidiomycota pick of `gst_family` (A0A8H6TP90, named "Signal peptidase complex catalytic subunit SEC11", 371 residues) and of `alo1` (A0ABR2ZDV1, named "AP-2 complex subunit sigma", 687 residues). Both carry the step EC number, so they may be fused gene models. Do not use them without a look at the sequence.
- The Mucoromycota and Chytridiomycota picks of `grx_dithiol` are named "Monothiol glutaredoxin-5". The NOX picks are named "FAD-binding FR-type domain-containing protein" and may be ferric reductases.
- The picks are concentrated in few genomes (for example *Spizellomyces punctatus* and *Lichtheimia corymbifera*), because the rule takes the best-annotated entry.

Before a candidate becomes a leaf, a person or a tree must confirm the subfamily. This was not done.
:::

## 9. Shared trees with the metal topic (owner decision Q10) and the glutaredoxin cross-reference (Q4)

The metal branch `pathway-census-metal` (worktree `DeltaGain_Fungi_wt_metal`) was read at commit `aa6103d`, not edited. Its accession lists below are from that commit.

**Cu/Zn-SOD-fold tree, and who owns CCS (settled by the ruling of 2026-11-26).** The CCS reference set lives once, in the metal pathway `copper`, step `ccs1`. The ROS set has no CCS step.

What was changed in the ROS set:

- The step `ccs` was removed from `pathways/antioxidant_ros.yaml` and parked (`refs/antioxidant_ros/parked/`, with its 6 references and 3 decoys). It was the only `role: auxiliary` step.
- The route `superoxide_removal` and the `sod_cuzn` step now say in their notes that CCS is read from `copper`/`ccs1`.
- **The joint tree is not broken.** CCS proteins were already decoys of the two ROS steps (P40202 and Q4X1K0 for `sod_cuzn`; Q4X1K0 for `sod_cu_only`), and they stay. So the ROS side of the tree still has CCS leaves that bound the SOD1 and SOD5 targets. The decoy reasons now name `ccs1` of the metal pathway as the owner.
- Nothing was changed on the metal branch.

One difference to hand over: the parked ROS `ccs` set has 6 references and the metal `ccs1` set has 5 (commit `aa6103d`). The one the metal set lacks is **Q75DD6** (CCS1 of *Eremothecium gossypii*; reviewed; UniProt evidence level `annotation_only`). Whether to add it is a decision for the metal set.

Sets to merge into the one shared tree:

| set | branch | references | decoys |
|---|---|---|---|
| `sod_cuzn` | ROS | P00445, P28758, P07509, Q9Y8D9, J9VLJ9, O59924 | Q5AD07, Q5AD05, P40202, Q4X1K0 |
| `sod_cu_only` | ROS | Q5AD07, Q5AD05, Q5ACV9, D4B5D4 | P00445, O59924, Q9Y8D9, Q4X1K0 |
| `ccs1` (pathway `copper`) | metal | P40202, Q10357, Q6FU61, Q6BZU2, Q4X1K0 | P00445, P38636 |
| `atx1` (pathway `copper`) | metal | P38636, O74735, Q4WTL5 | P40202, P38995 |

**NOX and ferric reductase tree.** Merge these reference sets into one tree:

| set | branch | references | decoys |
|---|---|---|---|
| `nox_a` | ROS | G2X9I0, Q8J0N4, B0BES1, Q7RW00 | G2XIE8, P32791, Q04800, Q5A446, P53109 |
| `nox_b` | ROS | G2XIE8, V5IKM9, F8WSD7 | G2X9I0, P32791, Q04800, P53109 |
| `ferric_reductase` (pathway `siderophore_iron`) | metal | P32791, P36033, Q08905, Q04800, Q4WR75, Q5A446, G2X8Y4 | G2X9I0, P04839, Q9FIJ0, P53109 |

Both sides treat AIM14 (P53109) as a decoy. The metal set adds two non-fungal NOX decoys (human CYBB, *Arabidopsis* RBOHD) that the ROS set does not have.

**Glutaredoxins (Q4).** The monothiol glutaredoxins Grx3, Grx4 and Grx5 are the step `grx_monothiol` of the ROS set only. They work in iron-sulfur cluster handling and iron sensing; the metal set leaves Grx3 and Grx4 out. A reader of the metal report who looks for them must come here.

## 10. Considered and excluded

| item | why it is not a step | status |
|---|---|---|
| Glutaredoxins Grx6, Grx7, Grx8 | reviewed entries exist for *S. cerevisiae* only (3 entries); decoys of the two glutaredoxin steps. | PROPOSED |
| "Putative haem-binding peroxidases" (CCP2 type) and hybrid-type B peroxidases | function not shown in the UniProt entries; decoys of `ccp` and `katg`. | owner: keep as decoys (Q6) |
| Lignin, manganese and versatile peroxidases (class II) | lignin degradation, not defence; decoys. | by the bounding rule |
| Dye-decolorising and unspecific peroxygenases | another project covers UPO; not antioxidant enzymes. | by the bounding rule |
| AIM14 (YNO1) | UniProt name "probable metalloreductase" but GO:0016175; decoy of `nox_a` and `nox_b`. | owner: keep as decoy (Q5) |
| Ferric reductases (FRE family) | metal topic; decoys of the NOX steps; shared tree. | owner: shared tree (Q10) |
| GST classes (omega, Ure2p, GTT1, GTT2) | one family-size observable instead. | owner: parked (Q3) |
| NoxR, cytosolic Mn SOD | no reference passes the machine rule. | owner: parked (Q7) |
| SOD1 copper chaperone CCS | the reference set lives in the metal pathway `copper` (step `ccs1`); CCS proteins are decoys here. | ruling: parked here |
| D-arabinose dehydrogenase ARA2 | aldo-keto reductase PF00248: 89 reviewed fungal entries. Not separable by profile. | PROPOSED |
| Egt2 (second ergothioneine enzyme) | aminotransferase class V PF00266: 55 reviewed fungal entries. Not separable by profile. | PROPOSED |
| EF1-gamma, MAK16, maleylacetoacetate isomerase | GST fold, another function; decoys of `gst_family` (MAK16 not included). | by the bounding rule |
| Transcription factors and kinases (Yap1, Skn7, Msn2/4, histidine kinases) | regulators; bZIP and kinase families are not a census step. | by the bounding rule |
| NADPH supply (pentose phosphate enzymes) | central metabolism. | by the bounding rule |
| Selenocysteine GPx | not visible in predicted proteins. | owner: blind spot accepted (Q11) |
| Metallothioneins (CUP1 carries GO:0004784 in UniProt) | metal topic. | by the bounding rule |

## 11. Risks that matter for the analysis goal

- **Presence will be uninformative for the core steps.** `sod_cuzn`, `sod_mn`, `ccp`, `trx`, `trr`, `gsh1`, `gsh2`, `glr`, `msra`, `msrb`, `grx_monothiol` are expected in nearly every genome (PROPOSED; not measured). Their observable is copy number, or an absence that needs a check. The steps expected to vary are `sod_cu_only`, the three catalase types, `katg`, `srx`, `aox`, `egt1`, `alo1`, `yhb1` and the NOX steps.
- **`gst_family` is one profile from mixed sequence types.** Its 13 references carry three different Pfam pairs (PF02798 plus PF00043: 8; PF13409 plus PF13410: 4; PF13409 plus PF00043: 1). One HMM built from all of them may be poor. A count of proteins with any GST Pfam domain gives the same observable another way (PROPOSED, not tested). The count will include maleylacetoacetate isomerase, elongation factor 1-gamma and cluster GSTs unless they are removed.
- **Short proteins.** `sod_cuzn` (154 residues in all 6 references), `gpx`, the four peroxiredoxins, `trx`, the glutaredoxins and `srx` (124 to 127) are short. Bit scores will be low and the margin to decoys may be small. A short gene is also missed more often by gene prediction, so an absence call is weak.
- **Promiscuous Pfam families** (reviewed fungal entries, MEASURED): PF00085 thioredoxin 39; PF07992 61; PF00175 118; PF00970 75; PF01565 108; PF08030 35 (2 are NADPH oxidases by name). The steps `trr`, `glr`, `yhb1`, `alo1`, `nox_a`, `nox_b` depend on a tree or a domain rule for this reason; `trx` is "family present" for this reason.
- **`make_min_scores`: nothing blocks.** The rule needs a decoy score only for a single-reference step. The one single-reference step, `frmsr`, has 2 decoys. The 4 steps with no decoy (`gsh1`, `gsh2`, `msra`, `msrb`) have 2 to 4 references and use the leave-one-out score. What the script will return is not known until step 2 is run.
- **Weak floors to expect.** `frmsr`: its 2 decoys are GAF domains inside histidine kinases of more than 2,300 residues; if they score near zero the floor is near zero. `gpx`: its 4 decoys share no Pfam id with the step.
- **Steps with no decoy: 4** (`gsh1`, `gsh2`, `msra`, `msrb`). No family member with another function was found. These are candidates for the "family present" label.
- **Selenocysteine (blind spot accepted, Q11).** A Sec codon is read as a stop in gene prediction. A Sec-GPx in an early-diverging fungus will be truncated or missing in the protein set. The census cannot separate "Cys GPx", "Sec GPx" and "no GPx" in those lineages. A nucleotide-level side check on early-diverging genomes is a later item.
- **Lateral transfer and contamination.** PMID 19614592 and 22698962 report a bacterial origin for KatG and for large-subunit catalases. A bacterial contig in an assembly gives a hit that looks real.
- **Paralogues of one species as references.** `sod_cu_only` (3 of 4 from *Candida albicans*); `gst_family` (6 of 13 from *S. cerevisiae*, 4 from *S. pombe*, and 3 URE2 orthologues from other yeasts).

## 12. What would change this, and what was not done

**What would change the design**

- If step 2 (scoring references and decoys against each step HMM) shows that the `neighbour_subfamily` decoys score above the lowest reference, the search cannot separate the subfamilies and everything rests on the trees. The test: `bin/score_refs_decoys.py` on this YAML with `--provisional`; read `leave_one_out` against the top decoy score for each of the 30 steps with 2 or more references.
- If the joint catalase tree does not give L1, L2 and small-subunit clades free of each other's references, the three catalase steps collapse to one step with a copy number. The test: one tree of the 16 catalase references and the 4 easC-type decoys; the outcome is read from `clade_report.json`.
- If SOD5-type and SOD1-type proteins do not separate, `sod_cu_only` cannot be called and the informative SOD observable is lost.
- If the `gst_family` profile misses one of the three GST sequence types among its own references (leave-one-out), replace the profile by a domain count.

**Not done here**

- No HMM build, no search, no SLURM job, no tree.
- No paper was read by a person. No full text was read. All 154 references and all 117 decoy rows have `verified: false`.
- No `kb/antioxidant_ros/` tables (compounds, reactions, evidence tiers with quoted sentences). `reactions: []` in every step. The evidence tiers T1 to T4 of the pigment pathways were not applied.
- No domain coordinates set (`region` is empty for every reference).
- No reference from Mucoromycota, Zoopagomycota or Blastocladiomycota. 1 from Chytridiomycota, 1 from Glomeromycota, 1 from Microsporidia. The candidate leaves of section 8 are not checked and not added.
- The shared trees of section 9 are not built.
- No definition test for this pathway under `tests/`. The schema change has tests (`tests/test_defs.py`, the `uniprot_checked` block). The full test suite was run on the branch after the last rebuild: 894 passed, 2 skipped.
- `curation_scripts/antioxidant_ros/` has no README; the module docstrings of `survey.py`, `literature.py`, `plan.py`, `build.py` and `leaf_candidates.py` describe the run order.

## 13. Open after the owner decisions

1. A person has to read the papers of the 19 candidates of section 5c before any reference can be `verified: true`. Who does it?
2. Should the metal step `ccs1` take Q75DD6 (section 9)?
3. `gst_family`: one profile from 13 mixed references (as now), or a count of proteins with a GST Pfam domain?
4. The candidate leaves of section 8 need a check of the subfamily before use. Who does it, and by which test?

## 14. Files

All paths are in the worktree `DeltaGain_Fungi_wt_ros`, branch `pathway-census-ros`.

| file | content |
|---|---|
| `analysis/pathway_census/pathways/antioxidant_ros.yaml` | the definition (generated; `verified: false`; 31 steps) |
| `analysis/pathway_census/pathway_census/defs.py`, `README.md`, `tests/test_defs.py` | the optional key `uniprot_checked` (identical to commit `aa6103d` of the metal branch) |
| `analysis/pathway_census/refs/antioxidant_ros/<step>.faa` | 31 reference FASTA files |
| `analysis/pathway_census/refs/antioxidant_ros/decoys/<step>.faa` | 27 decoy FASTA files (4 steps have no decoy) |
| `analysis/pathway_census/refs/antioxidant_ros/provenance.tsv`, `decoys/provenance.tsv` | the 9 columns of the other pathways plus `uniprot_checked` |
| `analysis/pathway_census/refs/antioxidant_ros/reference_details.tsv`, `decoys/decoy_details.tsv` | reviewed status, evidence level and basis, abstract columns, EC, Pfam, GO terms, signal peptide, phylum |
| `analysis/pathway_census/refs/antioxidant_ros/step_summary.tsv` | the counts of section 4 |
| `analysis/pathway_census/refs/antioxidant_ros/UNVERIFIED.md` | the candidates for human reading, every reference that fails the machine rule with the reason, flagged decoys |
| `analysis/pathway_census/refs/antioxidant_ros/candidates_for_human_reading.tsv` | the 19 proteins of section 5c (not verification) |
| `analysis/pathway_census/refs/antioxidant_ros/candidate_tree_leaves.tsv` | the 93 rows of section 8 |
| `analysis/pathway_census/refs/antioxidant_ros/parked/` | the 7 parked steps with `README.md` |
| `analysis/pathway_census/curation_scripts/antioxidant_ros/survey.py`, `literature.py`, `plan.py`, `build.py`, `leaf_candidates.py` | the reproducible scripts; `plan.py` holds every curator choice |
| `analysis/pathway_census/curation_scripts/antioxidant_ros/survey/` | GO and Pfam tables, the 1,294 reviewed fungal entries, PubMed records (abstract text is git-ignored) |
