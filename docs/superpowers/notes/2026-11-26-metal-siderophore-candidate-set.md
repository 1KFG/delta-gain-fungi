---
title: "Metal handling and siderophores: candidate gene set for the pathway census"
subtitle: "Review packet for the owner's gate. No HMM was built and no search was run."
date: 2026-11-26
author: "Stajich Lab (curation agent, branch pathway-census-metal)"
toc-depth: 3
---

::: {.callout-important}
## What this is, what it is not, and where it stops being reliable

- This is a **candidate gene set** for review. It is a list of steps, reference proteins and decoys. It is not a census result. No HMM was built, no search was run and no SLURM job was submitted.
- All six pathway files have `verified: false`. Every `copy_expect`, cut rule, placement rule and risk statement is PROPOSED.
- **`verified: true` on a reference is a machine rule, not a reading of the paper.** It means: reviewed UniProt entry, gene name found in the entry, an experimental evidence code (ECO:0000269) on the catalytic activity, disruption phenotype or function text, and a PMID that PubMed returns. No abstract was read to set a flag. 147 of 191 references pass; 44 do not.
- 8 abstracts were read (listed in section 7). Every other PMID in the files was checked for existence only.
- The evidence is uneven by metal. Iron has 26 steps and 98 references. Mercury and lead have no gene of their own: 0 reviewed fungal UniProt entries carry a mercury or lead GO term (8 terms checked). Chromium rests on one unreviewed entry.
- 105 GO terms were checked and gave 738 distinct reviewed fungal entries. Not all 738 were read. The broad terms (for example "metal ion transport", 308 entries) were used as a net, and only the entries listed in section 4 were screened one by one.
- The owner widened the topic on 2026-11-26 from iron and siderophores to all metals, and asked for a split by metal or function. This note covers the widened topic. The file `pathways/metal_siderophore.yaml` of the first brief was not written; six files replace it (section 2).
:::

## 1. Summary

MEASURED (from `analysis/pathway_census/refs/metal_topic/steps.tsv`, written by `curation_scripts/metal_siderophore/build.py`):

- **56 steps in 6 pathway files, 191 references, 126 decoys.**
- References: 147 `verified: true`, 44 `verified: false`. 175 of 191 are fungal; 16 are bacterial, plant or animal proteins and are never fungal evidence.
- Evidence level of the 191 references (UniProt evidence codes): 24 assay, 71 mutant phenotype, 52 experimental code on the function text only, 44 annotation only.
- Decoys: 125 `verified: true`, 1 `verified: false` (Q75QK1, unreviewed). The 126 decoy rows are 101 distinct proteins. 15 proteins are a reference of one step and a decoy of another step.
- `validate()` gives 0 errors for each of the 6 files. The test suite gives 887 passed, 2 skipped (`/usr/bin/python3.12 -m pytest analysis/pathway_census/tests`, 2026-11-26). No code was added under `bin/` or `pathway_census/`, so no test was added.

| Pathway file | Steps | References (fungal; verified) | Decoys (verified) |
|---|---|---|---|
| `siderophore_iron` | 25 | 94 (87; 81) | 90 (90) |
| `copper` | 7 | 37 (37; 26) | 10 (10) |
| `zinc` | 4 | 12 (11; 10) | 9 (9) |
| `manganese_nickel_cobalt` | 4 | 13 (13; 9) | 5 (5) |
| `heavy_metal_detox` | 7 | 18 (10; 16) | 12 (11) |
| `metallothionein` | 9 | 17 (17; 5) | 0 (0) |
| **Total** | **56** | **191 (175; 147)** | **126 (125)** |

Counts per metal. **A step that handles two metals is counted once for each metal, so this table does not sum to 56 steps.** It sums to 77 step-metal pairs. Source: `refs/metal_topic/counts_by_metal.tsv`.

| Metal | Steps | References (fungal; verified; UNVERIFIED) | Decoys (verified) | Comment |
|---|---|---|---|---|
| Fe | 26 | 98 (91; 85; 13) | 90 (90) | 25 steps of `siderophore_iron` plus `nramp_smf` |
| Cu | 19 | 73 (70; 46; 27) | 21 (20) | includes 8 metallothionein steps and the shared reductase and ferroxidase |
| Zn | 7 | 16 (15; 12; 4) | 9 (9) | |
| Cd | 7 | 19 (15; 17; 2) | 12 (11) | |
| Mn | 4 | 14 (14; 8; 6) | 4 (4) | |
| As | 4 | 12 (7; 12; 0) | 7 (6) | |
| Co | 3 | 9 (9; 9; 0) | 5 (5) | no cobalt-only step |
| Ag | 3 | 6 (6; 3; 3) | 4 (4) | no silver-only step; copper proteins only |
| Cr | 1 | 3 (1; 2; 1) | 0 (0) | thin: one unreviewed fungal entry |
| Ni | 1 | 2 (2; 2; 0) | 1 (1) | |
| Hg | 1 | 4 (4; 4; 0) | 2 (2) | `ycf1_abcc` only; no mercury evidence in the records |
| Pb | 1 | 4 (4; 4; 0) | 2 (2) | `ycf1_abcc` only; one paper title |

## 2. The split into six files, and why (PROPOSED)

The first brief asked for one file, `metal_siderophore.yaml`. The owner then asked for a split. The split is by metal where a metal has its own machinery, and by function where one machinery handles several metals.

| File | Content | Reason for a separate file |
|---|---|---|
| `siderophore_iron` | siderophore biosynthesis (hydroxamate, carboxylate, catecholate), siderophore uptake, reductive iron assimilation, low-affinity uptake, storage, iron regulators | the only part with reaction chains; the routes carry "type" signal (which siderophore class a genome can make) |
| `copper` | Ctr uptake, P1B-type ATPase, chaperones, copper-fist regulators | one metal, one set of families |
| `zinc` | ZIP uptake, CDF vacuolar transporters, Pra1 zincophore, Zng1 chaperone | one metal; Cot1 puts cobalt here too |
| `manganese_nickel_cobalt` | NRAMP, Pmr1, Gdt1, Nic1 | small, general divalent-metal transport; few steps per metal |
| `heavy_metal_detox` | phytochelatin, vacuolar ABC transporters, cadmium ATPase, arsenic resistance, chromate transporter | toxic metals; defined by detoxification, not by one metal |
| `metallothionein` | 9 metallothionein families | short proteins that need a different method; a separate file keeps their caveats out of the other files |

Two reading traps follow from the split:

1. **A route in these files is a module, not always a chain.** The census tool reads a route as a step order. Only the siderophore biosynthesis routes are chains. Each route note says which it is.
2. **Three steps are shared between metals and live in one file only.** `ferric_reductase` and `ferroxidase_fet3` (iron and copper) are in `siderophore_iron`. `vit_ccc1` (iron and manganese) is in `siderophore_iron`. `cdf_zrc1` (zinc, cobalt, cadmium) is in `zinc`. The per-metal table counts them under each metal.

The alternative is one file with all 56 steps. It was not chosen because the tool reports per pathway, and one report with 56 steps and 25 routes would mix chains and modules.

## 3. Bounding rule (PROPOSED)

A gene is in the set when all three conditions hold:

1. Its main recorded function is to take up, chelate, store, move, export or sense a metal or metalloid, or to make a molecule whose function is to bind a metal (siderophore, phytochelatin, metallothionein).
2. At least one fungal protein has a sequence record with gene-level information (a reviewed UniProt entry, or an unreviewed entry tied to a named paper).
3. The protein belongs to a family that a profile HMM can model. A step whose family is larger than its function gets decoys and a placement rule.

A gene is out when it only uses a metal as a cofactor, when it belongs to iron-sulphur cluster or heme biosynthesis, or when it belongs to the ROS topic.

**Boundary to the ROS / antioxidant topic** (curated by another agent). No SOD, catalase, peroxiredoxin, thioredoxin or glutathione enzyme is a reference here. The topics touch at these points:

| Point of contact | Decision here |
|---|---|
| Ccs1, the copper chaperone for Sod1 | step `ccs1` in `copper`; Sod1 (P00445) is a decoy of that step |
| Ferric reductases and NADPH oxidases (one family) | `ferric_reductase` is a step; NoxA (G2X9I0), human NOX2 and plant RBOHD are decoys |
| Ferritin and Ccc1 (protection against Fenton chemistry) | steps here, because the function is iron storage |
| Glutathione exchangers Gex1 and Gex2 (SIT family) | decoys of `sit_transporter` |
| Glutathione biosynthesis (gcs1, gsa1), monothiol glutaredoxins (Grx3, Grx4) | not steps; they carry cadmium and iron GO terms; left to the ROS topic |
| Yap1 | decoy of `hapx` |
| Phytochelatin synthase and Ycf1 (use glutathione or its conjugates) | steps here; the enzyme and transporter act on the metal complex |
| Iron-sulphur cluster assembly (Atm1, Isu1, Nfs1, frataxin) | not steps; Atm1 is a decoy of `hmt1_abcb` |

MEASURED reason for the care: the GO search for zinc and copper homeostasis returns the fungal Sod1 entries (for example O59924 carries GO:0055070, GO:0006878, GO:0006825 and GO:0006882). A list built from GO terms alone would put Sod1 in this topic.

## 4. Proposed step list

Columns: References = number (fungal; verified). Evidence = assay / mutant / function text only / annotation only, from UniProt evidence codes. Length = reference length in residues. Source: `refs/metal_topic/steps.tsv`. The cut rule and the risk text of each step are in the `lineage_note` of the YAML and in the `cut` and `risk` columns of `steps.tsv`.

### 4.1 `siderophore_iron` (25 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `orn_n5_monooxygenase` | Fe | 8 (8; 7) | 3/2/2/1 | 5 | single | yes | 431-649 |
| `sidi_mevalonyl_coa_ligase` | Fe | 2 (2; 2) | 0/2/0/0 | 4 | single | yes | 576-590 |
| `sidh_mevalonyl_coa_hydratase` | Fe | 2 (2; 2) | 0/2/0/0 | 2 | single | yes | 270-280 |
| `n5_transacylase_sidf` | Fe | 5 (5; 5) | 0/4/1/0 | 6 | single | yes | 427-462 |
| `n5_acetyltransferase_sidl` | Fe | 2 (2; 2) | 0/2/0/0 | 5 | single | yes | 484-529 |
| `sidg_fsc_acetyltransferase` | Fe | 1 (1; 1) | 0/1/0/0 | 2 | single | yes | 235 |
| `nrps_ferrichrome_type` | Fe | 8 (8; 7) | 0/5/2/1 | 8 | single | yes | 4114-5386 |
| `nrps_fusarinine_type` | Fe | 4 (4; 4) | 0/4/0/0 | 7 | single | yes | 1460-2083 |
| `nrps_coprinoferrin_type` | Fe | 2 (2; 2) | 0/1/1/0 | 6 | single | yes | 2410-2464 |
| `nis_rhizoferrin_synthetase` | Fe | 1 (1; 1) | 0/0/1/0 | 6 | single | yes | 634 |
| `entc_isochorismate_synthase` | Fe | 1 (0; 1) | 1/0/0/0 | 3 | single | yes | 391 |
| `entb_isochorismatase` | Fe | 1 (0; 1) | 1/0/0/0 | 1 | single | yes | 285 |
| `enta_dehydrogenase` | Fe | 1 (0; 1) | 1/0/0/0 | 1 | single | yes | 248 |
| `ente_dhb_amp_ligase` | Fe | 1 (0; 1) | 1/0/0/0 | 3 | single | yes | 536 |
| `entf_nrps` | Fe | 1 (0; 1) | 1/0/0/0 | 3 | single | yes | 1293 |
| `sit_transporter` | Fe | 10 (10; 10) | 0/2/8/0 | 7 | multi | yes | 577-659 |
| `ferric_reductase` | Fe, Cu | 7 (7; 6) | 1/3/2/1 | 4 | multi | yes | 564-760 |
| `ferroxidase_fet3` | Fe, Cu | 7 (7; 5) | 1/2/2/2 | 6 | multi | yes | 592-636 |
| `iron_permease_ftr1` | Fe | 7 (7; 5) | 0/3/2/2 | 0 | multi | no | 362-486 |
| `fet4_low_affinity` | Fe, Cu, Zn | 2 (2; 1) | 0/0/1/1 | 0 | single | no | 552-584 |
| `vit_ccc1` | Fe, Mn | 3 (3; 1) | 1/0/0/2 | 0 | single | no | 242-322 |
| `ferritin` | Fe | 4 (2; 2) | 1/0/1/2 | 2 | single | yes | 175-202 |
| `sre_gata_repressor` | Fe | 7 (7; 6) | 0/4/2/1 | 6 | single | yes | 517-1084 |
| `hapx` | Fe | 4 (4; 4) | 0/3/1/0 | 3 | single | yes | 295-704 |
| `aft` | Fe | 3 (3; 3) | 0/2/1/0 | 0 | multi | no | 416-798 |

How the steps give "type" signal (PROPOSED reading, no data yet):

- **Hydroxamate, extracellular (fusarinine or coprogen type):** `orn_n5_monooxygenase` + `sidi` + `sidh` + `n5_transacylase_sidf` + `nrps_fusarinine_type`; `sidg` adds the triacetylfusarinine C end product.
- **Hydroxamate, intracellular (ferrichrome type):** `orn_n5_monooxygenase` + `n5_acetyltransferase_sidl` + `nrps_ferrichrome_type`.
- **Hydroxamate, basidiomycete one-module type:** `orn_n5_monooxygenase` + `nrps_coprinoferrin_type`. Source: PMID 28842536 (abstract read) reports a "type VI siderophore synthetase family" as widespread in basidiomycetes.
- **Carboxylate (rhizoferrin):** `nis_rhizoferrin_synthetase`. Shown in *Rhizopus delemar* (PMID 28610916; UniProt I1C129). This is the NRPS-independent type.
- **Catecholate (enterobactin), bacterial origin:** the five `ent*` steps. PMID 30799038 (abstract read) reports the horizontal transfer of a siderophore biosynthesis operon from relatives of *Escherichia coli* into a group of budding yeasts (keywords: *Wickerhamiella*, *Starmerella*, enterobactin). PMID 38415839 (abstract read) names the group the *Wickerhamiella/Starmerella* clade and shows that the fungal transporter Enb1 imports enterobactin.
- **User without a producer:** `sit_transporter` present and no biosynthesis route (the state of *Saccharomyces cerevisiae*, whose four SIT entries are references).
- **Regulator type:** `sre_gata_repressor` and `hapx` against `aft`.

### 4.2 `copper` (7 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `ctr_transporter` | Cu | 9 (9; 7) | 2/3/2/2 | 0 | multi | no | 173-406 |
| `cu_atpase_p1b` | Cu, Ag | 4 (4; 3) | 0/3/0/1 | 4 | multi | yes | 904-1254 |
| `atx1` | Cu | 3 (3; 2) | 0/1/1/1 | 2 | single | yes | 68-79 |
| `ccs1` | Cu | 5 (5; 3) | 0/1/2/2 | 2 | single | yes | 234-297 |
| `cox17` | Cu | 3 (3; 2) | 0/1/1/1 | 0 | single | no | 69-76 |
| `sco1` | Cu | 3 (3; 1) | 0/1/0/2 | 0 | multi | no | 263-301 |
| `copper_fist_tf` | Cu | 10 (10; 8) | 0/4/4/2 | 2 | multi | yes | 225-1048 |

### 4.3 `zinc` (4 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `zip_zrt_uptake` | Zn | 4 (4; 4) | 1/2/1/0 | 3 | multi | yes | 376-468 |
| `cdf_zrc1` | Zn, Co, Cd | 3 (3; 3) | 1/2/0/0 | 4 | multi | yes | 387-442 |
| `pra1_zincophore` | Zn | 2 (2; 1) | 0/1/0/1 | 1 | single | yes | 299-310 |
| `zng1` | Zn | 3 (2; 2) | 2/0/0/1 | 1 | single | yes | 393-429 |

`pra1_zincophore` is the zinc analogue of a siderophore system: PMID 22761575 (abstract read) reports that Pra1 of *Candida albicans* is a secreted zinc scavenger that binds back to the cell through Zrt1, and that PRA1 and ZRT1 are syntenic. The *Aspergillus fumigatus* pair is aspf2 and zrfC (PMID 20038606, abstract read).

### 4.4 `manganese_nickel_cobalt` (4 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `nramp_smf` | Mn, Fe, Co, Cd | 4 (4; 4) | 2/0/2/0 | 0 | multi | no | 473-575 |
| `pmr1_p2a_atpase` | Mn | 4 (4; 2) | 0/1/1/2 | 4 | single | yes | 899-1061 |
| `gdt1` | Mn | 3 (3; 1) | 1/0/0/2 | 0 | single | no | 262-287 |
| `nicot_nic1` | Ni, Co | 2 (2; 2) | 0/1/1/0 | 1 | single | yes | 408-492 |

### 4.5 `heavy_metal_detox` (7 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `phytochelatin_synthase` | Cd, Cu, As | 4 (1; 4) | 1/1/2/0 | 1 | single | yes | 414-500 |
| `hmt1_abcb` | Cd | 2 (1; 1) | 0/1/0/1 | 2 | single | yes | 801-830 |
| `ycf1_abcc` | Cd, As, Hg, Pb | 4 (4; 4) | 1/2/1/0 | 2 | multi | yes | 1469-1559 |
| `pca1_cd_atpase` | Cd | 1 (1; 1) | 1/0/0/0 | 3 | single | yes | 1216 |
| `arr2_arsenate_reductase` | As | 1 (1; 1) | 0/0/1/0 | 2 | single | yes | 130 |
| `acr3_arsenite_efflux` | As | 3 (1; 3) | 0/1/2/0 | 2 | single | yes | 357-404 |
| `chromate_transporter_chr` | Cr | 3 (1; 2) | 0/0/2/1 | 0 | single | no | 401-560 |

Phytochelatin synthase is the clearest lineage marker in this file: PMID 25926993 (abstract read) states that PCS homologs have a wide distribution in fungi and that their absence in most Ascomycota and Basidiomycota can be explained by a small number of gene losses.

### 4.6 `metallothionein` (9 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `mt_type8` | Cu | 5 (5; 1) | 0/0/1/4 | 0 | multi | no | 24-27 |
| `mt_type9_cgla_mt1` | Cu, Ag | 1 (1; 0) | 0/0/0/1 | 0 | single | no | 63 |
| `mt_type10_cgla_mt2` | Cu, Ag | 1 (1; 0) | 0/0/0/1 | 0 | multi | no | 52 |
| `mt_type11_yarrowia` | Cu | 4 (4; 0) | 0/0/0/4 | 0 | multi | no | 54-55 |
| `mt_type12_cup1` | Cu, Cd | 1 (1; 0) | 0/0/0/1 | 0 | multi | no | 61 |
| `mt_type13_crs5` | Cu, Zn | 1 (1; 0) | 0/0/0/1 | 0 | single | no | 69 |
| `mt_zym1` | Zn | 1 (1; 1) | 0/0/1/0 | 0 | single | no | 50 |
| `mt_cmta` | Cu | 1 (1; 1) | 0/1/0/0 | 0 | single | no | 111 |
| `mt_cmt_cryptococcus` | Cu | 2 (2; 2) | 0/2/0/0 | 0 | multi | no | 122-183 |

UniProt has 22 reviewed fungal entries in the "metallothionein superfamily". They fall in 6 numbered types (8 to 13) and 3 families without a type. One step was made per family, because the families are not shown to be homologous and one alignment of all of them would not be meaningful. 17 of the 22 entries are references. The 5 that are not: P0CX81 (second copy of CUP1) and four CRS5 entries of other *Saccharomyces cerevisiae* strains (A6ZNN4, B3LJ84, C8ZHZ1, C7GLG0).

## 5. Design points for the analysis goal

### 5.1 Multi-domain proteins and the per-domain cut (PROPOSED)

- **NRPS steps (4 steps: three fungal types and `entf_nrps`).** The references are 1,293 to 5,386 residues and have 1 to 3 or more adenylation domains. They are stored full length. The proposal: build each step model from the first adenylation domain, and call the step by placing every adenylation domain hit on **one joint NRPS tree** with the references of all NRPS steps and the non-siderophore NRPS decoys (SidE, ACV synthetase, Lys2, HC-toxin synthetase, GliP, enniatin synthase). This follows the joint PKS tree of the melanin census.
- No cut was made here. UniProt gives adenylation Region features for some references and not for others: Q4WR82 (SidC) has three, O43103 (Sid2) and Q9P7T1 (Sib1) have none. The features that exist are in `refs/metal_topic/nrps_domain_features.tsv` (129 rows). A uniform cut needs a domain search of the references, which is an HMM run and was not done.
- **P1B-type ATPases (`cu_atpase_p1b`, `pca1_cd_atpase`).** Call from the ATPase core on one joint tree. The N-terminal heavy-metal-associated domain (PF00403) is also the whole of Atx1 and the first domain of Ccs1.
- **`ccs1`.** The call needs both domains. The second domain is Sod1-like, so a domain-only call would count Sod1.
- **Short DNA-binding domains (`sre_gata_repressor`, `copper_fist_tf`).** The domain cut gives about 35 to 40 residues. Placement on so short an alignment may not resolve the step.

### 5.2 Steps that need tree placement

37 of 56 steps are marked "placement: yes". 19 are marked "no": the 9 metallothionein steps and 10 steps for which no reviewed family member with another function was found (`iron_permease_ftr1`, `fet4_low_affinity`, `vit_ccc1`, `aft`, `ctr_transporter`, `cox17`, `sco1`, `nramp_smf`, `gdt1`, `chromate_transporter_chr`). "No decoy found" means that none was found in the reviewed entries that were screened. It does not show that the family has one function.

Three joint trees are needed, or one protein can be called in two steps:

1. NRPS adenylation domains: the 3 fungal NRPS steps and `entf_nrps`.
2. P1B-type ATPases: `cu_atpase_p1b` and `pca1_cd_atpase`.
3. Multicopper oxidases: `ferroxidase_fet3` here and `mco_abr1` / `laccase_abr2` of `melanin_dhn`. Abr1 (Q4WZB4) is a reference there and a decoy here.

### 5.3 Steps likely to be "family present" only (PROPOSED, no data)

`sidi_mevalonyl_coa_ligase` (adenylate-forming family), `sidh_mevalonyl_coa_hydratase` (enoyl-CoA hydratase family), `sidg_fsc_acetyltransferase` (GNAT), `enta_dehydrogenase` (short-chain dehydrogenase), `ycf1_abcc` (ABCC), `pmr1_p2a_atpase`, `sre_gata_repressor`, `atx1`, `arr2_arsenate_reductase` (rhodanese fold). For the siderophore steps, the gene cluster context is the stronger evidence than the family hit; the census has no cluster step yet.

### 5.4 Single-reference steps and the `min_score` rule

- 15 of 56 steps have one reference. 9 more have two.
- **6 steps have one reference and no decoy** (`mt_type9_cgla_mt1`, `mt_type10_cgla_mt2`, `mt_type12_cup1`, `mt_type13_crs5`, `mt_zym1`, `mt_cmta`). The owner's rule (2026-11-22) sets the cutoff of a single-reference step from its highest decoy score. For these 6 steps `bin/make_min_scores.py` will stop with an error. They need an owner decision before step 2.
- 5 steps have no fungal reference at all (the `ent*` steps). Their references are *Escherichia coli* proteins.

### 5.5 Risks that are specific to this topic

1. **Short genes.** The metallothioneins (24 to 183 residues), Atx1 (68 to 79) and Cox17 (69 to 76) are in the size range where gene prediction often fails. An absence in the protein set is weak evidence. The `absence_check` (tblastn) step is the control, and its `min_query_cover` and `min_bitscore` values were not tested on queries this short.
2. **Bacterial contamination.** The `ent*` steps, `nis_rhizoferrin_synthetase`, `acr3_arsenite_efflux` and `chromate_transporter_chr` have bacterial references or bacterial decoys. A hit on a bacterial contaminant scaffold looks like a horizontal transfer. A call needs the scaffold context, and the contamination flag of the census has no reference set yet.
3. **Tandem and repeat copies.** UniProt has two entries for two copies of CUP1. If an assembly collapses the copies, copy number is undercounted. UNVERIFIED for BFD assemblies.
4. **Transporter steps are tree regions.** For `sit_transporter`, `zip_zrt_uptake`, `cdf_zrc1` and `cu_atpase_p1b` the decoys are transporters of the same family with another substrate or another membrane. The owner's rule applies: a placement target is a tree region, not an ortholog set.

## 6. GO terms checked

MEASURED on 2026-11-26. Each id was looked up in QuickGO (name, aspect, obsolete flag). The count is the number of reviewed UniProtKB entries in Fungi (taxon 4751) returned by the search `(go:<id>) AND (taxonomy_id:4751) AND (reviewed:true)`. **The UniProt `go:` search includes descendant terms**, so a parent count contains its children. 105 ids were checked: 0 obsolete, 0 not found, 28 with a count of 0. Full table: `refs/metal_topic/go_terms.tsv`. Entries: `refs/metal_topic/go_reviewed_fungal.tsv` (2,051 rows, 738 distinct entries).

Format below: id, name, count.

**Siderophore and iron**

| GO id | Name | Reviewed fungal entries |
|---|---|---|
| GO:0019290 | siderophore biosynthetic process | 43 |
| GO:0019539 | hydroxymate-containing siderophore biosynthetic process | 23 |
| GO:0019540 | catechol-containing siderophore biosynthetic process | 0 |
| GO:0031169 | ferrichrome biosynthetic process | 23 |
| GO:0031172 | ornithine N5-monooxygenase activity | 13 |
| GO:0015891 | siderophore transport | 9 |
| GO:0044718 | siderophore transmembrane transport | 0 |
| GO:0015343 | siderophore-iron transmembrane transporter activity | 12 |
| GO:0015344 | siderophore uptake transmembrane transporter activity | 1 |
| GO:0033214 | siderophore-iron import into cell | 24 |
| GO:0033215 | reductive iron assimilation | 32 |
| GO:0000293 | ferric-chelate reductase activity | 34 |
| GO:0052851 | ferric-chelate reductase (NADPH) activity | 12 |
| GO:0004322 | ferroxidase activity | 18 |
| GO:0033573 | high-affinity iron permease complex | 19 |
| GO:0015092 | high-affinity ferric iron transmembrane transporter activity | 0 |
| GO:0061840 | high-affinity ferrous iron transmembrane transporter activity | 3 |
| GO:0005381 | iron ion transmembrane transporter activity | 17 |
| GO:0006826 | iron ion transport | 137 |
| GO:0006879 | intracellular iron ion homeostasis | 224 |
| GO:0140315 | iron ion sequestering activity | 0 |
| GO:1990461 | detoxification of iron ion | 1 |
| GO:0008199 | ferric iron binding | 11 |

**Copper, zinc, manganese**

| GO id | Name | Reviewed fungal entries |
|---|---|---|
| GO:0055070 | copper ion homeostasis | 41 |
| GO:0006878 | intracellular copper ion homeostasis | 37 |
| GO:0015677 | copper ion import | 23 |
| GO:0006825 | copper ion transport | 46 |
| GO:0016531 | copper chaperone activity | 18 |
| GO:0016532 | superoxide dismutase copper chaperone activity | 6 |
| GO:0010273 | detoxification of copper ion | 5 |
| GO:1990880 | cellular detoxification of copper ion | 1 |
| GO:0046688 | response to copper ion | 23 |
| GO:1990169 | stress response to copper ion | 6 |
| GO:0071280 | cellular response to copper ion | 15 |
| GO:0035874 | cellular response to copper ion starvation | 0 |
| GO:0006882 | intracellular zinc ion homeostasis | 38 |
| GO:0005385 | zinc ion transmembrane transporter activity | 15 |
| GO:0000006 | high-affinity zinc transmembrane transporter activity | 2 |
| GO:0000007 | low-affinity zinc ion transmembrane transporter activity | 1 |
| GO:0022883 | zinc efflux transmembrane transporter activity | 0 |
| GO:0140486 | zinc ion sequestering activity | 1 |
| GO:0010043 | response to zinc ion | 3 |
| GO:1990359 | stress response to zinc ion | 2 |
| GO:0071294 | cellular response to zinc ion | 1 |
| GO:0034224 | cellular response to zinc ion starvation | 5 |
| GO:0030026 | intracellular manganese ion homeostasis | 15 |
| GO:0006828 | manganese ion transport | 18 |
| GO:0071421 | manganese ion transmembrane transport | 17 |
| GO:0055071 | manganese ion homeostasis | 15 |

**Cadmium, arsenic, mercury, lead, nickel, cobalt, chromium, silver**

| GO id | Name | Reviewed fungal entries |
|---|---|---|
| GO:0046686 | response to cadmium ion | 51 |
| GO:1990170 | stress response to cadmium ion | 8 |
| GO:0071276 | cellular response to cadmium ion | 34 |
| GO:0015691 | cadmium ion transport | 6 |
| GO:0046870 | cadmium ion binding | 3 |
| GO:0071585 | detoxification of cadmium ion | 8 |
| GO:0098849 | cellular detoxification of cadmium ion | 6 |
| GO:0070574 | cadmium ion transmembrane transport | 5 |
| GO:0015086 | cadmium ion transmembrane transporter activity | 4 |
| GO:0046938 | phytochelatin biosynthetic process | 6 |
| GO:0016756 | glutathione gamma-glutamylcysteinyltransferase activity | 1 |
| GO:0071995 | phytochelatin import into vacuole | 3 |
| GO:0046685 | response to arsenic-containing substance | 22 |
| GO:0071243 | cellular response to arsenic-containing substance | 6 |
| GO:0071722 | detoxification of arsenic-containing substance | 0 |
| GO:0015700 | arsenite transport | 5 |
| GO:0008490 | arsenite secondary active transmembrane transporter activity | 0 |
| GO:0015105 | arsenite transmembrane transporter activity | 1 |
| GO:0030791 | arsenite methyltransferase activity | 0 |
| GO:0030611 | arsenate reductase activity | 1 |
| GO:0008794 | arsenate reductase (glutaredoxin) activity | 0 |
| GO:1903840 | response to arsenite(3-) | 0 |
| GO:0046689 | response to mercury ion | 0 |
| GO:0071288 | cellular response to mercury ion | 0 |
| GO:0015694 | mercury ion transport | 0 |
| GO:0050787 | detoxification of mercury ion | 0 |
| GO:0010288 | response to lead ion | 0 |
| GO:0071284 | cellular response to lead ion | 0 |
| GO:0015692 | lead ion transport | 0 |
| GO:0015094 | lead ion transmembrane transporter activity | 0 |
| GO:0010045 | response to nickel cation | 0 |
| GO:0071289 | cellular response to nickel ion | 0 |
| GO:0015675 | nickel cation transport | 2 |
| GO:0035444 | nickel cation transmembrane transport | 2 |
| GO:0015099 | nickel cation transmembrane transporter activity | 2 |
| GO:0016151 | nickel cation binding | 29 |
| GO:0035785 | intracellular nickel ion homeostasis | 0 |
| GO:0006824 | cobalt ion transport | 2 |
| GO:0006877 | intracellular cobalt ion homeostasis | 1 |
| GO:0010299 | detoxification of cobalt ion | 0 |
| GO:0032025 | response to cobalt ion | 1 |
| GO:0046687 | response to chromate | 0 |
| GO:0071247 | cellular response to chromate | 0 |
| GO:0015703 | chromate transport | 0 |
| GO:0015109 | chromate transmembrane transporter activity | 0 |
| GO:0010272 | response to silver ion | 2 |
| GO:0071292 | cellular response to silver ion | 2 |
| GO:0015673 | silver ion transport | 0 |

**General**

| GO id | Name | Reviewed fungal entries |
|---|---|---|
| GO:0030001 | metal ion transport | 308 |
| GO:0000041 | transition metal ion transport | 203 |
| GO:0010038 | response to metal ion | 140 |
| GO:0071248 | cellular response to metal ion | 72 |
| GO:0097501 | stress response to metal ion | 13 |
| GO:0016530 | metallochaperone activity | 83 |
| GO:0140487 | metal ion sequestering activity | 1 |
| GO:0006799 | polyphosphate biosynthetic process | 8 |

Reading trap: "nickel cation binding" has 29 entries, and "nickel cation transport" has 2. The 29 were not screened; a binding term is expected to return nickel enzymes (UNVERIFIED), which the bounding rule excludes. "Metallochaperone activity" has 83 entries; the screened list shows that most are Dph3 and the cytosolic iron-sulphur assembly factors Nbp35 and Cfd1, which are outside the bounding rule.

## 7. Literature that was read

According to PubMed, for the 8 papers whose abstracts were read:

| PMID | Used for | Link |
|---|---|---|
| 30799038 | bacterial siderophore operon in budding yeasts | [DOI](https://doi.org/10.1016/j.cell.2019.01.034) |
| 38415839 | Enb1 as the enterobactin importer; *Wickerhamiella/Starmerella* clade | [DOI](https://doi.org/10.1093/molbev/msae045) |
| 28842536 | basidiomycete one-module siderophore NRPS (CsNPS2, basidioferrin) | [DOI](https://doi.org/10.1128/AEM.01478-17) |
| 8706873 | mycelial ferritin of *Absidia spinosa* is a bacterioferritin | [DOI](https://doi.org/10.1016/0014-5793(96)00667-9) |
| 25926993 | phytochelatin synthase in *Sporobolomyces* and its distribution in fungi | [DOI](https://doi.org/10.1186/s40694-015-0013-3) |
| 22761575 | Pra1 zincophore of *Candida albicans* | [DOI](https://doi.org/10.1371/journal.ppat.1002777) |
| 20038606 | zrfC and aspf2 of *Aspergillus fumigatus* | [DOI](https://doi.org/10.1128/EC.00348-09) |
| 32727924 | siderophore genes and bacterial horizontal transfer in *Basidiobolus* | [DOI](https://doi.org/10.1534/g3.120.401516) |

PMIDs found by a PubMed search and used by title only (not read): 28610916 (rhizoferrin gene of *Rhizopus delemar*; also the evidence PMID of UniProt I1C129), 23085746 (*Neurospora crassa* chr-1), 26776948 and 29112921 (arsenic methyltransferase of *Westerdykella aurantiaca*), 12872132 (yeast YCF1 for lead and cadmium tolerance in plants), 14975765 (alr0975 of *Nostoc*), 6175618 (*Phycomyces blakesleeanus* ferritin), 19669622, 5032807, 20027864, 15837384 (mycoferritin of *Fusarium verticillioides*, *Mortierella alpina*, *Aspergillus flavus*, *Aspergillus parasiticus*), 42105604 (phosphate and iron/zinc toxicity). The PMIDs in the YAML `pmid` fields come from the UniProt records and were checked for existence in PubMed with esummary; all were returned.

## 8. Negative results

1. **Mercury: no fungal gene found.** 0 reviewed fungal entries for GO:0046689, GO:0071288, GO:0015694 and GO:0050787. A PubMed search for a fungal merA gave 112 hits; the 8 top titles are bacterial or plant-transgene papers. No step.
2. **Lead: no fungal gene of its own.** 0 reviewed fungal entries for the 4 lead GO terms. The only link is Ycf1, from one paper title (PMID 12872132). `ycf1_abcc` is listed for lead and mercury on that basis; this is weak.
3. **Silver: no silver-specific gene.** The 2 entries for "response to silver ion" are the *Candida glabrata* metallothioneins. A PubMed search for silver resistance and *Candida albicans* CRP1 gave 0 hits.
4. **Chromium: 0 reviewed fungal entries** for the 4 chromate GO terms. One step rests on an unreviewed *Neurospora crassa* entry (Q7S816) found by organism and Pfam family. That it is the CHR-1 protein of PMID 23085746 is UNVERIFIED.
5. **Arsenic methylation: 0 reviewed fungal entries** for GO:0030791. 80 unreviewed fungal entries carry the protein name; none was tied to the two *Westerdykella* papers. No step.
6. **Catecholate biosynthesis: 0 reviewed fungal entries** for GO:0019540. Three UniProt searches for the yeast ent proteins (one in *Starmerella bombicola*, two in Saccharomycotina) returned no biosynthesis entry. The `ent*` steps have bacterial references only.
7. **Ferritin: 0 reviewed fungal entries carry Pfam PF00210.** The only reviewed fungal ferritin records are two *Absidia spinosa* fragments of 40 and 33 residues. 274 unreviewed fungal entries have the family annotation "ferritin"; 2 were taken as references and both are `verified: false`.
8. **The full text of PMID 30799038 could not be obtained** through Europe PMC (`fetch_fulltext.py` printed `NO FULL TEXT`). So the list of ent genes that the yeasts carry is UNVERIFIED.
9. **The machine rule fails well-known proteins.** Ftr1 (P40088), Fet4 (P40988), Pmr1 (P13586), Cup1 (P0CX80), Cup2 (P15315) and Urbs1 (P40349) are `verified: false`, because their UniProt entries carry no ECO:0000269 code on the function, activity or phenotype text. 41 of the 44 unverified references are of this kind; 3 are unreviewed entries. This is a limit of the rule, not evidence against the proteins.
10. **No unique gene name was found for 2 proteins named in the brief.** "CRD1" of *Candida albicans*: the search returned the copper ATPase under the gene name CRP1, unreviewed only (A0A1D8PEI4, Q9UVL6). "fer4" of *Ustilago maydis* (named in the UniProt text of fer5): a search by gene name returned 0 entries.

## 9. Considered and not made a step

38 items, with the reason for each, are in `refs/metal_topic/considered_not_steps.tsv`. The groups:

- **Iron:** siderophore esterases EstB and SidJ (one reference each, siderophore use), heme uptake (Rbt5 and the CFEM family, Shu1), Fit mannoproteins, mitochondrial iron carriers Mrs3 / Mrs4 (mitochondrial carrier family), iron-sulphur cluster proteins, frataxin, Grx3 / Grx4, Cth1 / Cth2, the bacterial PvdA, the *Escherichia coli* bacterioferritin.
- **Copper:** Cox11, the *Candida albicans* Crp1 ATPase (unreviewed).
- **Zinc:** Zap1 and ZafA (C2H2 zinc fingers), Zps1 and the *Verticillium* ASPF2 (same Pfam family as Pra1, function not zinc scavenging in the record), zrfC (unreviewed).
- **Manganese:** Bsd2, Ypk9, Pho84.
- **Cadmium and arsenic:** Yor1, hmt2, gcs1 and gsa1 (glutathione synthesis), Arr1 / Yap8, Fps1, the fungal arsenic methyltransferase.
- **General:** Vtc4 (polyphosphate), organic acid chelation (no gene family identified), sulfate permeases (chromate).

## 10. Not done here

- No HMM build, no search, no placement, no SLURM job.
- No `kb/` tables (compounds, reactions, quoted sentences), so `reactions: []` in every step and no evidence tier (T1a to T4) was assigned. The decisive work: one quoted abstract sentence per (protein, function) link, as for the pigment pathways.
- No test file `tests/test_<pathway>_def.py`. The pigment pathways have one each. They were not written because no code was added; they would pin the YAML to the provenance tables.
- No pairwise identity between references and decoys. This would show which decoys are close enough to matter (the mycosporine curation measured it).
- No domain search of the NRPS references, so no adenylation domain cut.
- The 738 GO-derived entries were not all read. The entries under the specific terms were screened; the broad terms were not.
- Pfam and InterPro were used through the cross-references of the UniProt records and through UniProt searches by Pfam id for 11 families (PF00210, PF01758, PF02417, PF03824, PF04183, PF05023, PF08731, PF10297, PF13434, PF13523, PF13933). InterPro and NCBIfam (TIGRFAM) were not queried as separate sources, and no Pfam family name was fetched from InterPro. The Pfam ids in `domains_any` are ids from the records, without names.
- Unreviewed fungal entries were not searched for more diverse references, except for ferritin and the chromate transporter. Many steps have references from Ascomycota yeasts only (for example `nramp_smf`, `fet4_low_affinity`, `cdf_zrc1`).
- Outside the worktree: nothing was pushed, and no other worktree was changed.

## 11. What would change this

- Reading the papers behind the 44 `verified: false` references would move most of them to `verified: true` or show that the entry is annotation by similarity.
- The full text of PMID 30799038 would settle which ent genes to keep.
- A full-length fungal bacterioferritin record would split `ferritin` into two steps.
- A pairwise identity table could show that some decoys are too far from the references to bound a target; those steps would need closer decoys.
- A first search on a small genome set would show which of the steps in section 5.3 are "family present". That is after the gate.

## 12. Questions for the owner

1. **Split.** Accept the six files of section 2? The alternatives: one file, or `metallothionein` merged into `copper` (8 of its 9 steps are copper).
2. **Routes as modules.** Accept routes that are functional groups and not chains, with the statement in each route note?
3. **`verified` rule.** Accept the machine rule (UniProt experimental evidence code plus PMID existence) for this topic, or require one read abstract per reference as for the pigments? The second choice needs about 147 abstracts read for the passing references and a decision for the 44 that fail.
4. **Metallothioneins.** Six steps have one reference and no decoy, so the `min_score` rule gives no cutoff. Options: (a) leave them out of the HMM census and handle metallothioneins by a separate short-ORF scan; (b) set a floor by another rule; (c) keep only the three multi-reference families. Which?
5. **Enterobactin steps.** Keep five steps with bacterial references, or wait until the yeast sequences are fetched from the genomes of the paper? Bacterial contamination gives the same hits.
6. **NRPS cut.** Accept the adenylation-domain rule and one joint NRPS tree for the four NRPS steps? It needs a domain search of the references first.
7. **Joint trees across pathways.** `ferroxidase_fet3` and the melanin step `mco_abr1` share a family. Should the metal census reuse the melanin multicopper oxidase tree?
8. **Steps with no evidence of their own.** Keep `ycf1_abcc` tagged for mercury and lead (one paper title, no GO term), or tag it for cadmium and arsenic only?
9. **Chromate.** Keep `chromate_transporter_chr` (one unreviewed fungal entry, direction is uptake) or drop it?
10. **Shared and control steps.** Keep `cox17` and `sco1` (expected in almost every aerobic fungus, little composition signal) as controls for short-gene recovery, or drop them? Keep `pmr1_p2a_atpase` and `gdt1` (calcium is the main substrate in the records)?
11. **Not included.** Add heme uptake (CFEM hemophores), the siderophore esterases (EstB, SidJ), polyphosphate (Vtc4) or the zinc regulators (Zap1 / ZafA)? Each is in the considered table with the reason it is out.
12. **Regulators.** Keep the four regulator steps (`sre_gata_repressor`, `hapx`, `aft`, `copper_fist_tf`) although the DNA-binding domains are short and placement may fail?

## 13. Files

All under `analysis/pathway_census/` on branch `pathway-census-metal`:

- `pathways/{siderophore_iron,copper,zinc,manganese_nickel_cobalt,heavy_metal_detox,metallothionein}.yaml`
- `refs/<id>/<step>.faa`, `refs/<id>/provenance.tsv`, `refs/<id>/decoys/<step>.faa`, `refs/<id>/decoys/provenance.tsv`, `refs/<id>/UNVERIFIED.md` for each of the six ids
- `refs/metal_topic/steps.tsv`, `counts_by_pathway.tsv`, `counts_by_metal.tsv`, `go_terms.tsv`, `go_reviewed_fungal.tsv`, `considered_not_steps.tsv`, `nrps_domain_features.tsv`
- `curation_scripts/metal_siderophore/` (`plan.py`, `build.py`, `go_terms.py`, `h.py`, search and display helpers, `README.md`)

To rebuild: `cd analysis/pathway_census/curation_scripts/metal_siderophore && /usr/bin/python3.12 go_terms.py && /usr/bin/python3.12 build.py`. UniProt changes between releases, so a rebuild on a later date can change entry versions, evidence codes and counts.
