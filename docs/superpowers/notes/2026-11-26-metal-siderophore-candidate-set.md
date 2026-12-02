---
title: "Metal handling and siderophores: candidate gene set for the pathway census"
subtitle: "Review packet for the owner's gate. Written before any HMM was built; steps 1 and 2 followed (see 2026-11-26-metal-step2.md)."
date: 2026-11-26
author: "Stajich Lab (curation agent, branch pathway-census-metal)"
toc-depth: 3
---

::: {.callout-important}
## What this is, what it is not, and where it stops being reliable

- This is a **candidate gene set** for review. It is a list of steps, reference proteins and decoys. It is not a census result. When this note was first written, no HMM was built, no search was run and no SLURM job was submitted. Later the same day step 1 and step 2 were run (`2026-11-26-metal-step2.md`); no genome search was run.
- All six pathway files have `verified: false`. Every `copy_expect`, cut rule, placement rule and risk statement is PROPOSED.
- **Two flags with two meanings** (owner decision, 2026-11-26; section 0):
  - `verified: true` means that a person read the paper of the reference. **0 of 140 references** have it. Two had it (from abstracts read by the curation agent) and were set to false on 2026-11-26 (section 0, later decisions). No decoy has it.
  - `uniprot_checked: true` is a **machine rule**; no paper was read for it. For a reference: reviewed UniProt entry, gene name found in the entry, an experimental evidence code (ECO:0000269) on the catalytic activity, disruption phenotype or function text of the entry, and a PMID for that evidence that PubMed returns. 111 of 140 references pass; 29 do not. For a decoy: reviewed entry, gene name found in the entry, not a reference of the same step. 99 of 100 pass.
- 8 abstracts were read (section 7). Every other PMID in the files was checked for existence only.
- The evidence is uneven by metal. Iron has 18 steps and 79 references. Mercury and lead have no gene of their own: 0 reviewed fungal UniProt entries carry a mercury or lead GO term (8 terms checked). Mercury, lead and chromium have no census step (section 0).
- 105 GO terms were checked and gave 738 distinct reviewed fungal entries. Not all 738 were read. The broad terms (for example "metal ion transport", 308 entries) were used as a net, and only the entries under the specific terms were screened one by one.
- The owner widened the topic on 2026-11-26 from iron and siderophores to all metals, and asked for a split by metal or function. The file `pathways/metal_siderophore.yaml` of the first brief was not written; six files replace it (section 2).
- **20 of the 56 curated entries are not census steps** (owner decisions, section 0): 14 parked entries and 6 single-reference metallothionein families. They are kept in marked folders, they are not searched, and they are not counted in the tables below. So this census cannot report catecholate siderophores, iron or copper regulators, mitochondrial copper chaperones, Golgi manganese transport or chromate transport.
:::

## 0. Owner decisions (2026-11-26)

Source: the owner's answers to the questions of the first version of this note, relayed by the coordinating session in four messages on 2026-11-26. The owner stated that all of them will be revisited in later iterations, so parked items are kept and not deleted. All files were regenerated with `build.py` after these decisions; nothing was edited by hand.

| Question (first version) | Decision | Applied as |
|---|---|---|
| Q1, split | The six-file split is accepted as it is. | No change. |
| Q3, the `verified` rule | The machine rule must not be called `verified`. In this repository `verified: true` means that a person read the paper for that reference. | New optional key `uniprot_checked` (YAML bool) on a reference and on a decoy, in `pathway_census/defs.py` (backward compatible; 5 new tests in `tests/test_defs.py`; README schema paragraph updated). The machine-rule result moved to `uniprot_checked`. `verified` was false for every reference and decoy, except the 2 references whose supporting abstract was read (below). Those 2 were set to false later the same day (later decisions, below). |
| Q4, metallothioneins | Keep as HMM census steps only the three families with more than one reference. Move the other six to a documented short-ORF scan list. | `metallothionein.yaml` has 3 steps. The 6 single-reference families are in `refs/metallothionein/short_orf_scan/` (FASTA, `provenance.tsv`, `README.md`). The scan is a later, separate method and is not done here. |
| Q5, enterobactin | Park the five steps. Keep them, do not search them. They wait for yeast sequences. | The 5 steps and the route `catecholate_enterobactin_hgt` are out of `siderophore_iron.yaml`. References and decoys are in `refs/siderophore_iron/parked_enterobactin/` (section 4.7). |
| Q2, routes as modules | Accepted. | Stated in the header and in the route notes of each YAML. A route whose steps are all parked is not written. |
| Q6 and Q7, joint trees | Three joint trees accepted: the NRPS adenylation-domain tree (the adenylation-domain cut rule is accepted as PROPOSED), the P1B-type ATPase tree, and the multicopper oxidase tree of the melanin census, reused. | Stated in the cut text of the 3 NRPS steps, of `cu_atpase_p1b` and `pca1_cd_atpase`, and of `ferroxidase_fet3`. The melanin calls may need a rerun on the joint tree for consistency. **That rerun is not done here.** No tree was built. |
| Q8, mercury and lead | Keep `ycf1_abcc`; tag it for arsenic and cadmium only. Mercury and lead are recorded as "literature only, no gene-level evidence". | `metals` of the step is Cd, As. No Hg or Pb row in the metal table. |
| Q9, chromate | Park `chromate_transporter_chr`. | `refs/heavy_metal_detox/parked/`. |
| Q10, control and calcium steps | Park `cox17`, `sco1`, `pmr1_p2a_atpase`, `gdt1`. | `refs/copper/parked/` and `refs/manganese_nickel_cobalt/parked/`. |
| Q11, not included | Do not add heme uptake, siderophore esterases, polyphosphate or zinc regulators now. | They stay in `refs/metal_topic/considered_not_steps.tsv`. |
| Q12, regulators | Park the four regulator steps. | `sre_gata_repressor`, `hapx`, `aft` in `refs/siderophore_iron/parked/`; `copper_fist_tf` in `refs/copper/parked/`. |

Each parked folder has a `README.md` that lists why each entry is parked and what would unpark it. Section 4.7 lists all of them.

**The 2 references that had `verified: true` (history; both are false since the later decision below).** The rule: the abstract was read on 2026-11-26, it names the protein and the organism of the entry, it states an assay or a mutant phenotype, and the UniProt entry cites the paper. This is an abstract read by the curation agent, not a full paper read by a person; the owner may want to hold these two at `false` as well (question 3 in section 12).

| Step | Accession | Protein, organism | PMID | What the abstract states |
|---|---|---|---|---|
| `nrps_coprinoferrin_type` | A0A248AFK6 | NPS2 (CsNPS2), *Ceriporiopsis subvermispora* B | 28842536 | the full-length enzyme made the linear trimer basidioferrin in vitro |
| `pra1_zincophore` | P87020 | Pra1, *Candida albicans* | 22761575 | recombinant Pra1 bound zinc in vitro; deletion of PRA1 prevented sequestration and use of host zinc |

### Later decisions (2026-11-26, after the first answers)

| Question | Decision | Applied as |
|---|---|---|
| Question 1 of section 12: the 2 `verified: true` references | Set both to `false`. `verified: true` means that a person read the paper; these rested on an abstract read by an agent. | `plan.READ_ABSTRACT` is empty and `build.py` regenerated the files. A0A248AFK6 (NPS2) and P87020 (Pra1) are `verified: false`. The `pmid` of P87020 is now the evidence PMID of the UniProt record (9440517). Human-verified references: 0 of 140. |
| Question 2 of section 12: the 3 remaining metallothionein steps | Kept as steps. | No change. |
| Step 2 result: `sidg_fsc_acetyltransferase` | Parked (owner, 2026-11-26): `refs/siderophore_iron/parked/`. It has one reference and no decoy scores against its HMM. | Removed from the YAML. |
| Step 2 result: `mt_type8` | Moved to the short-ORF scan list (owner, 2026-11-26): its floor of 6.9 bits was unusable. | Removed from the YAML; now in `refs/metallothionein/short_orf_scan/`. `metallothionein.yaml` keeps `mt_type11_yarrowia` and `mt_cmt_cryptococcus`. |
| Order of work (question 4) | Build step HMMs and run step 2 for the six pathways. The adenylation-domain cut comes first. Do not run the genome search. | Done: `2026-11-26-metal-step2.md`. The 3 NRPS steps are cut to the first A domain (Pfam PF00501). |

Abstracts read that set no flag: PMID 20038606 names aspf2 of *Aspergillus fumigatus*, but the entry P79017 does not cite it and carries no gene name aspf2. PMID 38415839 shows Enb1 of *Starmerella bombicola*; the reference Q08299 is the *Saccharomyces cerevisiae* protein. PMID 25926993 (*Sporobolomyces* PCS1), 8706873 (*Absidia spinosa* ferritin), 30799038 and 32727924 support no reference of the set.

## 1. Summary

**Counts after the two moves of 2026-11-26 (see `2026-11-26-metal-step2.md`, section 13).** `sidg_fsc_acetyltransferase` and `mt_type8` are out of the YAML. Now: **34 steps** (siderophore_iron 16, copper 4, zinc 4, manganese_nickel_cobalt 2, heavy_metal_detox 6, metallothionein 2), **134 references** (125 fungal; 109 UniProt-checked, 25 not; 0 `verified`), **98 decoys** (97 UniProt-checked). Parked or set aside: 22 entries (MEASURED, `refs/metal_topic/counts_by_pathway.tsv`). The tables and counts below are the state before the two moves, unless stated.

MEASURED (from `analysis/pathway_census/refs/metal_topic/steps.tsv`, `counts_by_pathway.tsv` and `counts_by_metal.tsv`, written by `curation_scripts/metal_siderophore/build.py`):

- **36 steps in 6 pathway files, 140 references, 100 decoys.** (The curation holds 56 entries and 191 references; 20 entries with 51 references and 26 decoys are parked or set aside.)
- References: **0 human-verified** (`verified: true`; two were set to false on 2026-11-26); **111 UniProt-checked (machine rule)**, 29 not UniProt-checked. 131 of 140 are fungal; 9 are bacterial, plant or animal proteins and are never fungal evidence.
- Evidence level of the 140 references (UniProt evidence codes, not a reading of papers): 18 assay, 54 mutant phenotype, 39 experimental code on the function text only, 29 annotation only.
- Decoys: 0 human-verified; 99 UniProt-checked (machine rule), 1 not (Q75QK1, unreviewed). The 100 decoy rows are 83 distinct proteins. 12 proteins are a reference of one step and a decoy of another step.
- Not steps: 20 entries with 51 references and 26 decoys (14 parked entries in 5 folders, 6 metallothionein families for a short-ORF scan). All 51 references have `verified: false`; 36 are UniProt-checked (machine rule).
- `validate()` gives 0 errors for each of the 6 files. The test suite result is in section 13.

Columns: "UniProt-checked" and "not checked" are the machine rule. "Read" is `verified: true`.

| Pathway file | Steps | References | fungal | UniProt-checked | not checked | Read (`verified`) | Decoys | UniProt-checked | Read |
|---|---|---|---|---|---|---|---|---|---|
| `siderophore_iron` | 17 | 75 | 73 | 63 | 12 | 0 | 70 | 70 | 0 |
| `copper` | 4 | 21 | 21 | 15 | 6 | 0 | 8 | 8 | 0 |
| `zinc` | 4 | 12 | 11 | 10 | 2 | 0 | 9 | 9 | 0 |
| `manganese_nickel_cobalt` | 2 | 6 | 6 | 6 | 0 | 0 | 1 | 1 | 0 |
| `heavy_metal_detox` | 6 | 15 | 9 | 14 | 1 | 0 | 12 | 11 | 0 |
| `metallothionein` | 3 | 11 | 11 | 3 | 8 | 0 | 0 | 0 | 0 |
| **Total** | **36** | **140** | **131** | **111** | **29** | **0** | **100** | **99** | **0** |

Counts per metal. **A step that handles two metals is counted once for each metal, so this table does not sum to 36 steps.** It sums to 51 step-metal pairs.

| Metal | Steps | References | fungal | UniProt-checked | not checked | Read (`verified`) | Decoys | UniProt-checked | Read |
|---|---|---|---|---|---|---|---|---|---|
| Ag | 1 | 4 | 4 | 3 | 1 | 0 | 4 | 4 | 0 |
| As | 4 | 12 | 7 | 12 | 0 | 0 | 7 | 6 | 0 |
| Cd | 6 | 18 | 14 | 17 | 1 | 0 | 12 | 11 | 0 |
| Co | 3 | 9 | 9 | 9 | 0 | 0 | 5 | 5 | 0 |
| Cu | 11 | 52 | 49 | 34 | 18 | 0 | 19 | 18 | 0 |
| Fe | 18 | 79 | 77 | 67 | 12 | 0 | 70 | 70 | 0 |
| Mn | 2 | 7 | 7 | 5 | 2 | 0 | 0 | 0 | 0 |
| Ni | 1 | 2 | 2 | 2 | 0 | 0 | 1 | 1 | 0 |
| Zn | 5 | 14 | 13 | 11 | 3 | 0 | 9 | 9 | 0 |

Comments on the metal table: Fe is the 17 steps of `siderophore_iron` plus `nramp_smf`. Cu is the 4 steps of `copper`, the 3 metallothionein steps, the shared reductase, ferroxidase and Fet4, and phytochelatin synthase. Mn is `nramp_smf` and `vit_ccc1`. Co has no cobalt-only step. Ag is `cu_atpase_p1b` only. **Hg, Pb and Cr have no row**: mercury and lead are literature only, with no gene-level evidence, and the chromate step is parked.

## 2. The split into six files, and why (accepted by the owner, 2026-11-26)

The first brief asked for one file, `metal_siderophore.yaml`. The owner then asked for a split. The split is by metal where a metal has its own machinery, and by function where one machinery handles several metals.

| File | Content | Reason for a separate file |
|---|---|---|
| `siderophore_iron` | siderophore biosynthesis (hydroxamate, carboxylate), siderophore uptake, reductive iron assimilation, low-affinity uptake, storage | the only part with reaction chains; the routes carry "type" signal (which siderophore class a genome can make) |
| `copper` | Ctr uptake, P1B-type ATPase, the chaperones Atx1 and Ccs1 | one metal, one set of families |
| `zinc` | ZIP uptake, CDF vacuolar transporters, Pra1 zincophore, Zng1 chaperone | one metal; Cot1 puts cobalt here too |
| `manganese_nickel_cobalt` | NRAMP, Nic1 | small, general divalent-metal transport; few steps per metal |
| `heavy_metal_detox` | phytochelatin, vacuolar ABC transporters, cadmium ATPase, arsenic resistance | toxic metals; defined by detoxification, not by one metal |
| `metallothionein` | 3 metallothionein families with more than one reference | short proteins; a separate file keeps their caveats out of the other files |

Two reading traps follow from the split:

1. **A route in these files is a module, not always a chain** (accepted by the owner). The census tool reads a route as a step order. Only the siderophore biosynthesis routes are chains. Each route note says which it is.
2. **Four steps are shared between metals and live in one file only.** `ferric_reductase`, `ferroxidase_fet3` (iron and copper), `fet4_low_affinity` (iron, copper, zinc) and `vit_ccc1` (iron and manganese) are in `siderophore_iron`. `cdf_zrc1` (zinc, cobalt, cadmium) is in `zinc`. The per-metal table counts them under each metal.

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
| Yap1 | decoy of the parked entry `hapx` |
| Phytochelatin synthase and Ycf1 (use glutathione or its conjugates) | steps here; the enzyme and transporter act on the metal complex |
| Iron-sulphur cluster assembly (Atm1, Isu1, Nfs1, frataxin) | not steps; Atm1 is a decoy of `hmt1_abcb` |

MEASURED reason for the care: the GO search for zinc and copper homeostasis returns the fungal Sod1 entries (for example O59924 carries GO:0055070, GO:0006878, GO:0006825 and GO:0006882). A list built from GO terms alone would put Sod1 in this topic.

## 4. Step list

Columns: References = number (fungal; UniProt-checked by the machine rule; read, that is `verified: true`). Evidence = assay / mutant / function text only / annotation only, from UniProt evidence codes. Length = reference length in residues. Source: `refs/metal_topic/steps.tsv`. The cut rule and the risk text of each step are in the `lineage_note` of the YAML and in the `cut` and `risk` columns of `steps.tsv`.

### 4.1 `siderophore_iron` (17 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `orn_n5_monooxygenase` | Fe | 8 (8; 7; 0) | 3/2/2/1 | 5 | single | yes | 431-649 |
| `sidi_mevalonyl_coa_ligase` | Fe | 2 (2; 2; 0) | 0/2/0/0 | 4 | single | yes | 576-590 |
| `sidh_mevalonyl_coa_hydratase` | Fe | 2 (2; 2; 0) | 0/2/0/0 | 2 | single | yes | 270-280 |
| `n5_transacylase_sidf` | Fe | 5 (5; 5; 0) | 0/4/1/0 | 6 | single | yes | 427-462 |
| `n5_acetyltransferase_sidl` | Fe | 2 (2; 2; 0) | 0/2/0/0 | 5 | single | yes | 484-529 |
| `sidg_fsc_acetyltransferase` | Fe | 1 (1; 1; 0) | 0/1/0/0 | 2 | single | yes | 235 |
| `nrps_ferrichrome_type` | Fe | 8 (8; 7; 0) | 0/5/2/1 | 8 | single | yes | 4114-5386 |
| `nrps_fusarinine_type` | Fe | 4 (4; 4; 0) | 0/4/0/0 | 7 | single | yes | 1460-2083 |
| `nrps_coprinoferrin_type` | Fe | 2 (2; 2; 0) | 0/1/1/0 | 6 | single | yes | 2410-2464 |
| `nis_rhizoferrin_synthetase` | Fe | 1 (1; 1; 0) | 0/0/1/0 | 6 | single | yes | 634 |
| `sit_transporter` | Fe | 10 (10; 10; 0) | 0/2/8/0 | 7 | multi | yes | 577-659 |
| `ferric_reductase` | Fe, Cu | 7 (7; 6; 0) | 1/3/2/1 | 4 | multi | yes | 564-760 |
| `ferroxidase_fet3` | Fe, Cu | 7 (7; 5; 0) | 1/2/2/2 | 6 | multi | yes | 592-636 |
| `iron_permease_ftr1` | Fe | 7 (7; 5; 0) | 0/3/2/2 | 0 | multi | no | 362-486 |
| `fet4_low_affinity` | Fe, Cu, Zn | 2 (2; 1; 0) | 0/0/1/1 | 0 | single | no | 552-584 |
| `vit_ccc1` | Fe, Mn | 3 (3; 1; 0) | 1/0/0/2 | 0 | single | no | 242-322 |
| `ferritin` | Fe | 4 (2; 2; 0) | 1/0/1/2 | 2 | single | yes | 175-202 |

How the steps give "type" signal (PROPOSED reading, no data yet):

- **Hydroxamate, extracellular (fusarinine or coprogen type):** `orn_n5_monooxygenase` + `sidi` + `sidh` + `n5_transacylase_sidf` + `nrps_fusarinine_type`; `sidg` adds the triacetylfusarinine C end product.
- **Hydroxamate, intracellular (ferrichrome type):** `orn_n5_monooxygenase` + `n5_acetyltransferase_sidl` + `nrps_ferrichrome_type`.
- **Hydroxamate, basidiomycete one-module type:** `orn_n5_monooxygenase` + `nrps_coprinoferrin_type`. Source: PMID 28842536 (abstract read) reports a "type VI siderophore synthetase family" as widespread in basidiomycetes.
- **Carboxylate (rhizoferrin):** `nis_rhizoferrin_synthetase`. Shown in *Rhizopus delemar* (PMID 28610916, title read; UniProt I1C129). This is the NRPS-independent type.
- **Catecholate (enterobactin), bacterial origin:** parked, not searched (section 4.7). So the census as defined here **cannot** report the catecholate type.
- **User without a producer:** `sit_transporter` present and no biosynthesis route (the state of *Saccharomyces cerevisiae*, whose four SIT entries are references).
- **Regulator type** (SreA / HapX against Aft): parked, not searched (section 4.7).

### 4.2 `copper` (4 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `ctr_transporter` | Cu | 9 (9; 7; 0) | 2/3/2/2 | 0 | multi | no | 173-406 |
| `cu_atpase_p1b` | Cu, Ag | 4 (4; 3; 0) | 0/3/0/1 | 4 | multi | yes | 904-1254 |
| `atx1` | Cu | 3 (3; 2; 0) | 0/1/1/1 | 2 | single | yes | 68-79 |
| `ccs1` | Cu | 5 (5; 3; 0) | 0/1/2/2 | 2 | single | yes | 234-297 |

### 4.3 `zinc` (4 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `zip_zrt_uptake` | Zn | 4 (4; 4; 0) | 1/2/1/0 | 3 | multi | yes | 376-468 |
| `cdf_zrc1` | Zn, Co, Cd | 3 (3; 3; 0) | 1/2/0/0 | 4 | multi | yes | 387-442 |
| `pra1_zincophore` | Zn | 2 (2; 1; 0) | 0/1/0/1 | 1 | single | yes | 299-310 |
| `zng1` | Zn | 3 (2; 2; 0) | 2/0/0/1 | 1 | single | yes | 393-429 |

`pra1_zincophore` is the zinc analogue of a siderophore system: PMID 22761575 (abstract read) reports that Pra1 of *Candida albicans* is a secreted zinc scavenger that binds back to the cell through Zrt1, and that PRA1 and ZRT1 are syntenic. The *Aspergillus fumigatus* pair is aspf2 and zrfC (PMID 20038606, abstract read).

### 4.4 `manganese_nickel_cobalt` (2 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `nramp_smf` | Mn, Fe, Co, Cd | 4 (4; 4; 0) | 2/0/2/0 | 0 | multi | no | 473-575 |
| `nicot_nic1` | Ni, Co | 2 (2; 2; 0) | 0/1/1/0 | 1 | single | yes | 408-492 |

### 4.5 `heavy_metal_detox` (6 steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `phytochelatin_synthase` | Cd, Cu, As | 4 (1; 4; 0) | 1/1/2/0 | 1 | single | yes | 414-500 |
| `hmt1_abcb` | Cd | 2 (1; 1; 0) | 0/1/0/1 | 2 | single | yes | 801-830 |
| `ycf1_abcc` | Cd, As | 4 (4; 4; 0) | 1/2/1/0 | 2 | multi | yes | 1469-1559 |
| `pca1_cd_atpase` | Cd | 1 (1; 1; 0) | 1/0/0/0 | 3 | single | yes | 1216 |
| `arr2_arsenate_reductase` | As | 1 (1; 1; 0) | 0/0/1/0 | 2 | single | yes | 130 |
| `acr3_arsenite_efflux` | As | 3 (1; 3; 0) | 0/1/2/0 | 2 | single | yes | 357-404 |

Phytochelatin synthase is the clearest lineage marker in this file: PMID 25926993 (abstract read) states that PCS homologs have a wide distribution in fungi and that their absence in most Ascomycota and Basidiomycota can be explained by a small number of gene losses.

### 4.6 `metallothionein` (3 steps) and the short-ORF scan list (6 families, not steps)

| Step | Metals | References | Evidence | Decoys | Copy | Placement | Length |
|---|---|---|---|---|---|---|---|
| `mt_type8` | Cu | 5 (5; 1; 0) | 0/0/1/4 | 0 | multi | no | 24-27 |
| `mt_type11_yarrowia` | Cu | 4 (4; 0; 0) | 0/0/0/4 | 0 | multi | no | 54-55 |
| `mt_cmt_cryptococcus` | Cu | 2 (2; 2; 0) | 0/2/0/0 | 0 | multi | no | 122-183 |

UniProt has 22 reviewed fungal entries in the "metallothionein superfamily". They fall in 6 numbered types (8 to 13) and 3 families without a type. The families are not shown to be homologous, so each is its own unit. 17 of the 22 entries were curated. The 5 that were not: P0CX81 (second copy of CUP1) and four CRS5 entries of other *Saccharomyces cerevisiae* strains (A6ZNN4, B3LJ84, C8ZHZ1, C7GLG0).

By owner decision the 3 families with more than one reference are census steps (11 references). The 6 families with one reference are the **short-ORF scan list** in `refs/metallothionein/short_orf_scan/`: type 9 (P15113, *Candida glabrata* MT-I), type 10 (P15114, MT-II), type 12 (P0CX80, Cup1), type 13 (P41902, Crs5), Zym1 (Q9UTC0) and CmtA (A4DA78). 2 of the 6 are UniProt-checked (machine rule); none is read. The scan is a later, separate method. It is not done here and it is not designed here.

Reading trap: the 3 remaining steps are still weak. `mt_type8` references are 24 to 27 residues. `mt_type11_yarrowia` has 4 references from one species, and `mt_cmt_cryptococcus` has 2 from one species, so a leave-one-out score is optimistic for both. None of the 3 has a decoy. 8 of the 11 references are not UniProt-checked.

### 4.7 Parked entries (14 entries in 5 folders, not steps)

Parked entries are kept with their references, decoys and provenance. They are out of the YAML, so no census tool reads them. Counts are from the `provenance.tsv` of each folder.

| Folder | Entries | References | Decoys | Why parked | What would unpark |
|---|---|---|---|---|---|
| `refs/siderophore_iron/parked_enterobactin/` | `entc_isochorismate_synthase`, `entb_isochorismatase`, `enta_dehydrogenase`, `ente_dhb_amp_ligase`, `entf_nrps` | 5 | 11 | every reference is an *Escherichia coli* protein; a search cannot tell a transferred yeast gene from bacterial contamination | full text of PMID 30799038 and 38415839, and the ent accessions of the *Wickerhamiella/Starmerella* yeasts |
| `refs/siderophore_iron/parked/` | `sre_gata_repressor`, `hapx`, `aft` | 14 | 9 | short DNA-binding domains; placement may not resolve the step; `aft` has no decoy | a clade test on a small genome set; a decoy for PF08731 |
| `refs/copper/parked/` | `cox17`, `sco1`, `copper_fist_tf` | 16 | 2 | Cox17 and Sco1: expected in almost every aerobic fungus, little composition signal, no decoy; copper-fist: 40-residue domain, two functional types in one family | a decision to use Cox17 / Sco1 as short-gene controls; a clade test against the Haa1 decoys |
| `refs/manganese_nickel_cobalt/parked/` | `pmr1_p2a_atpase`, `gdt1` | 7 | 4 | calcium is the main substrate in the records; 4 of 7 references are annotation only | gene-level evidence for a main manganese role in more than one species |
| `refs/heavy_metal_detox/parked/` | `chromate_transporter_chr` | 3 | 0 | one unreviewed fungal entry, identity with CHR-1 UNVERIFIED, no decoy | full text of PMID 23085746 with the locus of chr-1; a decoy or outgroup |

**Enterobactin, in more detail.** PMID 30799038 (abstract read) reports the horizontal transfer of a siderophore biosynthesis operon from relatives of *Escherichia coli* into a group of budding yeasts (keywords: *Wickerhamiella*, *Starmerella*, enterobactin). PMID 38415839 (abstract read) names the group the *Wickerhamiella/Starmerella* clade. The abstract of 30799038 does not list the genes of the yeast operon, and Europe PMC returned no full text on 2026-11-26. Three UniProt searches returned no yeast ent accession. UNVERIFIED: which of the five *Escherichia coli* enzymes the yeasts carry.

## 5. Design points for the analysis goal

### 5.1 Multi-domain proteins and the per-domain cut (PROPOSED)

- **NRPS steps (3 steps; rule accepted by the owner as PROPOSED).** The references are 1,460 to 5,386 residues and have 1 to 3 or more adenylation domains. They are stored full length. The proposal: build each step model from the first adenylation domain, and call the step by placing every adenylation domain hit on **one joint NRPS tree** with the references of all three NRPS steps and the non-siderophore NRPS decoys (SidE, ACV synthetase, Lys2, HC-toxin synthetase, GliP, enniatin synthase). This follows the joint PKS tree of the melanin census.
- **Update 2026-11-26 (after this note was first written): the cut was made.** The references of the 3 NRPS steps are cut to the first adenylation domain found with Pfam PF00501 (plus 20 residues each side); full-length sequences are in `refs/siderophore_iron/full_length/`. See `2026-11-26-metal-step2.md` section 2. The text below describes the state before the cut: UniProt gives adenylation Region features for some references and not for others: Q4WR82 (SidC) has three, O43103 (Sid2) and Q9P7T1 (Sib1) have none. The features that exist are in `refs/metal_topic/nrps_domain_features.tsv` (127 rows). A uniform cut needs a domain search of the references, which is an HMM run and was not done.
- **P1B-type ATPases (`cu_atpase_p1b`, `pca1_cd_atpase`).** Call from the ATPase core on one joint tree. The N-terminal heavy-metal-associated domain (PF00403) is also the whole of Atx1 and the first domain of Ccs1.
- **`ccs1`.** The call needs both domains. The second domain is Sod1-like, so a domain-only call would count Sod1.

### 5.2 Steps that need tree placement

28 of 36 steps are marked "placement: yes". 8 are marked "no": the 3 metallothionein steps and 5 steps for which no reviewed family member with another function was found (`iron_permease_ftr1`, `fet4_low_affinity`, `vit_ccc1`, `ctr_transporter`, `nramp_smf`). These 8 are also the 8 steps without a decoy. "No decoy found" means that none was found in the reviewed entries that were screened. It does not show that the family has one function.

Three joint trees are needed, or one protein can be called in two steps. The owner accepted all three on 2026-11-26. None was built.

1. NRPS adenylation domains: the 3 NRPS steps.
2. P1B-type ATPases: `cu_atpase_p1b` and `pca1_cd_atpase`.
3. Multicopper oxidases: `ferroxidase_fet3` here and `mco_abr1` / `laccase_abr2` of `melanin_dhn`, on the melanin tree, reused. Abr1 (Q4WZB4) is a reference there and a decoy here. The melanin calls may need a rerun on the joint tree for consistency; that is not done here.

### 5.3 Steps likely to be "family present" only (PROPOSED, no data)

`sidi_mevalonyl_coa_ligase` (adenylate-forming family), `sidh_mevalonyl_coa_hydratase` (enoyl-CoA hydratase family), `sidg_fsc_acetyltransferase` (GNAT), `ycf1_abcc` (ABCC), `atx1`, `arr2_arsenate_reductase` (rhodanese fold). For the siderophore steps, the gene cluster context is stronger evidence than the family hit; the census has no cluster step yet.

### 5.4 Single-reference steps and the `min_score` rule

- 4 of 36 steps have one reference: `sidg_fsc_acetyltransferase`, `nis_rhizoferrin_synthetase`, `pca1_cd_atpase`, `arr2_arsenate_reductase`. Each has 2 or more decoys, so the owner's rule (highest decoy score as the floor) can give a cutoff. 9 more steps have two references.
- No step has one reference and no decoy. The 6 that had were moved to the short-ORF scan list.
- Every step has at least one fungal reference. The 5 entries without one are parked.

**What can still stop `bin/make_min_scores.py`** (PROPOSED reading of the README rule; no score exists, because step 2 was not run):

1. The script stops when a single-reference step has no decoy score. The 4 single-reference steps have decoys, but a decoy gives a value only if it scores against the step HMM. `sidg_fsc_acetyltransferase` has 2 bacterial GNAT decoys and `arr2_arsenate_reductase` has 2 CDC25-like decoys. Whether they score is UNVERIFIED. If they do not, these two steps need closer decoys or an owner floor.
2. (Done 2026-11-26.) The 3 NRPS steps held full-length references of 1,460 to 5,386 residues. They are now cut to the first adenylation domain, so step 2 used the accepted rule.
3. The 8 steps without a decoy and with two or more references use the lowest leave-one-out score, so they do not stop the script. The cutoff is then not bounded by any decoy. For `mt_type11_yarrowia` and `mt_cmt_cryptococcus` all references are one species, so the leave-one-out score is optimistic.
4. All six pathways are `verified: false`, so every CLI needs `--provisional`.

### 5.5 Risks that are specific to this topic

1. **Short genes.** The metallothioneins (24 to 183 residues) and Atx1 (68 to 79) are in the size range where gene prediction often fails. An absence in the protein set is weak evidence. The `absence_check` (tblastn) step is the control, and its `min_query_cover` and `min_bitscore` values were not tested on queries this short.
2. **Bacterial contamination.** `nis_rhizoferrin_synthetase` and `acr3_arsenite_efflux` have bacterial references or bacterial decoys. A hit on a bacterial contaminant scaffold looks like a horizontal transfer. A call needs the scaffold context, and the contamination flag of the census has no reference set yet.
3. **Transporter steps are tree regions.** For `sit_transporter`, `zip_zrt_uptake`, `cdf_zrc1` and `cu_atpase_p1b` the decoys are transporters of the same family with another substrate or another membrane. The owner's rule applies: a placement target is a tree region, not an ortholog set.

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

Of these 8 abstracts, 2 had set a `verified: true` flag (PMID 28842536 for A0A248AFK6; PMID 22761575 for P87020). Both flags were set to false on 2026-11-26. See section 0.

## 8. Negative results

1. **Mercury: no fungal gene found.** 0 reviewed fungal entries for GO:0046689, GO:0071288, GO:0015694 and GO:0050787. A PubMed search for a fungal merA gave 112 hits; the 8 top titles are bacterial or plant-transgene papers. No step.
2. **Lead: no fungal gene of its own.** 0 reviewed fungal entries for the 4 lead GO terms. The only link is Ycf1, from one paper title (PMID 12872132). By owner decision mercury and lead are recorded as literature only, with no gene-level evidence, and `ycf1_abcc` is tagged for cadmium and arsenic only.
3. **Silver: no silver-specific gene.** The 2 entries for "response to silver ion" are the *Candida glabrata* metallothioneins, which are now on the short-ORF scan list. A PubMed search for silver resistance and *Candida albicans* CRP1 gave 0 hits.
4. **Chromium: 0 reviewed fungal entries** for the 4 chromate GO terms. The one candidate is an unreviewed *Neurospora crassa* entry (Q7S816) found by organism and Pfam family. That it is the CHR-1 protein of PMID 23085746 is UNVERIFIED. The entry is parked.
5. **Arsenic methylation: 0 reviewed fungal entries** for GO:0030791. 80 unreviewed fungal entries carry the protein name; none was tied to the two *Westerdykella* papers. No step.
6. **Catecholate biosynthesis: 0 reviewed fungal entries** for GO:0019540. Three UniProt searches for the yeast ent proteins (one in *Starmerella bombicola*, two in Saccharomycotina) returned no biosynthesis entry. The five entries are parked.
7. **Ferritin: 0 reviewed fungal entries carry Pfam PF00210.** The only reviewed fungal ferritin records are two *Absidia spinosa* fragments of 40 and 33 residues. 274 unreviewed fungal entries have the family annotation "ferritin"; 2 were taken as references and neither is UniProt-checked.
8. **The full text of PMID 30799038 could not be obtained** through Europe PMC (`fetch_fulltext.py` printed `NO FULL TEXT`).
9. **The machine rule fails well-known proteins.** Ftr1 (P40088), Fet4 (P40988), Fet5 (P43561), Frp1 (Q04800) and Sid2 (O43103) have `uniprot_checked: false`, because their UniProt entries carry no ECO:0000269 code on the function, activity or phenotype text. 27 of the 29 references that are not UniProt-checked are of this kind; 2 are unreviewed entries (the fungal ferritins). This is a limit of the rule, not evidence against the proteins.
10. **No unique gene name was found for 2 proteins named in the brief.** "CRD1" of *Candida albicans*: the search returned the copper ATPase under the gene name CRP1, unreviewed only (A0A1D8PEI4, Q9UVL6). "fer4" of *Ustilago maydis* (named in the UniProt text of fer5): a search by gene name returned 0 entries.
11. **No reference is human-verified.** The 2 that were (abstract read) were set to false on 2026-11-26. The other 6 abstracts that were read support no reference of the set (section 0).

## 9. Considered and not made a step

38 items, with the reason for each, are in `refs/metal_topic/considered_not_steps.tsv`. The groups:

- **Iron:** siderophore esterases EstB and SidJ (one reference each, siderophore use), heme uptake (Rbt5 and the CFEM family, Shu1), Fit mannoproteins, mitochondrial iron carriers Mrs3 / Mrs4 (mitochondrial carrier family), iron-sulphur cluster proteins, frataxin, Grx3 / Grx4, Cth1 / Cth2, the bacterial PvdA, the *Escherichia coli* bacterioferritin.
- **Copper:** Cox11, the *Candida albicans* Crp1 ATPase (unreviewed).
- **Zinc:** Zap1 and ZafA (C2H2 zinc fingers), Zps1 and the *Verticillium* ASPF2 (same Pfam family as Pra1, function not zinc scavenging in the record), zrfC (unreviewed).
- **Manganese:** Bsd2, Ypk9, Pho84.
- **Cadmium and arsenic:** Yor1, hmt2, gcs1 and gsa1 (glutathione synthesis), Arr1 / Yap8, Fps1, the fungal arsenic methyltransferase.
- **General:** Vtc4 (polyphosphate), organic acid chelation (no gene family identified), sulfate permeases (chromate).

The 20 parked and set-aside entries are not in that table; they have their own folders. By owner decision heme uptake, the siderophore esterases, polyphosphate and the zinc regulators are not added now and stay in the table.

## 10. Not done here

- No HMM build, no search, no placement, no SLURM job. No short-ORF scan.
- No paper was read in full. 138 of 140 references have no read abstract behind them.
- No tree was built. The rerun of the melanin multicopper oxidase calls on a joint tree is not done.
- No `kb/` tables (compounds, reactions, quoted sentences), so `reactions: []` in every step and no evidence tier (T1a to T4) was assigned. The decisive work: one quoted abstract sentence per (protein, function) link, as for the pigment pathways.
- No test file `tests/test_<pathway>_def.py` for the six pathways. The pigment pathways have one each; they would pin the YAML to the provenance tables.
- No pairwise identity between references and decoys. This would show which decoys are close enough to matter (the mycosporine curation measured it).
- (Done later the same day.) The domain search of the NRPS references and the adenylation domain cut were made after this note was first written; see `2026-11-26-metal-step2.md`.
- The 738 GO-derived entries were not all read. The entries under the specific terms were screened; the broad terms were not.
- Pfam and InterPro were used through the cross-references of the UniProt records and through UniProt searches by Pfam id for 11 families (PF00210, PF01758, PF02417, PF03824, PF04183, PF05023, PF08731, PF10297, PF13434, PF13523, PF13933). InterPro and NCBIfam (TIGRFAM) were not queried as separate sources, and no Pfam family name was fetched from InterPro. The Pfam ids in `domains_any` are ids from the records, without names.
- Unreviewed fungal entries were not searched for more diverse references, except for ferritin and the chromate transporter. Many steps have references from Ascomycota yeasts only (for example `nramp_smf`, `fet4_low_affinity`, `cdf_zrc1`).
- Outside the worktree: nothing was pushed, and no other worktree was changed.

## 11. What would change this

- Reading the papers would move references from UniProt-checked to `verified: true`, or show that an entry is annotation by similarity. The 29 references that are not UniProt-checked need it most.
- The full texts of PMID 30799038 and 38415839 and the yeast accessions would bring the parked enterobactin steps back.
- A full-length fungal bacterioferritin record would split `ferritin` into two steps.
- A pairwise identity table could show that some decoys are too far from the references to bound a target; those steps would need closer decoys.
- A first search on a small genome set would show which of the steps in section 5.3 are "family present". That is after the gate.

## 12. Questions for the owner

All 12 questions of the first version were answered on 2026-11-26 (section 0). The owner will revisit them in later iterations. Still open after the answers:

1. **The 2 `verified: true` references.** ANSWERED 2026-11-26: set to false (section 0, later decisions).
2. **Remaining metallothionein steps.** ANSWERED 2026-11-26: kept as steps. (The 3 kept families have no decoy, and two of them have references from one species only, section 4.6.)
3. **Single-reference steps with distant decoys.** If the decoys of `sidg_fsc_acetyltransferase` and `arr2_arsenate_reductase` do not score in step 2, which floor applies (section 5.4)?
4. **Order of work.** ANSWERED 2026-11-26: cut first, then step 2 for the six pathways; no genome search (done, see `2026-11-26-metal-step2.md`).

## 13. Files and checks

All under `analysis/pathway_census/` on branch `pathway-census-metal`:

- `pathways/{siderophore_iron,copper,zinc,manganese_nickel_cobalt,heavy_metal_detox,metallothionein}.yaml`
- `refs/<id>/<step>.faa`, `refs/<id>/provenance.tsv`, `refs/<id>/decoys/<step>.faa`, `refs/<id>/decoys/provenance.tsv`, `refs/<id>/UNVERIFIED.md` for each of the six ids
- `refs/siderophore_iron/parked_enterobactin/`, `refs/{siderophore_iron,copper,manganese_nickel_cobalt,heavy_metal_detox}/parked/` and `refs/metallothionein/short_orf_scan/` (not read by any census tool; each has a `README.md`)
- `refs/metal_topic/steps.tsv`, `counts_by_pathway.tsv`, `counts_by_metal.tsv`, `go_terms.tsv`, `go_reviewed_fungal.tsv`, `considered_not_steps.tsv`, `nrps_domain_features.tsv`
- `curation_scripts/metal_siderophore/` (`plan.py`, `build.py`, `go_terms.py`, `h.py`, search and display helpers, `README.md`)
- Schema change: `pathway_census/defs.py` (optional key `uniprot_checked`), `tests/test_defs.py` (5 new test functions, 7 test cases), `README.md` (schema paragraph)

Checks (MEASURED, 2026-11-26): `validate()` gives 0 errors for each of the 6 files. Test suite: 894 passed, 2 skipped (`/usr/bin/python3.12 -m pytest analysis/pathway_census/tests`). Update after the step 2 work (2026-11-26): 897 passed, 3 skipped (same command); `validate()` still gives 0 errors for each of the 6 files.

To rebuild: `cd analysis/pathway_census/curation_scripts/metal_siderophore && /usr/bin/python3.12 go_terms.py && /usr/bin/python3.12 build.py`. UniProt changes between releases, so a rebuild on a later date can change entry versions, evidence codes and counts.
