---
title: "DNA repair and DNA damage sensing: candidate gene set for the pathway census (review packet)"
date: 2026-11-26
---

::: {.callout-important}
## What this is, what it is not, and where it stops being reliable

- This is a **candidate step list for the owner's review gate**. All 8 pathway files have `verified: false`. No HMM was built, no search was run, no SLURM job was submitted, and no sequence was aligned.
- **`verified: true` on a reference is a rule on the UniProt record, not a reading of a paper.** It means: reviewed entry, gene name and organism match the catalogue, an experimental GO evidence code on a DNA repair or DNA damage term, and a PMID that exists in PubMed. No abstract was read for any reference or decoy.
- The "CURATOR NOTE" text in each `lineage_note` (function, known losses, name traps not marked MEASURED) is general knowledge of the field. It is **UNVERIFIED**.
- Copy number, placement need, domain cuts and the links to the protectant pathways are **PROPOSED**. No census data exists for any step.
- The reference set is weak outside two yeasts. Of 227 fungal reference rows, 152 have experimental evidence (level A or B), and all 152 are *Saccharomyces cerevisiae* or *Schizosaccharomyces pombe* except one (*Aspergillus nidulans* uvsH). Every other fungal reference is annotation only.
- Only abstracts were read for the 11 lineage papers in section 7. Full texts were not read.
:::

Labels used below: **MEASURED** = from a file or an API response obtained on 2026-11-26. **PROPOSED** = the curator's choice, for the owner to accept or change. **UNVERIFIED** = not checked.

## 1. Result in numbers (MEASURED from the generated files)

| pathway file | steps | reference rows | verified | decoy rows |
|---|---|---|---|---|
| `dna_repair_ber` | 12 | 30 | 23 | 35 |
| `dna_repair_ner` | 12 | 28 | 25 | 27 |
| `dna_repair_uv_direct` | 7 | 21 | 11 | 25 |
| `dna_repair_mmr` | 9 | 21 | 14 | 38 |
| `dna_repair_hr` | 18 | 53 | 33 | 53 |
| `dna_repair_nhej` | 6 | 20 | 12 | 15 |
| `dna_repair_tls` | 8 | 24 | 15 | 20 |
| `dna_damage_sensing_checkpoint` | 20 | 49 | 35 | 44 |
| **total** | **92** | **246** | **168** | **257** |

- `pathway_census.defs.validate` returns 0 errors for each of the 8 files. The test suite gives 887 passed, 2 skipped (`/usr/bin/python3.12 -m pytest tests`, run on the final files). No code was added under `bin/` or `pathway_census/`, so no test was added.
- References: 246 rows are 246 different accessions. 168 are `verified: true` and 78 are `verified: false` (**UNVERIFIED**).
- Reference rows by source and evidence level (level rule in section 3):

| group | A | B | C | D | total |
|---|---|---|---|---|---|
| fungal, reviewed | 64 | 88 | 57 | 3 | 212 |
| fungal, unreviewed | 0 | 0 | 14 | 1 | 15 |
| non-fungal, reviewed | 9 | 7 | 3 | 0 | 19 |

- Decoys: 257 rows are 174 different accessions. All are reviewed entries, so all have `verified: true` under the decoy rule. 226 rows are fungal and 31 are non-fungal. 48 of 257 rows share no Pfam id with the references of their step (distant decoys).
- PMIDs: 301 PMIDs were checked with PubMed `esummary`; 301 were found.
- Steps to look at first: 5 single-reference steps (`dun1`, `ddb2`, `rad59`, `fbh1`, `mlh2`); 2 probe steps with no fungal reference (`alkb`, `ddb2`); 8 steps with no fungal reference at level A or B (`rfx1`, `parp`, `ddb2`, `mpg`, `brh2`, `photolyase_64`, `cry_dash`, `alkb`); 11 steps with no decoy (`ddc2`, `mrc1`, `rfx1`, `tof1`, `csm3`, `mpg`, `xrs2`, `sae2`, `brh2`, `rad14`, `rad10`); 6 steps whose references share no Pfam id (`clamp_rad9`, `ddc2`, `rad55`, `rad7`, `lif1`, `nej1`).

## 2. The split and the bounding rules (PROPOSED)

### 2.1 Eight files

| file | content | why its own file |
|---|---|---|
| `dna_repair_ber` | glycosylases, AP endonucleases, Tdp1, FEN1, ligase I | one mechanism; the glycosylase set is the variable part |
| `dna_repair_ner` | Rad4-Rad23, Rad14, Rad7-Rad16, Rad3, Rad25, Rad2, Rad1-Rad10, Rad26, Rad28 | one mechanism, mostly conserved |
| `dna_repair_uv_direct` | photolyase and cryptochrome family, Uve1, Mgt1, Atl1, AlkB | single-enzyme routes that are lineage-variable; holds the UV set for the pigment comparison |
| `dna_repair_mmr` | MutS and MutL paralogs, Exo1 | paralog composition and loss are the signal |
| `dna_repair_hr` | MRX, Sae2, RecA family, Rad52 family, Brh2, SNF2 motors, helicases, Mus81 | one mechanism |
| `dna_repair_nhej` | Ku70, Ku80, Dnl4, Lif1, Nej1, Pol4 | a pathway reported lost as a whole in some lineages |
| `dna_repair_tls` | Rev1, Rev3, Rev7, Pol eta, Pol kappa, Rad6, Rad18, Rad5 | damage tolerance, not repair by excision or joining |
| `dna_damage_sensing_checkpoint` | RPA, 9-1-1 clamp and loader, Dpb11, ATR, ATRIP, ATM, mediators, effector kinases, fork protection, PARP, DDB1, DDB2, RFX | signalling proteins that do not belong to one repair pathway |

Two changes from the example in the task: NHEJ and TLS are separate files (they share no enzyme and no family), and "direct reversal" is widened to `dna_repair_uv_direct`, which also holds Uve1 (an excision enzyme) so that the UV-specific, lineage-variable enzymes sit together.

### 2.2 Rule for "DNA repair topic" against the other protectant topics

A protein belongs here when its described primary function is to recognise, signal, remove, reverse, bypass or rejoin damaged DNA. **The test is "acts on DNA".**

- Ogg1, Ntg1/Ntg2/Nth1 and Myh1 remove oxidised or mispaired bases from DNA. They are here (`ogg1`, `nth`, `myh`), not in the ROS topic.
- Glutathione, thioredoxin, catalase, superoxide dismutase and peroxiredoxin systems act on ROS or on proteins. They belong to the ROS topic and are not here.
- Nucleotide-pool enzymes (8-oxo-dGTPase of the MutT/Nudix type, dUTPase) act on free nucleotides, not on DNA. They are not here. They are a boundary case: the ROS agent or the owner should decide where they go (question Q9).
- No metal transporter or siderophore gene is here. Iron-sulfur cluster proteins among the steps (Nth, Myh, Rad3 families) are repair enzymes that hold a cluster; they stay here.

### 2.3 Rule for "detection" against "repair"

A step is in exactly one file. Two files with the same step would count one gene twice.

1. `dna_damage_sensing_checkpoint` holds a protein when its primary function is damage sensing or signalling that is not tied to one repair pathway.
2. A lesion-recognition protein that is a subunit of one repair pathway stays in that pathway file and has `class = recognition` in `refs/<id>/step_design.tsv` and "DETECTION CLASS" in its `lineage_note`.
3. The **detection set** for analysis is the union: `class = signalling` plus `class = recognition`.

Boundary cases resolved by this rule: Rad4, Rad23, Rad14, Rad7, Rad16, Rad26, Rad28 (NER file, recognition); Msh1, Msh2, Msh3, Msh6 (MMR file, recognition); Mre11, Rad50, Xrs2 (HR file, recognition); Ku70, Ku80 (NHEJ file, recognition); Rad18 (TLS file, recognition); Atl1 (UV/direct file, recognition); CRY-DASH (UV/direct file, signalling, because it can only be called inside the photolyase family tree); Mag1 (BER file, repair; its damage-induced transcription is not a sensor function).

## 3. Proposed step list

Evidence level of a reference, from the GO evidence codes of its UniProt entry on terms inside the evidence set (`curation_scripts/dna_repair/go_descendants.tsv`, 296 GO ids). No paper was read.

- **A** biochemical assay: IDA or EXP on a molecular-function term.
- **B** mutant phenotype or process-level assay: IMP or IGI, or IDA/EXP on a process term.
- **C** annotation only: no experimental code (IBA, ISS, IEA and others).
- **D** none: no GO term of the evidence set on the entry.

Columns: **refs** = reference rows (fungal rows; fungal rows at level A or B). **placement**: `tree` = a step call needs tree placement with the decoys; `hit` = a search hit above the floor is proposed as the call; `family` = likely "family present" only, or too poorly conserved for a reliable absence call. **link** = proposed link to a protectant pathway (uv, ox = oxidative, alk = alkylation; not a protectant topic today). The per-reference accession, organism, gene name, PMID, Pfam ids and GO evidence are in `refs/<id>/provenance.tsv`. The cut and risk text for each step is in `refs/<id>/step_design.tsv` and in the `lineage_note` of the YAML.

Counts: 65 steps `tree`, 10 `hit`, 17 `family`; 84 steps `copy_expect: single`, 8 `multi`; 53 steps class repair, 18 recognition, 21 signalling.

### 3.1 `dna_repair_ber` (12 steps)

| step | protein | class | refs | levels | decoys | copy | placement | link |
|---|---|---|---|---|---|---|---|---|
| `ung1` | uracil-DNA glycosylase, family 1 | repair | 2 (2; 2) | A/A | 3 | single | tree | - |
| `thp1` | TDG/MUG-family uracil glycosylase | repair | 2 (1; 1) | A/A | 2 | single | tree | - |
| `ogg1` | 8-oxoguanine glycosylase | repair | 2 (1; 1) | A/A | 4 | single | tree | ox |
| `nth` | endonuclease III family (Ntg1, Ntg2, Nth1) | repair | 4 (4; 3) | A/A/A/C | 4 | multi | tree | ox |
| `myh` | MutY-family adenine glycosylase | repair | 2 (1; 1) | A/B | 3 | single | tree | ox |
| `mag1` | AlkA-family 3-methyladenine glycosylase | repair | 3 (3; 3) | A/A/A | 4 | multi | tree | alk |
| `mpg` | AAG/MPG-family glycosylase (probe) | repair | 2 (1; 0) | C/C | 0 | single | hit | alk |
| `apn1` | AP endonuclease, endonuclease IV family | repair | 2 (2; 1) | A/C | 2 | single | hit | ox |
| `apn2` | AP endonuclease, exonuclease III family | repair | 2 (2; 2) | A/A | 4 | single | tree | ox |
| `tdp1` | tyrosyl-DNA phosphodiesterase 1 | repair | 2 (1; 1) | B/A | 1 | single | hit | - |
| `rad27` | flap endonuclease 1 | repair | 5 (5; 2) | A/A/C/C/C | 4 | single | tree | - |
| `cdc9` | DNA ligase I | repair | 2 (2; 2) | A/A | 4 | single | tree | - |

### 3.2 `dna_repair_ner` (12 steps)

| step | protein | class | refs | levels | decoys | copy | placement | link |
|---|---|---|---|---|---|---|---|---|
| `rad4` | XPC family (Rad4, Rad34, Rhp41, Rhp42) | recognition | 4 (4; 4) | A/B/B/B | 1 | multi | tree | uv |
| `rad23` | Rad23 | recognition | 2 (2; 2) | A/B | 2 | single | tree | uv |
| `rad14` | XPA family | recognition | 2 (2; 2) | A/B | 0 | single | hit | uv |
| `rad3` | XPD helicase | repair | 2 (2; 2) | A/B | 4 | single | tree | uv |
| `rad25` | XPB helicase (Ssl2) | repair | 2 (2; 1) | A/C | 3 | single | tree | uv |
| `rad2` | XPG nuclease | repair | 2 (2; 2) | A/B | 4 | single | tree | uv |
| `rad1` | XPF nuclease | repair | 3 (3; 2) | A/A/C | 2 | single | tree | uv |
| `rad10` | ERCC1 family | repair | 3 (3; 2) | A/B/C | 0 | single | hit | uv |
| `rad7` | Rad7 (leucine-rich repeats) | recognition | 2 (2; 2) | B/B | 2 | single | family | uv |
| `rad16` | Rad16 (SNF2 with RING) | recognition | 2 (2; 2) | B/B | 3 | single | tree | uv |
| `rad26` | CSB family | recognition | 2 (2; 2) | B/B | 4 | single | tree | uv |
| `rad28` | CSA family (WD40) | recognition | 2 (2; 2) | B/B | 2 | single | family | uv |

### 3.3 `dna_repair_uv_direct` (7 steps)

| step | protein | class | refs | levels | decoys | copy | placement | link |
|---|---|---|---|---|---|---|---|---|
| `cpd_photolyase` | CPD photolyase | repair | 4 (4; 1) | A/C/C/C | 5 | single | tree | uv |
| `photolyase_64` | (6-4) photolyase | repair | 3 (2; 0) | C/C/A | 4 | single | tree | uv |
| `cry_dash` | cryptochrome DASH | signalling | 3 (2; 0) | C/C/B | 4 | single | tree | uv |
| `uve1` | UV damage endonuclease | repair | 2 (2; 1) | A/C | 2 | single | hit | uv |
| `mgt1` | O6-methylguanine-DNA methyltransferase | repair | 4 (2; 1) | A/C/C/A | 2 | single | tree | alk |
| `atl1` | alkyltransferase-like protein | recognition | 2 (1; 1) | A/A | 3 | single | tree | alk |
| `alkb` | AlkB-family dioxygenase (probe) | repair | 3 (0; 0) | B/B/B | 5 | multi | tree | alk |

### 3.4 `dna_repair_mmr` (9 steps)

| step | protein | class | refs | levels | decoys | copy | placement | link |
|---|---|---|---|---|---|---|---|---|
| `msh2` | Msh2 | recognition | 3 (3; 2) | B/B/C | 5 | single | tree | - |
| `msh6` | Msh6 | recognition | 2 (2; 2) | B/B | 5 | single | tree | - |
| `msh3` | Msh3 | recognition | 5 (5; 2) | A/B/C/C/C | 5 | single | tree | - |
| `msh1` | Msh1 (mitochondrial) | recognition | 2 (2; 1) | A/C | 5 | single | tree | ox |
| `mlh1` | Mlh1 | repair | 2 (2; 1) | B/C | 4 | single | tree | - |
| `pms1` | Pms1 | repair | 2 (2; 2) | B/B | 4 | single | tree | - |
| `mlh2` | Mlh2 | repair | 1 (1; 1) | B | 3 | single | tree | - |
| `mlh3` | Mlh3 | repair | 2 (1; 1) | B/C | 3 | single | tree | - |
| `exo1` | exonuclease 1 | repair | 2 (2; 2) | A/A | 4 | single | tree | - |

### 3.5 `dna_repair_hr` (18 steps)

| step | protein | class | refs | levels | decoys | copy | placement | link |
|---|---|---|---|---|---|---|---|---|
| `mre11` | Mre11 | recognition | 5 (5; 2) | A/B/C/C/C | 2 | single | hit | - |
| `rad50` | Rad50 | recognition | 3 (3; 2) | A/B/C | 4 | single | tree | - |
| `xrs2` | Xrs2/Nbs1 | recognition | 3 (3; 2) | A/B/C | 0 | single | family | - |
| `sae2` | Sae2/Ctp1 | repair | 2 (2; 2) | A/A | 0 | single | family | - |
| `rad51` | Rad51 | repair | 5 (5; 2) | A/A/C/C/C | 6 | single | tree | - |
| `dmc1` | Dmc1 | repair | 2 (2; 2) | A/A | 4 | single | tree | - |
| `rad55` | Rad55 | repair | 2 (2; 2) | B/B | 5 | single | tree | - |
| `rad57` | Rad57 | repair | 2 (2; 2) | B/B | 5 | single | tree | - |
| `rad52` | Rad52 | repair | 5 (5; 2) | A/A/C/C/C | 2 | single | tree | - |
| `rad59` | Rad59 | repair | 1 (1; 1) | B | 3 | single | tree | - |
| `brh2` | BRCA2 family (Brh2) | repair | 2 (1; 0) | C/A | 0 | single | family | - |
| `rad54` | Rad54 | repair | 3 (3; 2) | B/B/C | 5 | single | tree | - |
| `rdh54` | Rdh54 | repair | 2 (2; 2) | B/B | 3 | single | tree | - |
| `sgs1` | RecQ helicase, BLM subfamily | repair | 4 (4; 2) | A/A/C/C | 3 | multi | tree | - |
| `mph1` | FANCM family (Mph1, Fml1, Fml2) | repair | 5 (5; 2) | A/A/C/C/C | 2 | multi | tree | - |
| `srs2` | Srs2 | repair | 2 (2; 2) | A/B | 3 | single | tree | - |
| `fbh1` | Fbh1 | repair | 1 (1; 1) | A | 4 | single | tree | - |
| `mus81` | Mus81 | repair | 4 (4; 2) | B/A/C/C | 2 | single | tree | - |

### 3.6 `dna_repair_nhej` (6 steps)

| step | protein | class | refs | levels | decoys | copy | placement | link |
|---|---|---|---|---|---|---|---|---|
| `ku70` | Ku70 | recognition | 5 (5; 2) | B/B/C/C/C | 2 | single | tree | - |
| `ku80` | Ku80 | recognition | 4 (4; 2) | B/B/C/C | 2 | single | tree | - |
| `dnl4` | DNA ligase IV | repair | 5 (5; 2) | A/B/C/C/C | 3 | single | tree | - |
| `lif1` | XRCC4 family (Lif1, Xrc4) | repair | 2 (2; 2) | B/B | 2 | single | family | - |
| `nej1` | XLF family (Nej1, Xlf1) | repair | 2 (2; 2) | B/B | 2 | single | family | - |
| `pol4` | DNA polymerase IV (family X) | repair | 2 (2; 2) | A/A | 4 | single | tree | - |

### 3.7 `dna_repair_tls` (8 steps)

| step | protein | class | refs | levels | decoys | copy | placement | link |
|---|---|---|---|---|---|---|---|---|
| `rev1` | Rev1 | repair | 2 (2; 2) | A/B | 3 | single | tree | uv |
| `rev3` | Pol zeta catalytic subunit | repair | 3 (3; 2) | A/B/C | 3 | single | tree | uv |
| `rev7` | Rev7 | repair | 2 (2; 1) | B/C | 1 | single | tree | uv |
| `rad30` | Pol eta (Rad30; part of Eso1) | repair | 2 (2; 2) | A/B | 3 | single | tree | uv |
| `polk` | Pol kappa (Mug40) | repair | 2 (1; 1) | B/A | 2 | single | tree | - |
| `rad6` | Rad6/Ubc2 | repair | 5 (5; 1) | B/C/C/C/C | 4 | single | tree | - |
| `rad18` | Rad18 | recognition | 4 (4; 3) | A/B/C/B | 1 | single | hit | uv |
| `rad5` | Rad5 | repair | 4 (4; 2) | A/B/C/C | 3 | single | tree | - |

### 3.8 `dna_damage_sensing_checkpoint` (20 steps)

| step | protein | class | refs | levels | decoys | copy | placement | link |
|---|---|---|---|---|---|---|---|---|
| `rfa1` | RPA large subunit | signalling | 2 (2; 2) | A/A | 2 | single | hit | - |
| `clamp_rad9` | 9-1-1 subunit (Ddc1, Rad9 of S. pombe) | signalling | 2 (2; 2) | B/B | 2 | single | family | - |
| `clamp_rad1` | 9-1-1 subunit (Rad17 of S. cerevisiae, Rad1 of S. pombe, Rec1) | signalling | 3 (3; 2) | B/B/C | 2 | single | family | - |
| `clamp_hus1` | 9-1-1 subunit (Mec3, Hus1) | signalling | 2 (2; 2) | B/B | 2 | single | family | - |
| `rad24` | clamp loader (Rad24, Rad17 of S. pombe) | signalling | 2 (2; 2) | B/B | 4 | single | tree | - |
| `dpb11` | TopBP1 family (Dpb11, Rad4/Cut5) | signalling | 2 (2; 2) | B/B | 3 | single | family | - |
| `mec1` | ATR kinase | signalling | 4 (4; 2) | B/B/C/C | 5 | single | tree | - |
| `ddc2` | ATRIP family | signalling | 3 (3; 2) | A/B/D | 0 | single | family | - |
| `tel1` | ATM kinase | signalling | 5 (5; 2) | B/B/C/C/C | 5 | single | tree | - |
| `rad9` | 53BP1-like mediator (Rad9, Crb2) | signalling | 2 (2; 2) | B/B | 2 | single | family | - |
| `mrc1` | Claspin family | signalling | 2 (2; 2) | B/B | 0 | single | family | - |
| `rad53` | Chk2 family (Rad53, Cds1) | signalling | 3 (3; 2) | B/B/C | 5 | multi | tree | - |
| `dun1` | Dun1 kinase | signalling | 1 (1; 1) | B | 3 | single | tree | - |
| `chk1` | Chk1 kinase | signalling | 3 (3; 2) | B/B/C | 3 | single | tree | - |
| `rfx1` | RFX-family transcription factor | signalling | 3 (3; 0) | D/D/D | 0 | multi | family | - |
| `tof1` | Timeless family | signalling | 2 (2; 2) | B/B | 0 | single | hit | - |
| `csm3` | Tipin family | signalling | 2 (2; 2) | B/B | 0 | single | family | - |
| `parp` | poly(ADP-ribose) polymerase | signalling | 3 (2; 0) | C/C/A | 1 | single | tree | ox |
| `ddb1` | DDB1 | signalling | 2 (1; 1) | B/B | 3 | single | tree | uv |
| `ddb2` | DDB2 (probe) | signalling | 1 (0; 0) | B | 2 | single | family | uv |

## 4. The detection set, counted separately (MEASURED)

| set | steps | reference rows | verified | decoy rows |
|---|---|---|---|---|
| `dna_damage_sensing_checkpoint` file alone | 20 | 49 | 35 | 44 |
| detection set by class (signalling 21 + recognition 18) | 39 | 106 | 74 | 96 |
| repair class | 53 | 140 | 94 | 161 |

The 39 detection steps are the 20 steps of the sensing file, `cry_dash`, and the 18 recognition steps: `rad4`, `rad23`, `rad14`, `rad7`, `rad16`, `rad26`, `rad28`, `msh1`, `msh2`, `msh3`, `msh6`, `mre11`, `rad50`, `xrs2`, `ku70`, `ku80`, `rad18`, `atl1`.

How the owner's list of 2026-11-26 was handled:

| owner's item | result |
|---|---|
| XPC/Rad4-Rad23, Rad14/XPA | steps `rad4`, `rad23`, `rad14` in the NER file, class recognition |
| DDB1/DDB2 | `ddb1`: one reviewed fungal entry (S. pombe). `ddb2`: 0 reviewed fungal entries (MEASURED); kept as a probe step with the human protein only |
| Ku70/Ku80 | `ku70`, `ku80` in the NHEJ file, class recognition |
| MRX/MRN | `mre11`, `rad50`, `xrs2` in the HR file, class recognition |
| RPA | `rfa1` (large subunit only) |
| 9-1-1 clamp and loader, Ddc1/Mec3 | `clamp_rad9`, `clamp_rad1`, `clamp_hus1`, `rad24` |
| Mec1/ATR-Ddc2/ATRIP, Tel1/ATM | `mec1`, `ddc2`, `tel1` |
| Rad53/Chk2, Chk1, Rad9/Crb2 | `rad53`, `chk1`, `rad9` |
| Mrc1/Claspin, Tof1/Csm3, Dpb11/TopBP1 | `mrc1`, `tof1`, `csm3`, `dpb11` |
| histone H2A phosphorylation machinery | the kinases are `mec1` and `tel1`; the reader is `rad9`. Histone H2A and the PP4 phosphatase are excluded (section 10) |
| PARP | `parp`: 0 reviewed fungal entries with Pfam PF00644 (MEASURED); two unreviewed fungal entries and human PARP1 are the references |
| mismatch sensors Msh2-Msh6 | `msh2`, `msh6` (and `msh3`, `msh1`) in the MMR file, class recognition |
| cryptochrome/CRY-DASH | `cry_dash` in the UV/direct file, class signalling |
| UVR8-like | not a step: 0 reviewed fungal entries (MEASURED). See section 9 |
| Crt1/Rfx1 repressors | `rfx1`, "family present" only. The S. cerevisiae Rfx1 entry has no GO term in the evidence set (level D) |
| Mag1/Dun1 pathway components | `dun1` here; `mag1` in the BER file |

## 5. Design for the analysis goal (PROPOSED)

The owner will compare gain, loss, copy number and subfamily composition with the pigment, ROS and metal pathways. Presence of a conserved family carries no signal. The step list is built so that the signal can be read at three levels.

### 5.1 Three kinds of step

1. **Candidate loss or presence steps**, from three kinds of evidence:
   - One of the two model yeasts has no reviewed entry by gene name or Pfam id (MEASURED by `discover.py`; a missing reviewed entry is a lead, not proof of absence from the genome): `thp1`, `myh`, `uve1`, `ddb1`, `fbh1`, `polk`, `atl1` (none in S. cerevisiae); `ogg1`, `cpd_photolyase`, `mgt1`, `mlh2`, `mlh3`, `rad59` (none in S. pombe); `photolyase_64`, `cry_dash`, `parp`, `mpg`, `brh2` (none in either).
   - A loss is reported in a paper whose abstract was read (section 7): `mag1`, `cpd_photolyase`, `pol4`, `clamp_hus1`, `rad9` (*Hanseniaspora*); `mlh3`, `exo1`, `dpb11` (powdery mildews).
   - The curator's memory only (UNVERIFIED): the NHEJ file as a whole, `dmc1`, `rdh54`.
2. **Paralog families, where copy number and subfamily composition are the signal.** Each family needs one joint tree with all its steps and decoys as named leaves (the rule accepted for the PKS tree on 2026-11-24).
3. **Likely universal steps** (`rad27`, `cdc9`, `rad3`, `rad25`, `rfa1`, `dpb11`, `rad6`, `mre11`, `rad50`, `tof1`). Presence is expected in nearly every genome (UNVERIFIED, no census data). They are useful as a per-genome completeness control and as named leaves in the joint trees. They are not expected to correlate with anything.

### 5.2 Joint trees (families that hold more than one step)

| family (Pfam ids MEASURED from the references) | steps | files |
|---|---|---|
| HhH-GPD glycosylases (PF00730) | `ogg1`, `nth`, `myh`, `mag1` | BER |
| uracil-DNA glycosylase superfamily (PF03167) | `ung1`, `thp1` | BER |
| Rad2/XPG nucleases (PF00752, PF00867) | `rad27`, `rad2`, `exo1` | BER, NER, MMR |
| ATP-dependent ligases (PF01068, PF04675) | `cdc9`, `dnl4` | BER, NHEJ |
| ERCC4 nucleases (PF02732) | `rad1`, `mus81` | NER, HR |
| SNF2 ATPases (PF00176, PF00271) | `rad16`, `rad26`, `rad54`, `rdh54`, `rad5` | NER, HR, TLS |
| MutS (PF00488 and others) | `msh1`, `msh2`, `msh3`, `msh6` | MMR |
| MutL (PF13589; PF01119 in every reference except Mlh3 of S. cerevisiae) | `mlh1`, `pms1`, `mlh2`, `mlh3` | MMR |
| RecA family (PF08423) | `rad51`, `dmc1`, `rad55`, `rad57` | HR |
| Rad52 family (PF04098) | `rad52`, `rad59` | HR |
| UvrD helicases (PF00580, PF13361) | `srs2`, `fbh1` | HR |
| Ku (PF02735) | `ku70`, `ku80` | NHEJ |
| Y-family polymerases (PF00817) | `rev1`, `rad30`, `polk` | TLS |
| photolyase/cryptochrome (PF00875, PF03441) | `cpd_photolyase`, `photolyase_64`, `cry_dash` | UV/direct |
| alkyltransferase fold (PF01035) | `mgt1`, `atl1` | UV/direct |
| PIKK kinases (PF00454, PF02260) | `mec1`, `tel1` | sensing |
| FHA kinases (PF00069, PF00498) | `rad53`, `dun1` | sensing |

**Five families cross pathway files** (Rad2/XPG, ligases, ERCC4, SNF2, and the kinase tree if `chk1` is added to it). The census tool places per pathway today. A joint tree across files needs a decision (question Q3).

RAD55 is in the RecA family table by its UniProt name, but the two `rad55` references share no Pfam id (MEASURED). An HMM from these two references may be poor.

### 5.3 Multi-domain proteins and the per-domain cut

No `region` is set in any YAML. The cut proposed for each step is in `step_design.tsv`. The cases that need a decision before an HMM build:

- **`rad30`: fusion.** The S. pombe reference Eso1 (O42917, 872 residues) is named "N-acetyltransferase eso1 (ECO1 homolog)" in UniProt and is also the Pol eta reference. The polymerase part must be cut out before the build. The coordinates are not set. Until then the step is not buildable.
- **Long repeat or coiled-coil proteins:** `rad50` (ABC ATPase halves at the two ends, coiled coil between), `mec1` and `tel1` (2,368 to 3,023 residues; HEAT repeats, then FAT, kinase and FATC domains). Fragmented gene models will give several partial hits per genome, so copy counts need a rule that merges hits on one locus.
- **Shared catalytic domain plus a specific domain:** `ogg1` (PF07934 is specific, PF00730 is shared), `myh` (PF14815 specific), `dnl4` (BRCT pair), `rad5` (PF08797 HIRAN), `rad16` (PF00097 RING in the SNF2 domain), `rev1` (PF16589 BRCT), `sgs1` (PF09382 and PF16124), `rad23` (PF09280), `ku70` (PF03730, PF03731). PROPOSED: build the step HMM on the full protein, and use the specific domain as a second check for the call.
- **Split nuclease domain:** `rad2` (XPG-N and XPG-I far apart) can give two domain hits for one protein.

### 5.4 Risks

- **Promiscuous families**: helicases (`rad3`, `rad25`, `sgs1`, `mph1`, `srs2`, `fbh1`), SNF2 ATPases, protein kinases (`rad53`, `dun1`, `chk1`), AAA+ (`rad24`), SMC-like (`rad50`), E2 enzymes (`rad6`), WD40 (`rad28`, `ddb2`), leucine-rich repeats (`rad7`), BRCT repeats (`dpb11`, `rad9`), RFX (`rfx1`).
- **17 steps are marked `family`**: `rad7`, `rad28`, `xrs2`, `sae2`, `brh2`, `lif1`, `nej1`, `clamp_rad9`, `clamp_rad1`, `clamp_hus1`, `dpb11`, `ddc2`, `rad9`, `mrc1`, `rfx1`, `csm3`, `ddb2`. For the poorly conserved ones (`xrs2`, `sae2`, `lif1`, `nej1`, `ddc2`, `mrc1`, `rad9`, the three clamp subunits) **an absence from an HMM search is not evidence of loss**. These should be reported as "not detected", and they are the first candidates to drop.
- **Single-reference steps** (5): `dun1`, `ddb2`, `rad59`, `fbh1`, `mlh2`. The single-reference target rule of 2026-11-23 applies.
- **Decoys were not tested.** 48 of 257 decoy rows share no Pfam id with the references of their step. A decoy is confirmed only by family membership in Pfam; no score exists.
- **Gene-name traps found by `discover.py` (MEASURED)**: NTH1 of S. cerevisiae is trehalase; `rad27` is a synonym of `chk1` in S. pombe; `rad2` of S. pombe is FEN1; CDC17 of S. cerevisiae is polymerase alpha; CDC9 is a synonym of LIG4 in *Candida albicans*; MAG2 of S. cerevisiae is a ubiquitin ligase; THP1 of S. cerevisiae is an mRNA export protein; PHR1 of *C. albicans* is a glycosidase; CRY1 of S. cerevisiae is a ribosomal protein; `abh1` and `fbh1` are hydrophobins in *Agaricus bisporus* and *Pleurotus ostreatus*; SWI1 and SWI3 of S. cerevisiae are SWI/SNF subunits; `sak1` is a kinase in S. cerevisiae and a HOG1 synonym in *Botrytis cinerea*; `rad9` of *Coprinopsis cinerea* is an SCC2 homolog. The gene-name rule of 2026-11-22 (a name is valid only with its organism) is needed for nearly every step here.

## 6. Steps for the comparison with the UV and oxidative protectant pathways (PROPOSED)

- **UV set, first choice** (lineage-variable, single enzymes): `cpd_photolyase`, `photolyase_64`, `cry_dash`, `uve1`, `rad30`.
- **UV set, second choice** (NER and bypass, expected to be mostly conserved): the 12 NER steps, `rev1`, `rev3`, `rev7`, `rad18`, `ddb1`, `ddb2`. 23 steps carry the `uv` link in total.
- **Oxidative set** (7 steps): `ogg1`, `nth`, `myh`, `apn1`, `apn2`, `msh1`, `parp`. This is the set to compare with the ROS topic. It does not overlap it (section 2.2).
- **Alkylation set** (5 steps): `mag1`, `mpg`, `mgt1`, `atl1`, `alkb`. No protectant topic covers alkylation today.

One paper links pigment and photolyase directly: in *Knufia petricola* and *Cryomyces antarcticus*, wild types and non-melanized pks1 deletion mutants were exposed to UV-B; DHN melanin gave UV-B protection in *C. antarcticus* and not in *K. petricola*; both fungi showed functional photoreactivation, in agreement with the presence of photolyase genes (PMID 39548356, abstract read). The abstract supports the comparison as a question. It does not show a correlation across species.

## 7. Hypermutator and repair-loss lineages in the literature (abstracts read; PMIDs checked in PubMed)

| lineage | reported | PMID |
|---|---|---|
| *Hanseniaspora* (Saccharomycotina), 25 genomes | Both lineages lost DNA repair genes including MAG1 and PHR1. The faster-evolving lineage lost 33 more genes, including POL4 and POL32, and checkpoint genes MEC3 and RAD9. Higher mutational load and more mutations of the 8-oxoguanine type are reported. | 31112549 |
| Ascomycota, 1,107 species, 52 MMR genes | Median genome has 49 of 52 MMR genes. Four powdery mildew species (*Erysiphe*, *Blumeria*) lost 5 to 21 MMR genes, including MLH3, EXO1 and DPB11. | 34554246 |
| Ascomycota classes (Taphrinomycotina, Saccharomycotina, Leotiomycetes, Sordariomycetes, Dothideomycetes, Eurotiomycetes) | The yeast subphyla have a smaller DNA repair gene repertoire than Pezizomycotina. Rad51 and its paralogs are less conserved than other recombination proteins. UV repair gene repertoire differs between *Brettanomyces bruxellensis* and another yeast (abstract truncated in our copy). | 31693105 |
| *Encephalitozoon cuniculi* (Microsporidia) | Lacks 16 (plus 6 possible) of 56 DNA repair genes sought, and 6 of 14 DNA polymerases or subunits. | 17374165 |
| *Cryptococcus deuterogattii* outbreak lineage | Nonsense mutation in MSH2; a hypermutator lineage spread over two continents. | 28948913 |
| *Cryptococcus neoformans* clinical isolates | Two isolates with MSH2 mutations and a mutator phenotype. Deletion of MSH2, MLH1 or PMS1 (3 of 8 MMR genes tested) raises the mutation rate. | 28559486 |
| *Candida glabrata* clinical isolates | MSH2 alterations give a mutator phenotype; found in 55% of isolates recovered from patients in that study. | 27020939 |
| *Aspergillus fumigatus* | mshA (MSH2 homolog) variants in 12 of 62 strains; the null mutant acquires posaconazole resistance fast. | 31391280 |
| Ascomycota, 1,107 genomes | Saccharomycotina have higher rates of sequence evolution than Pezizomycotina (context, not a repair result). | 33148650 |
| review | Hypermutator fungal pathogens (review; abstract gives no gene list). | 40781033 |

Reading limits. The strain-level cases (*Cryptococcus*, *C. glabrata*, *A. fumigatus*) are point mutations in single isolates. **A gene census of one reference genome per species will not see them.** Only the species-level and lineage-level losses (*Hanseniaspora*, powdery mildews, Microsporidia, the yeast subphyla) can show in the BFD census, and they are also the best positive controls for the pipeline: the *Hanseniaspora* and powdery mildew losses should be recovered if BFD holds those genomes (UNVERIFIED: BFD content was not checked).

Not supported by a paper in this pass (UNVERIFIED, stated from the curator's memory only): loss of NHEJ genes in specific yeast lineages, loss of Dmc1 in specific fungal lineages, absence of Ogg1 in S. pombe. A PubMed search found one paper on NHEJ loss (PMID 31311886), but its abstract concerns parasitic protists, not fungi. A paper on Rad51 and Dmc1 (PMID 31371435) names *Caenorhabditis elegans* as an organism without Dmc1 and no fungus.

Prior work to compare with: PMID 31693105 and PMID 34554246 already did a repair-gene census in Ascomycota. Their gene lists (full text, not read) should be compared with this step list before the review gate closes (question Q8).

## 8. GO terms checked

Each id below came from a QuickGO search by exact term name on 2026-11-26. No id was taken from memory. Counts are UniProt results for `go:<id> AND taxonomy_id:4751` with and without `reviewed:true`; the UniProt `go` field also matches descendant terms. File: `curation_scripts/dna_repair/go_terms.tsv`.

| term name | GO id | aspect | reviewed fungal entries | all fungal entries |
|---|---|---|---|---|
| DNA repair | GO:0006281 | P | 1,174 | 276,691 |
| DNA damage response | GO:0006974 | P | 1,405 | 316,486 |
| base-excision repair | GO:0006284 | P | 110 | 24,298 |
| nucleotide-excision repair | GO:0006289 | P | 183 | 45,070 |
| mismatch repair | GO:0006298 | P | 75 | 23,179 |
| double-strand break repair | GO:0006302 | P | 519 | 99,198 |
| double-strand break repair via homologous recombination | GO:0000724 | P | 362 | 71,800 |
| double-strand break repair via nonhomologous end joining | GO:0006303 | P | 100 | 14,834 |
| recombinational repair | GO:0000725 | P | 391 | 75,467 |
| translesion synthesis | GO:0019985 | P | 64 | 11,246 |
| error-prone translesion synthesis | GO:0042276 | P | 40 | 8,669 |
| DNA damage tolerance | GO:0006301 | P | 103 | 14,738 |
| photoreactive repair | GO:0000719 | P | 3 | 842 |
| UV-damage excision repair | GO:0070914 | P | 29 | 6,086 |
| DNA alkylation repair | GO:0006307 | P | 6 | 5,602 |
| interstrand cross-link repair | GO:0036297 | P | 87 | 14,557 |
| single strand break repair | GO:0000012 | P | 4 | 1,442 |
| mitochondrial DNA repair | GO:0043504 | P | 20 | 2,929 |
| DNA integrity checkpoint signaling | GO:0031570 | P | 220 | 37,044 |
| DNA damage checkpoint signaling | GO:0000077 | P | 141 | 30,091 |
| mitotic DNA damage checkpoint signaling | GO:0044773 | P | 91 | 20,670 |
| DNA replication checkpoint signaling | GO:0000076 | P | 99 | 14,996 |
| signal transduction in response to DNA damage | GO:0042770 | P | 141 | 30,101 |
| cellular response to UV | GO:0034644 | P | 36 | 6,342 |
| DNA recombination | GO:0006310 | P | 734 | 140,905 |
| damaged DNA binding | GO:0003684 | F | 77 | 33,043 |
| DNA damage sensor activity | GO:0140612 | F | 62 | 19,444 |
| mismatched DNA binding | GO:0030983 | F | 55 | 15,898 |
| DNA N-glycosylase activity | GO:0019104 | F | 13 | 10,948 |
| DNA-(apurinic or apyrimidinic site) endonuclease activity | GO:0003906 | F | 11 | 8,922 |
| DNA photolyase activity | GO:0003913 | F | 8 | 3,027 |
| deoxyribodipyrimidine photo-lyase activity | GO:0003904 | F | 8 | 3,024 |
| DNA (6-4) photolyase activity | GO:0003914 | F | 0 | 0 |
| methylated-DNA-[protein]-cysteine S-methyltransferase activity | GO:0003908 | F | 8 | 1,303 |
| DNA helicase activity | GO:0003678 | F | 191 | 54,873 |
| DNA nuclease activity | GO:0004536 | F | 256 | 41,288 |
| DNA ligase activity | GO:0003909 | F | 20 | 6,331 |
| DNA-directed DNA polymerase activity | GO:0003887 | F | 109 | 41,959 |
| single-stranded DNA binding | GO:0003697 | F | 221 | 62,503 |
| NAD+ poly-ADP-ribosyltransferase activity | GO:0003950 | F | 1 | 3,510 |

40 of 43 names asked have an exact QuickGO name. Three do not: "cellular response to DNA damage stimulus" (QuickGO suggests GO:0006974, DNA damage response), "postreplication repair" (suggests GO:0006301, DNA damage tolerance) and "double-strand break repair sensing" (no such term found; the closest function term is GO:0140612, DNA damage sensor activity).

These counts are entries retrieved by the query, not entries inspected. The references were chosen from gene-name searches in the two yeasts and from one listing of reviewed fungal entries outside the two yeasts (query on GO:0006974, GO:0006281 and GO:0000077): **500 of 750 rows of that listing were retrieved and read; the other 250 were not** (the page size of the query was 500).

## 9. Negative results (MEASURED on 2026-11-26, reviewed fungal UniProtKB entries)

| searched | result | consequence |
|---|---|---|
| UVR8 (gene or protein name) | 0 entries | no step; UVR8-like photoreceptors are not shown in fungi by this search |
| DDB2 (gene or protein name) | 0 entries | `ddb2` is a probe step with the human protein only |
| "DNA polymerase beta" (protein name) | 0 entries | Pol beta is a named decoy leaf of `pol4` (human POLB). This is not evidence of absence from fungal genomes |
| PARP catalytic domain (Pfam PF00644) | 0 entries | `parp` rests on two unreviewed fungal entries (annotation only) and human PARP1 |
| AAG/MPG glycosylase (Pfam PF02245) | 1 entry, a microsporidian protein, annotation only | `mpg` is a probe step |
| AlkB family (Pfam PF13532) with a DNA repair function | 4 entries; the 3 named ones are annotated as RNA or tRNA demethylases | `alkb` has no fungal reference; the fungal entries are decoys |
| (6-4) photolyase | 2 entries, both Hypocreales, annotation only. GO:0003914 has 0 fungal entries of any kind | `photolyase_64` has no fungal reference at level A or B |
| OGG1, MutY (myh1), TDG (thp1), Uve1, Fbh1, Pol kappa by gene name | each has a reviewed entry in only one of the two yeasts | these are single-fungal-reference steps and candidate loss steps |
| Rad51, ATR, RecQ, Rad54, Rev3, XPF, ERCC1, Chk2, BRCA2 in *Neurospora crassa*, *Aspergillus nidulans*, *Ustilago maydis* | no reviewed entry; unreviewed entries exist | 15 unreviewed fungal references are used, all `verified: false` |
| 26 gene names of filamentous fungi and others (mei-3, uvsC, lim15, mus-25, qde-3, musN, mus-9, uvsB, uvsD, prpA, upr-1, mus-38, mus-44, prd-4, mus-58, mus-59, BRH2, cryA, rfxA, dinB, ddb2, mus-26, mus-40, recQ-2, phl1, cpcR1) | 0 reviewed fungal entries each | as above; `lim15`, `prpA`, `cryA` and `rfxA` also gave no unreviewed entry in the 8 organisms searched |

The evidence gap is the main negative result: **of 227 fungal reference rows, 75 (57 reviewed at level C, 3 reviewed at level D, 15 unreviewed) have no experimental GO evidence**, and all fungal references outside the two yeasts except one are in this group.

## 10. Considered and excluded (PROPOSED)

| excluded | reason |
|---|---|
| replication core (PCNA, RFC subunits, Pol alpha, delta, epsilon, MCM) | primary function is replication; they are decoys where they are family relatives |
| TFIIH subunits other than Rad3 and Rad25 (Tfb1 to Tfb5, Ssl1, Kin28) | general transcription; Rad33 and centrin for the same reason |
| Rfa2, Rfa3 | small subunits; the large subunit `rfa1` stands for RPA |
| Msh4, Msh5 | meiotic crossover, not repair; they are decoys and named leaves of the MutS tree |
| Mms4/Eme1, Slx1, Slx4, Yen1, Sfr1, Swi5, Shu complex, Mms2, Ubc13, Pol32, Rev7 partners | accessory or poorly conserved; Yen1 and Din7 are decoys of the Rad2/XPG family. Open to the owner (Q5) |
| Tpp1/Pnk1, Hnt3 (aprataxin) | end-processing accessory enzymes. Open to the owner (Q5) |
| Rlp1, Rdl1 (S. pombe Rad51 paralogs), Rti1, Hrq1 (RecQ4-like) | named decoy leaves, not steps. They could become steps if the owner wants full paralog coverage (Q5) |
| histone H2A, PP4 phosphatase (Pph3, Psy2, Psy4), chromatin remodelers (INO80, SWR1, NuA4), Dot1 | chromatin; histones and PP2A-type phosphatases are too conserved or too promiscuous for a step |
| Sml1, ribonucleotide reductase | nucleotide supply, not DNA |
| MutT/Nudix 8-oxo-dGTPase, dUTPase | act on nucleotides, not DNA. Boundary with the ROS topic (Q9) |
| Smc5/6, cohesin, telomere proteins, topoisomerases | genome maintenance in a wider sense; outside "repair and damage sensing" |
| RIP, MIP and quelling genes (RID, Dim-2, RNAi) | genome defence, not repair. Open to the owner (Q6) |
| Spo11 and meiosis-specific machinery other than `dmc1` and `rdh54` | meiosis, not repair |
| XRCC1, ligase III, aprataxin-like factors | no fungal reference was sought; human LIG3 is a named decoy leaf of `cdc9` and `dnl4` |
| UVR8 | 0 reviewed fungal entries (section 9) |

## 11. Reading traps

- **"verified" does not mean a person checked the paper.** It is the record rule in the callout. The 168 verified references have a PMID that is the source of a GO annotation; nobody read it in this pass.
- **Step counts by file and by class differ.** The sensing file has 20 steps; the detection set by class has 39 (section 4). Use the class when the question is "detection against repair", and the file when the question is "which YAML".
- **Decoy rows and decoy proteins differ.** 257 decoy rows are 174 accessions, and 84 of those accessions are also references of another step. A decoy is "not the target of this step", not "not a repair protein".
- **`refs` in the step tables counts rows of all organisms.** The bracket gives the fungal rows and the fungal rows at level A or B. A step such as `alkb` has 3 references and 0 fungal ones.
- **Evidence level A or B is from GO codes.** Level C for human MGMT (P16455) and human MPG (P29372) shows the limit: both are well-studied enzymes whose UniProt entries carry only non-experimental GO codes on the evidence-set terms. Level C means "no experimental GO code on the entry", not "no evidence exists".
- **`pmid` of an unverified reference is not evidence.** It is the first PubMed citation of the entry, often a genome paper. The YAML comment above each such reference says so.
- **Step ids follow S. cerevisiae names, and the same name means another protein in S. pombe**: step `rad1` is XPF (S. pombe rad16), step `rad2` is XPG (S. pombe rad13), step `rad4` is XPC (S. pombe rhp41), step `rad9` is the 53BP1-like mediator (S. pombe crb2), step `rad26` is CSB (S. pombe rhp26), step `rad16` is the SNF2 protein (S. pombe rhp16). The 9-1-1 steps are named `clamp_rad9`, `clamp_rad1`, `clamp_hus1` to avoid the clash.

## 12. Not done here, and what would change this

Not done:

- No HMM build, no search, no alignment, no tree, no SLURM job. No pairwise identity between references and decoys was measured.
- No abstract or full text was read for any reference or decoy protein. No `kb/` tables (compounds, reactions, quoted sentences, evidence tiers T1 to T4) were made, so `reactions` is empty in every step and the T-tier system of the pigment pathways is not applied.
- No `region` was set; the Eso1 cut for `rad30` is not done.
- No hmmscan was run; Pfam ids are the cross-references of the UniProt entries. The names of the 39 Pfam ids named in this note were checked in the InterPro API on 2026-11-26.
- 250 of 750 rows of the non-yeast reviewed listing were not read (section 8).
- TIGRFAM/NCBIfam and PANTHER families were not collected. Only Pfam ids are recorded. InterPro was not queried.
- BFD content was not checked for the control lineages of section 7.
- The gene lists of PMID 31693105 and PMID 34554246 were not compared with this step list.

What would change the list:

- A leave-one-out HMM score and decoy scores per step (census step 2) would show which `family` steps are detectable at all. If the best decoy scores above the lowest reference for a step, the step becomes "family present" or is dropped.
- Reading the primary papers for the 15 unreviewed and 60 annotation-only fungal references would move some to verified, or remove them.
- A test on *Hanseniaspora* and powdery mildew genomes: the census should recover the reported losses (MAG1, PHR1, POL4, MEC3, RAD9 in *Hanseniaspora*; MLH3, EXO1 in powdery mildews). If it does not, absence calls from this step list are not reliable.

## 13. Questions for the owner

- **Q1. Size.** 92 steps is about 6 times the carotenoid set (14 steps). Accept all 92 for step 2 (HMM build and reference/decoy scoring), or cut the 17 `family` steps and the 2 probe steps first? Curator's recommendation: run step 2 on all 92 and cut by score; drop `ddb2` now.
- **Q2. The split.** Accept 8 files, with NHEJ and TLS separate and `dna_repair_uv_direct` holding photolyases, Uve1, Mgt1, Atl1 and AlkB? One report folder and site page for the whole topic, or the sensing set as its own report?
- **Q3. Joint trees across files.** Five families cross pathway files (section 5.2). Should placement run per family across the 8 files, with each step's own decoys bounding its target (the per-step decoy rule of 2026-11-24)? This needs a family table that the tool does not have today.
- **Q4. Detection rule.** Accept "one step in one file; detection is a class (`signalling` or `recognition`) recorded in `step_design.tsv`"? The alternative is to move Rad4, Rad23, Rad14, Ku, MRX and Msh2/Msh6 into the sensing file.
- **Q5. Paralogs and accessory factors now excluded.** Add as steps any of: Rlp1 and Rdl1 (Rad51 paralogs of S. pombe), Rti1, Hrq1 (RecQ4-like), Msh4, Msh5, Yen1, Slx1/Slx4, Mms4/Eme1, Mms2, Ubc13, Tpp1/Pnk1, Hnt3?
- **Q6. Genome defence.** Are RIP and related genes (RID, Dim-2) part of "genome maintenance" for this topic, or a later topic?
- **Q7. Unreviewed references.** 15 unreviewed fungal entries are used so that Pezizomycotina and Basidiomycota are in the HMMs (for example mei-3, uvsC, mus-9, uvsB, qde-3, musN, Brh2, the two PARP entries). Keep them as `verified: false` references, or use them only as named tree leaves?
- **Q8. Prior census papers.** Should the step list be reconciled with the 52 MMR genes of PMID 34554246 and the repair gene list of PMID 31693105 (full texts to be read) before step 2?
- **Q9. Boundary with the ROS topic.** Nucleotide-pool sanitation (8-oxo-dGTPase, dUTPase) is in neither topic by the "acts on DNA" rule. Which topic takes it? `parp` and `msh1` carry a proposed oxidative link here; confirm that the ROS agent does not hold them.
- **Q10. Evidence rule.** Is the GO-evidence-code rule acceptable for `verified` at this gate, or should the pigment rule apply (a quoted sentence that names the protein and states an assay or a product, owner decision 1 of 2026-11-22)? The pigment rule needs the papers read for 246 references.
- **Q11. Universal steps.** Keep the likely universal steps (section 5.1, group 3) as controls, or leave them out to save search time?
- **Q12. Step names.** Step ids follow S. cerevisiae gene names. Accept, or rename to family names (`xpc`, `xpa`, `xpd`, `xpb`, `xpg`, `xpf`, `ercc1`, `csb`, `csa`, `atr`, `atm`, `chk2`) to avoid the S. pombe clashes of section 11?

## Files

All paths are in the worktree `DeltaGain_Fungi_wt_dnarepair`, branch `pathway-census-dnarepair`.

- `analysis/pathway_census/pathways/dna_repair_ber.yaml`, `dna_repair_ner.yaml`, `dna_repair_uv_direct.yaml`, `dna_repair_mmr.yaml`, `dna_repair_hr.yaml`, `dna_repair_nhej.yaml`, `dna_repair_tls.yaml`, `dna_damage_sensing_checkpoint.yaml`
- `analysis/pathway_census/refs/<id>/<step>.faa`, `decoys/<step>.faa`, `provenance.tsv`, `decoys/provenance.tsv`, `step_design.tsv`, `UNVERIFIED.md` for each of the 8 ids
- `analysis/pathway_census/curation_scripts/dna_repair/`: `catalogue.py` (every curator choice), `discover.py`, `go_terms.py`, `build.py`, `go_terms.tsv`, `go_descendants.tsv`, `summary.tsv`, `README.md`
