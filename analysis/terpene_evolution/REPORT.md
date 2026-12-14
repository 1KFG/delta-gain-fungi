---
title: "Terpene synthase candidates outside antiSMASH terpene regions"
subtitle: "Post-remerge candidate set, Pfam-profile motif checks, and what they can and cannot show"
date: 2026-12-03
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

::: {.callout-note}
## What this is

A working analysis of genome-side terpene synthase (TPS) candidates in the BFD fungal genomes,
using the antiSMASH v5 snapshot and the BFD Pfam tables as rebuilt by the 2026-12-03 remerge.
Nothing here has been tested at the bench. No product is assigned to any gene.
:::

::: {.callout-important}
## Where this stops being reliable

- **The motif rules are PROPOSED.** The seed-derived rule (DDxx[DE] at profile nodes 10 to 14)
  is specific but not sensitive: it holds in 58 of 124 well-covered characterized fungal seeds.
  A candidate that fails it is not shown to be non-TPS.
- **Region calls use the BFD antiSMASH store (8.0.4, runs to 2026-12-02), not the v5 snapshot.**
  The v5 snapshot (2026-11-27) lacked two of the five leads' genomes. With the store, FE07DE89 and
  F1A56572 lie inside antiSMASH `terpene` regions, so they are not outside-region candidates. Three
  leads remain outside any region: F9AA3594 and F030C0CF (no region on their contigs) and F761510C
  (nearest region 70 kb away). Read §3 for the lead table.
- **The seeds are EC-annotated, not product-verified.** No TPS alignment with verified products
  was available on this machine.
- **The tree shows sequence similarity, not product.** Three of the five leads sit 2.4 to 3.8
  substitutions per site from their nearest reviewed seed (§2.5). Their placement is weak evidence
  for a family, and it says nothing about what the enzyme makes.
:::

# Summary

| Quantity | Value | Status |
|---|---|---|
| Candidate genes (terpene-type Pfam hit, E < 1e-5, outside terpene regions in the antiSMASH store), post-remerge | 382 genes in 355 genomes (v5 snapshot: 395 in 364) | MEASURED |
| Same quantity before the remerge | 655 genes in 428 genomes | MEASURED (superseded) |
| Class I or class II regex motif among the candidates | 70 of 395 (54 class I, 16 class II) | MEASURED, regex PROPOSED |
| Class I candidates passing the seed-derived DDxx[DE] rule | 6 of 54 | MEASURED |
| TPS-domain leads after dropping one SQHop-type gene | 5 (2 inside store terpene regions, 3 outside any region) | MEASURED |
| Seeds passing the seed-derived rule | 58 of 124 well-covered seeds | MEASURED |
| Seeds passing the fixed DDxxD rule | 41 of 124 | MEASURED |
| Reviewed EC 4.2.3 seeds after removing 69 non-terpene entries (AROM, chorismate synthase and similar) | 191 (from 260) | MEASURED |
| Focused tree: nearest reviewed seed to each lead (patristic distance, substitutions per site) | 0.31 (F9AA3594), 2.39 (FE07DE89), 2.40 (F1A56572), 2.72 (F030C0CF), 3.84 (F761510C) | MEASURED, §2.5 |

The five TPS-domain leads are in the table in §3. Two of them (FE07DE89, F1A56572) lie inside antiSMASH `terpene` regions in the BFD store, so they are not outside-region candidates. Three (F9AA3594, F030C0CF, F761510C) lie outside any store region.

# 1. Candidate set

The candidate set is the set of genes with a TPS-type Pfam hit (E < 1e-5) that lie outside
antiSMASH v5 terpene regions. A region is terpene when its product list contains the exact token
`terpene`. The SQL is `scripts/pfam_vs_antismash_terpene.sql`, which reads the current
`tables/pfam.parquet`.

**Remerge effect (MEASURED).** The candidate set before the remerge was 655 genes in 428 genomes.
On the current tables it is 395 genes in 364 genomes:

- 375 genes are in both sets.
- 280 genes dropped out.
- 20 genes are new.
- Of the 135 pre-remerge motif candidates, 67 no longer carry the Pfam name they were listed under.
- 24 pre-remerge candidates have no Pfam row now.

The pre-remerge Pfam calls were stale. All counts below use the post-remerge set. The
pre-remerge outputs are kept under `*_pre_remerge_2026-12-02` names in `results/`.

# 2. Motif checks

## 2.1 Regex screen (PROPOSED)

`scripts/tps_candidate_motif_check.py` screens each protein with three patterns: DD..D and
ND..S...E (class I) and D.DD (class II). The patterns are a screen, not an alignment. A random
400-residue protein matches DD..D in about 5 % of cases.

Result on the 395 candidates (MEASURED): 70 class I or class II hits (54 class I, 16 class II),
315 with no motif, and 10 with no protein sequence. Ten genomes have no proteome path.

## 2.2 Profile check (MEASURED)

`scripts/tps_hmm_column_check.py` aligns each candidate to Pfam 38.2 profiles with hmmalign, in
A2M format, and reads the residues at the profile nodes that carry the motif. The profiles are
Terpene_syn_C_2 (PF19086, 199 nodes), Terpene_synth_C (PF03936, 241 nodes), and SQHop_cyclase_C
(PF13243, 319 nodes). Coverage is the number of aligned profile positions divided by the profile
length. It is not a fraction of the protein.

Control: the consensus of each profile shows the motif at the reported nodes (DDIYD at node 10 of
Terpene_syn_C_2, DDTYD at node 50 of Terpene_synth_C, DVDD at node 67 of SQHop_cyclase_C).

## 2.3 Seed-derived rule (MEASURED)

`scripts/tps_seed_motif_rule.py` derives the motif from reviewed fungal EC 4.2.3 sequences from
UniProt, aligned to the Terpene_syn_C_2 profile. The download had 260 sequences. On 2026-12-05,
69 non-terpene entries were removed (§2.5), which leaves 191. Of the 191, 124 have coverage of at
least 0.5. All 69 removed entries had coverage below 0.5, so the 124 are the same set as before
the removal and the counts below did not change.

| Rule | Seeds passing (of 124) |
|---|---|
| DD at nodes 10 and 11, with D at node 14 (DDxxD) | 41 |
| DD at nodes 10 and 11, with D or E at node 14 (DDxx[DE]) | 58 (47 D, 11 E) |
| Any DD..D in the sequence, regardless of node | 66 |
| No DD..D anywhere in the sequence | 58 |

Terpene_synth_C has too few well-covered seeds (27, with 3 at node 50) to derive a rule.

Applied to the 54 class I regex candidates, the DDxx[DE] rule passes 6. The sixth is FAED2092, which
is SQHop-type (see §3).

## 2.4 Class II (DxDD) check (MEASURED)

DxDD is checked against the SQHop_cyclase_C profile, which has DxDD at node 67. The TPS profiles
have no DxDD node.

Six candidates carry DxDD at node 67:

- Three regex class II candidates: F3EA82B5_008912, F5D8BF46_010444, FE45FB16_001720. All three
  are SQHop-type, 80 to 188 aa, with SQHop_C coverage 0.22 to 0.43.
- Three regex class I candidates: F06578CB_002574, F1A69A01_000127, F44DC4E3_000130. All three
  are 1,173-aa peptidase M16 proteins with an SQHop_C fragment (coverage 0.28), so the DxDD sits in
  a peptidase domain.

None is a TPS call.

Seed check for class II: 82 reviewed EC 5.4.99 cyclases were aligned to SQHop_cyclase_C. Of 19
with coverage of at least 0.5, 5 carry DxDD at node 67. These five are squalene-hopene type
(for example SHC1_SCHJY and EFUA_HORCR). The remainder are lanosterol or oxidosqualene synthases
with a different motif.

## 2.5 Focused phylogeny (MEASURED)

**Question.** Where do the five leads sit among reviewed fungal TPS and cyclase sequences, and do
they group with the class I candidates or with class II?

**Input (335 sequences).** 70 regex class I or class II candidates (§2.1), 191 reviewed class I
seeds, and 74 reviewed class II seeds (EC 5.4.99). The seeds were UniProt entries with an EC
number. Their EC number does not show product. The 69 class I and 8 class II seeds with
non-terpene names were removed before the run. These were pentafunctional AROM proteins, chorismate
synthases, threonine synthases, CBF5 and RIB2. They share EC 4.2.3 with terpene cyclases, but they
are not terpene enzymes. The list is `refs/phylo/removed_nonterpene_seeds.tsv`.

**Method.** MAFFT 7.490 (`--auto`). IQ-TREE 2.2.2.6 with model Q.pfam+R6, chosen by BIC in an
earlier run, and fixed here. 1,000 ultrafast bootstrap replicates. The first run used ModelFinder
and used 11.7 hours on model selection alone. It then ran out of time before the bootstraps. The
fixed model avoids that step. Job 32745928 completed in 1 h 4 min. The tree is
`results/phylo/tps_focused.treefile`, with support values in `tps_focused.contree`.

**Result.** Each row gives the nearest tip and the nearest reviewed seed. Distance is patristic
(substitutions per site). Support is the bootstrap value on the branch joining the two tips.

| Lead | Nearest tip (distance, support) | Nearest reviewed seed (distance, support) |
|---|---|---|
| F9AA3594_007059 (*Grosmannia penicillata*) | S0ECT9, reviewed class I, "Terpene cyclase 4" (0.31, 100%) | same tip |
| FE07DE89_001247 (*P. lutzii* Pb01) | F1A56572_007291, candidate (0.014, 100%) | P9WER0, "Terpene cyclase braA" (2.39, 100%) |
| F1A56572_007291 (*P. brasiliensis* Pb18) | FE07DE89_001247, candidate (0.014, 100%) | P9WER0, "Terpene cyclase braA" (2.40, 100%) |
| F030C0CF_010588 (*Pyricularia oryzae*) | Q2U0K2, reviewed class I, "Sesquiterpene cyclase hepA" (2.72, 100%) | same tip |
| F761510C_008657 (*Dothideomycetes* sp. NU332) | F4EFA2BF_007546, candidate, class II (0.25, 100%) | A0A0A2JP58, "(+)-bicyclogermacrene synthase TS4" (3.84, 48%) |

Reading the table:

- *Grosmannia* F9AA3594 groups with a reviewed class I seed at full support. This is the
  closest reviewed link of the five.
- The two *Paracoccidioides* leads are each other's nearest tips (0.014). Their nearest reviewed
  seed is 2.4 substitutions per site away. The branch to that seed has 100% support, but the
  distance is large.
- *P. oryzae* F030C0CF is 2.7 from its nearest reviewed seed, also at full support.
- F761510C has a class I regex motif (DDAVE). Its nearest tip is a class II candidate. Its link to
  the class I seeds is 3.8 away, at 48% support. The class I call needs checking before it is used.

**Limits.** A tree shows sequence similarity. It does not show what a gene makes. The reviewed seeds
carry EC numbers, not product data. For three leads the nearest reviewed seed is more than 2
substitutions per site away, so the placement among distant sequences is weak. The Boltz-2
structure predictions for the five leads are analysed in §2.6.

## 2.6 Structure of the five leads: Boltz-2, AlphaFold 3 and Foldseek (MEASURED)

**Models.** Two predictors were run on the five leads. Both used the same MSA, from the ColabFold
MMseqs2 server, so the two predictions are not independent.

- Boltz-2 (`boltz/2.2.1`, GPU), five diffusion samples per lead (job 32712576). Top-sample
  confidence: F9AA3594 0.938, F1A56572 0.875, FE07DE89 0.828, F030C0CF 0.808, F761510C 0.777.
- AlphaFold 3 (job array 32748580, five tasks, one per lead; 5 samples per lead; no templates; the
  MSA was written from the Boltz MSA by `scripts/af3_inputs_from_boltz_msa.py`). Top-sample
  ranking score: F9AA3594 0.93, F1A56572 0.91, F030C0CF 0.92, FE07DE89 0.90, F761510C 0.87.

Single-chain models have no interface score, so iPTM is not used.

**Motif geometry.** For each sample, the Cα–Cα distances and the closest carboxylate-oxygen
distances between the motif residues (profile nodes 10, 11 and 14). Script
`scripts/boltz_motif_geometry.py`; per-sample output `results/boltz_motif_geometry.tsv`; ranges
`results/boltz_motif_geometry_summary.tsv`. Residue names were checked against the sequence for
every sample: ASP at nodes 10 and 11, and ASP or GLU at node 14.

| Lead | Cα D10–X14 (Å) | Cα D11–X14 (Å) | Carboxylate O–O D10–X14 (Å) | pLDDT at motif residues |
|---|---|---|---|---|
| F9AA3594 (DDPFD) | 5.89–6.15 | 5.20–5.30 | 4.53–4.97 | 85.4–87.4 |
| FE07DE89 (DDDAD) | 6.03–6.15 | 4.97–5.02 | 3.07–3.32 | 84.2–85.8 |
| F1A56572 (DDDAD) | 6.05–6.16 | 4.87–5.05 | 3.13–3.33 | 71.5–82.5 |
| F030C0CF (DDTID) | 5.77–6.10 | 4.92–5.07 | 2.70–4.58 | 78.1–79.5 |
| F761510C (DDAVE) | 7.58–8.14 | 5.95–7.42 | 6.07–7.48 | 71.5–73.3 |

Range over five samples. Cα D10–D11 is 3.79–3.81 Å in every model. These are adjacent residues, so
this value does not test the geometry. The samples agree closely with each other. The samples come
from one MSA, so this agreement is not independent evidence. No published DDxxD carboxylate
distance was used as a reference in this analysis. The distances are not yet compared with a
known active site (§7).

**AlphaFold 3 motif geometry and agreement with Boltz-2.** Same metrics, script
`scripts/af3_motif_geometry.py`; per-sample output `results/af3_motif_geometry.tsv`; comparison
of the top models `results/af3_vs_boltz_summary.tsv`.

| Lead | Cα D10–X14, AF3 (Å) | Cα D10–X14, Boltz (Å) | Carboxylate O–O D10–X14, AF3 / Boltz (Å) | pLDDT at motif, AF3 / Boltz | Core Cα RMSD (pLDDT ≥ 70, n) | Motif Cα RMSD |
|---|---|---|---|---|---|---|
| F9AA3594 | 6.13–6.37 | 5.89–6.15 | 3.53–5.18 / 4.53–4.97 | 86.9–87.8 / 85.4–87.4 | 0.62 (293) | 0.66 |
| FE07DE89 | 5.96–6.04 | 6.03–6.15 | 3.95–4.18 / 3.07–3.32 | 80.4–82.5 / 84.2–85.8 | 0.51 (327) | 2.05 |
| F1A56572 | 5.97–6.07 | 6.05–6.16 | 3.94–4.19 / 3.13–3.33 | 80.9–81.9 / 71.5–82.5 | 0.50 (324) | 1.96 |
| F030C0CF | 6.02–6.13 | 5.77–6.10 | 4.00–4.20 / 2.70–4.58 | 85.7–87.3 / 78.1–79.5 | 1.10 (280) | 1.22 |
| F761510C | 6.40–6.50 | 7.58–8.14 | 4.23–4.73 / 6.07–7.48 | 90.8–90.9 / 71.5–73.3 | 0.47 (265) | 1.62 |

Ranges are over five samples. The two top models are compared in the last two columns: the top
AF3 sample (highest ranking score) against the top Boltz sample (highest confidence). The core RMSD
uses the residues with pLDDT of at least 70 in both models, with the superposition refit on those
residues. The whole-chain Cα RMSD (not in the table; in `af3_vs_boltz_summary.tsv`) is 0.62 Å for
F9AA3594, 4.0 to 4.5 Å for F761510C and F030C0CF, and 7.0 Å and 13.8 Å for F1A56572 and FE07DE89.
Those larger values come from low-confidence regions and do not describe the core.

Reading the comparison:

- The cores of all five leads agree between the two predictors (core RMSD 0.47 to 1.10 Å). The
  fold prediction is consistent across the two methods. The MSA is shared, so this is not
  independent confirmation of the fold.
- The motif Cα distances agree within about 0.5 Å for four leads. F761510C is the exception. Its
  Boltz motif has pLDDT 71.5 to 73.3, and its D10–E14 distance (7.6 to 8.1 Å) is 1.1 to 1.7 Å longer
  than the AF3 value (6.4 to 6.5 Å). The AF3 motif pLDDT is 90.8 to 90.9. Treat the F761510C motif
  geometry as undetermined.
- The carboxylate O–O distances differ. For F761510C, AF3 gives 4.2 to 4.7 Å and Boltz gives 6.1 to
  7.5 Å. For FE07DE89 and F1A56572, AF3 is about 0.8 Å longer than Boltz. The F030C0CF Boltz range
  (2.7 to 4.6 Å) is wider than the AF3 range (4.0 to 4.2 Å). These O–O values are one contact
  measurement per model and carry no catalytic meaning here.
- No product assay exists for any lead. Agreement between two predictors does not show that the
  motif is catalytic.

**Foldseek.** Each top model was searched against the PDB (`/srv/projects/db/foldseek/pdb`) and
the AlphaFold proteome (`afproteome`), with Foldseek 10-941cd33 and E ≤ 1e-3 (job 32748517).
Hits are ranked by query TM-score (qTM), which measures the whole lead. Identity is the
sequence identity of the aligned region. A qTM of 0.5 or more is the usual threshold for the same
fold (a convention, not checked here).

| Lead | Best PDB hit (qTM, identity, E) | Best AFDB hit (qTM, identity, annotation) | Hits with qTM ≥ 0.5 (PDB / AFDB) |
|---|---|---|---|
| F9AA3594 | 8h6u, class I sesquiterpene synthase BCBOT2 (complex): 0.96, 44.5%, 1.5e-21 | AF-A0A175WA85: 0.98, 81.5%, "Terpene synthase" | 170 / 75 |
| F1A56572 | 7w5g, trichobrasilenol synthase TaTC6 (apo): 0.85, 22.1%, 3.0e-15 | AF-C1H4R6: 0.95, 98.9%, "Terpene synthase" | 180 / 56 |
| FE07DE89 | 7w5g, TaTC6 (apo): 0.79, 23.0%, 1.8e-15 | AF-C1H4R6: 0.86, 99.4%, "Terpene synthase" | 167 / 34 |
| F030C0CF | 7w5g, TaTC6 (apo): 0.74, 17.9%, 3.3e-8 | AF-A0A175VT43: 0.78, 27.7%, "Terpene synthase" | 121 / 10 |
| F761510C | 7ofl, sesquiterpene synthase Copu9: 0.58, 14.4%, 2.4e-5 | AF-A0A175VXL7: 0.67, 22.1%, "Iridoid synthase" | 39 / 6 |

Reading the hits:

- F9AA3594 (*Grosmannia*) has the strongest structural match. Its qTM to an experimental class I
  sesquiterpene synthase is 0.96, and its closest AFDB entry is 81.5% identical.
- The two *Paracoccidioides* leads each match one AFDB entry (AF-C1H4R6) at 99% identity. That
  entry is annotated only as "Terpene synthase". Its product and organism were not checked.
- F030C0CF has a fold-level match (qTM 0.74) to a trichobrasilenol synthase, at low identity.
- F761510C has no clear structural neighbour. Its best qTM, 0.58 in the PDB and 0.67 in the AFDB,
  is near the 0.5 threshold, and its motif has the lowest pLDDT of the five.
- The Foldseek annotations come from the database headers. They are not product assays.

**Reference residues from the alignment (MEASURED 2026-12-07).** The Foldseek alignments were rerun
with query and target positions and the aligned sequences (job 32790863, `refs/foldseek/run_foldseek_align.sbatch`).
For each lead and each model (Boltz-2 top, AF3 top), the best PDB hit by query TM-score was taken. The
motif residues (nodes 10, 11, 14) were mapped through the alignment (`scripts/foldseek_motif_map.py`).
Each mapped reference residue was checked against the aligned letter. The aligned letters agree at every
mapped position (agreement 1.0 for all ten mappings). The comparison table is written by
`scripts/foldseek_motif_compare.py` (`results/foldseek/motif_compare_reference.tsv`).

| Lead | Reference (Boltz / AF3) | Reference motif (D10/D11/X14) | Ref D10–X14 (Å) | Boltz top D10–X14 (Å) | AF3 top D10–X14 (Å) | Ref O–O (Å) | Boltz top O–O (Å) | AF3 top O–O (Å) |
|---|---|---|---|---|---|---|---|---|
| F9AA3594 | 8h6u_C | Asp102/Asp103/Asp106 | 6.58 | 6.03 | 6.37 | 3.39 | 4.67 | 3.65 |
| FE07DE89 | 7w5g_A | Asp128/Asp129/Asp132 | 5.63 | 6.03 | 6.04 | 4.11 | 3.07 | 4.18 |
| F1A56572 | 7w5g_A | Asp128/Asp129/Asp132 | 5.63 | 6.15 | 6.04 | 4.11 | 3.24 | 4.19 |
| F030C0CF | 7w5g_A | Asp128/Asp129/Asp132 | 5.63 | 5.77 | 6.13 | 4.11 | 3.97 | 4.00 |
| F761510C | 7ofl_B (Boltz); 4zq8_B (AF3) | Asp98/Asp99/Asp102 (Boltz); Asp108/Asn109/Glu113 (AF3) | 6.37 (Boltz); 6.42 (AF3) | 7.98 | 6.46 | 4.27 (Boltz); 4.88 (AF3) | 6.07 | 4.73 |

Reading:

- For F9AA3594, FE07DE89, F1A56572 and F030C0CF, the motif Asp residues map to Asp residues in the reference.
  The reference D10–X14 distance (5.6 to 6.6 Å) lies within the range of both lead models.
- The three leads that hit 7w5g share the same reference residues, so their reference distances are the same by
  construction. They are not three independent comparisons.
- The carboxylate O–O distances agree less well. The reference values are 3.4 to 4.1 Å. The lead values range from
  3.1 to 6.1 Å across the two models, and the Boltz and AF3 values differ for FE07DE89 and F1A56572 (about 0.8 to 1 Å).
- F761510C has no Asp at node 11 in its AF3 reference (4zq8_B: Asn109). Its Boltz reference (7ofl_B) has Asp at all three
  positions. The AF3 model does not place the motif on a conserved Asp-Asp pair in its best reference.
- The mapping shows that the motif residues sit at the same sequence positions and have the same residue identities
  as the reference structures. It does not show that these residues are catalytic. The reference papers were not checked
  for which residues are catalytic.

# 3. TPS-domain leads

Five genes pass the seed-derived rule and have a TPS-type Pfam domain. Two of them lie inside store terpene regions (FE07DE89, F1A56572; §1). Motif and coverage are from
§2.2 and §2.3. Species are from the BFD seqdb.

| Gene | Species | Length (aa) | Terpene_syn_C_2 domain | Coverage | Motif (nodes 10–14) | antiSMASH result (store, 8.0.4, 2026-12-08 check) |
|---|---|---|---|---|---|---|
| F9AA3594_007059 | *Grosmannia penicillata* | 294 | 38–234 | 0.99 | DDPFD | yes |
| FE07DE89_001247 | *Paracoccidioides lutzii* Pb01 | 398 | 147–338 | 0.97 | DDDAD | **yes (store, terpene region)** |
| F1A56572_007291 | *P. brasiliensis* Pb18 | 364 | 113–304 | 0.96 | DDDAD | **yes (store, terpene region)** |
| F030C0CF_010588 | *Pyricularia oryzae* | 366 | 75–285 | 0.88 | DDTID | yes |
| F761510C_008657 | *Dothideomycetes* sp. NU332 | 376 | 87–266 | 0.82 | DDAVE | **no** |

In all five leads, the motif starts 7 to 9 residues after the domain start (MEASURED 2026-12-05, from
`results/tps_motif_position.tsv`). The F030C0CF value was corrected from 6 to 7 on 2026-12-05 (§4).

Two leads (FE07DE89, F1A56572) are in genomes that BFD holds but the v5 snapshot does not. Their antiSMASH runs
were written on 2026-12-02, after the snapshot. In the store, both genes lie inside `terpene` regions (region 1 on
each contig; MEASURED 2026-12-08, `scripts/antismash_store_membership.py`). Earlier text called them outside-region
candidates. That was wrong. They are not in the rebuilt outside-region candidate set.
F761510C is in a genome with v5 results, and it is not in a region in the store. F761510C was in both sets, and it is a regex
class I candidate. It failed the fixed DDxxD rule because its node-14 residue is E (DDAVE). It enters
the lead list only under the DDxx[DE] rule (§2.3).

## 3.1 Dropped

- **FAED2092_002849** (*Niveomyces insectorum*, 231 aa): DDDVD passes the rule, but its Pfam calls
  are SQHop_cyclase_C and SQHop_cyclase_N, and TPS-profile coverage is 0.15. Dropped as SQHop-type.
- **FB31CF16_005506** (*Blastocladiella emersonii*, 344 aa): DDQKD sits on the Terpene_synth_C profile,
  but coverage is 0.08 and its Pfam calls are SQHop_cyclase_C and Prenyltrans. Dropped.
- **FD4608DA_007363** (*Colletotrichum graminicola*, 171 aa): a pre-remerge hit. It has no Pfam
  call in the current table. Dropped.

# 4. Reconciling the counts

Several counts in the earlier notes can be read as contradicting each other. They do not, once the
set and the rule are named.

- **655 vs 395 genes.** 655 is the pre-remerge candidate set. 395 is the post-remerge set.
  Use 395 for current results.
- **135 vs 70 class I/II candidates.** 135 was the regex result on the pre-remerge set. 70 is the
  regex result on the post-remerge set.
- **48 vs 45 class I without a profile motif.** The earlier draft said 48. The correct figure was
  45, because three class I regex hits carry DxDD on the SQHop profile and are counted under class II.
  The seed-rule run (§2.3) reports 48 failing class I candidates. That count includes the same
  three peptidase hits, which fail the DDxx[DE] rule at node 10.
- **F030C0CF motif position (corrected 2026-12-05).** The motif was reported at residues 81 to 85.
  The correct positions are 82 to 86 (DDTID, with D at 82, 83 and 86). The cause is a stop symbol
  (`*`) at residue 58 of the proteome sequence. HMMER drops it from the alignment, so every later
  residue index was one too low. The profile check now writes `*` as `X`. Only this lead and one
  other candidate (FE4FB096_011397, no motif at the profile nodes) contain `*`. The motif letters,
  the seed rule and the candidate calls did not change. Only the residue index moved. The earlier
  outputs are kept in `results/pre_star_fix_2026-12-05/`.
- **Four vs five leads.** The first message (033) listed four leads. F761510C_008657 was added after
  the seed-derived rule was applied, and FAED2092_002849 was dropped. Message 037 corrects the list.

# 5. Negative results

- **The fixed DDxxD node rule is not sensitive.** It holds in 41 of 124 well-covered characterized
  seeds, and 58 seeds have no DD..D anywhere. A candidate that fails the rule is therefore weak
  evidence against TPS identity.
- **Terpene_synth_C does not yield a rule.** With 27 well-covered seeds, and only 3 with DD at
  node 50, no rule was derived for this profile. The Terpene_synth_C motif call on FB31CF16 is
  not supported.
- **Most class I regex candidates lack the motif.** 48 of 54 class I regex candidates fail the
  DDxx[DE] rule at node 10. Failing is not a demonstration of non-TPS identity, because the seeds
  are not sensitive enough to show that.
- **SQHop-type proteins are not TPS.** Two candidates with TPS-profile motifs (FAED2092 and FB31CF16)
  have SQHop calls and low TPS-profile coverage. Three class II regex hits have DxDD on the SQHop
  profile, and they are SQHop-type. None is a TPS call.

# 6. Connection to the EBC work

The genome-side candidates have not been linked to any compound. The EBC census of quant_v6 terpenoid
features is in a separate track. The genome-side tables for that track are in message 034 and in
`EBC_share/bfd_hpcc_068/` (429,099 gene rows, 24,237 genomes, SHA-256 listed). Those tables use the
Pfam families without the motif rules above.

# 7. Not done here

- No seed alignment with product-verified sequences. The seeds are EC-annotated.
- The motif geometry was compared with reference residues from Foldseek hits (§2.6). Those residues are not
  checked against published catalytic residues, so the comparison is not a test of the active site.
- AlphaFold 3 and Boltz-2 used one shared MSA (ColabFold server). Their agreement is not independent
  evidence. No AF3 run with a separate MSA or with templates was done.
- Foldseek was run on the Boltz-2 and AF3 top models (§2.6). Both sets used the same MSA for the structure predictions.
- No product assignment for any gene. Foldseek annotations are database headers, not assays.
- The phylogeny (§2.5) is a sequence tree on EC-annotated seeds. It does not test whether the five
  leads are orthologs of product-verified TPS.
- No metabolite link between a lead and a measured compound.
- No check of the 48 failing class I candidates against a more sensitive rule.
- Species of the three leads without a v5 result have not been checked against the EBC species
  list (message 032).

What would settle the open questions:

- A product-verified TPS seed set (from literature or from EBC's metabolite side) to re-derive the
  motif rule, and to test whether the 48 failing candidates pass a more sensitive rule. One
  candidate source is Yuan et al., *Nat. Catal.* 2022 (doi 10.1038/s41929-022-00762-x): 39 fungal
  terpenoid BGCs expressed in *A. oryzae*, 185 terpenoids reported in the abstract. I have read only
  the abstract. Whether its supplement gives usable sequences is not checked. The plan is in
  `PLAN.md` §3b.
- v5-style antiSMASH runs for the three genomes without a v5 result (*Dothideomycetes* sp. NU332,
  *P. lutzii* Pb01, *P. brasiliensis* Pb18), to make the region status of their candidates testable.
- Per-species quant_v6 counts (message 032) matched to the genome-side TPS calls (message 034).

# 8. Files

| Item | File |
|---|---|
| Candidate set (post-remerge) | `results/tps_candidates_outside_terpene_regions.tsv` |
| Candidate set (pre-remerge, superseded) | `results/tps_candidates_outside_terpene_regions_pre_remerge_2026-12-02.tsv` |
| Regex screen | `results/tps_candidate_motifs.tsv` |
| Profile check | `results/tps_hmm_column_check.tsv` |
| Motif positions | `results/tps_motif_position.tsv` |
| Seed-derived rule | `results/tps_seed_rule_check.tsv` |
| Focused tree (ML, bootstrap) | `results/phylo/tps_focused.treefile`, `results/phylo/tps_focused.contree`, `results/phylo/tps_focused.iqtree` |
| Lead placement (nearest tips, support) | `results/phylo/lead_placement.tsv` |
| Phylogeny input and removed seeds | `refs/phylo/tps_focused_input.fasta`, `refs/phylo/tps_focused_labels.tsv`, `refs/phylo/removed_nonterpene_seeds.tsv` (not in git) |
| Scripts | `scripts/pfam_vs_antismash_terpene.sql`, `scripts/tps_candidate_motif_check.py`, `scripts/tps_hmm_column_check.py`, `scripts/tps_motif_position.py`, `scripts/tps_seed_motif_rule.py`, `scripts/tps_focused_phylogeny.py`, `scripts/tps_lead_placement.py` |
| Batch scripts | `refs/phylo/run_tps_focused_phylogeny.sbatch` (MAFFT and IQ-TREE); `refs/foldseek/run_foldseek.sbatch` |
| Boltz-2 models (five leads, five samples each) | `refs/boltz/out/boltz_results_<lead>/predictions/<lead>/` (not in git) |
| Motif geometry (per sample; summary) | `results/boltz_motif_geometry.tsv`, `results/boltz_motif_geometry_summary.tsv`; `scripts/boltz_motif_geometry.py` |
| AlphaFold 3 models (five leads, five samples each) | `results/af3/<lead>/` (not in git); inputs `refs/af3/inputs/`, MSAs `refs/af3/msa/`; job file `refs/af3/run_af3.sbatch`; input writer `scripts/af3_inputs_from_boltz_msa.py` |
| AF3 motif geometry and AF3-vs-Boltz agreement | `results/af3_motif_geometry.tsv`, `results/af3_vs_boltz_summary.tsv`; `scripts/af3_motif_geometry.py` |
| Foldseek hits | `results/foldseek/hits_pdb.tsv`, `results/foldseek/hits_afproteome.tsv` |
| Seed sequences | `refs/seed/` (UniProt reviewed, EC 4.2.3 and 5.4.99), not in git. Terpene-only class I file: `refs/seed/fungal_tps_reviewed_ec4232.terpene_only.fasta` (191) |
| Plan | `PLAN.md`, §8d item 3 |
| EBC messages | `collab/to-ebc/` 033, 035, 036, 037 (EBC-KT repo) |

Results files are under `results/`, which is gitignored. This report is committed in the repository.
