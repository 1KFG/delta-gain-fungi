---
title: "DNA repair census, step 5 placement: grouping of the 81 steps into joint trees (plan)"
subtitle: "PROVISIONAL. Plan written before the pilot run. Method as in the ROS and metal placement notes."
date: 2026-11-27
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Labels: MEASURED = read from a file or log; PROPOSED = a choice; UNVERIFIED = not checked.
- Candidate set: `results/search/dna_repair_merged_v2/` (1,869,592 rows, 1,731,135 proteins, 81 steps). See `2026-11-27-dna-repair-merged-candidate-set.md`.
- A "target" is a tree region. It is not an ortholog set and not a function call.
:::

## 1. Method (PROPOSED, same as the ROS and metal trees; deviations listed)

One row per protein (union of the step rows; the domain comes from the row with the highest raw score). Domain cut = HMM alignment region plus 20 residues. mmseqs2 `easy-cluster --min-seq-id 0.5 -c 0.8 --cov-mode 0`. Representatives: the cap is shared over the steps (step-stratified water-filling, phylum-stratified inside a step, seed 1). mafft `--auto`, clipkit `gappy -g 0.9`, raxml-ng 2.0.4 LG+G4 (2 parsimony starts), bootstrap with `--opt-topology nni`, epa-ng 0.3.8 `--filter-acc-lwr 0.999 --filter-max 10000`, `upo_place assign --min-lwr 0.5 --max-pendant 1.0`, `assign_steps --min-support 0.5`.

Owner answers used: no outgroup; NNI bootstrap; gappy 0.9 trim; step-stratified sampling; steps without a stable target get the label "family present".

Labelled leaves: the references of the steps on the tree, nothing else. No decoys, no named members, no outgroups. The 11 parked steps are not in the active reference files and stay out. References are cut to the domain of their own step HMM (same cut as the candidates).

Rule for the target: the largest tree side that holds all references of the step and no reference of another step on the same tree.

Deviations from the ROS and metal runs (all PROPOSED):

1. Representative cap = max(300, 100 x number of steps). Trees with 4 steps get 400, with 5 steps 500.
2. Step-stratified draw on every tree (the ROS and metal runs used it for NOX only).
3. The references are cut to the domain.
4. NNI bootstrap (`--bootstrap --opt-topology nni`), not the standard bootstrap of the earlier runs.

## 2. Grouping (PROPOSED)

Rule: two steps share a tree when their references share a Pfam domain (`refs/*/step_design.tsv`, column `pfam_common`) and the alignment of the domains is meaningful. Steps with measured shared hits (merged set) are always together.

| Tree | Steps | Rows (sum) | Union proteins | Reason |
|---|---|---|---|---|
| mutl (PILOT) | mlh1, mlh2, mlh3, pms2 | 118,443 | 68,878 | MutL paralogs, 42,289 proteins hit 2 or 3 steps. Priority steps mlh3, mlh2 |
| muts | msh1, msh2, msh3, msh6 | 87,529 | 86,523 | MutS paralogs; msh3 and msh6 share 1,006 proteins |
| reca | rad51, dmc1, rad55, rad57 | 76,831 | 68,236 | RecA core; rad55 shares 4,770 with rad57 and 3,825 with dmc1 |
| rad52 | rad52, rad59 | 38,588 | 27,073 | Rad52 domain; 11,515 shared. Priority rad59 |
| snf2 | rad54, rdh54, rad16_ggr, rad5, csb | 123,917 | 101,734 | SNF2 ATPase and helicase domain (PF00176, PF00271); rad54 and rdh54 share 22,176. Priority rdh54 |
| uvrd | srs2, fbh1 | 34,224 | 23,204 | UvrD-like core; 11,020 shared. Priority fbh1 |
| sf2hel | blm, xpb, xpd, fancm | 69,743 | 69,743 | SF2 helicases; no shared hits at the owner floors |
| photolyase | cpd_photolyase, photolyase_64, cry_dash | 53,758 | 43,244 | PF00875 family; cpd_photolyase and cry_dash share 10,373. Priority cry_dash |
| xpg_nuc | fen1, xpg, exo1 | 70,700 | 70,700 | XPG-N and XPG-I nucleases |
| ercc4 | xpf, mus81, ercc1 | 58,825 | 58,825 | ERCC4 nuclease fold, ercc1 is the inactive Rad10 partner of xpf |
| hhgpd | nthl1, ogg1, mutyh, alka | 69,228 | 69,228 | HhH-GPD glycosylases (PF00730) |
| udg | ung, tdg | 37,253 | 37,253 | UDG superfamily (PF03167) |
| ligase | lig1, lig4 | 44,520 | 44,520 | ATP-dependent ligases (PF01068) |
| ku | ku70, ku80 | 45,373 | 45,373 | Ku core (PF02735) |
| yfam | rev1, polh, polk | 63,188 | 63,188 | Y-family polymerases (PF00817) |
| chek | chek2, dun1, chek1 | 204,165 | 180,217 | CAMK kinase and FHA; chek2 and dun1 share 23,948. Priority dun1 |
| pikk | atr, atm | 44,014 | 44,014 | PIKK kinase domain |
| mgmt_atl | mgmt, atl | 18,357 | 18,357 | alkyltransferase fold (PF01035) |

18 trees, 54 of 81 steps. All seven priority steps (rdh54, mlh3, fbh1, rad59, mlh2, dun1, cry_dash) are on a tree.

## 3. Steps not on a tree: 27 (blocked by an owner decision)

apex2, endo4, tdp1, mpg, alkb, uvde, polx, rev7, rad6, rad18, rev3, rad1, rad17, rpa1, topbp1, rfx, timeless, tipin, parp, ddb1, xpc, rad23, xpa, rad7_ggr, csa, mre11, rad50.

Each is the only step of its protein family in the set. With "only step references as labelled leaves" the target of a one-step tree is the whole tree, so a placement says nothing. They need bounding leaves: the curated decoys of `refs/*/decoys/` (PROPOSED) or a "family present" label by HMM hit only. **Owner decision needed.** They are not run here.
