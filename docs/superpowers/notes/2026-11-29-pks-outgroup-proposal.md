---
title: "Proposal: an outgroup for the melanin PKS joint tree"
subtitle: "What the tree's domain is, which outgroups can align, three options and a recommendation (a proposal for owner review, not a result)"
date: 2026-11-29
---

::: {.callout-important}
## Status and limits

- This is a proposal. No tree was built and no placement was run. Only existing files were read, and one small HMM search was run (section 3).
- Labels: MEASURED = read from a file or tool output named here. REPORTED = taken from a PubMed abstract. PROPOSED = a choice. UNVERIFIED = not checked.
- **The literature was read from PubMed abstracts only.** PMC returned no full text for Kroken 2003 (PMID 14676319). What the papers say about the position of one PKS group relative to another is therefore UNVERIFIED unless the abstract states it.
- The effect of any outgroup on the target boundaries is a hypothesis. No data tests it.
- No sequence was downloaded. Every sequence used is already in `results/step5/melanin_dhn/pks_joint/inputs/screen_input.faa` (33 proteins).
- Files read in `DeltaGain_Fungi_wt_melanin` (branch `pathway-census-melanin-myco`) and `DeltaGain_Fungi_wt_pigment`: read only.
:::

## 1. What the tree's domain is

**The tree is not a KS domain tree. It covers almost the whole protein.** The note `docs/superpowers/notes/IDEA_PKS_NRPS.md` (section 2) calls it "the KS domain tree". That is not what the files show.

| Item | Value | Source (MEASURED) |
|---|---|---|
| HMMs | `thn_synthase` (LENG 2187, NSEQ 1), `hexaketide_pks` (LENG 2177, NSEQ 1), `heptaketide_pks` (LENG 2159, NSEQ 2). Each HMM is built from the full-length reference protein(s), not from a Pfam domain | `results/hmms/melanin_dhn/*.PROVISIONAL.hmm`, header lines |
| Reference score on its own HMM | 4,850.3 to 5,390.1 bits; best-domain coverage 0.987 to 1.0 | `inputs/screen_alignability.tsv` |
| Cut domain per candidate | best row over the three HMMs, `ali_from..ali_to` padded by 20; length 942 to 2,250 residues, median 2,160 | `pks_joint/domain_coords.tsv`, `RUN.md` |
| Alignment | 3,658 columns after clipkit (0.7 run); 4,118 columns (0.8 run); 44.63% gaps (0.7 run) | `RUN.md`; `melanin/REPORT.md` line 125 |
| Model | LG+G4, raxml-ng, 2 starts | `RUN.md` |

So the "domain" is the region of a non-reducing PKS that the reference HMMs align: SAT, KS, AT, PT, ACP and the C-terminal part (the references are 2,146 to 2,187 residues). The KS domain is about 380 residues of that (section 3).

**Current labelled leaves** (0.7 run, 264 leaves; the 0.8 run has 559 leaves with the same labelled set, `melanin/REPORT.md` line 125):

- 4 references: P79068 (thn_synthase), Q9Y7A7 (hexaketide_pks), Q4WZA8 and A2QUI2 (heptaketide_pks).
- 5 decoys, all fungal NR-PKS of other products: Q03149 (wA), Q12053 (aflC), Q12397 (stcA), Q6DQW3 (CTB1), S0DZM7 (bik1).
- 18 named leaves: UniProt reviewed fungal NR-PKS (`inputs/named_leaves.tsv`).
- Outgroups: none. LovB Q0C8M3, EryA1 Q03131, yeast FAS1 P07149 and FAS2 P19097 failed the alignability rule (best domain 10 bits or more and 50% or more of the HMM covered) on all three HMMs (`2026-11-24-melanin-myco-pks-placement.md`, section 2).

**Reading trap.** The four failures are failures of coverage of a full-length NR-PKS HMM. They are not evidence that the KS domains of these proteins cannot be aligned with NR-PKS KS domains. LovB (3,038 aa) and EryA1 (3,491 aa) cover 0.402 to 0.418 of the HMM. Section 3 shows that their KS domains do match Pfam KS models.

All 237 representatives of the 0.7 run are Ascomycota. The PKS sampling label is "not yet adequate" (criterion C4 failed for 200 of 8,842 non-representative domains, 2.3%; `melanin/REPORT.md` line 126). The owner accepted that label and decided "no outgroup, return to this" on 2026-11-24 (`melanin/REPORT.md` line 470).

## 2. Candidate outgroup groups and the evidence for their position

All literature below is from PubMed abstracts (REPORTED).

| Candidate group | Local sequence (MEASURED present) | What the literature says | What it does not say |
|---|---|---|---|
| Fungal highly reducing and partially reducing PKS (HR-PKS, PR-PKS) | LovB Q0C8M3 (3,038 aa) | Kroken 2003, PMID 14676319, [DOI](https://doi.org/10.1073/pnas.2532165100): a KS-domain genealogy; the bulk of fungal PKS genes fall into eight groups; four groups predicted to make reduced polyketides, four to make unreduced polyketides. Gallo 2013, PMID 23604065, [DOI](https://doi.org/10.3390/toxins5040717): KS and AT trees confirm separate classes of highly, partially and non-reducing PKS. Brunauer 2009, PMID 18822374, [DOI](https://doi.org/10.1016/j.mycres.2008.08.007): names "non-reducing clade I" (anthraquinone-type) and "non-reducing clade II" (dihydroxynaphthalene synthases) | Whether the reducing groups form a sister group of all NR-PKS, and where the tree is rooted, is not in the abstracts (UNVERIFIED) |
| Fungal fatty acid synthase (FAS) | FAS2 P19097 (alpha chain, carries KS), FAS1 P07149 (beta chain, no KS) | Jenke-Kodama 2005, PMID 15958783, [DOI](https://doi.org/10.1093/molbev/msi193): KS-domain phylogeny of PKS and of several FAS types; PKS and FAS "passed through a long joint evolution"; modular PKS derive from bacterial FAS and primary iterative PKS and share an ancestor with animal FAS and secondary iterative PKS. Jenke-Kodama and Dittmann 2009, PMID 19619887, [DOI](https://doi.org/10.1016/j.phytochem.2009.05.021): same joint FAS and PKS history | The abstracts do not place the yeast-type (alpha6-beta6) fungal FAS KS relative to fungal NR-PKS (UNVERIFIED) |
| Bacterial type I PKS (modular and iterative) | EryA1 Q03131 (3,491 aa, two KS domains) | Kroken 2003: bacteria and fungi have separate groups of PKS genes, with a few exceptions attributed to horizontal transfer from bacteria. Jenke-Kodama 2005: bacterial modular PKS arose by repeated duplication of one module and are distinct from fungal iterative PKS in KS phylogeny | The exact fungal sister group of bacterial PKS is not in the abstracts (UNVERIFIED) |
| Type III PKS (chalcone-synthase fold) | none local | Navarro-Munoz and Collemare 2019, PMID 32038517, [DOI](https://doi.org/10.3389/fmicb.2019.03018) (abstract only, as in `IDEA_PKS_NRPS.md`): fungal type III PKS are a different family, with one KS-like domain and no ACP | **Not usable.** A type III PKS has no sequence similarity to the type I KS domain that I can claim without a test. I did not test it. Exclude |
| Plant type III PKS | none local | not searched | Exclude, as above |

Position summary (REPORTED plus PROPOSED): fungal and bacterial PKS form separate KS groups (Kroken 2003). Reduced and unreduced fungal PKS form separate groups (Kroken 2003; Gallo 2013). FAS and PKS share a long joint history (Jenke-Kodama 2005). From this, the fungal HR-PKS is the nearest outgroup that I can support from the abstracts, and FAS and bacterial PKS are more distant. This ordering is my reading of the abstracts, not a statement in them (UNVERIFIED).

## 3. Does the sequence align? (MEASURED, one small search)

**Method.** `hmmsearch` (HMMER 3.4), 2 CPUs, `$SCRATCH`, E-value 1e-5, four Pfam 34.0 models (ketoacyl-synt PF00109.28, Ketoacyl-synt_C PF02801.24, Acyl_transf_1 PF00698.23, KAsynt_C_assoc PF16197.7) from `/bigdata/stajichlab/cassande/seagrass/AMF/Pfam-A.34.0.hmm`, against the 33 proteins of `inputs/screen_input.faa`. Output kept in `$SCRATCH/ksck/dom.tsv` (not saved in the repository).

| Protein | Group | PF00109 KS (bits; residues) | PF02801 KS_C (bits; residues) |
|---|---|---|---|
| P79068 | thn_synthase reference | 234.5; 384-631 | 119.6; 639-759 |
| Q9Y7A7 | hexaketide_pks reference | 217.3; 368-616 | 117.9; 624-743 |
| Q4WZA8 | heptaketide_pks reference | 264.2; 376-625 | 111.6; 633-752 |
| A2QUI2 | heptaketide_pks reference | 262.4; 376-625 | 121.8; 633-752 |
| Q03149 | wA decoy | 269.5; 378-626 | 122.5; 634-753 |
| Q0C8M3 | LovB, fungal HR-PKS | 250.0; 9-259 | 104.7; 268-394 |
| Q03131 | EryA1, bacterial modular PKS | 292.9; 505-755 and 298.3; 1980-2226 | 143.5; 763-878 and 132.4; 2234-2349 |
| P19097 | yeast FAS2 | 67.4; 1182-1390 | 45.6; 1522-1611 |
| P07149 | yeast FAS1 | no KS hit | no KS hit |

- The KS plus KS_C region is about 370 to 380 residues in the NR-PKS references (for example P79068 384-759). The cut domain is about 2,160 residues. The KS region is about 17% of the cut length (calculated from the table).
- LovB, EryA1 and yeast FAS2 each carry a KS and a KS_C hit. FAS1 does not (it has no KS; its only strong hit is the acyltransferase, 398.9 bits, 1663-2037).
- **Yeast FAS2 is a weak match** (67.4 bits for KS, against 217 to 292 bits for the others). This is a hypothesis for a long branch. It is not measured on a tree.
- Not tested: whether these KS regions align well with the NR-PKS KS regions in a multiple alignment (alignment gaps, identity). Not tested: any other protein. LovB at residue 9 for the KS start is consistent with an HR-PKS that has no SAT domain; I did not check the UniProt feature table.

## 4. Options

All three need a new alignment and a new tree. None adds a leaf to the existing full-length tree and keeps it valid, because the outgroups share only 0.40 of the full-length HMM (section 1). Only option 3 tries that.

### Option 1 (recommended). A companion KS+KS_C tree rooted on fungal HR-PKS

- **What.** Cut the KS plus KS_C region (PF00109 + PF02801, plus a fixed pad) from the same 559 representatives (0.8 run), the 4 references, 5 decoys and 18 named leaves. Add fungal HR-PKS KS regions as outgroup. Build one tree. Map the existing target clades onto it by leaf identity. The full-length tree stays as it is.
- **Outgroup accessions.** LovB Q0C8M3 (local). Further reviewed fungal HR-PKS: up to 5 more, selected by a UniProt query (reviewed, fungal, Pfam PF00109, gene or product text "highly reducing"). **I do not list accessions here: I have not read a list and will not invent one.** Total fetch at most 6 sequences, within the limit of 20.
- **Expected effect (hypothesis).** A root between the HR-PKS and the NR-PKS gives an order of divergence for the NR-PKS clades, which the full-length tree cannot give. It may also show whether wA (Q03149) sits inside or outside the Alb1/AlbA clade (unresolved now: separated in 2 of 100 NNI trees and 0 of 2 standard trees, `melanin/REPORT.md` line 130). The KS region has fewer columns, so resolution among close NR-PKS may fall. The effect on any target boundary is not known.
- **Cost.** The full-length 0.8 tree needed 25,357.7 s of raxml-ng time (`pks_joint_id0.8/raxml.log`; thread count not checked). The KS tree has about one tenth of the columns (calculated: 380 of 4,118 columns, about 9%). Time is not linear in columns; I did not measure it (UNVERIFIED). Plan: 4 CPUs, `$SCRATCH`, one job under the 1 to 1.5 hour guide, with the time check done on a 50-leaf test first.
- **Risks.** (a) Fewer columns, less resolution. (b) HR-PKS and NR-PKS may be far apart, so the root can be wrong by long-branch attraction to the longest NR-PKS branch. Use more than one HR-PKS leaf and compare roots. (c) The KS region does not carry the SAT, PT or TE signal that separates NR-PKS clades in the literature, so a KS tree can disagree with the full-length tree. Report the disagreement. Do not choose by which tree gives the wanted answer.

### Option 2. Option 1 plus distant outgroups (FAS2 and EryA1) as a sensitivity run

- **What.** Same as option 1, with two more outgroups: yeast FAS2 P19097 and bacterial EryA1 Q03131 (KS regions 505-755 and 1980-2226; use one or both KS regions as separate leaves, a PROPOSED choice). Build a second tree with HR-PKS only and a third with all outgroups. Compare the root of each.
- **Accessions.** All local: Q0C8M3, P19097, Q03131 (no fetch).
- **Expected effect (hypothesis).** If the root is the same with near and distant outgroups, the root is more credible. If it differs, the root is not supported.
- **Cost.** Two trees instead of one, so about twice option 1 (not measured).
- **Risks.** FAS2 is the weakest match (67.4 bits, section 3) and is the most likely to attract a long branch. EryA1 is bacterial; the abstract of Kroken 2003 reports a separation of bacterial and fungal groups, so its branch is expected to be long (UNVERIFIED on a tree). A distant outgroup can pull the root onto the longest branch in the ingroup.

### Option 3. Keep the full-length tree and relax the alignability rule

- **What.** Lower the coverage threshold from 0.5 to 0.4. LovB (0.402 to 0.411) and EryA1 (0.402 to 0.418) pass; FAS1 and FAS2 still fail. Add them to the existing full-length alignment.
- **Accessions.** Q0C8M3, Q03131 (local).
- **Expected effect (hypothesis).** A root with no new HMM. But each outgroup aligns over 40% of the columns, so about 60% of its row is gaps.
- **Cost.** Lowest: one rerun of the 0.8 tree (25,357.7 s, threads not checked).
- **Risks.** The threshold was set before the data were seen and a change after seeing the failures is a post hoc change, which `WRITING.md` rule 4 asks us to state. The outgroup would align only to the KS-AT part, so its root signal comes from a fraction of the columns. A gap-heavy row can move to a wrong place. I do not recommend this option.

## 5. Recommendation

**Option 1.** Reason, from the files and not from a tree: the failure was one of coverage of a whole-protein HMM, the KS region matches in all candidates except FAS1 (section 3), and a rooted KS tree is the form of analysis in the cited literature (Kroken 2003 and Jenke-Kodama 2005 both use the KS domain, REPORTED). Run option 2 only if option 1 gives a root that the owner doubts. Do not use option 3.

Set the root rule before the run: the root is the branch to the HR-PKS leaves. State which result would count as "no root supported" (for example HR-PKS leaves not monophyletic in the tree). This follows `WRITING.md` rule 5.

## 6. Unverified items

- Kroken 2003 (PMID 14676319): the outgroup or root used, and the position of the reducing groups relative to the non-reducing groups. Full text not available through PMC.
- Which of the eight Kroken groups holds the melanin PKS references. Not looked up.
- Ma 2009 and a Liu/Hurley or Hang review were named in the request. I did not find or read a paper I could identify as these. Not cited.
- The position of yeast-type fungal FAS KS relative to fungal NR-PKS.
- The extra HR-PKS accessions (to select by UniProt query). None listed.
- Whether the KS regions of Q0C8M3, Q03131 and P19097 align well with NR-PKS KS regions in a multiple alignment.
- The Pfam 34.0 search was run once, on 33 sequences, with a loose E-value (1e-5). Pfam version differs from other steps (not checked).
- Time and memory of a KS tree.
- Thread count of the 25,357.7 s full-length raxml-ng run.
- `docs/superpowers/notes/IDEA_PKS_NRPS.md` calls the tree a KS domain tree. Section 1 shows it is a near-full-length tree. The IDEA note is on other branches and was not edited.

## 7. Decision for the owner

1. Choose the outgroup definition: option 1 (HR-PKS, companion KS tree), option 2 (add FAS2 and EryA1 as sensitivity), or option 3 (relax the threshold).
2. Confirm that the PKS tree may be extended with a second, KS-only tree. This changes the domain definition from the one in the current report (section 4.2 of `reports/melanin/REPORT.md`).
3. If option 1 or 2: approve the UniProt query for up to 5 more reviewed fungal HR-PKS, and the "no root supported" rule.

## 8. Not done here

- No tree, no placement, no alignment of the outgroup KS regions with the NR-PKS KS regions.
- No download. No measure of branch lengths.
- No full-text reading of any cited paper.
- No test of type III PKS or plant PKS (excluded in section 2 without a test).
