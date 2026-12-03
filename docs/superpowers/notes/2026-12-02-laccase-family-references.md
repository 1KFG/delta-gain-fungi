# Laccase-family references for the melanin census (2026-12-02)

Status: PROVISIONAL. Labels: MEASURED = read from a file or record named here. PROPOSED = a choice made here. UNVERIFIED = not checked.

## Why

`laccase_diphenol` (`pathways/melanin_ldopa.yaml`) has three references, all *Cryptococcus* (Q55P57, J9VY90, J9VQZ4), and a leave-one-out cutoff of 1127.7. In the census all 402 of its candidates are *Cryptococcus*, in 215 genomes, and 0 of 1,844 Agaricomycetes genomes have a call (MEASURED, melanin report Table 2 and `step_presence_by_class.tsv`). Laccases of Agaricomycetes cannot score above that cutoff. The owner asked (2026-12-02) to add references, rebuild if there is better information, and search again.

## What BFD shows (MEASURED, `candidate_search/laccase/`, job 32637670)

Proteins with all three multicopper-oxidase Pfam domains (PF00394, PF07731, PF07732; domain i-evalue at most 1e-5): 200,605 of 242,008 proteins with at least one. By class, genomes with at least one such protein and proteins in total:

| Class | Genomes in the species table | With one | Proteins |
|---|---:|---:|---:|
| Agaricomycetes | 1,982 | 1,758 | 21,391 |
| Tremellomycetes | 571 | 555 | 2,425 |
| *Cryptococcus* only | 249 | 244 | 1,179 |

These are domain counts. They include Fet3-type ferroxidases, ascorbate-oxidase-like and other multicopper oxidases, so they are an upper bound for laccases, not a laccase count. The 402 `laccase_diphenol` proteins are about a third of the 1,179 *Cryptococcus* proteins. Tables: `mco_by_order.tsv`, `mco_agarico_tremello_by_genus.tsv`, `mco_proteins.tsv.gz`.

## UniProt (MEASURED, 2026-12-02)

UniProtKB reviewed entries with EC 1.10.3.2 in Agaricomycotina (taxonomy id 5302; this includes the Tremellomycetes): 37. Many are fragments of 8 to 63 residues. Full length (450 residues or more): 25. All Agaricomycete entries are from a small set of species: *Trametes*, *Pleurotus*, *Agaricus*, *Phlebia*, *Pycnoporus*, *Fomitopsis*, *Rhizoctonia (Thanatephorus)*.

## References chosen (PROPOSED; 10 Agaricomycetes plus the 3 Cryptococcus)

Definition: `pathways/melanin_laccase.yaml`, one step `laccase_agaricomycotina`. It is a separate file because the L-DOPA tests tie every step of `melanin_ldopa.yaml` to the curated knowledge base, and a search definition is not a curated step. The curated L-DOPA pathway is unchanged. Build script: `curation_scripts/melanin_laccase_family/add_laccase_family.py`. It asserts for each entry: reviewed, EC 1.10.3.2, the PMID is cited by the entry, the gene name and length (450 or more).

Evidence review (abstracts only; full texts not read; `candidate_search/laccase/tables/ref_review.tsv`):

| Meets the strict rule (abstract names the protein and states an assay or product) | Accession |
|---|---|
| *Fomitopsis* LCC1 and LCC2 (PMID 34116754: recombinant, purified, ABTS, 2,6-DMP and guaiacol assays; the abstract gives no gene model id, so the tie of FpLcc1 and FpLcc2 to these accessions rests on the UniProt entry) | S8FIE4, S8FGV1 |
| *Rhizoctonia solani* LCC1 (PMID 8598061: "r-lcc1 and r-lcc4 ... purified and characterized") | P56193 |

| Borderline | Accession |
|---|---|
| *Pleurotus ostreatus* POX2: the abstract calls the 533-residue gene product a laccase isoenzyme already purified and characterised; it does not say "POX2" | Q12739 |

| Family inference only (sequence, expression or structure; no assay or product in the abstract) | Accession |
|---|---|
| *P. ostreatus* POX1, *Agaricus bisporus* lcc1, *Trametes maxima* (structures 2H5U, 3DIV; the papers say *Cerrena maxima*), *T. versicolor* LCC2 (paper name lccI; tie through PDB 1GYC), *Pycnoporus cinnabarinus* LCC3-1 (names the gene, no assay), *Phlebia radiata* LAC | Q12729, Q12541, D0VWU3, Q12718, O59896, Q01679 |

The three *Cryptococcus* references are the ones already in `laccase_diphenol` (organism and strain checked: Q55P57 is *C. deneoformans* B-3501A, J9VY90 and J9VQZ4 are *C. neoformans* H99; J9VQZ4 has existence level PE3, inferred from homology).

Things to know:
- UniProt function and catalytic evidence for nearly all the Agaricomycete entries is ECO:0000250 (by similarity). Experimental codes appear only on D0VWU3 and the two *Fomitopsis* entries.
- Taxon names differ from the papers for *Fomitopsis* (UniProt *F. schrenkii*, paper *F. pinicola*; the strain FP-58527 matches) and for D0VWU3.
- `verified: true` in the YAML means the accession was fetched and the PMID is cited by the entry. It does not mean the strict evidence rule is met.
- No reference is tied to melanin. Most of these laccases are known for lignin or xenobiotic oxidation (UNVERIFIED for each; not looked up). A hit is a laccase-family hit, not a melanin call.

Decoys (6, other multicopper oxidases or other-lineage laccases): P38993 (Fet3), Q8LPL3 (ascorbate oxidase), Q4WZB4 (*A. fumigatus* Abr1), Q0CCX6 (gedJ), P0DYC3 (phlC), P00450 (human ceruloplasmin).

## Step 2 (MEASURED, job 32637860)

HMM from the 13 references. Leave-one-out scores: 343.4 (P56193 held out) to 828.6; the other 12 are at 588.6 or more. Full-HMM scores of the references 698.4 to 867.2. The owner rule (lowest leave-one-out) gives `min_score` 343.4 with 13 references. The highest decoy score is 336.2, so 0 decoys score at or above the cutoff, with a margin of 7.2 bits. Files: `results/step2/melanin_laccase/` (git-ignored).

## Step 4 and step 5

Run record, results and limits: `analysis/pathway_census/candidate_search/laccase/README.md`. In short: 83,059 candidates in 18,880 genomes; after tree placement 18,725 are in the target (Agaricomycetes: 18,679 proteins in 1,654 of 1,844 genomes), 0 in the Sordariomycetes, Dothideomycetes and Eurotiomycetes; the 13 references split into an Agaricomycete clade and a *Cryptococcus* clade that are not sisters, so the target is defined by the 10 Agaricomycete references (PROPOSED); the bootstrap term of the stability rule was not run.

## Update: run 2 with 15 references (owner ruling 2026-12-02, MEASURED)
Owner chose to relax the reference rule for Russulales. UniProt has no reviewed laccase for Boletales and only a 10-residue reviewed fragment for Russulales (B3A0L4). Two unreviewed, full-length, transcript-level (protein existence 2) entries were added: A0A2S0X9K6 (*Peniophora lycii* Laccase A; PMID 27400399) and A0A873P8Q8 (*Amylostereum areolatum* Laccase 1; PMID 33266512 by title only, `verified: false`). Neither paper gives an assay of the named protein (abstracts only). Boletales has no reference. Result: `min_score` 348.6 (was 343.4), 76,518 candidates (was 83,059), target 123 of 318 leaves, 18,711 target proteins (18,671 shared with run 1), all three stability terms pass ((b) 98 of 100 NNI trees). The automatic outgroup choice picked an Agaricomycete laccase-like protein (claX) that blocked a clean target; the run 1 outgroups were reused. Full record: `analysis/pathway_census/candidate_search/laccase/README.md`.

**Owner decisions, 2026-12-02:** the target is the Agaricomycete-side clade with *Cryptococcus* LAC1 and LAC2 as non-target leaves (accepted); Boletales stays placement-only (no reference).
