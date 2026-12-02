# Circadian-clock and light-sensing proteins in *Arthrobotrys* and other Orbiliomycetes

**Whether the FRQ clock protein and the white-collar, phytochrome, cryptochrome/photolyase, VVD and opsin light-sensing proteins are present in the same way in the 17 BFD *Arthrobotrys* genomes, judged by Pfam domains and by best hits to *Neurospora crassa* proteins.**

2026-12-02. Working analysis; nothing is bench-tested. **This shows that homologs are present, not that they are orthologs or that the clock runs or the fungus senses light.** FRQ is poorly conserved, so the FRQ hits (25 to 30% identity) are domain-level evidence. One difference between species is clear: in the four *A. flagrans* genomes (and in *A. pseudoclavata*) the phytochromes match at low coverage and class I photolyase is not found.

## 1. The question and the data
BFD has 17 *Arthrobotrys* genomes from 9 species (order Orbiliales; the nematode-trapping fungi). I compared them with the other 50 genomes of the class Orbiliomycetes in BFD (genera *Orbilia* 28, *Dactylellina* 10, *Hyalorbilia* 6, *Drechslerella* 5, *Dactylella* 1) and with three controls, 3 genomes each: *Neurospora crassa* (has the machinery), *Aspergillus nidulans* (has white-collar-type and phytochrome genes but no FRQ) and *Saccharomyces cerevisiae* (none of the white-collar or clock proteins). The controls were picked as the first listed genomes of each species in the BFD sample sheet (*N. crassa* had 6 genomes, *A. nidulans* 40, *S. cerevisiae* 1,312).

## 2. What was run
| Step | What |
|---|---|
| References | 10 *N. crassa* proteins fetched from UniProt (accession in brackets): FRQ [P19970], FRH [Q1K502], WC-1 [Q01371], WC-2 [P78714], VVD [Q1K5Y8], PHY-1 [Q7S6K1], PHY-2 [Q7S5Q3], cryptochrome-DASH [Q7SI68], photolyase PHR [P27526], opsin NOP-1 [Q9UW81] |
| Protein search | DIAMOND blastp `--sensitive`, e-value 1e-5, best hit per genome and reference; a hit counts when it covers 30% or more of the reference (SLURM 32645730, 55 s) |
| Domains | the Pfam hmmscan results of the BFD run (e-value 1e-5): FRQ PF09421; GATA zinc finger PF00320 with a PAS domain (PF00989, PF08447, PF13426, PF08448, PF13188) in the same protein; photolyase FAD domain PF00875; opsin PF01036; phytochrome-like = (PHY PF00360 or GAF PF01590, PF13185) together with a histidine kinase domain (HisKA PF00512 or HATPase PF02518) |

Code: [`analysis/clock_light_orbiliales/`](https://github.com/1KFG/delta-gain-fungi/tree/main/analysis/clock_light_orbiliales).

## 3. Result 1: the domain-level picture (Pfam)
Copies of proteins with the domains, per genome (minimum to maximum, genomes with none in brackets):

| Machinery | *Arthrobotrys* (n=17) | Other Orbiliomycetes (n=50) | *N. crassa* (n=3) | *A. nidulans* (n=3) | *S. cerevisiae* (n=3) |
|---|---|---|---|---|---|
| FRQ domain protein | 1 to 2 (0) | 1 to 4 (0) | 1 | 0 (3) | 0 (3) |
| GATA zinc finger plus PAS | 1 to 2 (0) | 1 to 2 (0) | 1 to 2 | 2 | 0 (3) |
| Photolyase FAD domain | 1 to 3 (0) | 1 to 3 (0) | 2 | 1 | 1 |
| Opsin domain | 1 (0) | 1 to 2 (0) | 2 | 1 | 3 |
| Phytochrome-like histidine kinase | 1 to 3 (0) | 2 to 4 (0) | 4 | 6 | 0 (3) |

- **All 17 *Arthrobotrys* genomes carry every one of these**, and the copy numbers lie inside the range of the other Orbiliomycetes. 16 have one FRQ-domain protein and one has two.
- The controls behave as expected: FRQ-domain proteins are found in *N. crassa* and not in *A. nidulans* or the yeast; the yeast has no white-collar-type or phytochrome-like protein.
- **All four *A. musiformis* genomes have one GATA-plus-PAS protein where the other species have two.** The protein search finds both a WC-1 and a WC-2 hit in every genome (below), so this may be a missing domain annotation and not a lost gene; I did not examine it.

## 4. Result 2: best hits to the *N. crassa* proteins
![Figure 8. Identity of the best hit to each N. crassa protein, per Arthrobotrys genome and as group medians.](figures/out/fig8_clock_light_identity.png)

*Evidence that all ten proteins have a homolog in every Arthrobotrys genome except photolyase in the four A. flagrans genomes, and that the identities are close to those of the other Orbiliomycetes. **The asterisk marks a best hit that covers less than half of the N. crassa protein**: a low-coverage hit is a partial match, not a full-length homolog. White cells have no hit that covers 30% of the reference. FRH is the Mtr4-type helicase, which the yeast also has, and the cryptochrome-DASH and opsin hits in the yeast are other members of their families; neither is a clock or light signal on its own.* [PDF](figures/out/fig8_clock_light_identity.pdf) · [data](figures/out/fig8_clock_light_identity.csv)

| Protein | *Arthrobotrys*, identity (min to median to max) | Other Orbiliomycetes (median) | Genomes with a hit |
|---|---|---|---|
| FRQ | 25 to 28 to 30% | 29% | 17 of 17; 50 of 50 |
| FRH | 62 to 62 to 64% | 63% | 17 of 17 |
| WC-1 | 53 to 54 to 55% | 54% | 17 of 17; 49 of 50 |
| WC-2 | 46 to 52 to 54% | 54% | 17 of 17 |
| VVD | 41 to 44 to 45% | 44% | 17 of 17 |
| PHY-1 | 44 to 55 to 56% | 55% | 17 of 17 |
| PHY-2 | 30 to 36 to 37% | 36% | 17 of 17 |
| Cryptochrome-DASH | 29 to 43 to 44% | 42% | 17 of 17 |
| Photolyase PHR | 47 to 52 to 53% | 52% | **13 of 17**; 50 of 50 |
| Opsin NOP-1 | 38 to 40 to 46% | 40% | 17 of 17 |

## 5. Result 3: the difference between species
- **Photolyase PHR has no hit (30% coverage) in any of the four *A. flagrans* genomes** (CBS 565.50, CBS H-5679, CIM1, RPAN-10); in *A. pseudoclavata* it has a hit that covers only 31% of the reference. In the other 12 genomes and in all 50 other Orbiliomycetes it is present at 50 to 53%.
- **The phytochromes PHY-1 and PHY-2 match with low coverage in the same genomes** (coverage 37 and 38%, against about 98% and 92% in the others): the four *A. flagrans* genomes and *A. pseudoclavata*. This agrees with the Pfam result: these five genomes have 1 phytochrome-like protein where most others have 2 or 3 (*A. megalospora* also has 1).
- **Entomopaga's cryptochrome-DASH hit is partial** (29% identity, 35% coverage), the only such case outside this group.
- All four *A. flagrans* genomes show the same pattern, but they are four strains of one species and may be near-identical, so they should be counted as one observation, not four. The cause (a gene loss, a split gene model or a gene not predicted) was not examined.

## 6. Negative results and limits
- **FRQ is only domain-level:** 25 to 30% identity with 55 to 81% coverage. It is nearly the same in the other Orbiliomycetes (25 to 36%) and absent in *A. nidulans*, which is the expected pattern, but identity this low cannot separate an FRQ ortholog from a related protein.
- **"Phytochrome-like" is a crude count.** It counts any GAF or PHY protein with a histidine kinase domain, so it also includes other hybrid kinases. *N. crassa* has two phytochromes and 4 such proteins; *A. nidulans* has 6.
- **WC-1 and WC-2 are paralogs of other GATA factors.** A hit at 46 to 55% identity covering half of the reference shows a related protein; it does not exclude that the best hit is a paralog.
- **VVD is a small LOV protein (186 aa)**; other LOV proteins would also match at 41 to 45%.

## 7. Reading traps
- **Identity and coverage are separate.** A 45% hit with 37% coverage (the *A. flagrans* PHY-1) is a worse result than a 45% hit with 98% coverage.
- **The Pfam count and the protein search measure different things.** The Pfam count says how many proteins carry a domain; the protein search gives the best match to one reference. They agree here except for the *A. musiformis* white-collar-type count.
- **Controls first:** the yeast hits for FRH, cryptochrome, photolyase and opsin are not clock or light signals; only the absent FRQ, WC-1, WC-2, VVD and phytochrome hits in the yeast are informative.

## 8. What would change this, and what was not done
- **A tree of FRQ, WC-1 and WC-2 homologs** with the *N. crassa* and Sordariomycete sequences would show whether the *Arthrobotrys* proteins are orthologs; not done.
- **Checking the gene models** in the four *A. flagrans* genomes (a search of the assembly for a photolyase and for the missing phytochrome regions with a protein-to-genome aligner, and their assembly quality) would show whether the signal is a loss or an annotation gap; not done.
- **The rest of the clock** (casein kinases, FWD-1, PRD-4) and further photoreceptors (other LOV proteins, ENVOY, a full phytochrome domain check) were not assessed.
- **No expression or phenotype data** (circadian rhythms, light responses) were examined.

## 9. Files
| Path | What |
|---|---|
| `results/per_genome.tsv` | per genome: best hit (identity%/coverage) for each of the 10 references and the Pfam copy numbers |
| `results/subjects.tsv` | the 76 genomes (group, LOCUSTAG, file, species, strain) |
| `refs_ncrassa.faa` | the 10 reference proteins |
| `run.sh`, `analyze.py`, `make_figs_clock.py` | the search, the tables and the figure (paths are HPCC paths) |
