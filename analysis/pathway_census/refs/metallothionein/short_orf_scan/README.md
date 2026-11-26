# Short-ORF scan list (`metallothionein`)

Written by `curation_scripts/metal_siderophore/build.py` on 2026-11-26 from `plan.py`. Do not edit by hand.

The 7 entries here are **not** steps of `pathways/metallothionein.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): a metallothionein family is an HMM census step only when it has more than one reference.
Six families here have one reference each and no decoy, so the `min_score` rule gives them no cutoff.
`mt_type8` (5 references of 24 to 27 residues, 4 species, no decoy) was moved here by owner decision on 2026-11-26, after step 2: its leave-one-out minimum was 6.9 bits and 2 of 5 held-out references were not found, so the floor was unusable. Its references are kept.

A short-ORF scan is a later, separate method. **It is not done here**, and it is not designed here.
Open points for that design: the search space (six-frame genome translation or unannotated ORFs), the cysteine-motif rule, and a false-positive control.

Content: one FASTA file per entry, `decoys/` where decoys were curated, and `provenance.tsv` (11 references and 0 decoys for 7 entries).
`uniprot_checked` (machine rule of the build script, no paper read) is true for 3 of 11 references; `verified` (paper read) is false for all.

| Entry | Kind | Accession | Organism | Gene | Length |
|---|---|---|---|---|---|
| `mt_type8` | reference | P02807 | Neurospora crassa | cmt | 26 |
| `mt_type8` | reference | P04358 | Agaricus bisporus | P04358_metallothionein_Abisp | 25 |
| `mt_type8` | reference | Q00369 | Colletotrichum gloeosporioides | CAP5 | 27 |
| `mt_type8` | reference | Q99334 | Colletotrichum gloeosporioides | CAP3 | 26 |
| `mt_type8` | reference | P84865 | Neonectria lugdunensis | P84865_metallothionein_Nlugd | 24 |
| `mt_type9_cgla_mt1` | reference | P15113 | Candida glabrata | MT-I | 63 |
| `mt_type10_cgla_mt2` | reference | P15114 | Candida glabrata | MT-II | 52 |
| `mt_type12_cup1` | reference | P0CX80 | Saccharomyces cerevisiae | CUP1-1 | 61 |
| `mt_type13_crs5` | reference | P41902 | Saccharomyces cerevisiae | CRS5 | 69 |
| `mt_zym1` | reference | Q9UTC0 | Schizosaccharomyces pombe | zym1 | 50 |
| `mt_cmta` | reference | A4DA78 | Aspergillus fumigatus | cmtA | 111 |
