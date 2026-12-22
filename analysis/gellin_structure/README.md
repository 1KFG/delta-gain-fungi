# Gellin analyses in BFD: index

Giant ricin-B-like "gellin" proteins (Mucoromycota): a ten-domain β-trefoil "Gll" array, a long low-complexity linker and a C-terminal HAD-like domain (Nguyen et al. 2021, Curr Biol 31:271). All work here is computational; nothing was tested at the bench.

## Reports

| Report | Question | Read it for |
|---|---|---|
| [`REPORT.md`](REPORT.md) | Does the chytrid *Cladochytrium replicatum* protein share the Mucor gellin architecture, structure and gene model? | Single-protein structures (ESMFold, Foldseek), the 401-domain tree, RNA-seq check of the chytrid gene model, position profiles G1–G10 |
| [`all_ZZF/REPORT_gellin_family_distribution.md`](all_ZZF/REPORT_gellin_family_distribution.md) | Where does the family occur in BFD, and is Pfam ricin-B a marker for it? | Pfam ricin-B census, phmmer search of 796 genomes, Dikarya control, Gll profile search of all 23,412 proteomes, divergent-gellin embedding scan |
| [`all_ZZF/REPORT_gellin_gll_domains_alignment_tree_motif_had.md`](all_ZZF/REPORT_gellin_gll_domains_alignment_tree_motif_had.md) | How do the Gll domains align and group, is the di-phenylalanine motif conserved, and which proteins have the HAD-like domain? | Full-length and domain alignments, aligner comparison, trees, domain-number test, F-F scoring, HAD by profile and by structure, embedding pilot, per-genus architecture PDF |
| [`tblastn_fn/REPORT_tblastn_false_negatives.md`](tblastn_fn/REPORT_tblastn_false_negatives.md) | Are gellins missing from chytrid and blastoclad genomes, or only from their gene models? | TBLASTN and six-frame search of 170 raw assemblies, per-genome calls, contigs removed by BFD cleaning |
| [`GLL_HMM.md`](GLL_HMM.md) | What is the Gll profile and what are its limits? | Provenance, no cutoffs or negative set, known gaps, rerun command |

Figures: [`figures/out/`](figures/out/) (earlier report) and [`all_ZZF/figures/gellin_architecture_by_genus.pdf`](all_ZZF/figures/gellin_architecture_by_genus.pdf) (51 genera, 9 pages).

## Main numbers (each with its denominator and report)

- Pfam ricin-B is not a gellin marker: 49,688 proteins carry it; 41% of the 724 proteins with ≥ 3 Gll domains lack it (family report).
- Proteins with ≥ 3 Gll domains: 724 in 373 genomes — Mucoromycotina 612, Mortierellomycotina 105, chytrids 5 (3 genomes), *Penicillium* sp. W3 2 (family report).
- HAD-like domain: 46 of 87 selected proteins by ESMFold and Foldseek (43 of 61 Mucoromycotina, 0 of 20 Mortierellomycotina, 3 of 5 chytrids); the profile search finds 26. No hit in a model does not prove absence (domain report, sections 7 and 10).
- Di-phenylalanine pair in domain 1: 59 of 61 Mucoromycotina, 2 of 5 chytrids, 0 of 20 Mortierellomycotina (deleted in the alignment) (domain report, section 8).
- Domain number d1–d10 agrees with the nearest domain in another genus for 566 of 678 domains (83.5%; shuffled numbers about 11%) (domain report, section 9).

## Open ideas (not done)

- Divergent gellins outside Mucoromycotina and Mortierellomycotina: the embedding scan found none beyond the 5 known chytrid proteins, but it missed the one profile-negative member (*Linderina*), so the question is open (family report, section 5). A better test needs a truth set of divergent members.
- Gll-6 β7–β8 hydrophobic motif: not defined in the paper text; needs Figure 3E or the supplement.
- Gene-model checks (RNA-seq or alternative models) of the 41 proteins with no HAD-like hit; fold their whole C-terminal region.
- Rebuild the Gll profile with Mucoromycotina, Mortierellomycotina and chytrid domains plus a non-gellin ricin-B negative set.
- Read-level search for a gellin in *C. tenue* (GCA_026954515.1). The genome `tblastn` is done: no hit, but the assembly is incomplete (`tblastn_fn/`).
- Contig-level check of the two *Penicillium* sp. W3 proteins.
- Structure-based check of the Gll alignment (AlphaFold or ESMFold models superposed on a ricin-B structure).
