# Species tree: Mucoromycota + Zoopagomycota + Chytridiomycota (BFD)

- `select_taxa.sql` -> `taxa.tsv` (292 genomes: <=3 per genus by BUSCO complete_pct; outgroup = Rozella, Paramicrosporidium, 2 aphelids, 6 Dikarya subphyla).
- `input_pep/` symlinks to BGZF proteomes (`seqdb/proteins/`; phyling rejects plain gzip). Rozella sp. PSC023 was re-bgzipped in `rozella_bgzf/`.
- Pipeline: `1_align.sbatch` (phyling align, fungi_odb12, 1122 HMMs) -> `2_filter_tree.sbatch` (phyling filter top-N treeness/RCV, FastTree, IQ-TREE partitioned).
- `search_markers.py`, `markers1122.hmm`, `search_markers.sbatch` are an abandoned custom approach; superseded by phyling.
- Test dirs `test_*` are an 8-genome / 40-marker smoke test of the chain.
