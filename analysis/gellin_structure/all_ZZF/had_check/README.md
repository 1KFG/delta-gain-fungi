# HAD check on the 87 alignment proteins
- `had_pfams.hmm`: 11 Pfam HAD-superfamily profiles (Hydrolase PF00702, HAD_2, HAD, Hydrolase_3/6/like, Acid_PPase, LNS2, NIF, Put_Phosphatase, S6PP), cut from Pfam-A 38.2 at /srv/projects/db/pfam/current/.
- `full.faa` (87 full proteins), `cterm800.faa` (last 800 aa of each). `hmmsearch --noali -E 1e-3` (HMMER 3.4), results in `*.domtbl`. Database size is 87 sequences, so E-values are lenient.
- Pfam table in BFD (`pfam.parquet`, i-E <= 1e-3): 0 HAD-family rows for these 87 proteins; 72 of 87 have any Pfam row.
