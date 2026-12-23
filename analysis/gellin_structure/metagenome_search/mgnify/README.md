# MGnify search for gellins (2026-12-22)

> **Limits.** One database was searched: `mgnify30_c2` (MGnify30 non-singletons, release 2026_07,
> 128,674,267 sequences), through the EBI HMMER web API. The other two MGnify30 databases were not
> searched. Hit counts are ricin-B hits, not gellin counts. The scoring steps were run
> interactively; no script reproduces them. The HAD-tail profile was not tested for sensitivity on
> divergent tails. The decoy filter of `../README.md` was not used here; the Pfam ricin-B profile
> `ricin_pfam.hmm` was used instead.

## Result

One of 1,496 significant sequences has the gellin layout: `MGYP009790060460` (6,144 aa), ten Gll
domains followed by a HAD-like tail. No other sequence has a HAD-tail hit at i-E <= 1e-3.

| Item | Value |
|---|---|
| Gll domains (`GllWide`, i-E <= 1e-5) | 10, at residues 3-1960 |
| HAD-tail profile hit | i-E 1e-116, residues 5778-6141 (after the last Gll domain) |
| Pfam (curated cut-offs) | 1 domain: Ricin_B_lectin 369-495 |
| Residues 1961-5777 | no Pfam hit, even at E < 1e-3. phmmer against UniProt reference proteomes: 46 of 57 hits at E < 1e-10, all eukaryotic, 21 species, top hits *Mucor plumbeus*, *M. circinelloides*, *Parasitella parasitica* |
| Contig | `ERZ21846124.1` = NODE_1, 18,671 nt, coverage 228x, minus strand |
| CDS | 18,435 nt (87-18521), ATG to TAA, no internal stop, no N, no intron; its translation equals the MGnify protein exactly |
| Source | assembly ERZ21846124 (third-party-annotation metaSPAdes assembly), study ERP152745 / PRJEB67738, sample `Study_327_RNA`, "human gut shotgun metatranscriptomics", host *Homo sapiens* |

Reading: the protein is a Mucorales gellin expressed in a human faecal sample. The data do not show
whether the organism lives in the gut or came from food or the environment. No species call was made.

## Searches

| Search | Query | Hits | Below E 1e-10 |
|---|---|---|---|
| phmmer | Mucor G1 domain of `F750FE6D_010098` (157 aa) | 149 | 7 |
| phmmer | chytrid d1 domain of `F3B19FD7_013580` (144 aa) | 73 | 2 |
| hmmsearch | `GllWide.hmm` (678 domains, 148 positions) | 2,594 (1,496 significant) | 248 |

The server's domain count (144 sequences with >= 5 domains at E < 1e-10) used a looser threshold than
the local count. Locally, at i-E <= 1e-5: 0 domains 700 sequences, 1 domain 674, 2 domains 93,
3 domains 15, 4 domains 8, 5 domains 4, 6 domains 1, 10 domains 1. Median length 487 aa: most hits
are short ricin-B proteins or fragments.

## Negative result

phmmer with one domain finds the one long gellin and then mostly ricin-B proteins (132 of 149 Mucor
hits and 58 of 73 chytrid hits carry a ricin-B Pfam). A single domain is not enough to find gellins
in MGnify.

## Files

| File | Contents |
|---|---|
| `phmmer_*_mgnify30_c2.tsv`, `phmmer_*_stats.json` | phmmer hits and run statistics |
| `hmmsearch_GllWide_mgnify30_c2.tsv`, `..._stats.json` | all 2,594 hmmsearch hits |
| `hmmsearch_GllWide_candidates_scored.tsv` | 1,496 significant sequences: local Gll domain count, HAD-tail hit, ricin-B Pfam count |
| `mgnify30_c2_GllWide_significant_fullfasta.faa.gz` | their full-length sequences |
| `HADtail.hmm` | `hmmbuild` of `had_motifs/tails_plus.aln` (47 tails) |
| `MGYP009790060460.faa`, `.cds.fna` | protein and CDS |
| `MGYP009790060460.*.domtbl` | Pfam (curated, relaxed), `GllWide`, `gll` and HAD-tail domain tables |
| `MGYP009790060460_tblastn_to_ERZ21846124.tsv` | tblastn of five 300-aa pieces to the assembly |

## How

- phmmer: `POST https://www.ebi.ac.uk/Tools/hmmer/api/v1/search/phmmer` with `{"database":"mgnify30_c2","input":"<fasta>"}`.
- hmmsearch: same URL with `/hmmsearch` and the HMMER3 text of `GllWide.hmm` as `input`.
- Results: `GET /api/v1/result/{id}?page=N&page_size=100`. Full-length sequences: `POST /api/v1/download/{id}/fullfasta`, then read `GET /api/v1/download/{id}` for the URL.
- Local scoring: HMMER 3.3.2 `hmmsearch -E 10 --domE 1e-3` of `GllWide.hmm`, `HADtail.hmm` and `ricin_pfam.hmm` on the full-length FASTA. Pfam 38.2 `hmmscan` on the accession.
- Contig: `https://ftp.sra.ebi.ac.uk/vol1/sequence/ERZ218/ERZ21846124/contig.fa.gz` (143,381 contigs), `tblastn` 2.17.0+, CDS read by translating the minus strand.

## Not done here

- Species-level placement of `MGYP009790060460`.
- The other two MGnify30 databases (`mgnify30_c5_fl`, `mgnify30_c5_ppfam`).
- The 4- to 6-domain sequences (13 in total) were not examined one by one.
- The Decoys profile set of `../README.md`.
- A second contig, `ERZ21846124.92`, matches the protein at 30-45 % identity in 6 alignments. It was not examined.
