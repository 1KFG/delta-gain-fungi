# OMG_prot50 converted to FASTA, searched for gellins (2026-12-22)

Data and the large outputs: `/bigdata/stajichlab/shared/projects/BFD/omg_prot50/`. Source: `/bigdata/stajichlab/shared/db/OMG/OMG_prot50/data/` (32 parquet shards, 51,331,995,605 bytes,
size-checked against the Hugging Face API). 207,248,723 proteins; MMseqs2 linclust 50 % identity,
90 % coverage, singletons removed (dataset card). cc-by-sa-4.0.

> **Limits.** Singleton clusters are removed, so a gellin without a 50 %-identity partner at 90 %
> coverage is not in this set. The known MGnify gellin (`MGYP009790060460`, assembly ERZ21846124)
> is not in this set (no record carries `ERZ21846124` or `ERP152745`), so this search has no positive
> control. A negative here says nothing about gellins that the dataset never contained. The gene
> caller and partial/complete flags are not stated by the dataset.

## Files
| Path | Contents |
|---|---|
| `fasta/omg50_NNNNN.faa.zst` | FASTA, ids `OMG50_NNNNN_<row>`, one sequence line each |
| `fasta/omg50_NNNNN.ids.tsv.zst` | short id, length, original id (contig and coordinates) |
| `fasta/omg50_NNNNN.stats.json` | rows, residues, non-standard characters |
| `hmmsearch/{GllWide,HADtail,ricin_pfam}.NNNNN.{tbl,dom}` | HMMER tables, `-Z 207248723`, `-E 1e-5 --domE 1e-3` |
| `candidates_scored.tsv.gz` (in git; the rest of `hmmsearch/` stays under `/bigdata/stajichlab/shared/projects/BFD/omg_prot50/`) | 974 sequences with >= 3 Gll domains or a HAD-tail hit |
| `bin/parquet_to_fasta.py`, `bin/search_shards.sh` | the two steps |

Check: per shard, parquet rows = FASTA records = ids lines; total 207,248,723.
Non-standard characters in the sequences: `X` (about 4 % of records), `U`, `B`, `Z`, `O`, `J`,
and `-` in a few shards. `search_shards.sh` strips `-` and `*` because Easel rejects them.
Profiles: `GllWide.hmm` (678 domains), `HADtail.hmm` (47 tails), `ricin_pfam.hmm`, copied from
`/bigdata/stajichlab/shared/projects/BFD/logan_proteins/human_search/`. Run time: about 45 s per shard on 2 CPUs.

## Result
- Gll domain count (`GllWide`, i-E <= 1e-5), sequences with at least one domain: 1 domain 129,
  2 domains 10, 3 domains 2, 4 domains 1, 6 domains 1. Total 143 of 207,248,723.
- No sequence has both a Gll domain and a HAD-tail hit (i-E <= 1e-3). No gellin-layout protein.
- The best candidate by domain count: `OMG50_00031_5217866`, 3,203 aa, 6 Gll domains (`GllWide`
  residues 60-196, 266-411, 460-629, 806-961, 1014-1153, 1192-1340), JGI IMG scaffold
  `Ga0496065_001251`, coordinates 30771:40382 (9,612 nt for 3,204 codons, so no intron in the span).
  It starts `LLGEIV`, not Met, and has no stop. No HAD-tail hit even at i-E <= 1 over the whole
  sequence. Pfam (curated cut-offs): one Ricin_B_lectin at 811-924; the 1340-3203 region has no
  Pfam hit that is significant (best relaxed hits E >= 1). phmmer against UniProt reference proteomes
  gives 374 hits; the top hits are *Rhizopus arrhizus*, *R. delemar*, *R. microsporus* (6,938 to 5,010
  bits), and 85 of the first 100 hits are below E 1e-10, all eukaryotic, mostly *Rhizopus*, *Mucor*,
  *Absidia*. This is a Mucorales gellin fragment: 3,203 aa against about 6,000 aa for a full protein,
  with no HAD tail and no start codon. Reading: the scaffold probably ends or breaks inside the gene.
  I did not check the scaffold ends. The other 3-4 domain hits are 785-1,454 aa.
- HAD-tail profile: 970 sequences at i-E <= 1e-3, 354 at <= 1e-10, median 242 aa. None carries a Gll
  domain. These are HAD-family proteins, not gellin tails.

## Not done here
- No taxonomy, no structure check, no inspection of the 6-domain protein or its scaffold.
- No lower-threshold or domain-1-only search for fragments.
- No embedding (gLM2) search.
