# Profiles for a metagenome search for gellins

Built and tested 2026-12-22 by `bin/01_build_and_test.py` (hmmer 3.3.2, mafft 7.505, mmseqs2 18).
Every E-value uses a fixed database size, `-Z 1e9 --domZ 1e9`, so scores are comparable between runs.

## Files
| File | What it is |
|---|---|
| `profiles/GllAll.hmm` | all 678 Gll domains of the 86 BFD gellins |
| `profiles/GllD1.hmm` | the 86 N-terminal (domain 1) domains |
| `profiles/GllRest.hmm` | the other 592 domains |
| `profiles/Decoys.hmm` | 20 profiles of fungal ricin-B domains that are not gellins, plus the 41 Pfam trefoil-clan families |
| `heldout_summary.tsv` | the table below |
| `heldout_scores.tsv.gz` | one row per tested domain |
| `swissprot_hits.tsv` | every Swiss-Prot hit, with its decoy score |

Decoy domains come from 42,226 Dikarya ricin-B proteins with fewer than 3 Gll domains: 2,404 carry a
Gll-like domain at i-E <= 1 and were clustered at 30 % identity.

## How it was tested
Profiles never saw the sequence they score. Folds are by genus, for gellins and decoys alike. Two
further runs drop a whole subphylum from training: these stand in for finding a gellin in a lineage
we have never sampled. Domains were tested whole and as random 100, 75 and 50 aa pieces.
"Kept" means the Gll score beats the best decoy score by the stated margin.

## Result
Held-out by genus, whole domains: 678 of 678 gellin domains found at i-E <= 1e-3, and 8 of 2,404
decoy domains survive the decoy filter. Sensitivity falls with length: 669 of 669 at 100 aa,
639 of 673 at 75 aa, 380 of 678 at 50 aa.

Dropping a whole subphylum costs more. With no chytrid in training, all 24 chytrid domains are
still found whole, but only 15 of 24 at 75 aa and 4 of 24 at 50 aa.

**Domain 1 cannot be recognised in an unseen lineage.** Within the genus folds, `GllD1` beats
`GllRest` for 84 of 86 first domains and for only 17 of 592 others. With the subphylum dropped,
this falls to 4 of 5 (chytrids) and 2 of 20 (Mortierellomycotina). Use `GllD1` to label domains of
a known lineage, never to decide whether a metagenome fragment is a gellin.

Swiss-Prot (569,213 proteins) gives 8 hits at i-E <= 1e-3, and 5 survive the decoy filter. One is
`RLT1_RHIO9`, a *Rhizopus* ricin-B lectin, which is the expected true relative. The other four are
animal or amoebal beta-gamma-crystallin / ricin proteins: single-domain false positives at a rate
of about 1 per 10^5 proteins.

## Settings to use
- Search with `GllAll` at i-E <= 1e-3, `-Z 1e9 --domZ 1e9`.
- Score every hit against `Decoys.hmm` with `--max` and keep those where the Gll score is higher.
  A larger margin is not worth it: at 10 bits, 21 of 123 whole Mortierellomycotina domains are lost.
- Three or more kept domains on one contig is a strong call. One domain is a candidate only.
- Do not expect to find 50 aa pieces. Search assembled contigs or predicted proteins, not reads.

## Not done here
No search of any metagenome. No gene calling. The profiles are not calibrated against the
eukaryotic protein sets they will be run on, because those are not downloaded yet.
