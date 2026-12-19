# The Gll profile HMM: what it is, how it behaves, how to use it

This note is the reference for the ricin-B-like "Gll" domain profile used across `analysis/gellin_structure/`.
Results of searching it over all of BFD are in [`all_ZZF/REPORT_gellin_family_distribution.md`](all_ZZF/REPORT_gellin_family_distribution.md).

::: {.callout-note}
## Where this profile stops being reliable

`bfd/gll.hmm` was built from **7 domains of one Mucor protein**, with no negative (non-gellin ricin-B) set and no curated
cutoff. It detects Gll domains in other Mucoromycotina well, in Mortierellomycotina moderately and in the chytrid
Cladochytriales weakly (best domain per protein i-E 8.2e-10 to 2.7e-18; the weaker domains reach 4.3e-5 per `REPORT_chytrid_vs_mucor_gellin_architecture.md`). A **single** hit is not diagnostic: 4,573 proteins with exactly one domain
at i-E ≤ 1e-3 have a median length of 181 aa. Treat three or more domains in one protein as the working definition of a gellin-like array.
Nothing here was tested at the bench.
:::

## The file

| Item | Value | Source |
|---|---|---|
| Profile | [`bfd/gll.hmm`](bfd/gll.hmm) (HMMER3/f 3.3.2; `NAME Gll`; `LENG 149`; `NSEQ 7`; `EFFN 1.24`) | file header |
| Built | 2026-12-11 23:04 | `DATE` line in the file |
| Training domains | 7 Mucor domains, [`bfd/gll_domains.fa`](bfd/gll_domains.fa) (aligned in `bfd/gll_domains.aln`), named `gll_<start>_<end>` | `bfd/gll_domains.fa` |
| Cutoffs | none (no `GA/TC/NC` lines) | file header |
| Build command | **not recorded** in the file or the repo; presumably `hmmbuild` on `bfd/gll_domains.aln` | not verified |

The frozen copy used for the BFD-wide search is [`all_ZZF/gll_bfd_wide/gll.hmm`](all_ZZF/gll_bfd_wide/gll.hmm) (identical size, 70,292 bytes).

## What it detects, with denominators

All from `hmmsearch` over the 23,412 BFD proteomes in `seqdb` (about 253.9 M proteins), per-domain i-E ≤ 1e-3 with `-Z = --domZ = 253,877,499`
(files: [`all_ZZF/gll_bfd_wide/`](all_ZZF/gll_bfd_wide/)):

| Result | Count |
|---|---|
| Proteins with ≥ 1 Gll domain | 5,398 in 1,029 genomes |
| Proteins with ≥ 3 Gll domains | 724 in 373 genomes |
| Proteins with ≥ 5 domains and ≥ 2,000 aa | 629 in 325 genomes |
| ≥ 3-domain proteins that also carry a Pfam ricin-B hit | 428 of 724 (59 %) |

Pfam's `Ricin_B_lectin` and `RicinB_lectin_2` miss 41 % of the ≥ 3-domain proteins, which is why this profile is used instead of Pfam for this family.

## Known gaps

1. **Mucor-only training set.** Mucor E-values are self-hits; they cannot be compared with chytrid E-values (also noted in [`REPORT_chytrid_vs_mucor_gellin_architecture.md`](REPORT_chytrid_vs_mucor_gellin_architecture.md), Gll counts section).
2. **No null set.** The report's own "not done" list says the same. Proteins with one or two domains (4,674 proteins) are mostly short single ricin-B proteins.
3. **Position assignment fails beyond Mucorales** (`REPORT_chytrid_vs_mucor_gellin_architecture.md`, "Position assignment"): Mortierellomycota domains 2–5 all land on G3.
4. **Two *Penicillium* proteins** hit as arrays (see `all_ZZF/REPORT_gellin_family_distribution.md`); I did not check whether they are contamination.

## How to rerun

```bash
module load hmmer/3.4
zcat <proteome>.fa.gz | hmmsearch --noali -Z 253877499 --domZ 253877499 -E 1e-3 --domE 1e-3 \
    --domtblout out.domtbl analysis/gellin_structure/bfd/gll.hmm - > /dev/null
```

One proteome takes about 0.13 s of CPU. The full-BFD run is `all_ZZF/gll_bfd_wide/search_gll.sbatch` (about 5 minutes on 16 CPUs; 160 shards).
Pass `--domtblout` to a file and send stdout to `/dev/null`; the BFD-wide scripts sent both to one stream and the shards needed cleaning ([`all_ZZF/bin/05_gll_extract.sh`](all_ZZF/bin/05_gll_extract.sh)).

## Other files that define the Gll family here

| File | What it is |
|---|---|
| [`bfd/gll_domains_rep.aln`](bfd/gll_domains_rep.aln), [`bfd/gll_domains_rep.nwk`](bfd/gll_domains_rep.nwk) | 401-domain representative alignment and tree used in the *C. replicatum* vs *Mucor* report |
| [`bfd/pos/`](bfd/pos/) | Per-position profiles G1–G10 (Mucorales only, Mucor species left out) |
| [`bfd/gellin_candidates.tsv`](bfd/gellin_candidates.tsv) | 501 BFD gellin candidates from the earlier (smaller) search |
| [`REPORT_chytrid_vs_mucor_gellin_architecture.md`](REPORT_chytrid_vs_mucor_gellin_architecture.md) | The *C. replicatum* vs *Mucor lusitanicus* comparison that defines the Gll array + linker + HAD-like architecture |
