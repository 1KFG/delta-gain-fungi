# curation_scripts/dna_repair

One-off build helpers for the DNA repair and DNA damage sensing topic (2026-11-26). They are not
tested code and the test suite does not run them. They need network access.

| file | what it does |
|---|---|
| `catalogue.py` | Every choice a person made: the 8 pathway files, the steps, the references and decoys (as `GENE@organism` or `ACCESSION:gene`), and the curator's notes. |
| `discover.py` | Lists UniProtKB entries for gene names or a free query. Used to choose accessions. Writes nothing. |
| `go_terms.py` | Resolves GO term names to ids in QuickGO (exact name), counts fungal UniProtKB entries per term, and writes the evidence set. Outputs `go_terms.tsv`, `go_descendants.tsv`. |
| `build.py` | Fetches every protein of the catalogue from UniProt, checks gene name and organism, checks PMIDs in PubMed, and writes `pathways/<id>.yaml`, `refs/<id>/` and `summary.tsv`. Stops on any mismatch. |

Run order, from `analysis/pathway_census`:

    /usr/bin/python3.12 curation_scripts/dna_repair/go_terms.py
    /usr/bin/python3.12 curation_scripts/dna_repair/build.py --cache <directory for fetched JSON>

The cache directory holds the fetched UniProt and PubMed records. It is not committed. A rerun with
an empty cache fetches the current UniProt release, so entry versions and GO annotations can change.
The versions used are in the `source_database` column of each `refs/<id>/provenance.tsv`.

UniProt returned HTTP 429 (too many requests) at a fast pace on 2026-11-26. The scripts wait 0.5 to
0.6 s after each request and retry with a longer wait.

Rules for `uniprot_checked` (the machine rule; `verified` is false everywhere because no paper was read), evidence levels A to D, parked steps and the decoy fields: see the docstring of `build.py`
and the header of each YAML. Review note: `docs/superpowers/notes/2026-11-26-dna-repair-candidate-set.md`.
