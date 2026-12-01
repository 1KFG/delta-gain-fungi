# One-off build helpers for the metal topic (candidate gene set, 2026-11-26)

These scripts are one-off build helpers. They are not run by the tests and they are not tested code.
They fetch records from UniProt REST, QuickGO, NCBI E-utilities and Europe PMC. Fetched UniProt records are
kept in `analysis/pathway_census/.cache/metal_siderophore/` (git-ignored). No script builds an HMM, runs a
search or submits a job.

Run from this directory with `/usr/bin/python3.12 <script>.py`. A run needs network access unless the
cache is full. UniProt returns HTTP 429 when the rate is too high; `h.get` waits 30 s and tries again.

| Script | What it does |
|---|---|
| `h.py` | Shared helpers: `get` (retry and back-off), `cached`, `uniprot` (one entry as JSON), `uniprot_search` (all pages of a search and the `x-total-results` count), `pubmed_titles` (esummary). |
| `plan.py` | The curator's choices: pathway files, routes (modules), steps, the accession and expected gene name of each reference and decoy, the reason for each decoy, the PROPOSED cut and placement rule, the risks, and the list of items that were considered and not made a step. |
| `build.py` | Reads `plan.py`, fetches each record, checks the expected gene name against the names of the record, and writes `pathways/<id>.yaml`, `refs/<id>/` (FASTA, `provenance.tsv`, `decoys/`, `UNVERIFIED.md`) for the six pathways, and the topic tables in `refs/metal_topic/` (`steps.tsv`, `counts_by_pathway.tsv`, `counts_by_metal.tsv`, `considered_not_steps.tsv`, `nrps_domain_features.tsv`). The rules for `pmid`, `evidence_uniprot` and `verified` are in its docstring. |
| `go_terms.py` | Checks each GO id in QuickGO (name, aspect, obsolete flag) and counts the reviewed UniProtKB entries in Fungi (taxon 4751) with `go:<id>` (the UniProt search includes descendant terms). Writes `refs/metal_topic/go_terms.tsv` and `refs/metal_topic/go_reviewed_fungal.tsv`. |
| `search_uniprot.py` | UniProt searches (arguments: queries). Used to find candidates. |
| `show_uniprot.py` | Function text, disruption phenotype, catalytic activity and evidence codes of entries (arguments: accessions; `FEAT` first also prints Region and Domain features). |
| `search_pubmed.py` | PubMed search (esearch, then esummary titles). |
| `fetch_fulltext.py` | Open-access full text from Europe PMC with a word search. Prints `NO FULL TEXT` when there is none. |

The pathway ids are `siderophore_iron`, `copper`, `zinc`, `manganese_nickel_cobalt`, `heavy_metal_detox`
and `metallothionein`. The directory name `metal_siderophore` is the name of the first brief; the owner
widened the topic to all metals on 2026-11-26 and asked for a split into several pathway files.

Two flags (owner decision, 2026-11-26): `uniprot_checked` is the machine rule of `build.py` (no paper read).
`verified: true` is written only for the (step, accession) pairs of `plan.READ_ABSTRACT`, whose abstract was read.

Parked and set-aside entries (owner decisions, 2026-11-26): a pathway of `plan.py` can carry `set_aside` groups
(`folder`, `steps`, `readme`). `build.py` writes their references, decoys, `provenance.tsv` and `README.md` to
`refs/<id>/<folder>/` and leaves them out of the YAML, of `steps.tsv` and of the count tables. To unpark an
entry, remove its id from the group and run `build.py` again.

The YAML files are generated. To change a step, edit `plan.py` and run `build.py` again.
