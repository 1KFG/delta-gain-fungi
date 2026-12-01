# NRPS adenylation-domain cut (2026-11-26, PROVISIONAL)

- Script: `curation_scripts/metal_siderophore/nrps_a_domains.py`. Output table: `refs/metal_topic/nrps_a_domains.tsv`.
- HMM: Pfam 38.2 PF00501.35 (AMP-binding), `/srv/projects/db/pfam/2026-01-27-Pfam38.2/Pfam-A.hmm`, `hmmsearch --cut_ga` (hmmer 3.4).
- Rule (PROPOSED): first A domain in N to C order that passes GA, plus 20 residues each side, clamped.
- 14 references, 31 A domains (25 ferrichrome-type, 4 fusarinine-type, 2 coprinoferrin-type). All 14 have a domain. Cut records are 371 to 435 residues.
- Files in this folder (git-ignored): `PF00501.hmm`, `PF13193.hmm`, `refs_all.faa` (full-length, before the cut), `decoys_all.faa`, `*.domtbl`. PF13193 (AMP-binding_C) hit 1 of 14 references and was not used.
- Full-length sequences after the cut: `refs/siderophore_iron/full_length/`. UNVERIFIED: that the first A domain is the same module in all references.
- Note: `docs/superpowers/notes/2026-11-26-metal-step2.md` section 2.
