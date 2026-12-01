# Parked step: chromate transporter (`heavy_metal_detox`)

Written by `curation_scripts/metal_siderophore/build.py` on 2026-11-26 from `plan.py`. Do not edit by hand.

The 1 entries here are **not** steps of `pathways/heavy_metal_detox.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): parked. The entries are kept, not deleted, and they are not searched. The owner will revisit them in a later iteration.

Why each entry is parked, and what would unpark it:
- `chromate_transporter_chr`: the only fungal reference is an unreviewed Neurospora crassa entry (Q7S816) matched by organism and Pfam PF02417; that it is the CHR-1 protein of PMID 23085746 is UNVERIFIED; the other references are bacterial; no decoy; 0 reviewed fungal entries carry a chromate GO term. Unpark: the full text of PMID 23085746 with the locus of chr-1, and a decoy or outgroup.

Content: one FASTA file per entry, `decoys/` where decoys were curated, and `provenance.tsv` (3 references and 0 decoys for 1 entries).
`uniprot_checked` (machine rule of the build script, no paper read) is true for 2 of 3 references; `verified` (paper read) is false for all.

| Entry | Kind | Accession | Organism | Gene | Length |
|---|---|---|---|---|---|
| `chromate_transporter_chr` | reference | Q7S816 | Neurospora crassa | NCU01055 | 560 |
| `chromate_transporter_chr` | reference | P14285 | Pseudomonas aeruginosa | chrA | 416 |
| `chromate_transporter_chr` | reference | P17551 | Cupriavidus metallidurans | chrA1 | 401 |
