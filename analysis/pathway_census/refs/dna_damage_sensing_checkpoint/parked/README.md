# Parked steps of `dna_damage_sensing_checkpoint`

Written by `curation_scripts/dna_repair/build.py` on 2026-11-26 from `catalogue.py`. Do not edit by hand.

The 1 entry here is **not** in `pathways/dna_damage_sensing_checkpoint.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): parked. The files are kept, not deleted, and they are not searched.

- `ddb2` (DDB2 (UV-lesion sensor; human DDB2; probe step)). Why parked: 0 fungal reference: no reviewed fungal UniProtKB entry has the gene name DDB2 or the protein name 'DNA damage-binding protein 2' (MEASURED 2026-11-26). The only reference is the human protein, and its only Pfam id is the WD40 repeat (PF00400), which is promiscuous. Unpark: a fungal protein with published evidence of UV-lesion binding as a DDB2 homolog, or a tree of fungal WD40 proteins in which a clade groups with DDB2 and away from Cdt2 and Ckn1.

`verified` (a person read the paper) is false for every row. `uniprot_checked` (machine rule of the build script, no paper read) is true for 2 of 3 rows. See `provenance.tsv`.

| entry | kind | accession | organism | gene | length | fungal |
|---|---|---|---|---|---|---|
| `ddb2` | reference | Q92466 | Homo sapiens | DDB2 | 427 | false |
| `ddb2` | decoy | Q10990 | Schizosaccharomyces pombe | cdt2 | 490 | true |
| `ddb2` | decoy | Q9USR0 | Schizosaccharomyces pombe | ckn1 | 404 | true |
