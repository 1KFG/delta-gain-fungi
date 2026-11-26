# Parked steps of `dna_damage_sensing_checkpoint`

Written by `curation_scripts/dna_repair/build.py` on 2026-11-26 from `catalogue.py`. Do not edit by hand.

The 6 entries here are **not** in `pathways/dna_damage_sensing_checkpoint.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): parked. The files are kept, not deleted, and they are not searched.

- `rad9` (9-1-1 clamp subunit, Rad9 family (Ddc1 of Saccharomyces cerevisiae, Rad9 of Schizosaccharomyces pombe)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). the rule floor 9.7 comes from a partial leave-one-out: 1 of 2 held-out references is not found, and 9.7 bits is near the noise level of a search over 23,376 proteomes. Unpark: references from more fungal classes so that every held-out reference is found.
- `hus1` (9-1-1 clamp subunit, Hus1 family (Mec3 of Saccharomyces cerevisiae, Hus1 of Schizosaccharomyces pombe)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). no rule min_score: neither held-out reference is found by the leave-one-out HMM (2 of 2); own scores 414.4 and 998.7; the decoys have no hit. Unpark: references from more fungal classes; this is the step to unpark first if the 9-1-1 clamp is wanted complete (rad1 is active).
- `atrip` (ATRIP family partner of ATR (Ddc2/Lcd1 of Saccharomyces cerevisiae, Rad26 of Schizosaccharomyces pombe, UvsD of Aspergillus nidulans)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). the rule floor 17.0 comes from a partial leave-one-out: 2 of 3 held-out references are not found; no decoy. Unpark: references from more fungal classes so that every held-out reference is found, and at least one decoy.
- `tp53bp1` (53BP1-like checkpoint mediator (Rad9 of Saccharomyces cerevisiae, Crb2 of Schizosaccharomyces pombe)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). the rule floor 24.2 comes from a partial leave-one-out: 1 of 2 held-out references is not found; the decoys have no hit. Unpark: references from more fungal classes so that every held-out reference is found.
- `clspn` (Claspin family replication checkpoint mediator (Mrc1)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). no rule min_score: neither held-out reference is found by the leave-one-out HMM (2 of 2); own scores 1727.6 and 1997.3; no decoy. Unpark: references from more fungal classes so that a leave-one-out model finds a held-out reference, and at least one decoy.
- `ddb2` (DDB2 (UV-lesion sensor; human DDB2; probe step)). Why parked: 0 fungal reference: no reviewed fungal UniProtKB entry has the gene name DDB2 or the protein name 'DNA damage-binding protein 2' (MEASURED 2026-11-26). The only reference is the human protein, and its only Pfam id is the WD40 repeat (PF00400), which is promiscuous. Unpark: a fungal protein with published evidence of UV-lesion binding as a DDB2 homolog, or a tree of fungal WD40 proteins in which a clade groups with DDB2 and away from Cdt2 and Ckn1.

`verified` (a person read the paper) is false for every row. `uniprot_checked` (machine rule of the build script, no paper read) is true for 11 of 20 rows. See `provenance.tsv`.

| entry | kind | accession | organism | gene | length | fungal |
|---|---|---|---|---|---|---|
| `rad9` | reference | Q08949 | Saccharomyces cerevisiae | DDC1 | 612 | true |
| `rad9` | reference | P26306 | Schizosaccharomyces pombe | rad9 | 426 | true |
| `rad9` | decoy | P15873 | Saccharomyces cerevisiae | POL30 | 258 | true |
| `rad9` | decoy | Q03392 | Schizosaccharomyces pombe | pcn1 | 260 | true |
| `hus1` | reference | Q02574 | Saccharomyces cerevisiae | MEC3 | 474 | true |
| `hus1` | reference | P78955 | Schizosaccharomyces pombe | hus1 | 287 | true |
| `hus1` | decoy | P15873 | Saccharomyces cerevisiae | POL30 | 258 | true |
| `hus1` | decoy | Q03392 | Schizosaccharomyces pombe | pcn1 | 260 | true |
| `atrip` | reference | Q04377 | Saccharomyces cerevisiae | LCD1 | 747 | true |
| `atrip` | reference | P36632 | Schizosaccharomyces pombe | rad26 | 614 | true |
| `atrip` | reference | Q9UV54 | Aspergillus nidulans | uvsD | 778 | true |
| `tp53bp1` | reference | P14737 | Saccharomyces cerevisiae | RAD9 | 1309 | true |
| `tp53bp1` | reference | P87074 | Schizosaccharomyces pombe | crb2 | 778 | true |
| `tp53bp1` | decoy | P38850 | Saccharomyces cerevisiae | RTT107 | 1070 | true |
| `tp53bp1` | decoy | Q10337 | Schizosaccharomyces pombe | brc1 | 849 | true |
| `clspn` | reference | P25588 | Saccharomyces cerevisiae | MRC1 | 1096 | true |
| `clspn` | reference | Q9P7T4 | Schizosaccharomyces pombe | mrc1 | 1019 | true |
| `ddb2` | reference | Q92466 | Homo sapiens | DDB2 | 427 | false |
| `ddb2` | decoy | Q10990 | Schizosaccharomyces pombe | cdt2 | 490 | true |
| `ddb2` | decoy | Q9USR0 | Schizosaccharomyces pombe | ckn1 | 404 | true |
