# Parked steps of `dna_repair_hr`

Written by `curation_scripts/dna_repair/build.py` on 2026-11-26 from `catalogue.py`. Do not edit by hand.

The 3 entries here are **not** in `pathways/dna_repair_hr.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): parked. The files are kept, not deleted, and they are not searched.

- `nbs1` (Xrs2/Nbs1 (FHA-BRCT subunit of the MRX/MRN complex)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). the rule floor 33.9 comes from a partial leave-one-out: 2 of 3 held-out references are not found; no decoy. Unpark: references from more fungal classes so that every held-out reference is found, and at least one decoy.
- `ctip` (Sae2/Ctp1 (CtIP family resection factor)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). no rule min_score: neither held-out reference is found by the leave-one-out HMM (2 of 2, no hit at E <= 10); own scores 484.0 and 665.2; no decoy. Unpark: references from more fungal classes so that a leave-one-out model finds a held-out reference, and at least one decoy.
- `brca2` (BRCA2 family Rad51 mediator (Brh2 of Ustilago maydis)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). no rule min_score: bin/score_refs_decoys.py fails on this step (mafft exits with an error on the single 3,418-residue human sequence in the leave-one-out). Hand check, not a tool output: own scores 7763.1 and 430.0; hand leave-one-out 124.2 and 129.3. No decoy. Unpark: the later tool fix (per-step failure caught in score_refs_decoys.py), or a cut of the human reference to its DNA-binding region, then a rerun of step 2.

`verified` (a person read the paper) is false for every row. `uniprot_checked` (machine rule of the build script, no paper read) is true for 2 of 7 rows. See `provenance.tsv`.

| entry | kind | accession | organism | gene | length | fungal |
|---|---|---|---|---|---|---|
| `nbs1` | reference | P33301 | Saccharomyces cerevisiae | XRS2 | 854 | true |
| `nbs1` | reference | O43070 | Schizosaccharomyces pombe | nbs1 | 613 | true |
| `nbs1` | reference | G0SAV1 | Thermochaetoides thermophila | NBS1 | 954 | true |
| `ctip` | reference | P46946 | Saccharomyces cerevisiae | SAE2 | 345 | true |
| `ctip` | reference | O74986 | Schizosaccharomyces pombe | ctp1 | 294 | true |
| `brca2` | reference | Q8NJ74 | Mycosarcoma maydis | BRH2 | 1075 | true |
| `brca2` | reference | P51587 | Homo sapiens | BRCA2 | 3418 | false |
