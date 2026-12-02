# Parked steps of `dna_repair_nhej`

Written by `curation_scripts/dna_repair/build.py` on 2026-11-26 from `catalogue.py`. Do not edit by hand.

The 2 entries here are **not** in `pathways/dna_repair_nhej.yaml`. No census tool reads this folder.

Owner decision (2026-11-26): parked. The files are kept, not deleted, and they are not searched.

- `xrcc4` (XRCC4 family protein (Lif1 of Saccharomyces cerevisiae, Xrc4 of Schizosaccharomyces pombe)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). no rule min_score: neither held-out reference is found by the leave-one-out HMM (2 of 2); own scores 311.4 and 842.1; the decoys have no hit. Unpark: references from more fungal classes so that a leave-one-out model finds a held-out reference.
- `xlf` (XLF family protein (Nej1 of Saccharomyces cerevisiae, Xlf1 of Schizosaccharomyces pombe)). Why parked: Owner decision of 2026-11-26 after step 2 (note 2026-11-26-dna-repair-step2.md, section 9). no rule min_score: neither held-out reference is found by the leave-one-out HMM (2 of 2); own scores 355.2 and 523.3; the decoys have no hit. Unpark: references from more fungal classes so that a leave-one-out model finds a held-out reference.

`verified` (a person read the paper) is false for every row. `uniprot_checked` (machine rule of the build script, no paper read) is true for 5 of 8 rows. See `provenance.tsv`.

| entry | kind | accession | organism | gene | length | fungal |
|---|---|---|---|---|---|---|
| `xrcc4` | reference | P53150 | Saccharomyces cerevisiae | LIF1 | 421 | true |
| `xrcc4` | reference | Q92361 | Schizosaccharomyces pombe | xrc4 | 264 | true |
| `xrcc4` | decoy | Q06148 | Saccharomyces cerevisiae | NEJ1 | 342 | true |
| `xrcc4` | decoy | Q9P7J2 | Schizosaccharomyces pombe | xlf1 | 203 | true |
| `xlf` | reference | Q06148 | Saccharomyces cerevisiae | NEJ1 | 342 | true |
| `xlf` | reference | Q9P7J2 | Schizosaccharomyces pombe | xlf1 | 203 | true |
| `xlf` | decoy | P53150 | Saccharomyces cerevisiae | LIF1 | 421 | true |
| `xlf` | decoy | Q92361 | Schizosaccharomyces pombe | xrc4 | 264 | true |
