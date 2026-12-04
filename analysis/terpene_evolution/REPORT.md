---
title: "Terpene synthase candidates outside antiSMASH terpene regions"
subtitle: "Post-remerge candidate set, Pfam-profile motif checks, and what they can and cannot show"
date: 2026-12-03
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

::: {.callout-note}
## What this is

A working analysis of genome-side terpene synthase (TPS) candidates in the BFD fungal genomes,
using the antiSMASH v5 snapshot and the BFD Pfam tables as rebuilt by the 2026-12-03 remerge.
Nothing here has been tested at the bench. No product is assigned to any gene.
:::

::: {.callout-important}
## Where this stops being reliable

- **The motif rules are PROPOSED.** The seed-derived rule (DDxx[DE] at profile nodes 10 to 14)
  is specific but not sensitive: it holds in 58 of 124 well-covered characterized fungal seeds.
  A candidate that fails it is not shown to be non-TPS.
- **Three of the five leads sit in genomes with no antiSMASH v5 result.** For them, "outside
  terpene regions" means no antiSMASH run was made, not that no region exists.
- **The seeds are EC-annotated, not product-verified.** No TPS alignment with verified products
  was available on this machine.
:::

# Summary

| Quantity | Value | Status |
|---|---|---|
| Candidate genes (terpene-type Pfam hit, E < 1e-5, outside v5 terpene regions), post-remerge | 395 genes in 364 genomes | MEASURED |
| Same quantity before the remerge | 655 genes in 428 genomes | MEASURED (superseded) |
| Class I or class II regex motif among the candidates | 70 of 395 (54 class I, 16 class II) | MEASURED, regex PROPOSED |
| Class I candidates passing the seed-derived DDxx[DE] rule | 6 of 54 | MEASURED |
| TPS-domain leads after dropping one SQHop-type gene | 5 | MEASURED |
| Seeds passing the seed-derived rule | 58 of 124 well-covered seeds | MEASURED |
| Seeds passing the fixed DDxxD rule | 41 of 124 | MEASURED |

The five leads are in the table in §3.

# 1. Candidate set

The candidate set is the set of genes with a TPS-type Pfam hit (E < 1e-5) that lie outside
antiSMASH v5 terpene regions. A region is terpene when its product list contains the exact token
`terpene`. The SQL is `scripts/pfam_vs_antismash_terpene.sql`, which reads the current
`tables/pfam.parquet`.

**Remerge effect (MEASURED).** The candidate set before the remerge was 655 genes in 428 genomes.
On the current tables it is 395 genes in 364 genomes:

- 375 genes are in both sets.
- 280 genes dropped out.
- 20 genes are new.
- Of the 135 pre-remerge motif candidates, 67 no longer carry the Pfam name they were listed under.
- 24 pre-remerge candidates have no Pfam row now.

The pre-remerge Pfam calls were stale. All counts below use the post-remerge set. The
pre-remerge outputs are kept under `*_pre_remerge_2026-12-02` names in `results/`.

# 2. Motif checks

## 2.1 Regex screen (PROPOSED)

`scripts/tps_candidate_motif_check.py` screens each protein with three patterns: DD..D and
ND..S...E (class I) and D.DD (class II). The patterns are a screen, not an alignment. A random
400-residue protein matches DD..D in about 5 % of cases.

Result on the 395 candidates (MEASURED): 70 class I or class II hits (54 class I, 16 class II),
315 with no motif, and 10 with no protein sequence. Ten genomes have no proteome path.

## 2.2 Profile check (MEASURED)

`scripts/tps_hmm_column_check.py` aligns each candidate to Pfam 38.2 profiles with hmmalign, in
A2M format, and reads the residues at the profile nodes that carry the motif. The profiles are
Terpene_syn_C_2 (PF19086, 199 nodes), Terpene_synth_C (PF03936, 241 nodes), and SQHop_cyclase_C
(PF13243, 319 nodes). Coverage is the number of aligned profile positions divided by the profile
length. It is not a fraction of the protein.

Control: the consensus of each profile shows the motif at the reported nodes (DDIYD at node 10 of
Terpene_syn_C_2, DDTYD at node 50 of Terpene_synth_C, DVDD at node 67 of SQHop_cyclase_C).

## 2.3 Seed-derived rule (MEASURED)

`scripts/tps_seed_motif_rule.py` derives the motif from 260 reviewed fungal EC 4.2.3 sequences
from UniProt, aligned to the Terpene_syn_C_2 profile. Of these, 124 have coverage of at least 0.5.

| Rule | Seeds passing (of 124) |
|---|---|
| DD at nodes 10 and 11, with D at node 14 (DDxxD) | 41 |
| DD at nodes 10 and 11, with D or E at node 14 (DDxx[DE]) | 58 (47 D, 11 E) |
| Any DD..D in the sequence, regardless of node | 66 |
| No DD..D anywhere in the sequence | 58 |

Terpene_synth_C has too few well-covered seeds (27, with 3 at node 50) to derive a rule.

Applied to the 54 class I regex candidates, the DDxx[DE] rule passes 6. The sixth is FAED2092, which
is SQHop-type (see §3).

## 2.4 Class II (DxDD) check (MEASURED)

DxDD is checked against the SQHop_cyclase_C profile, which has DxDD at node 67. The TPS profiles
have no DxDD node.

Six candidates carry DxDD at node 67:

- Three regex class II candidates: F3EA82B5_008912, F5D8BF46_010444, FE45FB16_001720. All three
  are SQHop-type, 80 to 188 aa, with SQHop_C coverage 0.22 to 0.43.
- Three regex class I candidates: F06578CB_002574, F1A69A01_000127, F44DC4E3_000130. All three
  are 1,173-aa peptidase M16 proteins with an SQHop_C fragment (coverage 0.28), so the DxDD sits in
  a peptidase domain.

None is a TPS call.

Seed check for class II: 82 reviewed EC 5.4.99 cyclases were aligned to SQHop_cyclase_C. Of 19
with coverage of at least 0.5, 5 carry DxDD at node 67. These five are squalene-hopene type
(for example SHC1_SCHJY and EFUA_HORCR). The remainder are lanosterol or oxidosqualene synthases
with a different motif.

# 3. TPS-domain leads

Five genes pass the seed-derived rule and have a TPS-type Pfam domain. Motif and coverage are from
§2.2 and §2.3. Species are from the BFD seqdb.

| Gene | Species | Length (aa) | Terpene_syn_C_2 domain | Coverage | Motif (nodes 10–14) | v5 antiSMASH result |
|---|---|---|---|---|---|---|
| F9AA3594_007059 | *Grosmannia penicillata* | 294 | 38–234 | 0.99 | DDPFD | yes |
| FE07DE89_001247 | *Paracoccidioides lutzii* Pb01 | 398 | 147–338 | 0.97 | DDDAD | **no** |
| F1A56572_007291 | *P. brasiliensis* Pb18 | 364 | 113–304 | 0.96 | DDDAD | **no** |
| F030C0CF_010588 | *Pyricularia oryzae* | 366 | 75–285 | 0.88 | DDTID | yes |
| F761510C_008657 | *Dothideomycetes* sp. NU332 | 376 | 87–266 | 0.82 | DDAVE | **no** |

In the four leads with a domain start in the table, the motif sits 6 to 9 residues after the
domain start (measured on the earlier candidate set; not recomputed for F761510C).

Three leads (FE07DE89, F1A56572, F761510C) are in genomes that BFD holds but the v5 snapshot does not.
FE07DE89 and F1A56572 are new in the post-remerge candidate set. F761510C was in both sets, and it is a regex
class I candidate. It failed the fixed DDxxD rule because its node-14 residue is E (DDAVE). It enters
the lead list only under the DDxx[DE] rule (§2.3).

## 3.1 Dropped

- **FAED2092_002849** (*Niveomyces insectorum*, 231 aa): DDDVD passes the rule, but its Pfam calls
  are SQHop_cyclase_C and SQHop_cyclase_N, and TPS-profile coverage is 0.15. Dropped as SQHop-type.
- **FB31CF16_005506** (*Blastocladiella emersonii*, 344 aa): DDQKD sits on the Terpene_synth_C profile,
  but coverage is 0.08 and its Pfam calls are SQHop_cyclase_C and Prenyltrans. Dropped.
- **FD4608DA_007363** (*Colletotrichum graminicola*, 171 aa): a pre-remerge hit. It has no Pfam
  call in the current table. Dropped.

# 4. Reconciling the counts

Several counts in the earlier notes can be read as contradicting each other. They do not, once the
set and the rule are named.

- **655 vs 395 genes.** 655 is the pre-remerge candidate set. 395 is the post-remerge set.
  Use 395 for current results.
- **135 vs 70 class I/II candidates.** 135 was the regex result on the pre-remerge set. 70 is the
  regex result on the post-remerge set.
- **48 vs 45 class I without a profile motif.** The earlier draft said 48. The correct figure was
  45, because three class I regex hits carry DxDD on the SQHop profile and are counted under class II.
  The seed-rule run (§2.3) reports 48 failing class I candidates. That count includes the same
  three peptidase hits, which fail the DDxx[DE] rule at node 10.
- **Four vs five leads.** The first message (033) listed four leads. F761510C_008657 was added after
  the seed-derived rule was applied, and FAED2092_002849 was dropped. Message 037 corrects the list.

# 5. Negative results

- **The fixed DDxxD node rule is not sensitive.** It holds in 41 of 124 well-covered characterized
  seeds, and 58 seeds have no DD..D anywhere. A candidate that fails the rule is therefore weak
  evidence against TPS identity.
- **Terpene_synth_C does not yield a rule.** With 27 well-covered seeds, and only 3 with DD at
  node 50, no rule was derived for this profile. The Terpene_synth_C motif call on FB31CF16 is
  not supported.
- **Most class I regex candidates lack the motif.** 48 of 54 class I regex candidates fail the
  DDxx[DE] rule at node 10. Failing is not a demonstration of non-TPS identity, because the seeds
  are not sensitive enough to show that.
- **SQHop-type proteins are not TPS.** Two candidates with TPS-profile motifs (FAED2092 and FB31CF16)
  have SQHop calls and low TPS-profile coverage. Three class II regex hits have DxDD on the SQHop
  profile, and they are SQHop-type. None is a TPS call.

# 6. Connection to the EBC work

The genome-side candidates have not been linked to any compound. The EBC census of quant_v6 terpenoid
features is in a separate track. The genome-side tables for that track are in message 034 and in
`EBC_share/bfd_hpcc_068/` (429,099 gene rows, 24,237 genomes, SHA-256 listed). Those tables use the
Pfam families without the motif rules above.

# 7. Not done here

- No seed alignment with product-verified sequences. The seeds are EC-annotated.
- No structure, no folding, and no product assignment for any gene.
- No phylogeny of the leads, and no test of whether the five leads are orthologs of known TPS.
- No metabolite link between a lead and a measured compound.
- No check of the 48 failing class I candidates against a more sensitive rule.
- Species of the three leads without a v5 result have not been checked against the EBC species
  list (message 032).

What would settle the open questions:

- A product-verified TPS seed set (from literature or from EBC's metabolite side) to re-derive the
  motif rule, and to test whether the 48 failing candidates pass a more sensitive rule.
- v5-style antiSMASH runs for the three genomes without a v5 result (*Dothideomycetes* sp. NU332,
  *P. lutzii* Pb01, *P. brasiliensis* Pb18), to make the region status of their candidates testable.
- Per-species quant_v6 counts (message 032) matched to the genome-side TPS calls (message 034).

# 8. Files

| Item | File |
|---|---|
| Candidate set (post-remerge) | `results/tps_candidates_outside_terpene_regions.tsv` |
| Candidate set (pre-remerge, superseded) | `results/tps_candidates_outside_terpene_regions_pre_remerge_2026-12-02.tsv` |
| Regex screen | `results/tps_candidate_motifs.tsv` |
| Profile check | `results/tps_hmm_column_check.tsv` |
| Motif positions | `results/tps_motif_position.tsv` |
| Seed-derived rule | `results/tps_seed_rule_check.tsv` |
| Scripts | `scripts/pfam_vs_antismash_terpene.sql`, `scripts/tps_candidate_motif_check.py`, `scripts/tps_hmm_column_check.py`, `scripts/tps_motif_position.py`, `scripts/tps_seed_motif_rule.py` |
| Seed sequences | `refs/seed/` (UniProt reviewed, EC 4.2.3 and 5.4.99), not in git |
| Plan | `PLAN.md`, §8d item 3 |
| EBC messages | `collab/to-ebc/` 033, 035, 036, 037 (EBC-KT repo) |

Results files are under `results/`, which is gitignored. This report is committed in the repository.
