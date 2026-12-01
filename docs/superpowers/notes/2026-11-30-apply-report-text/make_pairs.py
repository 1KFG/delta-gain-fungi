#!/usr/bin/env python3
"""Build carotenoid.pairs.json, melanin.pairs.json and mycosporine.pairs.json.

Run with /usr/bin/python3.12. Paths are absolute (no BASH_SOURCE, no dirname tricks).
 - carotenoid: the 49 old/new pairs of the restore note are taken from the builder script of
   wt_pigment (analysis/pathway_census/bin/build_gainloss_restore_note.py, lines from "B = []" to
   "# ---- check and write"), so the text is identical to the note. Block 3 is "for the record only"
   and is kept with action "skip" (asserted once, not replaced). Three pairs are added by this
   script (callout header, dagger sentence); they are marked "extra".
 - melanin / mycosporine: pairs written here from 2026-11-29-melanin-myco-relabel.md, the figures
   addendum and the dagger-rule note. Long old texts are cut from the real file by anchors, so they
   are exact. The wt_melanin REPORT.md files are the source.
Each pair: id, section, old, new, action (apply | skip | optional), source.
"""
import json
import re
import sys

BASE = "/bigdata/stajichlab/shared/projects/BFD"
PIG = f"{BASE}/DeltaGain_Fungi_wt_pigment/analysis/pathway_census"
MEL = f"{BASE}/DeltaGain_Fungi_wt_melanin/analysis/pathway_census"
OUT = f"{BASE}/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/2026-11-30-apply-report-text"


def read(p):
    return open(p, encoding="utf-8").read()


def ex(text, start, end, label=""):
    """Exact substring from `start` through `end` (inclusive); both must give one unambiguous match."""
    assert text.count(start) == 1, ("start count", text.count(start), start[:70], label)
    i = text.index(start)
    j = text.index(end, i)
    assert j >= i
    return text[i:j + len(end)]


def dump(name, pairs, stale, meta):
    for k, p in enumerate(pairs, 1):
        p["id"] = f"{name[:3]}{k:03d}"
        p.setdefault("action", "apply")
    json.dump({"set": name, "meta": meta, "pairs": pairs, "stale": stale},
              open(f"{OUT}/{name}.pairs.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(name, len(pairs), "pairs,", sum(p["action"] == "apply" for p in pairs), "apply,", len(stale), "stale phrases")


# ============================================================ carotenoid
src = read(f"{PIG}/bin/build_gainloss_restore_note.py")
i0 = src.index("B = []  # (section")
i1 = src.index("# ---------------- check and write ----------------")
ns = {}
exec(src[i0:i1], ns)  # defines add(), B
car = []
for sec, prs in ns["B"]:
    for old, new in prs:
        a = "skip" if sec == "Section 6d" else "apply"
        car.append({"section": sec, "old": old, "new": new, "action": a, "source": "2026-11-29-carotenoid-gainloss-restore.md"})
assert len(car) == 50, len(car)

# extras (not in the restore note); applied to the real text
R = read(f"{PIG}/reports/carotenoid/REPORT.md")
hdr_old = "**Re-check of 2026-11-28 (MEASURED, PROVISIONAL; not yet applied to the sections below).**"
assert R.count(hdr_old) == 1
car.append({
    "section": "Top callout, re-check bullet header (extra: the sections below are now updated)",
    "old": hdr_old,
    "new": "**Re-check of 2026-11-28 and re-run of 2026-11-30 (MEASURED, PROVISIONAL; the text of sections 1, 6f, 6g, 6h and 9 follows the re-run; the figures were not redrawn).**",
    "source": "extra (derived from restore note status block)",
})
# dagger wording: append to the pair that handles the heatmap sentence
for p in car:
    if p["old"].startswith("The heatmaps (section 6d) and the gain and loss figures"):
        p["new"] += (" In the clade-by-step heatmaps (`reports/pigment_heatmap`), a dagger marks a blue step whose target holds at least 95% of the step's placed candidate proteins"
                     " (owner rule, 2026-11-30; counted on the tree call): `phytoene_synthase` (10,815 of 10,863), `lycopene_cyclase` (9,492 of 9,530), `phytoene_desaturase` (9,760 of 9,760) and `cart` (5,303 of 5,303)."
                     " `ggpp_synthase` has no dagger (67.0% of its placed candidates, old tree), and the single-reference steps keep their own double dagger.")
        p["source"] += " + dagger-rule.md section 5 (extra sentence)"
        break
else:
    raise SystemExit("heatmap pair not found")

car_stale = [
    {"phrase": 'read `ggpp_synthase` as "family present"', "max": 0, "note": "owner reversed this on 2026-11-29"},
    {"phrase": "Until a larger tree is tested", "max": 0, "note": "old wording"},
    {"phrase": "no genome lost", "max": 0, "note": "net change 31 new ids, 6 missing"},
    {"phrase": "21,933 to 21,958 of 23,376 (no genome", "max": 0, "note": ""},
    {"phrase": "1,540 of 1,609", "max": 0, "note": "now 1,542 of 1,609"},
    {"phrase": "1,540 present", "max": 1, "note": "one allowed: the Pagel bullet (Pagel run on the calls of 2026-11-23, not repeated)"},
    {"phrase": "1,540 observed", "max": 1, "note": "one allowed: the as-specified null sentence (786 present tips against 1,540 observed), kept by the note"},
    {"phrase": "0 gains and 60 losses", "max": 0, "note": ""},
    {"phrase": "57 of its 60 losses", "max": 0, "note": ""},
    {"phrase": "1,443 genomes", "max": 0, "note": "now 1,418"},
    {"phrase": "169 genomes have a 150-bit hit", "max": 0, "note": "now 144"},
    {"phrase": "21,933 of 22,102", "max": 0, "note": "now 21,958"},
    {"phrase": "28,094", "max": 1, "note": "one allowed: the sentence that says the old total was wrong"},
    {"phrase": "Owner decision, 2026-11-28", "max": 0, "note": ""},
    {"phrase": "the exclusivity term was not tested on these two steps", "max": 0, "note": "old rule wording"},
    {"phrase": "second term fails on all six", "max": 0, "note": ""},
    {"phrase": "queries lie in the target", "max": 0, "note": "old term (c) wording"},
    {"phrase": "carotenoid_noMicro_blasto_5steps/RUN.md", "max": 1, "note": "one allowed: 'the run of 2026-11-23, `carotenoid_noMicro_blasto_5steps/`, is unchanged' uses the folder without RUN.md; RUN.md of the old folder must not stay"},
    {"phrase": "carotenoid_noMicro_blasto_5steps_null/", "max": 1, "note": "one allowed: Section 9 names the old null folder as the run of 2026-11-23"},
    {"phrase": "not yet applied to the sections below", "max": 0, "note": ""},
    {"phrase": "$R/step5/carotenoid/ggpp_synthase/", "max": 0, "note": "old input path in the build command"},
]
dump("carotenoid", car, car_stale, {"target_default": f"{PIG}/reports/carotenoid/REPORT.md"})

# ============================================================ melanin
M = read(f"{MEL}/reports/melanin/REPORT.md")
mel = []


def add(section, old, new, source="2026-11-29-melanin-myco-relabel.md", action="apply"):
    mel.append({"section": section, "old": old, "new": new, "source": source, "action": action})


DAG_MEL = ("In the clade-by-step heatmaps a dagger marks a blue step whose target holds at least 95% of its placed candidate proteins "
           "(owner rule, 2026-11-30; counted on the tree call, before the Fet3 filter): `heptaketide_pks`, `t3hn_reductase`, `mco_abr1` and `laccase_diphenol`. "
           "For these the call is close to an HMM hit. `scytalone_dehydratase` (93.8%) has no dagger.")

# ---- top callout
old = ex(M, "- A `target` call means that a protein sits in a tree region", "beyond \"the HMM hit\".\n", "bullet2").rstrip("\n")
add("Top callout bullet 2", old,
    "- A `target` call means that a protein sits in a tree region bounded by the labelled leaves put in that step's tree (references, decoys, named members, outgroups). The call depends on which leaves were chosen. It is not an ortholog call. "
    "A step is labelled `target` only if three terms hold (owner rule of 2026-11-28, applied 2026-11-29): the target holds at most 90% of the tree leaves, the target region exists in at least 80% of the bootstrap trees, and at least 50% of the step's proteins are not in the target of another step. "
    "Five steps are labelled **family present** and are not placed calls: `t4hn_reductase` (target region in 48 of 100 bootstrap trees), `ayg1` (target holds 267 of 283 leaves, 94.4%), `tyrosinase` (1,007 of 1,010 leaves, 99.7%), `hppd` (662 of 667) and `hmga` (75 of 76). "
    "`mco_abr1` and `laccase_diphenol` stay `target` by owner ruling. " + DAG_MEL + " "
    "`laccase_abr2` is `target` with a leaf-set flag: the region exists in 100 of 100 bootstrap trees, but the median Jaccard of its leaf set with the target is 0.317 (flag below 0.5).",
    "relabel 4.1 + dagger-rule 5 (dagger sentence replaces 'dagger in the heatmap' for mco_abr1 and laccase_diphenol only)")
old = ex(M, "- The tyrosinase and hppd trees have only 3 and 4 labelled leaves", "read as \"family present\".")
add("Top callout bullet 3", old, "- The tyrosinase and hppd trees have only 3 and 4 labelled leaves outside the target. Both are labelled family present.")
add("Top callout bullet 4 (PKS), added sentence", "There is no outgroup in the PKS tree.",
    "There is no outgroup in the PKS tree. The target region of `thn_synthase`, `hexaketide_pks` and `heptaketide_pks` exists in 88, 99 and 81 of 100 NNI bootstrap trees (full-length tree).")
old = ex(M, "- The per-species comparison (section 6) uses placed-step calls only.", "The comparison reports counts only.")
add("Top callout bullet 6", old,
    "- The per-species comparison (section 6) uses placed-step calls only. `t4hn_reductase`, `ayg1` and `tyrosinase` are no longer placed steps, so the rules and counts of section 6 changed (section 6.2). "
    "The L-DOPA side has no tyrosinase left: 250 genomes are positive (`laccase_diphenol` 215 genomes and 35 more with both Asp-melanin steps). "
    "A different reasonable rule moves the counts by thousands of species. The comparison reports counts only.")
old = ex(M, "- Gain and loss (section 7) cover the placed steps only.", "changes gain counts strongly.")
add("Top callout bullet 7", old,
    "- Gain and loss (section 7) cover 7 placed DHN steps. `t4hn_reductase` and `ayg1` are family present and are not modelled, so the co-loss results that involved `t4hn_reductase` (5 of 144 tests at q below 0.05 before) no longer exist. "
    "Matched-null result of the 7-step run: 0 of 84 tests with q below 0.05 (smallest q 0.866). `mco_abr1` is counted without the 254 proteins that also hit the Fet3 HMM (owner ruling 2026-11-29). Model choice (ARD against ER) changes gain counts strongly.")

# ---- section 1
add("Section 1 item 1", "Of the 15 melanin steps, 12 are placed on a tree, 3 are PKS steps placed on one joint tree, and none is left as a search-hit step (section 3).",
    "Of the 15 melanin steps, 12 are placed on a tree and 3 are PKS steps placed on one joint tree, and none is left as a search-hit step (section 3). "
    "By the stability rule 10 of the 15 are `target` and 5 are `family present` (`t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`; section 4.1).")
old = ex(M, "2. **Step presence differs by clade.**", "(section 5).\n").rstrip("\n")
add("Section 1 item 2", old,
    "2. **Step presence differs by clade.** `thn_synthase` is placed in 3,124 of 23,376 genomes (13.4 %), `heptaketide_pks` in 2,091 (8.9 %), `hexaketide_pks` in 600 (2.6 %). "
    "A protein in the `tyrosinase` target region (family present, not a placed call) is in 14,219 genomes (60.8 %): Ascomycota 12,643 of 19,203 and Basidiomycota 1,491 of 3,242. Placed PKS calls are almost all in Ascomycota (section 5).")
old = ex(M, "3. **The headline per-species comparison.**", "(section 6).\n").rstrip("\n")
add("Section 1 item 3", old,
    "3. **The per-species comparison.** Under the placed-step rules (`D_pks`, `L_route`), of 7,387 species: DHN only 1,858, L-DOPA only 20, both 0, neither 5,509. At genome level (23,376): 5,523, 250, 0, 17,603 (section 6). "
    "The earlier headline (133, 2,933, 1,725, 2,596 species; 316, 9,232, 5,207, 8,621 genomes) counted the `tyrosinase` family as a placed L-DOPA step. "
    "With the tyrosinase-family hit counted as family-level evidence, the counts are unchanged by the Fet3 ruling (`tables_mco_only/sensitivity_four_class.tsv`).")
old = ex(M, "4. **The result depends on the rule.**", "(section 6.3).\n").rstrip("\n")
add("Section 1 item 4", old,
    "4. **The result depends on the rule.** The strict yaml-route rule (placed steps only: the PKS step, `scytalone_dehydratase`, `t3hn_reductase`) gives DHN only 703, L-DOPA only 20, both 0, neither 6,664 species. The wide rule (any placed step) gives 2,967, 19, 15, 4,386. "
    "The strict rule is small outside route (a) because almost no genome has all placed steps of the hexaketide or heptaketide route: 1,219 genomes have `heptaketide_pks` and `scytalone_dehydratase` placed and none has a placed `t3hn_reductase`; for the hexaketide route 559 genomes and 1 (section 6.3).")
old = ex(M, "5. **The L-DOPA side is dominated by the tyrosinase family.**", "(`laccase_diphenol` 215 genomes, and 35 more genomes with both Asp-melanin steps; section 6.3).")
add("Section 1 item 5", old,
    "5. **The L-DOPA side has no tyrosinase left.** `tyrosinase` is family present (1,007 of 1,010 tree leaves in the target), so `L_route` counts only `laccase_diphenol` (215 genomes) and genomes with both Asp-melanin steps (35 more): 250 genomes (section 6.3). "
    "With the tyrosinase family counted, 14,439 genomes were positive.")

# ---- section 4: Table 2 (inside generated block 'placement'; manual, survives only if the block is not regenerated afterwards)
add("Section 4.1 Table 2 row mco_abr1 (inside the generated 'placement' block)",
    "| `mco_abr1` | `mco_abr1` | 1,918 | 1,918 | 0 | 0 | 1,897 | 23,376 |",
    "| `mco_abr1` | `mco_abr1`, without the 254 Fet3 dual-hit proteins | 1,918 | 1,664 | 0 | 0 | 1,647 | 23,376 |")
add("Section 4.1 Table 2 row ayg1 label", "| `ayg1` | `ayg1` | 11,836 |", "| `ayg1` | `ayg1` (family present) | 11,836 |")
add("Section 4.1 Table 2 row t4hn_reductase label", "| `t4hn_reductase` | `t4hn_reductase` | 10,010 |", "| `t4hn_reductase` | `t4hn_reductase` (family present) | 10,010 |")
add("Section 4.1 Table 2 row tyrosinase label", "| `tyrosinase` | `tyrosinase_v2_allplace` | 50,452 |", "| `tyrosinase` | `tyrosinase_v2_allplace` (family present) | 50,452 |")
add("Section 4.1 Table 2 labels paragraph", "Reading traps for Table 2:\n",
    "Table 2 labels. `target`: `thn_synthase`, `hexaketide_pks`, `heptaketide_pks`, `t3hn_reductase`, `scytalone_dehydratase`, `laccase_abr2` (leaf-set flag), `mco_abr1`, `laccase_diphenol`, `aspulvinone_e_synthase`, `asp_melanin_tyrosinase`. "
    "`family present`: `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`. Source of the three terms: `term_b_table.tsv` (`wt_bootstrap`) and the exclusivity note of 2026-11-29 (`wt_notes`).\n\nReading traps for Table 2:\n")
old = ex(M, "- **A large target is not a result.**", "\"near the references in a tree with few neighbours\".")
add("Section 4.1 trap 1 (+ two new traps)", old,
    "- **A large target is not a result.** `tyrosinase`: target 1,007 of 1,010 leaves (99.7%; 3 vertebrate outgroups outside); 50,447 of the 50,452 candidate rows are target (5 rows were not placed). `hppd_v2`: 662 of 667 leaves (99.3%). "
    "`ayg1`: 267 of 283 leaves (94.4%) and 11,835 of 11,836 candidates. `hmga`: 75 of 76 leaves (98.7%; one archaeal outgroup). These five are labelled family present (term (a): at most 90% of the leaves). "
    "`mco_abr1` (106 of 124 leaves, 85.5%; 1,918 of 1,918 candidates in the target) and `laccase_diphenol` (70 of 87 leaves, 80.5%; 402 of 402) pass term (a) and stay `target`; in these two the target still holds nearly all candidates, so the call is close to an HMM hit. "
    "The same holds for `t3hn_reductase` (2,236 of 2,236 placed) and `heptaketide_pks` (2,123 of 2,130 placed): the dagger rule of 2026-11-30 marks all four (target holds at least 95% of the placed candidates). "
    "For `mco_abr1` 254 of the 1,918 proteins also hit the Fet3 HMM and are removed (owner ruling 2026-11-29): 1,664 remain. In these steps the target says \"near the references in a tree with few neighbours\".\n"
    "- **`t4hn_reductase` is family present although 8,457 of 10,010 candidates are target.** The target region (192 of 281 leaves) exists in 48 of 100 bootstrap trees (the rule needs 80). Its median Jaccard with the target is 0.946 where the region exists and 0.0 if a tree without the region counts as 0. The step is not modelled in section 7.\n"
    "- **`laccase_abr2` carries a leaf-set flag.** The target region (82 of 267 leaves) exists in 100 of 100 bootstrap trees, but only 29 of them have exactly the same leaf set, and the median Jaccard is 0.317. The target label is kept (owner ruling). Read its counts as 'a region near the references', not as a fixed set of leaves.",
    "relabel 4.3 + dagger-rule 3 (t3hn_reductase and heptaketide_pks daggers added to the sentence). Two new trap bullets are inserted directly after trap 1.")
add("Section 4.2 support sentence, added", "The node that joins the four references of the three steps: FBP 66, TBE 0.965.",
    "The node that joins the four references of the three steps: FBP 66, TBE 0.965. The target region exists in 88, 99 and 81 of 100 NNI bootstrap trees for `thn_synthase`, `hexaketide_pks` and `heptaketide_pks`. For `heptaketide_pks` this is 1 tree above the 80 line.")
add("Section 4.3 overlap bullet, added", "`laccase_abr2` and `mco_abr1` share the same 4 proteins in 3 genomes.",
    "`laccase_abr2` and `mco_abr1` share the same 4 proteins in 3 genomes. None of the 254 removed proteins is among them (checked).")

# ---- section 5
add("Section 5 first paragraph (extension: sixth alias row)", "with the 5 re-annotated genomes mapped through the alias file",
    "with the 6 re-annotated genomes mapped through the alias file", "addendum section 4 (extension, not listed there)")
old = ex(M, "*Percent of searched genomes with a placed call, by class", "[PDF](figures/out/fig1_step_presence_by_class.pdf)*")
add("Figure 1 caption", old,
    "*Percent of searched genomes (23,376; class size in brackets, classes with 25 or more genomes) with a placed call. Blue panels are the 7 placed DHN steps and the 3 placed L-DOPA steps. "
    "The grey panel holds the 5 family present steps (`t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`); its numbers are the share of genomes with a protein in the step's target region, and they are not placed calls. "
    "`mco_abr1` is drawn without the 254 proteins that also hit the Fet3 HMM (1,647 genomes, 7.0%). This figure is evidence for where each placed step has a call, not for pathway presence: a blank cell is \"no placed call\", and the placement targets are bounded by the labelled leaves (section 4). "
    "Read the Dothideomycetes row with section 4.2: 2,550 genomes have a PKS hit row and 5 have a placed call. Classes with no label (177 genomes) are drawn as \"(no label)\". [PDF](figures/out/fig1_step_presence_by_class.pdf)*",
    "figures-addendum section 2")

# ---- section 6
old = ex(M, "Rules are built from placed-step calls only.", "is not a placed call.")
add("Section 6.2 first paragraph", old,
    "Rules are built from placed-step calls only. Placed steps are the 7 DHN steps `thn_synthase`, `hexaketide_pks`, `heptaketide_pks`, `t3hn_reductase`, `scytalone_dehydratase`, `laccase_abr2`, `mco_abr1` and the 3 L-DOPA steps `laccase_diphenol`, `aspulvinone_e_synthase`, `asp_melanin_tyrosinase`. "
    "`t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd` and `hmga` are family present and are not counted. The yaml routes are applied without the family-present steps. "
    "The PKS steps count by reaction, with the \"any DHN PKS\" column. A search-hit level rule is shown once, as a contrast, and is not a placed call. `mco_abr1` is counted without the 254 Fet3 dual-hit proteins.")
# Table 5 definitions (the numbers come from the generator; these pairs touch only the definition cells)
for o, n in [
    ("any placed call in any of the 9 DHN steps", "any placed call in any of the 7 placed DHN steps"),
    ("| `D_route` | all placed steps of at least one yaml PKS route (strict) |", "| `D_route` | all placed steps of at least one yaml PKS route (strict; `t4hn_reductase` and `ayg1` not required) |"),
    ("any placed call in tyrosinase, laccase_diphenol, aspulvinone_e_synthase or asp_melanin_tyrosinase", "any placed call in laccase_diphenol, aspulvinone_e_synthase or asp_melanin_tyrosinase"),
    ("| `L_dopa` | tyrosinase or laccase_diphenol placed (the two routes that oxidise L-tyrosine or L-DOPA or diphenols) |", "| `L_dopa` | laccase_diphenol placed |"),
    ("| `L_tyr` | tyrosinase placed |", "| `L_tyr` | tyrosinase family present (target region hit; contrast only, not placed) |"),
    ("| `L_route` | complete route: tyrosinase, or laccase_diphenol, or both Asp-melanin steps (headline) |", "| `L_route` | complete route: laccase_diphenol, or both Asp-melanin steps (headline; equals `L_nontyr` now) |"),
    ("| `route_pks_thn` | all placed steps of yaml route pks_thn |", "| `route_pks_thn` | all placed steps of yaml route pks_thn (thn_synthase, scytalone_dehydratase, t3hn_reductase) |"),
    ("| `route_pks_hexaketide` | all placed steps of yaml route pks_hexaketide |", "| `route_pks_hexaketide` | all placed steps of yaml route pks_hexaketide (hexaketide_pks, scytalone_dehydratase, t3hn_reductase) |"),
    ("| `route_pks_heptaketide` | all placed steps of yaml route pks_heptaketide |", "| `route_pks_heptaketide` | all placed steps of yaml route pks_heptaketide (heptaketide_pks, scytalone_dehydratase, t3hn_reductase) |"),
]:
    add("Section 6.2 Table 5 definition cell (generated block; run the block generator first)", o, n, "relabel 4.4 Table 5 (definitions only; numbers come from make_report_tables.py)")
add("Section 6.2 headline paragraph: counts", "(Table 5: 1,892 genomes for `pks_thn`, 0 for the hexaketide and heptaketide routes). That choice is made with hindsight, and the strict result stays in the tables.",
    "(Table 5: 1,968 genomes for `pks_thn`, 1 for the hexaketide route and 0 for the heptaketide route). That choice is made with hindsight, and the strict result stays in the tables. "
    "The headline pair stays `D_pks` and `L_route` (owner decision 2026-11-30). `L_route` has 250 genomes and rests on `laccase_diphenol` (215 genomes) and the two Asp-melanin steps (35 more); it has no `tyrosinase`, which is family present. "
    "A contrast with the tyrosinase family counted is in `reports/melanin/tables_mco_only/`.",
    "relabel 4.4 + addendum 3 (caveat next to the headline)")
old = ex(M, "Why `D_route` is small (MEASURED, `tables/route_gap_t3hn.tsv`):", "of its 2,199 genomes.")
add("Section 6.2 'Why D_route is small'", old,
    "Why `D_route` is small (MEASURED, `genome_calls.mcoonly.tsv`; the earlier counts are in `tables/route_gap_t3hn.tsv`): 1,219 genomes have `heptaketide_pks` and `scytalone_dehydratase` placed, and 0 of them has a placed `t3hn_reductase`. "
    "For the hexaketide route the numbers are 559 and 1. For route (a), 2,713 genomes have `thn_synthase` and `scytalone_dehydratase`, and 1,968 of them also have `t3hn_reductase`. The `t3hn_reductase` target holds 2,187 Sordariomycetes genomes of its 2,199 genomes.",
    "relabel 4.4 (the metadata prefix is added by this script; UNVERIFIED: 491 and 2,593 of the old text were not re-derived)")
old = ex(M, "*Species level (any genome positive) and genome level for each rule pair.", "[PDF](figures/out/fig3_rule_sensitivity.pdf)*")
add("Figure 3 caption", old,
    "*Species level (any genome positive; 7,387 species) and genome level (23,376 searched genomes) for five rule pairs. The pair `D_pks / L_nontyr` is not drawn: it equals the headline pair now. "
    "This figure is evidence that the split between the four classes depends on the rule, not that any rule is right. Read the wide rule (any placed step) and the headline against the strict route: the strict rule moves DHN only from 1,858 to 703 species because it needs `scytalone_dehydratase` and `t3hn_reductase` placed. "
    "The L-DOPA side is 20 species (headline, strict, strict with oxidase) or 19 (wide), and \"both\" is 0 except under the wide rule (15). "
    "L-DOPA is positive in 250 genomes, and this rests on `laccase_diphenol` (215 genomes) and the two Asp-melanin steps (35 more); `tyrosinase` is family present and is not counted. "
    "The search-hit rows are a contrast (3,124 species \"both\") and not placed calls. [PDF](figures/out/fig3_rule_sensitivity.pdf)*",
    "figures-addendum section 2")
old = ex(M, "- **Collapse rule.**", "so the collapse matters for 1,842 species.")
add("Section 6.3 bullet: collapse rule", old,
    "- **Collapse rule.** Under the headline, `any` and `all` differ by 51 species in DHN only (1,858 and 1,807), by 3 in L-DOPA only (20 and 17), by 0 in both and by 54 in neither (5,509 and 5,563). 5,545 of the 7,387 species have one searched genome, so the collapse matters for 1,842 species.")
old = ex(M, "- **Pathway rule.**", "\"DHN only\" ranges from 2 to 1,858 species.")
add("Section 6.3 bullet: pathway rule", old,
    "- **Pathway rule.** \"Both\" is 0 under the headline, the strict route and `D_route_ox`, and 15 under the wide rule. \"DHN only\" ranges from 28 (`D_route_ox`) to 2,967 species (wide rule).")
old = ex(M, "- **Search-hit level versus placed level.**", "does not show that the placed calls are right.")
add("Section 6.3 bullet: search-hit level", old,
    "- **Search-hit level versus placed level.** The wide placed rule and the search-hit rule now differ by 3,109 species in \"both\" (15 and 3,124) and by 1,591 in \"L-DOPA only\" (19 and 1,610). "
    "The difference is the tyrosinase family and `t4hn_reductase` and `ayg1`, which are hits here and not placed calls. This is a count comparison; it does not show that the placed calls are right.")
old = ex(M, "- **The 5 re-annotated genomes.** Dropping", "under every placed rule.")
add("Section 6.3 bullet: re-annotated genomes (5 becomes 6)", old,
    "- **The 6 re-annotated genomes.** Dropping them changes the headline genome counts from 5,523 / 250 / 0 / 17,603 to 5,523 / 250 / 0 / 17,597 (n 23,370) and the species counts from 5,509 to 5,507 neither (n 7,385; two species, *Blastobotrys sasensis* and *Sugiyamaella casensis*, have only a re-annotated genome). "
    "They have no placed call (Table 8), so they fall into \"neither\" under every placed rule.",
    "relabel 4.4 + addendum 4 (the old 'n 23,371' is now 23,370: sixth alias row F3547434)")
old = ex(M, "Read it with Figure 3: under the strict route rule the blue and green segments change, and under the wide rule they grow.", "and under the wide rule they grow.")
add("Figure 2 caption (last two sentences)", old,
    "Read it with Figure 3: under the strict route rule the blue segments shrink, and under the wide rule they grow. The green segment (\"both\") is empty under the headline rules (0 species and 0 genomes).", "figures-addendum section 2")
add("Section 6.4 heading", "### 6.4 The five re-annotated genomes", "### 6.4 The six re-annotated genomes", "addendum 4")
add("Section 6.4 Table 8 caption: five to six, file name, sixth genome",
    "Table 8. The five genomes whose protein ids changed prefix. MEASURED (`tables/reannotated_5_genomes.tsv`).",
    "Table 8. The six genomes whose protein ids changed prefix. MEASURED (`tables_relabel/reannotated_5_genomes.tsv`, 6 rows). The sixth genome, F3547434 (*Arxiozyma pintolopesii*, alias prefix F201F649), has no placed call and no hit row (`reannotated_5_hit_rows.tsv`, all 0).",
    "addendum 4 (the file name keeps '5' in its name; the sentence on F3547434 is derived from addendum 4)")
old = ex(M, "- It does not separate tyrosinase from other members of the tyrosinase family (section 4.1).", "\"tyrosinase family placed\".")
add("Section 6.5 bullet", old,
    "- `tyrosinase` is family present and is not counted. L-DOPA only = 20 species under the headline rule.")

# ---- section 7
old = ex(M, "- Only placed steps are modelled. `hppd` is \"family present\" and is excluded.", "The 5-tip rule is PROPOSED.")
add("Section 7 callout bullet 1", old,
    "- Only placed steps are modelled. `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd` and `hmga` are \"family present\" and are excluded. The three remaining L-DOPA steps are not modelled, because fewer than 5 genus tips have them present "
    "(`laccase_diphenol` 1, `asp_melanin_tyrosinase` 0, `aspulvinone_e_synthase` 0). So only the DHN set is modelled. The 5-tip rule is PROPOSED.")
old = ex(M, "- The `ayg1`, `mco_abr1`, `tyrosinase` and `hmga` calls are close to search hits:", "For those steps a \"loss\" is an absent call.")
add("Section 7 callout bullet 2", old,
    "- The `mco_abr1` call is close to a search hit: the placed target holds all 1,918 candidates before the Fet3 removal and 1,664 after it. For this step a \"loss\" is an absent call. "
    "`mco_abr1` is modelled without the 254 proteins that also hit the Fet3 HMM (owner ruling 2026-11-29; record file in `results/gainloss/melanin_dhn_v2/`). `laccase_abr2` carries a leaf-set flag (median Jaccard 0.317).")
old = ex(M, "- `hmga` was modelled before the owner set it to \"family present\" (decision 15).", "It is not interpreted here.")
add("Section 7 callout bullet 4", old,
    "- `hmga` and `tyrosinase` were modelled before they were set to \"family present\" (`results/gainloss/melanin_ldopa/`). Those rows are not interpreted here.")
add("Section 7 callout bullet 5: ARD beat ER", "ARD beat ER for all 13 modelled steps", "ARD beat ER for all 7 modelled steps")
add("Section 7 DHN table: remove ayg1 and t4hn_reductase rows", "| `ayg1` | 14 | 66 | 27 |\n| `t4hn_reductase` | 4 | 76 | 27 |\n", "")
add("Section 7 DHN table: mco_abr1 row", "| `mco_abr1` | 1 | 44 | 116 |", "| `mco_abr1` | 1 | 45 | 106 |")
old = ex(M, "**Five of 72 co-event tests have q below 0.05 against the prevalence-matched null.**", "at the p floor.")
add("Section 7 co-event paragraph", old,
    "**No co-event test has q below 0.05 against the prevalence-matched null (0 of 84; smallest q 0.866).** The five earlier results all involved `t4hn_reductase`, which is not modelled now (family present, target region in 48 of 100 bootstrap trees); they are not results of this set. "
    "The BH q is over 84 tests. Co-loss of `hexaketide_pks` with `mco_abr1` is 8 branches against a null mean of 1.91 (q 0.866) and of `laccase_abr2` with `mco_abr1` 5 against 0.92 (q 0.866); neither is significant. "
    "Under the tree-blind permutation test (10,000 permutations, BH q over 84 tests) four pairs have q below 0.05: co-loss of `thn_synthase` with `t3hn_reductase` (4 branches, q 0.0026) and with `scytalone_dehydratase` (13, q 0.0026), "
    "co-loss of `hexaketide_pks` with `scytalone_dehydratase` (7, q 0.0051) and co-gain of `scytalone_dehydratase` with `mco_abr1` (1, q 0.047). None of them has q below 0.05 under the matched null (q 1.000, 0.866, 0.866 and 0.233). "
    "The permutation test ignores the tree-aware null; read the matched null.")
old = ex(M, "\"Any DHN PKS\" is present in 402 of 1,609 tips (7 gains, 41 losses).", "These are not read as shared events.")
add("Section 7 any-PKS paragraph", old,
    "\"Any DHN PKS\" is present in 402 of 1,609 tips (7 gains, 41 losses; unchanged). The two co-losses it had (with `t4hn_reductase` and `ayg1`) are gone with those steps. Matched null over 40 tests: 0 with q below 0.05 (smallest q 0.107). "
    "Permutation test (40 tests): co-loss with `scytalone_dehydratase` 15 (q 0.0032), `laccase_abr2` 6 (q 0.0032), `mco_abr1` 6 (q 0.010), `t3hn_reductase` 4 (q 0.030). "
    "`heptaketide_pks` (9 present tips) shares no event (no test of the 7-step matched null has q below 0.05). Pagel was not run (owner decision 2026-11-30).")
add("Section 7 counts figure link", "figures/out/gl_melanin_dhn_counts.png)", "figures/out/gl_melanin_dhn_v2_counts.png)", "relabel 4.5 figure captions")
old = ex(M, "![DHN co-events against the prevalence-matched null.", "gl_melanin_dhn_coevents_null_matched.png)")
add("Section 7 co-event figure (link and caption)", old,
    "![DHN co-events against the prevalence-matched null. This figure is evidence that no pair of the 7 placed steps exceeds the null after BH correction (0 of 84 tests with q below 0.05). It is not evidence of a mechanism.](figures/out/gl_melanin_dhn_v2_coevents_null_matched.png)")
old = ex(M, "`tyrosinase` is present in 1,146 tips (14 gains, 47 losses, 68 uncertain).", "is in section 6.")
add("Section 7 L-DOPA paragraph", old,
    "No L-DOPA step is modelled: `tyrosinase` is family present, and the three placed L-DOPA steps have 1, 0 and 0 present genus tips (fewer than 5). The earlier tyrosinase run (1,146 present tips, 14 gains, 47 losses, 68 uncertain) is kept in `results/gainloss/melanin_ldopa/` and is not interpreted. The species comparison for L-DOPA is in section 6.")
add("Section 7 negative results bullet 1", "- No heptaketide co-event. Three DHN Pagel fits did not converge (reason UNVERIFIED).",
    "- No heptaketide co-event and no matched-null co-event (0 of 84). Pagel was not run for the 7-step set (owner decision 2026-11-30).")
old = ex(M, "- Not done: a larger N for the DHN null", "the effect of PKS sampling on these counts.")
add("Section 7 negative results bullet 3", old,
    "- The co-loss signal of `t4hn_reductase` is gone as a result for this report (the step is family present). The BUSCO check of 2026-11-29 (`2026-11-29-t4hn-busco-check.md`) found that its co-loss with thn_synthase, ayg1 and mco_abr1 survives a BUSCO 90 filter and that with laccase_abr2 does not (matched null, N = 2,000); "
    "that result belongs to the family-present step and is not repeated here. Not done: a larger N for the DHN null; the effect of PKS sampling on these counts.")

add("Section 9 bullet: strict route rule (hexaketide route now 1 genome)",
    "- **The strict route rule finds 0 genomes for the hexaketide and heptaketide routes** (section 6.2).",
    "- **The strict route rule finds 1 genome for the hexaketide route and 0 for the heptaketide route** (section 6.2).",
    "derived from relabel 4.4 Table 5 (route_pks_hexaketide 1, route_pks_heptaketide 0); not listed as a sentence in the notes")

mel_stale = [
    {"phrase": 'read as "family present"', "max": 1, "note": "one allowed: historical decision row 2026-11-24 for hmga in section 8"},
    {"phrase": "Tyrosinase placed", "max": 0, "note": ""},
    {"phrase": "For `ayg1`, `mco_abr1`, `hmga`, `laccase_diphenol`, `tyrosinase` and `hppd` the target holds almost every candidate", "max": 0, "note": "old bullet 2"},
    {"phrase": "5 re-annotated genomes", "max": 1, "note": "one allowed: section 3 bullet 'The 5 re-annotated genomes. 39,700 proteins in 5 genomes' (needs recount, manual item)"},
    {"phrase": "five re-annotated genomes", "max": 1, "note": "one allowed: section 8 open decision (2), historical owner wording"},
    {"phrase": "The five genomes", "max": 0, "note": "Table 8 caption"},
    {"phrase": "The 5 re-annotated genomes.**", "max": 1, "note": "one allowed: section 3 bullet (manual)"},
    {"phrase": "(n 23,371)", "max": 0, "note": ""},
    {"phrase": "Five of 72", "max": 0, "note": ""},
    {"phrase": "q floor 0.036", "max": 0, "note": ""},
    {"phrase": "13 modelled steps", "max": 0, "note": ""},
    {"phrase": "2,933 species", "max": 1, "note": "one allowed: the 'earlier headline' sentence in section 1 item 3"},
    {"phrase": "9,232", "max": 1, "note": "one allowed: same sentence"},
    {"phrase": "dominated by the tyrosinase family", "max": 0, "note": ""},
    {"phrase": "gl_melanin_dhn_counts.png", "max": 0, "note": "old figure link"},
    {"phrase": "gl_melanin_dhn_coevents_null_matched.png", "max": 0, "note": "old figure link"},
    {"phrase": "any of the 9 DHN steps (not placed)", "max": 1, "note": "one allowed: D_hit_any definition (search-hit level, 9 DHN steps searched)"},
    {"phrase": "any placed call in any of the 9 DHN steps", "max": 0, "note": "Table 5 definition"},
    {"phrase": "1,897 (9.9)", "max": 0, "note": "generated block not regenerated? run the block generator first"},
    {"phrase": "1,897 (8.1)", "max": 0, "note": "same"},
    {"phrase": "(mapped through the alias file) | 5 |", "max": 0, "note": "generated block 'collapse' not regenerated"},
    {"phrase": "10,992 of 23,376", "max": 0, "note": "generated block 'rules' not regenerated"},
    {"phrase": "14,439 of 23,376", "max": 0, "note": "same"},
    {"phrase": "| `mco_abr1` | 1 | 44 | 116 |", "max": 0, "note": ""},
    {"phrase": "co-loss involving `t4hn_reductase` exceeds the null", "max": 0, "note": ""},
    {"phrase": "L-DOPA only = 2,933", "max": 0, "note": ""},
    {"phrase": "finds 0 genomes for the hexaketide", "max": 0, "note": ""},
    {"phrase": "queries lie in the target", "max": 0, "note": "old term (c) wording"},
    {"phrase": "(dagger in the heatmap)", "max": 0, "note": "old dagger wording"},
    {"phrase": "Until a larger tree is tested", "max": 0, "note": ""},
]
dump("melanin", mel, mel_stale, {"target_default": f"{MEL}/reports/melanin/REPORT.md",
                                 "regen_blocks": True})

# ============================================================ mycosporine
Y = read(f"{MEL}/reports/mycosporine/REPORT.md")
myc = []


def addy(section, old, new, source="2026-11-29-melanin-myco-relabel.md", action="apply"):
    myc.append({"section": section, "old": old, "new": new, "source": source, "action": action})


addy("Top callout bullet 4 (omt), added sentences",
     "**It is not a set of tested mycosporine O-methyltransferases** (owner decision 5 of 2026-11-25).",
     "**It is not a set of tested mycosporine O-methyltransferases** (owner decision 5 of 2026-11-25). Owner ruling 2026-11-29: `omt` is labelled `target` again (single-reference placement, old omt_v2 tree; percent values from that tree). "
     "Leaf-set flag: on the rebuilt 50-leaf tree the target leaf set is not stable (median Jaccard 0.09; 0.93 on the old tree). In the clade-by-step heatmap `omt` carries the single-reference mark (double dagger) and no dagger: its target holds 11,730 of 14,433 placed candidates (81.3%; dagger rule of 2026-11-30, at least 95%).")
addy("Top callout bullet 5 (ddgs), added sentence",
     "It does not separate DDGS from other members of the family.",
     "It does not separate DDGS from other members of the family. The `ddgs` target holds 133 of 156 tree leaves (85.3%) and the region exists in 98 of 100 bootstrap trees (old tree; 50 of 50 on the rebuilt tree), so it is `target` by the rule. "
     "It has a dagger in the clade-by-step heatmap: the target holds 8,864 of 8,865 placed candidates (at least 95%; dagger rule of 2026-11-30).",
     "relabel 4.6 + dagger-rule 2, 5")
addy("Section 8 callout bullet 1, added sentence",
     "`atp_grasp_ligase` is a search-hit step and is not modelled.",
     "`atp_grasp_ligase` is a search-hit step and is not modelled. `omt` is `target` by owner ruling of 2026-11-29 (old omt_v2 tree) with a leaf-set flag on the rebuilt tree (median Jaccard 0.09).",
     "relabel 4.7 (the sentence is placed after the last sentence of the bullet; the note says 'one added sentence')")

# optional pairs: only present in the wt_pigment copy (commit 33f6eae re-check bullet)
P = read(f"{PIG}/reports/mycosporine/REPORT.md")
# only the rule sentence through the end of the bullet is replaced
rule_old = ex(P, "The stability rule (owner ruling, 2026-11-28; the exclusivity term was not tested on these two steps)", "this was not tested.")
addy("wt_pigment copy only: re-check bullet, stability rule and omt decision (stale after the owner ruling of 2026-11-29)", rule_old,
     "The stability rule (owner ruling, 2026-11-29, final): label a step \"target\" only if (a) the target holds at most 90% of the tree's leaves, (b) a target region exists in at least 80% of the bootstrap trees (not the exact leaf set), and (c) at least 50% of the step's proteins in the target are not in the target of another step. "
     "A median Jaccard of the leaf set below 0.5 is a separate flag and does not remove the label \"target\". **Owner ruling 2026-11-29: `omt` is read as `target` again (single-reference placement, old omt_v2 tree), with a leaf-set flag on the rebuilt tree (median Jaccard 0.09; 0.93 on the old tree).**",
     "wording derived from the restore note and relabel 4.6; NOT written in a note as one block, needs owner check", action="optional")
addy("wt_pigment copy only: re-check bullet header", "**Re-check of 2026-11-28 (MEASURED, PROVISIONAL; not yet applied to the sections below).**",
     "**Re-check of 2026-11-28 (MEASURED, PROVISIONAL).**", "derived", action="optional")

myc_stale = [
    {"phrase": 'read `omt` as "family present"', "max": 0, "note": "reversed 2026-11-29"},
    {"phrase": "Owner decision, 2026-11-28", "max": 0, "note": ""},
    {"phrase": "the exclusivity term was not tested on these two steps", "max": 0, "note": "old rule wording"},
    {"phrase": "Another seed or a larger tree might pass", "max": 0, "note": ""},
    {"phrase": "Until a larger tree is tested", "max": 0, "note": ""},
    {"phrase": "queries lie in the target", "max": 0, "note": ""},
    {"phrase": "not yet applied to the sections below", "max": 0, "note": "wt_pigment copy header"},
]
dump("mycosporine", myc, myc_stale, {"target_default": f"{MEL}/reports/mycosporine/REPORT.md"})
