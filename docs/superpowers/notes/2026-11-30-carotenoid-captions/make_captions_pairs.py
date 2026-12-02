#!/usr/bin/env python3
"""Build carotenoid.captions.pairs.json from the carotenoid figures addendum and the current REPORT.md.
Run with /usr/bin/python3.12. Absolute paths only. Every old text is cut from the report or asserted equal to the
addendum 'Current' text, and must occur once. New caption texts are read from the addendum 'Corrected' paragraphs (no retyping)."""
import json, re, sys
B = "/bigdata/stajichlab/shared/projects/BFD"
REPORT = B + "/DeltaGain_Fungi_wt_pigment/analysis/pathway_census/reports/carotenoid/REPORT.md"
ADD = B + "/DeltaGain_Fungi_wt_pigment/docs/superpowers/notes/2026-11-30-carotenoid-figures-addendum.md"
OUT = B + "/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/2026-11-30-carotenoid-captions/carotenoid.captions.pairs.json"
rep = open(REPORT, encoding="utf-8").read()
add = open(ADD, encoding="utf-8").read()

def once(s):
    assert rep.count(s) == 1, (rep.count(s), s[:90])
    return s

pairs = []
def P(id_, section, old, new, source, action="apply"):
    pairs.append({"id": id_, "section": section, "old": once(old), "new": new, "action": action, "source": source})

# 1. captions: "### Figure N" sections of the addendum, Current / Corrected italic paragraphs
secs = {}
for m in re.finditer(r"^### (Figure [^\n]*)\n(.*?)(?=^### |^## )", add, re.S | re.M):
    secs[m.group(1)] = m.group(2)
def cap(key, label):
    body = [v for k, v in secs.items() if k.startswith(key)][0]
    cur = re.search(r"Current:\n\n(\*.*?\*)\n\n", body, re.S).group(1)
    new = re.search(r"Corrected:\n\n(\*.*?\*)\n\n", body, re.S).group(1)
    assert cur in rep and rep.count(cur) == 1, ("addendum Current text is not in the report once", key)
    P("cap-" + label, "Caption of " + key, cur, new, "carotenoid-figures-addendum section 2, " + key)
cap("Figure 9", "fig9"); cap("Figure 10", "fig10"); cap("Figure 11", "fig11")
cap("Figure 13 and 13b", "fig13b"); cap("Figure 15", "fig15")

# 2. line 11, top callout
hdr_old = "the text of sections 1, 6f, 6g, 6h and 9 follows the re-run; the figures were not redrawn)."
hdr_new = ("the text of sections 1, 6f, 6g, 6h and 9 follows the re-run; Figures 9, 10, 11, 13b and 15 were redrawn from "
           "the five-step v2 run on 2026-11-30, and Figures 7, 8 and 14 were not)." )
P("l11-header", "Top callout header (line 11)", hdr_old, hdr_new, "addendum section 3 item 1, reworded to the owner statement")
P("l11-redrawn", "Top callout: redraw sentence (line 11)",
  "Figures 9, 10, 11, 13 and 13b were not redrawn.",
  "Figures 9, 10, 11, 13b and 15 were redrawn from the five-step v2 run (`results/gainloss/carotenoid_noMicro_blasto_5steps_v2/` and its `_null` folder). "
  "Figure 13 is the file `fig13b_null_co_events_prevalence_matched`. The as-specified null (`fig13_null_co_events`) was not re-run and shows the run of 2026-11-23. "
  "Figures 7, 8 and 14 were not redrawn.",
  "addendum section 3 item 2 and the task statement")
P("l11-epa-10of25", "Top callout: three flagged statements (1 of 3)",
  "The epa-ng setting (`--filter-acc-lwr 0.999 --filter-max 10000`) caused 10 of the 25 added genomes.",
  "The epa-ng setting (`--filter-acc-lwr 0.999 --filter-max 10000`) alone added 10 genomes and lost none (21,933 to 21,943, old domains). "
  "The re-cut domains then added 21 genome ids and removed 6 (21,943 to 21,958). Net change since the first run: +25 genomes, from 31 added ids and 6 missing ids.",
  "addendum section 4 item 1")
P("l11-lost-no-genome", "Top callout: three flagged statements (2 of 3)",
  "the new setting changed 7 of 42 earlier trees across the pigment reports and lost no genome.",
  "the new epa-ng setting changed 7 of 42 earlier trees across the pigment reports and lost no genome in any of them "
  "(MEASURED, `docs/superpowers/notes/2026-11-28-epa999-summary-all.tsv`). The 6 genome ids missing from the new `ggpp_synthase` file come from the re-cut domains, not from the epa-ng setting.",
  "addendum section 4 item 2")
P("l11-21933-21943", "Top callout: three flagged statements (3 of 3)",
  "Of the carotenoid trees, only `ggpp_synthase` (21,933 to 21,943 genomes) and `acaa` (one query moved from unassigned to decoy; 284 genomes before and after) changed.",
  "Of the carotenoid trees, only `ggpp_synthase` (21,933 to 21,943 genomes with the old domains) and `acaa` (one query moved from unassigned to decoy; 284 genomes before and after) changed from the epa-ng setting.",
  "addendum section 4 item 3")

# 3. line 411: the p of the section 6h co-loss test (not a Pagel p)
P("l411-p-6h", "Pagel bullet, last sentence (line 411)",
  "The test of shared events is the one in section 6h (p 0.44).",
  "The test of shared events is the one in section 6h (p 0.41, matched null, `null_summary.tsv`: 0.4143; this is the v2 run, not the Pagel run).",
  "addendum section 3 item 5; Pagel was not re-run and its sentences are unchanged")

# 4. line 421: fig13_null_co_events is the 2026-11-23 run
P("l421-fig13-null-old-run", "Reading trap, as-specified null (line 421)",
  "unrelated to the pair (`fig13_null_co_events`).",
  "unrelated to the pair (`fig13_null_co_events`). That image shows the run of 2026-11-23 (1,540 present tips and 60 losses for `ggpp_synthase`) and was not redrawn.",
  "addendum section 3 item 4")

# 5. line 447: observed present tips in the as-specified null sentence
P("l447-1540", "6h, ggpp_synthase bullet (line 447)",
  "(786 present tips against 1,540 observed)",
  "(786 present tips against 1,542 observed in the current calls and 1,540 in the calls of 2026-11-23, on which that null was run)",
  "addendum section 3 item 3")

stale = [
  {"phrase": "the figures were not redrawn", "max": 0, "note": "old header"},
  {"phrase": "13 and 13b were not redrawn", "max": 0, "note": "old sentence"},
  {"phrase": "caused 10 of the 25", "max": 0, "note": "old callout statement"},
  {"phrase": "(p 0.44)", "max": 0, "note": "old p of the 6h co-loss test"},
  {"phrase": "agree closely", "max": 0, "note": "old Figure 9 wording"},
  {"phrase": "loss count is stable under ARD", "max": 0, "note": "not supported (Figure 10)"},
  {"phrase": "co-loss q 0.25 to 1.0", "max": 0, "note": "old Figure 11 wording"},
  {"phrase": "786 present tips against 1,540 observed)", "max": 0, "note": "old line 447"},
  {"phrase": "1,540", "max": 3, "note": "allowed: Pagel bullet (line 411, run of 2026-11-23), line 421 new sentence, line 447 new sentence"},
]
json.dump({"set": "carotenoid.captions", "meta": {"target_default": REPORT}, "pairs": pairs, "stale": stale}, open(OUT, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print("pairs:", len(pairs), "->", OUT)
