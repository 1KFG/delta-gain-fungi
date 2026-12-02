#!/usr/bin/env python3.12
"""Write heatmap_embed.<report>.pairs.json for apply_report_text.py (../2026-11-30-apply-report-text/).
Run: /usr/bin/python3.12 make_heatmap_pairs.py   (absolute paths; no BASH_SOURCE)
Each pair: old = one anchor line that occurs once in the report; new = anchor + blank line + the block (blocks/<report>.block.md).
"""
import json
D = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/2026-11-30-heatmap-embed"
WM = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin/analysis/pathway_census/reports"
WP = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_pigment/analysis/pathway_census/reports"
# melanin: after the sentence that follows Figure 1 (section 5). mycosporine: after the Figure 5 caption block, before the bullets (section 7).
# carotenoid: after the Figure 8 caption block, before "What the figures show" (section 6d). Anchors are whole lines.
SPEC = {
 "melanin": (WM + "/melanin/REPORT.md", "5. Step presence by clade",
   "Counts behind the figure, as genome counts per class, are in `tables/step_presence_by_class.tsv`.", "after"),
 "mycosporine": (WM + "/mycosporine/REPORT.md", "7. Step presence by phylum and class (By class)",
   "What the table and figure show (counts of genomes; descriptive only):", "before"),
 "carotenoid": (WP + "/carotenoid/REPORT.md", "6d. Which taxonomic groups have the steps",
   "What the figures show (MEASURED counts of genomes with a call; descriptive only):", "before"),
}
for name, (target, section, anchor, where) in SPEC.items():
    block = open(f"{D}/blocks/{name}.block.md", encoding="utf-8").read().rstrip("\n")
    new = anchor + "\n\n" + block if where == "after" else block + "\n\n" + anchor
    spec = {"set": f"heatmap_embed.{name}",
            "meta": {"target_default": target, "regen_blocks": False},
            "pairs": [{"id": f"{name}-heatmap-figure", "section": section, "old": anchor, "new": new}],
            "stale": []}
    with open(f"{D}/heatmap_embed.{name}.pairs.json", "w", encoding="utf-8") as f:
        json.dump(spec, f, indent=1, ensure_ascii=False)
    print("wrote", name)
