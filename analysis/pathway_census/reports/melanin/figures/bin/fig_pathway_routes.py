#!/usr/bin/env python3
"""Route diagrams for the DHN and L-DOPA melanin pathways (PNG, PDF and SVG through Graphviz `dot`).

Unlike `reports/carotenoid/figures/bin/fig_pathway_diagram.py`, which draws every reaction of the tables as one edge, this script
draws a hand-specified graph so that alternative routes are visible: the three PKS routes that meet at T4HN, the two oxidase
families of the polymerisation, the exogenous-substrate laccase route, pyomelanin against HmgA removal, and Asp-melanin. The
structure (nodes, edges, which step is on which edge) is written out below from `pathways/melanin_dhn.yaml`,
`pathways/melanin_ldopa.yaml` (their `routes:` blocks) and `kb/<pathway>/reaction.tsv`. The evidence tier of an edge is read from
`kb/<pathway>/step_reaction.tsv` (best tier among the links of the named reactions); a reaction id that is not in the tables is an
error. The census label of a step (target or family present) is copied from Table 2 of the report (stability rule of 2026-11-28)
and is not read from a file.

Reading traps (repeated in the report caption): the tier of an edge is the best link of its reactions, not the tier of a route.
An edge with no tier has no link in the tables. A dashed grey edge with "no step" is a reaction the tables list without a census
step. The diagram shows what is curated, not what a fungus does.
"""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
from pathlib import Path

TIER_ORDER = ["T1a", "T1b", "T1c", "T2", "T3", "T4"]
TIER_STYLE = {
    "T1a": ("#08306b", 2.6, "solid"), "T1b": ("#2171b5", 2.2, "solid"), "T1c": ("#6baed6", 2.0, "solid"),
    "T2": ("#6baed6", 1.6, "dashed"), "T3": ("#6f6e6a", 1.5, "dashed"), "T4": ("#8a8985", 1.2, "dotted"),
    None: ("#b9b8b3", 1.2, "dotted"),
}
# census label of each melanin step (Table 2 of the melanin report; stability rule of 2026-11-28, applied 2026-11-29)
CENSUS = {
    "thn_synthase": "target", "hexaketide_pks": "target", "heptaketide_pks": "target", "t3hn_reductase": "target",
    "scytalone_dehydratase": "target", "laccase_abr2": "target", "mco_abr1": "target", "laccase_diphenol": "target",
    "aspulvinone_e_synthase": "target", "asp_melanin_tyrosinase": "target",
    "t4hn_reductase": "family present", "ayg1": "family present", "tyrosinase": "family present",
    "hppd": "family present", "hmga": "family present",
}

# edge: (source, target, [step ids], [reaction ids of the kb], route note); None for steps means "no census step"
DHN_NODES = {
    "AC": "acetyl-CoA +\nmalonyl-CoA", "T4HN": "1,3,6,8-tetrahydroxynaphthalene\n(T4HN)", "AT4HN": "2-acetyl-T4HN",
    "YWA1": "YWA1\n(naphthopyrone)", "SCY": "scytalone", "T3HN": "1,3,8-trihydroxynaphthalene\n(T3HN)",
    "VER": "vermelone", "DHN": "1,8-dihydroxynaphthalene\n(DHN)", "POLY": "DHN-melanin\n(polymer; not a compound\nof the tables)",
    "FLAV": "flaviolin\n(side product)",
}
DHN_EDGES = [
    ("AC", "T4HN", ["thn_synthase"], ["CUR:melanin_dhn:t4hn_synthesis"], "route (a)"),
    ("AC", "AT4HN", ["hexaketide_pks"], ["CUR:melanin_dhn:at4hn_synthesis"], "route (b)"),
    ("AC", "YWA1", ["heptaketide_pks"], ["RHEA:62652"], "route (c)"),
    ("AT4HN", "T4HN", ["ayg1"], ["CUR:melanin_dhn:at4hn_deacetylation"], "route (b)"),
    ("YWA1", "T4HN", ["ayg1"], ["RHEA:62700"], "route (c)"),
    ("T4HN", "SCY", ["t4hn_reductase", "t3hn_reductase"], ["RHEA:21908"], ""),
    ("SCY", "T3HN", ["scytalone_dehydratase"], ["RHEA:24396"], ""),
    ("T3HN", "VER", ["t3hn_reductase", "t4hn_reductase"], ["CUR:melanin_dhn:t3hn_reduction"], ""),
    ("VER", "DHN", ["scytalone_dehydratase"], ["CUR:melanin_dhn:vermelone_dehydration"], ""),
    ("DHN", "POLY", ["laccase_abr2", "mco_abr1"], ["CUR:melanin_dhn:dhn_polymerisation"], "order not settled"),
    ("T4HN", "FLAV", [], ["CUR:melanin_dhn:t4hn_autooxidation"], "non-enzymatic"),
]
LDOPA_NODES = {
    "TYR": "L-tyrosine", "HPP": "4-hydroxyphenylpyruvate", "LDOPA": "L-DOPA", "DA": "dopamine\n(supplied)",
    "LDQ": "L-dopaquinone", "DCHR": "L-dopachrome", "DHICA": "5,6-dihydroxyindole-\n2-carboxylic acid", "DAC": "dopaminechrome\n(decarboxy dopachrome)",
    "HGA": "homogentisic acid", "MAA": "4-maleylacetoacetate\n(removed)", "PYO": "pyomelanin", "ASPE": "aspulvinone E",
    "ASPM": "Asp-melanin\n(product not in the tables)",
}
LDOPA_EDGES = [
    ("TYR", "LDQ", ["tyrosinase"], ["RHEA:18117"], "tyrosinase route"),
    ("LDOPA", "LDQ", ["tyrosinase"], ["RHEA:34287"], "tyrosinase route"),
    ("LDOPA", "LDQ", ["laccase_diphenol"], ["CUR:melanin_ldopa:ldopa_oxidation_laccase"], "exogenous substrate"),
    ("DA", "DAC", ["laccase_diphenol"], ["CUR:melanin_ldopa:dopamine_oxidation_laccase"], "exogenous substrate"),
    ("LDQ", "DCHR", [], ["CUR:melanin_ldopa:dopaquinone_cyclisation"], "no fungal enzyme"),
    ("DCHR", "DHICA", [], ["RHEA:13041"], "no fungal enzyme"),
    ("TYR", "HPP", [], [], "tyrosine aminotransferase (not a census step)"),
    ("HPP", "HGA", ["hppd"], ["RHEA:16189"], "pyomelanin route"),
    ("HGA", "MAA", ["hmga"], ["RHEA:15449"], "competes with pyomelanin"),
    ("HGA", "PYO", [], ["CUR:melanin_ldopa:hga_autooxidation"], "no enzyme link"),
    ("HGA", "PYO", ["laccase_diphenol"], ["CUR:melanin_ldopa:hga_oxidation_laccase"], "exogenous substrate"),
    ("HPP", "ASPE", ["aspulvinone_e_synthase"], ["RHEA:63824"], "Asp-melanin route"),
    ("ASPE", "ASPM", ["asp_melanin_tyrosinase"], ["RHEA:74195", "RHEA:74199"], "Asp-melanin route"),
]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def reaction_tiers(kb_dir):
    """reaction id -> best tier among its step_reaction links; also the set of reaction ids of reaction.tsv."""
    kb = Path(kb_dir)
    ids = {r["reaction_id"] for r in read_tsv(kb / "reaction.tsv")}
    best = {}
    for r in read_tsv(kb / "step_reaction.tsv"):
        t = r["tier"]
        if t in TIER_ORDER and (r["reaction_id"] not in best or TIER_ORDER.index(t) < TIER_ORDER.index(best[r["reaction_id"]])):
            best[r["reaction_id"]] = t
    return ids, best


def edge_tier(reactions, best):
    ts = [best[r] for r in reactions if r in best]
    return min(ts, key=TIER_ORDER.index) if ts else None


def check(edges, nodes, ids):
    """Fail on a reaction id that is not in the tables or a node that is not defined (a typo would otherwise draw silently)."""
    for s, t, steps, rxs, _ in edges:
        assert s in nodes and t in nodes, f"undefined node in edge {s}->{t}"
        for r in rxs:
            assert r in ids, f"reaction {r} is not in the tables"
        for st in steps:
            assert st in CENSUS, f"step {st} has no census label"


def dot_text(nodes, edges, best, title):
    out = ["digraph G {", '  rankdir=TB; bgcolor="#fcfcfb"; nodesep=0.35; ranksep=0.6; pad=0.3;',
           f'  labelloc=t; labeljust=l; fontname="Helvetica-Bold"; fontsize=15; label="{title}";',
           '  node [fontname="Helvetica", fontsize=11, shape=box, style="rounded,filled", fillcolor="#ffffff", color="#8a8985", penwidth=1.2];',
           '  edge [fontname="Helvetica", fontsize=9, arrowsize=0.8];']
    for k, name in nodes.items():
        extra = ', fillcolor="#efeeea", color="#b9b8b3", fontcolor="#52514e"' if ("polymer" in name or "not in the tables" in name or "supplied" in name or "side product" in name) else ""
        out.append(f'  {k} [label="{name}"{extra}];')
    for s, t, steps, rxs, note in edges:
        tier = edge_tier(rxs, best)
        colour, width, style = TIER_STYLE[tier]
        lines = []
        for st in steps:
            lines.append(f"{st} [{'T' if CENSUS[st] == 'target' else 'F'}]")
        if not steps:
            lines.append("no step")
        lines.append((tier or "no tier") + (f" · {note}" if note else ""))
        label = "\\n".join(lines)
        out.append(f'  {s} -> {t} [label="{label}", color="{colour}", fontcolor="#0b0b0b", penwidth={width}, style={style}];')
    rows = "".join(
        f'<TR><TD ALIGN="LEFT"><FONT COLOR="{TIER_STYLE[t][0]}"><B>{"&#9472;&#9472;" if TIER_STYLE[t][2]=="solid" else ("- - -" if TIER_STYLE[t][2]=="dashed" else "&#183; &#183; &#183;")}</B></FONT> {t}</TD></TR>'
        for t in ("T1a", "T1b", "T1c", "T3", "T4"))
    out.append('  legend [shape=plain, label=<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="2"><TR><TD><B>Best evidence tier of the reaction</B></TD></TR>'
               + rows + '<TR><TD ALIGN="LEFT">[T] census label target</TD></TR><TR><TD ALIGN="LEFT">[F] census label family present</TD></TR></TABLE>>];')
    out.append("}")
    return "\n".join(out)


def render(dot_source, out_dir, name):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / f"{name}.dot").write_text(dot_source)
    if shutil.which("dot") is None:
        raise RuntimeError("graphviz `dot` is not on PATH")
    for fmt, extra in (("png", ["-Gdpi=150"]), ("pdf", []), ("svg", [])):
        subprocess.run(["dot", f"-T{fmt}", *extra, str(out_dir / f"{name}.dot"), "-o", str(out_dir / f"{name}.{fmt}")], check=True)


SPECS = {
    "dhn": (DHN_NODES, DHN_EDGES, "kb/melanin_dhn", "DHN melanin: three PKS routes meet at T4HN, then one reduction and dehydration chain", "fig5a_pathway_dhn"),
    "ldopa": (LDOPA_NODES, LDOPA_EDGES, "kb/melanin_ldopa", "L-DOPA and related melanins: tyrosinase, exogenous-substrate laccase, pyomelanin and Asp-melanin routes", "fig5b_pathway_ldopa"),
}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True, type=Path, help="analysis/pathway_census")
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args(argv)
    for key, (nodes, edges, kb, title, name) in SPECS.items():
        ids, best = reaction_tiers(a.root / kb)
        check(edges, nodes, ids)
        render(dot_text(nodes, edges, best, title), a.out_dir, name)
        print(f"{key}: {len(nodes)} nodes, {len(edges)} edges -> {name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
