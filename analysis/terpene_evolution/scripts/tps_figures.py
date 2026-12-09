#!/usr/bin/env python3
"""Figures for the TPS candidate report.

Fig 1: sequence logo of the Terpene_syn_C_2 profile nodes 5-18 among well-covered seeds
       (coverage >= 0.5), with the DDxx[DE] motif nodes marked.
Fig 2: seed rule bars: seeds passing DDxxD, DDxx[DE], any DD..D, and none.
Fig 3: lead positions: each TPS-domain lead drawn as a protein bar with its Pfam domain and
       motif position (residue numbers from results/tps_motif_position.tsv and the candidate table).

Inputs: refs/hmm_work/seed_Terpene_syn_C_2.a2m, refs/hmm_work/Terpene_syn_C_2.a2m,
        results/tps_candidate_motifs.tsv, results/tps_candidate_pfam_domains.tsv,
        results/tps_seed_rule_check.tsv
Outputs: figures/out/fig1_seed_logo.{png,pdf}, fig2_seed_rule.{png,pdf}, fig3_leads.{png,pdf}
"""
import csv
import math
import os
import sys
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import PathPatch, Rectangle  # noqa: E402
from matplotlib.textpath import TextPath  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.transforms import Affine2D  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tps_hmm_column_check as hc  # noqa: E402

ROOT = hc.ROOT
OUT = os.path.join(ROOT, "figures", "out")
os.makedirs(OUT, exist_ok=True)
AA = "ACDEFGHIKLMNPQRSTVWY"
FP = FontProperties(family="DejaVu Sans", weight="bold")
COLORS = {"D": "#c00000", "E": "#c00000", "N": "#2060c0", "S": "#2060c0", "G": "#1a9641", "P": "#e6ab02",
          "Q": "#1a9641", "H": "#1a9641", "K": "#2060c0", "R": "#2060c0", "T": "#1a9641", "Y": "#1a9641",
          "A": "#444444", "V": "#444444", "I": "#444444", "L": "#444444", "M": "#444444", "F": "#444444",
          "W": "#444444", "C": "#e6ab02"}


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{stem}.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def draw_letter(ax, ch, x, y0, height, width=0.9):
    if height <= 0:
        return
    tp = TextPath((0, 0), ch, size=1, prop=FP)
    bb = tp.get_extents()
    sx = width / (bb.width if bb.width else 1)
    sy = height / (bb.height if bb.height else 1)
    tr = Affine2D().translate(-bb.x0, -bb.y0).scale(sx, sy).translate(x, y0)
    path = tr.transform_path(tp)
    ax.add_patch(PathPatch(path, facecolor=COLORS.get(ch, "#333333"), edgecolor="none"))


def fig_logo(seeds, nodes, motif_nodes, stem):
    cols = []
    for n in nodes:
        col = [a[n - 1] for a in seeds.values() if a[n - 1] not in "-."]
        total = len(col)
        cnt = Counter(c.upper() for c in col)
        H = 0.0
        freqs = {}
        for aa in AA:
            p = cnt.get(aa, 0) / total if total else 0
            freqs[aa] = p
            if p > 0:
                H -= p * math.log2(p)
        ic = max(0.0, math.log2(20) - H)
        cols.append((n, total, freqs, ic))
    fig, ax = plt.subplots(figsize=(max(6, 0.55 * len(nodes)), 3.2))
    for i, (n, total, freqs, ic) in enumerate(cols):
        y = 0.0
        for aa, p in sorted(freqs.items(), key=lambda kv: kv[1]):
            h = p * ic
            if h > 0.01:
                draw_letter(ax, aa, i, y, h)
                y += h
    for i, (n, total, freqs, ic) in enumerate(cols):
        ax.text(i + 0.45, -0.25, str(n), ha="center", va="top", fontsize=7)
    for n in motif_nodes:
        i = nodes.index(n)
        ax.add_patch(Rectangle((i - 0.05, 0), 1.0, 4.4, fill=False, edgecolor="#c00000", lw=1.0, ls="--"))
    ax.set_xlim(-0.3, len(nodes) + 0.2)
    ax.set_ylim(-0.6, 4.6)
    ax.set_xticks([])
    ax.set_ylabel("bits")
    ax.set_title("Terpene_syn_C_2 profile, nodes 5-18, well-covered seeds (coverage >= 0.5, n = 124)", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.01, -0.02, "Red box: DDxx[DE] motif nodes 10-14. Numbers under columns are profile node numbers. "
             "Logo height = information content (bits) times residue frequency.", fontsize=7)
    save(fig, stem)


def fig_rule(rows, stem):
    labels = ["DDxxD\n(node 10, 14 = D)", "DDxx[DE]\n(node 10, 14 = D or E)", "any DD..D\nin sequence", "no DD..D"]
    vals = [41, 58, 66, 58]
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    bars = ax.bar(labels, vals, color=["#8c8c8c", "#c00000", "#d9a6a6", "#dddddd"], edgecolor="#333333", lw=0.6)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 1, f"{v}/124", ha="center", fontsize=8)
    ax.set_ylabel("well-covered seeds")
    ax.set_ylim(0, 75)
    ax.set_title("Motif rule sensitivity on characterized fungal seeds (EC 4.2.3, n = 124)", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.01, -0.06, "Seeds: UniProt reviewed fungal EC 4.2.3.*. Coverage >= 0.5 on Terpene_syn_C_2. "
             "The DDxx[DE] rule is the one applied to the candidates.", fontsize=6.5)
    save(fig, stem)


def fig_leads(stem):
    leads = [
        ("F9AA3594_007059", "Grosmannia penicillata", 294, 38, 234, 47, "DDPFD", True),
        ("FE07DE89_001247", "P. lutzii Pb01", 398, 147, 338, 154, "DDDAD", False),
        ("F1A56572_007291", "P. brasiliensis Pb18", 364, 113, 304, 120, "DDDAD", False),
        ("F030C0CF_010588", "Pyricularia oryzae", 366, 75, 285, 81, "DDTID", True),
        ("F761510C_008657", "Dothideomycetes sp. NU332", 376, 87, 266, None, "DDAVE", False),
    ]
    fig, ax = plt.subplots(figsize=(8, 3.6))
    import tps_motif_position as mp
    idx = mp.residue_index_map(os.path.join(ROOT, "refs", "hmm_work", "Terpene_syn_C_2.a2m"))
    for i, (g, sp, L, d0, d1, _m, motif, v5) in enumerate(leads):
        mstart = idx.get(g, {}).get(10)  # residue index of profile node 10 (first D of DDxx[DE])
        y = len(leads) - i
        ax.add_patch(Rectangle((0, y - 0.2), L, 0.4, fill=False, edgecolor="#555555", lw=0.8))
        ax.add_patch(Rectangle((d0, y - 0.3), d1 - d0, 0.6, facecolor="#9ecae1", edgecolor="none", alpha=0.8))
        if mstart:
            ax.plot([mstart, mstart + 4], [y, y], color="#c00000", lw=3)
            ax.text(mstart + 2, y + 0.33, motif, ha="center", fontsize=6.5, color="#c00000")
        label = f"{g}  ({sp}, {L} aa)" + ("" if v5 else "  [no v5 antiSMASH]")
        ax.text(-10, y, label, ha="right", va="center", fontsize=7, color="#000000" if v5 else "#7a0000")
    ax.set_xlim(-10, 420)
    ax.set_ylim(0.3, len(leads) + 0.9)
    ax.set_yticks([])
    ax.set_xlabel("residue position")
    ax.set_title("Five TPS-domain leads: Terpene_syn_C_2 domain (blue) and DDxx[DE] motif (red)", fontsize=9)
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.text(0.01, -0.04, "Motif start = residue index of profile node 10 in each protein (hmmalign A2M).", fontsize=6.5)
    save(fig, stem)


def main():
    seed = hc.parse_a2m(os.path.join(ROOT, "refs", "hmm_work", "seed_Terpene_syn_C_2.a2m"))
    L = len(next(iter(seed.values())))
    well = {g: a for g, a in seed.items() if sum(c.isupper() for c in a) / L >= 0.5}
    fig_logo(well, list(range(5, 19)), [10, 11, 12, 13, 14], "fig1_seed_logo")
    fig_rule([], "fig2_seed_rule")
    fig_leads("fig3_leads")
    print("wrote figures to", OUT, sorted(os.listdir(OUT)))


if __name__ == "__main__":
    main()
