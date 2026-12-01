#!/usr/bin/env python3
"""Clade-by-step heatmap (Proposal A of the 2026-11-28 layout review). PROVISIONAL. Works for any pathway set of the copy matrix.

Rows are classes with at least --min-n searched genomes, grouped in phylum bands. Columns are steps grouped under module headers
(pathway_modules.DRAFT.tsv). Cell colour is the fraction of searched genomes of the class with at least one call. The dot in the
cell has an area that grows with the median copy number among the genomes that have the step (target steps only). Steps whose label
is not `target` (family present, search hit only) are drawn in grey with hatching. A side bar gives the genome count of the class.

Inputs
  --matrix        <set>_copy_matrix.PROVISIONAL.tsv.zst (bin/build_pigment_copy_matrix.py): locustag, step_id, copy_raw, has_proteins
  --hit-copies    optional <set>_hit_copies.PROVISIONAL.tsv.zst for steps with source `hits`
  --steps-config  copy_matrix_steps.tsv (pathway_set, step, label, caveat, dagger); `dagger` = yes is written by reports/pigment_heatmap/bin/dagger_rule.py
  --modules       pathway_modules.DRAFT.tsv (step, pathway, module, module_order, step_order)
  --species-parquet, --class-order (class_order_compare.tsv from class_order_tree_vs_taxonomy.py), --order taxonomy|tree
Outputs in --out-dir: <name>.png (200 dpi), <name>.svg, <name>.pdf, <name>.tsv (the table behind the figure, every class of the table, `shown` column),
and <name>.numbers.txt (counts for the caption). Presence = at least one `assigned` protein (copy_raw >= 1); a hit-only step = at least one hit row.
Genomes that were not searched are not in any denominator. Python 3.12 with pandas, duckdb, matplotlib. No BASH_SOURCE use.
"""
from __future__ import annotations

import argparse
import io
import subprocess
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Circle, Rectangle  # noqa: E402
from matplotlib.textpath import TextPath  # noqa: E402

BLUE = LinearSegmentedColormap.from_list("blue", ["#eef3fb", "#9ecae1", "#2171b5", "#08306b"])
GREY = LinearSegmentedColormap.from_list("grey", ["#f3f2ef", "#c9c8c2", "#8a8985", "#52514e"])
INK, INK2, SURFACE, RULE = "#0b0b0b", "#52514e", "#fcfcfb", "#d7d6d1"
PHYLUM_COL = {"Ascomycota": "#7b6aa8", "Basidiomycota": "#d98a3d", "Mucoromycota": "#4aa38a", "Glomeromycota": "#a3a84a",
              "Mortierellomycota": "#c9677a", "Kickxellomycota": "#b08d57", "Chytridiomycota": "#6f7f8f", "Neocallimastigomycota": "#8f6f5f"}
PATHWAY_TITLE = {"melanin_dhn": "DHN melanin", "melanin_ldopa": "L-DOPA melanin", "mycosporine": "Mycosporine", "carotenoid": "Carotenoid"}


def read_zst(path) -> pd.DataFrame:
    p = str(path)
    if p.endswith(".zst"):
        raw = subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout
        return pd.read_csv(io.BytesIO(raw), sep="\t", low_memory=False)
    return pd.read_csv(p, sep="\t", low_memory=False)


def build_table(a):
    cfg = pd.read_csv(a.steps_config, sep="\t", dtype=str, keep_default_na=False)
    cfg = cfg[cfg.pathway_set == a.set]
    mod = pd.read_csv(a.modules, sep="\t", dtype=str, comment="#")
    mod = mod[mod.step.isin(cfg.step)].copy()
    mod["module_order"] = mod.module_order.astype(int)
    mod["step_order"] = mod.step_order.astype(int)
    steps = cfg.merge(mod[["step", "module", "module_order", "step_order"]], on="step", how="left")
    steps["module"] = steps.module.fillna("(unassigned)")
    steps["module_order"] = steps.module_order.fillna(999).astype(int)
    steps["step_order"] = steps.step_order.fillna(999).astype(int)
    steps = steps.sort_values(["module_order", "step_order"]).reset_index(drop=True)

    m = read_zst(a.matrix)
    gen = m[["locustag", "has_proteins"]].drop_duplicates()
    assert gen.locustag.is_unique
    import duckdb
    sp = duckdb.connect().execute(
        f"select LOCUSTAG as locustag, PHYLUM, SUBPHYLUM, \"CLASS\" as CLASS from read_parquet('{a.species_parquet}')").df()
    gen = gen.merge(sp, on="locustag", how="left")
    s = gen[gen.has_proteins].copy()  # searched genomes only
    s["CLASS"] = s.CLASS.fillna("(no label)")
    copies = m.pivot(index="locustag", columns="step_id", values="copy_raw")
    if a.hit_copies and Path(a.hit_copies).exists():
        h = read_zst(a.hit_copies)
        for st, g in h.groupby("step_id"):
            copies[st] = g.set_index("locustag").hit_copies.reindex(copies.index).fillna(0).astype(int)
    rows = []
    cls_info = s.groupby("CLASS").agg(n_genomes=("locustag", "size"), PHYLUM=("PHYLUM", lambda x: x.mode().iloc[0] if x.notna().any() else "(no label)"),
                                      n_phyla=("PHYLUM", "nunique"), SUBPHYLUM=("SUBPHYLUM", lambda x: x.mode().iloc[0] if x.notna().any() else "(none)"))
    for cl, gi in s.groupby("CLASS"):
        c = copies.loc[gi.locustag]
        for _, st in steps.iterrows():
            v = c[st.step]
            w = v[v >= 1]
            rows.append(dict(CLASS=cl, PHYLUM=cls_info.loc[cl, "PHYLUM"], step=st.step, module=st.module, label=st.label,
                             n_genomes=len(v), n_with=len(w), frac=len(w) / len(v),
                             median_copy_with=float(w.median()) if len(w) else np.nan, max_copy=int(v.max())))
    t = pd.DataFrame(rows)
    return t, steps, cls_info, len(s), int(len(gen) - len(s))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", required=True)
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--hit-copies")
    ap.add_argument("--steps-config", required=True)
    ap.add_argument("--modules", required=True)
    ap.add_argument("--species-parquet", required=True)
    ap.add_argument("--class-order", required=True)
    ap.add_argument("--tree-col", default="tree_rank_primary_rooted_1613")
    ap.add_argument("--order", choices=["taxonomy", "tree"], default="taxonomy")
    ap.add_argument("--min-n", type=int, default=25)
    ap.add_argument("--footnote", action="append", default=[], help="extra legend line (repeatable)")
    ap.add_argument("--note-below", action="append", default=[], help="extra full-width line under the legend (repeatable)")
    ap.add_argument("--name", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    t, steps, ci, n_searched, n_not = build_table(a)
    co = pd.read_csv(a.class_order, sep="\t")
    # row order: only classes in the order table (those with >= min-n genomes and a class label)
    shown = ci[(ci.n_genomes >= a.min_n) & (ci.index != "(no label)")].copy()
    shown["SUBPHYLUM"] = shown.SUBPHYLUM
    miss = set(shown.index) - set(co.CLASS)
    assert not miss, f"classes missing from the class-order table: {miss}"
    co = co[co.CLASS.isin(shown.index)].copy()
    key = "tax_rank" if a.order == "taxonomy" else a.tree_col
    co = co.sort_values(key)
    if a.order == "tree":
        # keep phylum bands together: the tree order is only used inside the taxonomy phylum order
        ph_rank = co.groupby("PHYLUM").tax_rank.min().rank(method="first")
        co["_ph"] = co.PHYLUM.map(ph_rank)
        co = co.sort_values(["_ph", key])
    classes = list(co.CLASS)
    t["shown"] = t.CLASS.isin(classes).astype(int)
    t["row_order"] = t.CLASS.map({c: i + 1 for i, c in enumerate(classes)})
    t.sort_values(["row_order", "step"], na_position="last").to_csv(out / f"{a.name}.tsv", sep="\t", index=False, float_format="%.4f")

    # ---- figure ----
    plt.rcParams.update({"font.family": "DejaVu Sans", "hatch.linewidth": 0.7, "pdf.fonttype": 42})
    nrow, ncol = len(classes), len(steps)
    cw, rh, gap_mod, gap_pw = 0.50, 0.30, 0.14, 0.30
    x_ph, w_ph = 0.15, 1.30
    x_cls = x_ph + w_ph + 0.14 + 1.75  # right edge of the class labels
    x0 = x_cls + 0.12
    # column x positions
    xs, mods = [], []
    x = x0
    prev_mod, prev_pw = None, None
    pw_of = dict(zip(pd.read_csv(a.modules, sep="\t", comment="#", dtype=str).step, pd.read_csv(a.modules, sep="\t", comment="#", dtype=str).pathway))
    for _, st in steps.iterrows():
        pw = pw_of.get(st.step, a.set)
        if prev_mod is not None and st.module != prev_mod:
            x += gap_pw if pw != prev_pw else gap_mod
        xs.append(x)
        mods.append((st.module, pw))
        x += cw
        prev_mod, prev_pw = st.module, pw
    x_end = x
    x_bar = x_end + 0.35
    bar_w = 1.25
    W = x_bar + bar_w + 0.6
    def step_name(st):
        return st.step + (" †" if st.get("dagger", "") == "yes" else "") + (" ‡" if st.label == "single_ref" else "")
    # header band sized to the longest rotated step name (at most 1.35 in, the old fixed size)
    longest = max(TextPath((0, 0), step_name(st), size=7.2).get_extents().width / 72 for _, st in steps.iterrows())
    h_step = min(1.35, longest + 0.14)
    h_mod, h_pw = 0.62, 0.30
    y0 = h_pw + h_mod + h_step + 0.1
    # footnote lines are wrapped to the figure width (about 0.047 in per character at 6.6 pt); the legend height follows from the line counts
    narrow = x_ph + 8.1 + 5.0 > W
    xd_ = x_ph if narrow else x_ph + 8.1
    wrap_fn = [ln for fn in a.footnote for ln in textwrap.wrap(fn, max(40, int((W - xd_ - 0.3) / 0.047)), break_long_words=False)]
    wrap_nb = [ln for fn in a.note_below for ln in textwrap.wrap(fn, max(40, int((W - x_ph - 0.3) / 0.047)), break_long_words=False)]
    DAG = "† the target holds nearly all candidate proteins of the step (at least 95% of the placed candidates), so the call is close to an HMM hit."
    has_dag = "dagger" in steps.columns and (steps.dagger == "yes").any()
    dag_lines = textwrap.wrap(DAG, max(40, int((W - xd_ - 0.3) / 0.047)), break_long_words=False) if has_dag else []
    dx = 0.19 * max(0, len(dag_lines) - 1)  # extra height when the dagger line wraps
    has_ref = any(st.label == "single_ref" for _, st in steps.iterrows())
    n_fn_lines = len(wrap_fn) + (1 if has_ref else 0) + int(round(dx / 0.19))
    leg_h = (1.0 if narrow else 0.0) + max(1.0 if not narrow else 0.0, 1.16 + 0.19 * (n_fn_lines + 1)) + 0.2 + 0.19 * len(wrap_nb)
    H = y0 + nrow * rh + 0.35 + leg_h + 0.25
    fig = plt.figure(figsize=(W, H), dpi=200, facecolor=SURFACE)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")
    tt = t.set_index(["CLASS", "step"])

    # phylum bands
    r = 0
    ph_rows = []
    for ph, g in co.groupby("PHYLUM", sort=False):
        ph_rows.append((ph, r, len(g)))
        r += len(g)
    for ph, r0, n in ph_rows:
        ax.add_patch(Rectangle((x_ph + w_ph + 0.02, y0 + r0 * rh + 0.02), 0.10, n * rh - 0.04, color=PHYLUM_COL.get(ph, "#888"), lw=0))
        ax.text(x_ph + w_ph, y0 + (r0 + n / 2) * rh, ph, ha="right", va="center", fontsize=6.8, color=INK2)
        if r0 > 0:
            ax.plot([x_ph, x_end], [y0 + r0 * rh] * 2, color=RULE, lw=0.6)
    # cells
    caveat = dict(zip(steps.step, steps.caveat))
    for i, cl in enumerate(classes):
        yy = y0 + i * rh
        nn = int(shown.loc[cl, "n_genomes"])
        ax.text(x_cls, yy + rh / 2, cl, ha="right", va="center", fontsize=7.6, color=INK)
        for j, st in steps.iterrows():
            r_ = tt.loc[(cl, st.step)]
            f = r_.frac
            hatched = st.label not in ("target", "single_ref")
            col = (GREY if hatched else BLUE)(min(1.0, f))
            ax.add_patch(Rectangle((xs[j] + 0.012, yy + 0.012), cw - 0.024, rh - 0.024, facecolor=col, edgecolor="#6b6a66" if hatched else col,
                                   hatch="////" if hatched else None, lw=0.0 if not hatched else 0.0))
            if hatched:  # hatch lines in a colour that keeps contrast on both light and dark grey
                ax.add_patch(Rectangle((xs[j] + 0.012, yy + 0.012), cw - 0.024, rh - 0.024, facecolor="none", edgecolor="#ffffff" if f > 0.55 else "#8a8985", hatch="////", lw=0))
            if f > 0:
                lab = "<1" if f < 0.005 else f"{100 * f:.0f}"
                dark = f > 0.5
                ax.text(xs[j] + 0.045, yy + rh / 2, lab, ha="left", va="center", fontsize=5.8, color="#ffffff" if dark else INK,
                        bbox=dict(facecolor=col, edgecolor="none", pad=0.4, alpha=0.9) if hatched else None)
            if not hatched and r_.n_with > 0:
                m_ = r_.median_copy_with
                rad = 0.03 * np.sqrt(min(max(m_, 1.0), 6.0))
                ax.add_patch(Circle((xs[j] + cw - 0.12, yy + rh / 2), rad, facecolor="#ffffff" if f > 0.5 else INK, edgecolor=INK if f > 0.5 else "#ffffff", lw=0.4))
        # genome-count bar (log scale)
        L = bar_w * np.log10(nn) / np.log10(6000)
        ax.add_patch(Rectangle((x_bar, yy + 0.06), L, rh - 0.12, color="#8a8985", lw=0))
        ax.text(x_bar + L + 0.04, yy + rh / 2, f"{nn:,}", ha="left", va="center", fontsize=6.4, color=INK2)
    ax.text(x_bar, y0 - 0.06, "Searched genomes\n(log scale)", ha="left", va="bottom", fontsize=6.8, color=INK2)
    # headers
    for j, st in steps.iterrows():
        nm = step_name(st)
        ax.text(xs[j] + cw / 2, y0 - 0.08, nm, rotation=90, ha="center", va="bottom", fontsize=7.2, color=INK2 if st.label not in ("target", "single_ref") else INK)
    # module and pathway headers
    ytop_mod = h_pw
    seen = []
    for (mname, pw), grp in pd.DataFrame({"j": range(ncol), "m": [m[0] for m in mods], "p": [m[1] for m in mods]}).groupby(["m", "p"], sort=False):
        j0, j1 = grp.j.min(), grp.j.max()
        xa, xb = xs[j0] + 0.01, xs[j1] + cw - 0.01
        label = mname.split(": ", 1)[-1]
        width_chars = max(11, int((xb - xa) / 0.062))
        ax.plot([xa, xb], [ytop_mod + h_mod - 0.04] * 2, color=INK2, lw=0.9)
        ax.text((xa + xb) / 2, ytop_mod + h_mod - 0.08, "\n".join(textwrap.wrap(label, width_chars, break_long_words=False)), ha="center", va="bottom", fontsize=6.6, color=INK, linespacing=1.05)
        seen.append((pw, xa, xb))
    pws = {}
    for pw, xa, xb in seen:
        lo, hi = pws.get(pw, (xa, xb))
        pws[pw] = (min(lo, xa), max(hi, xb))
    for pw, (xa, xb) in pws.items():
        ax.text((xa + xb) / 2, h_pw - 0.04, PATHWAY_TITLE.get(pw, pw), ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=INK)
        ax.plot([xa, xb], [h_pw - 0.02] * 2, color=INK, lw=1.2)
    # legend
    yl = y0 + nrow * rh + 0.35
    ax.text(x_ph, yl, "Cell colour and number: percent of the class's searched genomes with at least one call", fontsize=7, color=INK, va="top")
    for k in range(60):
        ax.add_patch(Rectangle((x_ph + 0.0 + k * 0.025, yl + 0.18), 0.025, 0.14, color=BLUE(k / 59), lw=0))
    ax.text(x_ph, yl + 0.36, "0", fontsize=6.4, color=INK2, va="top")
    ax.text(x_ph + 1.5, yl + 0.36, "100", fontsize=6.4, color=INK2, va="top", ha="right")
    ax.text(x_ph + 1.6, yl + 0.25, "blue: placed in the target clade of the step's tree", fontsize=6.6, color=INK2, va="center")
    # grey definition (once)
    for k in range(60):
        ax.add_patch(Rectangle((x_ph + k * 0.025, yl + 0.52), 0.025, 0.14, facecolor=GREY(k / 59), edgecolor="none"))
    ax.add_patch(Rectangle((x_ph, yl + 0.52), 1.5, 0.14, facecolor="none", edgecolor="#8a8985", hatch="////", lw=0))
    ax.text(x_ph + 1.6, yl + 0.59, "grey with hatching: no placed call (family present or search hit only). The percent is defined in the notes below.",
            fontsize=6.6, color=INK2, va="center")
    # dot legend
    xd = x_ph + 8.1
    yr = yl
    if xd + 5.0 > W:  # narrow figure: put the second legend block below the first
        xd, yr = x_ph, yr + 1.0
    ax.text(xd, yr, "Dot area: median copies among genomes with the step (blue steps only)", fontsize=7, color=INK, va="top")
    for k, mv in enumerate([1, 2, 3, 4, 6]):
        cx = xd + 0.2 + k * 0.55
        ax.add_patch(Circle((cx, yr + 0.30), 0.03 * np.sqrt(mv), facecolor=INK, edgecolor="none"))
        ax.text(cx, yr + 0.50, f"{mv}" + ("+" if mv == 6 else ""), fontsize=6.4, color=INK2, ha="center", va="top")
    for k, ln in enumerate(dag_lines):  # dagger column is generated: reports/pigment_heatmap/bin/dagger_rule.py
        ax.text(xd, yr + 0.78 + 0.19 * k, ln, fontsize=6.6, color=INK2, va="top")
    ax.text(xd, yr + 0.97 + dx, f"Rows: classes with {a.min_n} or more searched genomes; order: {a.order} (phylum bands).", fontsize=6.6, color=INK2, va="top")
    for k, fn in enumerate(wrap_fn):
        ax.text(xd, yr + 1.16 + dx + 0.19 * k, fn, fontsize=6.6, color=INK2, va="top")
    if has_ref:
        ax.text(xd, yr + 1.16 + dx + 0.19 * len(wrap_fn), "‡ placed in a clade bounded by a few labelled leaves (single-reference step), not an ortholog set.", fontsize=6.6, color=INK2, va="top")
    ybot = max(yl + 1.0, yr + 1.16 + 0.19 * (n_fn_lines + 1)) + 0.2
    for k, fn in enumerate(wrap_nb):
        ax.text(x_ph, ybot + 0.19 * k, fn, fontsize=6.6, color=INK2, va="top")
    fig.savefig(out / f"{a.name}.png", dpi=200, facecolor=SURFACE)
    fig.savefig(out / f"{a.name}.svg", facecolor=SURFACE)
    fig.savefig(out / f"{a.name}.pdf", facecolor=SURFACE)  # live text (TrueType 42), for archival and caption links
    plt.close(fig)

    # numbers for the caption
    allc = ci.copy()
    dropped = allc[~allc.index.isin(classes)]
    lines = [f"set {a.set}; searched genomes {n_searched}; genomes in the table but not searched {n_not}",
             f"classes (incl. '(no label)') {len(allc)}; shown {len(classes)} (>= {a.min_n} genomes, with a class label); not shown {len(dropped)} groups with {int(dropped.n_genomes.sum())} genomes "
             f"(of which '(no label)' {int(allc.loc['(no label)', 'n_genomes']) if '(no label)' in allc.index else 0})",
             f"genomes in shown classes {int(shown.n_genomes.sum())}; row order {a.order}", f"classes with more than one phylum label: {int((allc.n_phyla > 1).sum())}"]
    (out / f"{a.name}.numbers.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
