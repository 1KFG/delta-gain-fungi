#!/usr/bin/env python3
"""Test whether taxonomy can stand in for a tree as the row order of a class-level heatmap. PROVISIONAL.

Inputs: Newick trees (tip label = LOCUSTAG of a genus representative), species.parquet (taxonomy), a class-count table
(CLASS, PHYLUM, n_genomes; step_presence_by_class.tsv), --min-n.
Outputs in --out-dir:
  tree_inventory.tsv        per tree: file, md5, tips, tips with a class label, tips with no taxonomy row, rooted (root has 2 children)
  class_monophyly_<tree>.tsv per class with >= 1 tip: tips, mrca_clade_tips, foreign_tips (tips in the MRCA clade of another class
                              or with no label), monophyletic (foreign_tips == 0), phylum_of_foreign (counts)
  class_order_compare.tsv   per class (n_genomes >= min-n): taxonomy rank, tree rank for each tree, tips, monophyletic flags
  class_order_stats.txt     Kendall tau and block statistics
Class order from taxonomy (rule T): phylum by total genomes descending; within phylum, subphylum by genomes descending (unlabelled last);
within subphylum, class by genomes descending. Genome counts are from the class-count table.
Class order from a tree (rule R): ladderize the rooted tree (smaller child clade first, ties by first tip label), number tips
left to right, rank classes by the median tip number of their tips.
Python only; Bio.Phylo for parsing. Run with /usr/bin/python3.12.
"""
from __future__ import annotations

import argparse
import hashlib
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import Phylo
from scipy.stats import kendalltau


def load(path):
    t = Phylo.read(str(path), "newick")
    return t


def tip_sets(tree):
    """Return (tips in left-to-right order after ladderize, dict clade id -> frozenset of tips) via post-order."""
    # sizes
    size = {}

    def sz(c):
        if c.is_terminal():
            size[id(c)] = 1
            return 1
        s = sum(sz(ch) for ch in c.clades)
        size[id(c)] = s
        return s

    sys_limit = __import__("sys").getrecursionlimit()
    __import__("sys").setrecursionlimit(max(sys_limit, 10000))
    sz(tree.root)

    def first(c):
        return first(c.clades[0]) if not c.is_terminal() else c.name

    def lad(c):
        if c.is_terminal():
            return
        c.clades.sort(key=lambda x: (size[id(x)], min(t.name for t in x.get_terminals())))
        for ch in c.clades:
            lad(ch)

    lad(tree.root)
    tips = [t.name for t in tree.get_terminals()]
    idx = {n: i for i, n in enumerate(tips)}
    sets = {}

    def mk(c):
        if c.is_terminal():
            sets[id(c)] = 1 << idx[c.name]
            return sets[id(c)]
        v = 0
        for ch in c.clades:
            v |= mk(ch)
        sets[id(c)] = v
        return v

    mk(tree.root)
    return tips, idx, sets


def analyse(path, tax, name):
    tree = load(path)
    tips, idx, sets = tip_sets(tree)
    lab = {t: tax.get(t) for t in tips}
    rooted = len(tree.root.clades) == 2
    rows = []
    # bit mask per class
    cmask = {}
    for t in tips:
        c = (lab[t] or (None, None))[0]
        if c:
            cmask[c] = cmask.get(c, 0) | (1 << idx[t])
    # MRCA by smallest clade whose mask contains class mask
    clades = list(tree.find_clades())
    clades.sort(key=lambda c: bin(sets[id(c)]).count("1"))
    for c, m in cmask.items():
        n = bin(m).count("1")
        for cl in clades:
            if sets[id(cl)] & m == m:
                mr = sets[id(cl)]
                break
        total = bin(mr).count("1")
        foreign = [tips[i] for i in range(len(tips)) if (mr >> i) & 1 and not (m >> i) & 1]
        ph = Counter((lab[t] or ("(no label)", "(no label)"))[1] if lab[t] else "(no taxonomy)" for t in foreign)
        cls = Counter((lab[t] or ("(no label)",))[0] if lab[t] else "(no taxonomy)" for t in foreign)
        rows.append(dict(CLASS=c, tips=n, mrca_clade_tips=total, foreign_tips=total - n, monophyletic=int(total == n),
                         foreign_phyla=";".join(f"{k}:{v}" for k, v in ph.most_common()),
                         foreign_classes_top3=";".join(f"{k}:{v}" for k, v in cls.most_common(3))))
    # maximal pure clades (all tips carry the same class label): fragments per class and the largest fragment
    frag = {}
    cl_of = {t: (lab[t][0] if lab[t] and lab[t][0] else None) for t in tips}

    def pure(c):
        ts = c.get_terminals()
        ls = {cl_of[t.name] for t in ts}
        return (ls.pop() if len(ls) == 1 else None), len(ts)

    stack = [tree.root]
    while stack:
        c = stack.pop()
        k, n = pure(c)
        if k is not None:
            frag.setdefault(k, []).append(n)
        elif not c.is_terminal():
            stack.extend(c.clades)
    mono = pd.DataFrame(rows).sort_values("tips", ascending=False)
    mono["pure_fragments"] = mono.CLASS.map(lambda k: len(frag.get(k, [])))
    mono["largest_fragment_tips"] = mono.CLASS.map(lambda k: max(frag.get(k, [0])))
    mono["largest_fragment_frac"] = (mono.largest_fragment_tips / mono.tips).round(3)
    # tree order of classes: median tip number
    med = {c: float(pd.Series([idx[t] for t in tips if (lab[t] or (None,))[0] == c]).median()) for c in cmask}
    info = dict(file=str(path), md5=hashlib.md5(Path(path).read_bytes()).hexdigest(), tips=len(tips),
                tips_with_class=sum(1 for t in tips if lab[t] and lab[t][0]), tips_no_taxonomy_row=sum(1 for t in tips if lab[t] is None),
                rooted=int(rooted))
    return info, mono, med


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", action="append", required=True, help="NAME=path.nwk (repeatable)")
    ap.add_argument("--species-parquet", required=True)
    ap.add_argument("--class-counts", required=True)
    ap.add_argument("--min-n", type=int, default=25)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    import duckdb
    sp = duckdb.connect().execute(
        f"select LOCUSTAG, \"CLASS\", PHYLUM, SUBPHYLUM from read_parquet('{a.species_parquet}')").df()
    tax = {r.LOCUSTAG: (r.CLASS, r.PHYLUM) for r in sp.itertuples()}
    sub = {r.CLASS: r.SUBPHYLUM for r in sp.dropna(subset=["CLASS"]).itertuples()}
    cc = pd.read_csv(a.class_counts, sep="\t")[["CLASS", "PHYLUM", "n_genomes"]]
    cc = cc[(cc.CLASS != "(no label)") & (cc.n_genomes >= a.min_n)].copy()
    ph_n = cc.groupby("PHYLUM").n_genomes.sum()
    cc["SUBPHYLUM"] = cc.CLASS.map(sub).fillna("(none)")
    sp_n = cc.groupby(["PHYLUM", "SUBPHYLUM"]).n_genomes.sum().rename("sub_n").reset_index()
    cc = cc.merge(sp_n, on=["PHYLUM", "SUBPHYLUM"])
    cc["ph_n"] = cc.PHYLUM.map(ph_n)
    cc["sub_none"] = (cc.SUBPHYLUM == "(none)").astype(int)
    cc = cc.sort_values(["ph_n", "PHYLUM", "sub_none", "sub_n", "SUBPHYLUM", "n_genomes"], ascending=[False, True, True, False, True, False])
    cc["tax_rank"] = range(1, len(cc) + 1)
    infos, monos, meds = [], {}, {}
    for spec in a.tree:
        name, p = spec.split("=", 1)
        info, mono, med = analyse(p, tax, name)
        info["name"] = name
        infos.append(info)
        mono.to_csv(out / f"class_monophyly_{name}.tsv", sep="\t", index=False)
        monos[name], meds[name] = mono, med
        cc[f"tips_{name}"] = cc.CLASS.map(mono.set_index("CLASS").tips).fillna(0).astype(int)
        cc[f"mono_{name}"] = cc.CLASS.map(mono.set_index("CLASS").monophyletic)
        cc[f"foreign_{name}"] = cc.CLASS.map(mono.set_index("CLASS").foreign_tips)
        m = cc.CLASS.map(med)
        cc[f"tree_median_tip_{name}"] = m
        cc[f"tree_rank_{name}"] = m.rank(method="first")
        cc[f"frag_{name}"] = cc.CLASS.map(mono.set_index("CLASS").pure_fragments)
        cc[f"largest_frag_frac_{name}"] = cc.CLASS.map(mono.set_index("CLASS").largest_fragment_frac)
        # the direction of a ladderized order is arbitrary: flip it when it runs against the taxonomy order
        d0 = cc.dropna(subset=[f"tree_rank_{name}"])
        if kendalltau(d0.tax_rank, d0[f"tree_rank_{name}"])[0] < 0:
            cc[f"tree_rank_{name}"] = cc[f"tree_rank_{name}"].max() + 1 - cc[f"tree_rank_{name}"]
    pd.DataFrame(infos).to_csv(out / "tree_inventory.tsv", sep="\t", index=False)
    cc.to_csv(out / "class_order_compare.tsv", sep="\t", index=False)
    lines = []
    for name in monos:
        d = cc.dropna(subset=[f"tree_rank_{name}"])
        tau, pv = kendalltau(d.tax_rank, d[f"tree_rank_{name}"])
        # block statistics: number of phylum changes when classes are listed in each order
        def n_breaks(order_col, key):
            s = d.sort_values(order_col)[key].tolist()
            return sum(1 for i in range(1, len(s)) if s[i] != s[i - 1]), len(set(s))
        b_tax_ph, nph = n_breaks("tax_rank", "PHYLUM")
        b_tree_ph, _ = n_breaks(f"tree_rank_{name}", "PHYLUM")
        b_tax_sp, nsp = n_breaks("tax_rank", "SUBPHYLUM")
        b_tree_sp, _ = n_breaks(f"tree_rank_{name}", "SUBPHYLUM")
        mono_all = monos[name]
        lines.append(f"tree {name}: classes shown {len(d)} of {len(cc)}; Kendall tau (taxonomy rank vs tree rank) {tau:.3f} (p {pv:.2g})")
        lines.append(f"  phylum breaks along the list: taxonomy order {b_tax_ph}, tree order {b_tree_ph}, minimum possible {nph - 1}")
        lines.append(f"  subphylum breaks along the list: taxonomy order {b_tax_sp}, tree order {b_tree_sp}, minimum possible {nsp - 1}")
        lines.append(f"  classes (all, any size) with >=1 tip: {len(mono_all)}; with >=2 tips: {(mono_all.tips >= 2).sum()}; "
                     f"monophyletic among those with >=2 tips: {int(mono_all[mono_all.tips >= 2].monophyletic.sum())}")
        sh = d[d[f"tips_{name}"] >= 2]
        lines.append(f"  shown classes with >=2 tips: {len(sh)}; monophyletic: {int(sh[f'mono_{name}'].sum())}; not monophyletic: "
                     f"{', '.join(f'{r.CLASS}({int(r._asdict()[f'foreign_{name}'])} foreign of {r._asdict()[f'tips_{name}']} tips)' for r in sh.itertuples() if r._asdict()[f'mono_{name}'] == 0)}")
        for ph, g in d.groupby("PHYLUM"):
            if len(g) >= 4:
                t2, p2 = kendalltau(g.tax_rank, g[f"tree_rank_{name}"])
                lines.append(f"  within {ph} ({len(g)} classes): Kendall tau {t2:.3f} (p {p2:.2g}), after orienting the tree order like the taxonomy order")
        fr = sh.sort_values("n_genomes", ascending=False)
        lines.append("  pure fragments per shown class with >=2 tips (class: fragments, largest fragment as fraction of tips): " +
                     "; ".join(f"{r.CLASS}: {r._asdict()[f'frag_{name}']}, {r._asdict()[f'largest_frag_frac_{name}']}" for r in fr.itertuples()))
        phmed = d.groupby("PHYLUM")[f"tree_rank_{name}"].median().sort_values()
        lines.append("  phylum order by median tree rank of its classes: " + " > ".join(phmed.index))
        lines.append(f"  shown classes with 0 tips in the tree: {', '.join(d[d[f'tips_{name}'] == 0].CLASS) or 'none'}; with 1 tip: {', '.join(d[d[f'tips_{name}'] == 1].CLASS) or 'none'}")
    (out / "class_order_stats.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
