#!/usr/bin/env python3.12
"""Per-genome copy matrix for the pigment pathways (melanin, mycosporine, carotenoid), from placed calls and search hits.

PROVISIONAL. Step 8 of the census (bin/build_matrix.py) wraps one assigned file and one flags file. The pigment runs have
one assigned file per step in different folders, no quality flags (step 4 flags were not run) and 5 re-annotated genomes whose
protein ids need prefix aliases. This script gathers the assigned files named in a config TSV, maps the aliases, and calls
pathway_census.matrix.build_matrix (same rules, same columns) once per pathway set. With an empty flags table every copy is
`copy_unknown`; `copy_raw` is the number of `assigned` proteins and is the copy number used downstream.

Config TSV columns: pathway_set, pathway_yaml, step, root, source, label, caveat.
  source = path under the root's results dir to an assigned.*.tsv, or `hits` (search hits, NOT placed; copy = distinct hit proteins).
  --root KEY=results_dir (repeatable).
Genome table rows: every genome of the genome table. `has_proteins` is set True only for genomes with status `searched` in
the search folder of the pathway set (--search-dir pathway_set=dir), so a genome that was not searched is not counted as zero.
Hit-only steps are written to a separate long table (hits_copy) because the matrix rules count `assigned` rows only.
Outputs in --out-dir: <pathway_set>_copy_matrix.PROVISIONAL.tsv.zst (all steps of the set that have assigned rows) and
<pathway_set>_hit_copies.PROVISIONAL.tsv.zst; <pathway_set>_matrix_counts.tsv (row counts per step).
Inputs may be plain, .gz or .zst. No BASH_SOURCE use. Run with /usr/bin/python3.12.
"""
from __future__ import annotations

import argparse
import csv
import glob
import io
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pathway_census.matrix import DEFAULT_REQUIRE, build_matrix  # noqa: E402


def read_tsv(path, **kw) -> pd.DataFrame:
    p = str(path)
    if p.endswith(".zst"):
        raw = subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout
        return pd.read_csv(io.BytesIO(raw), sep="\t", comment="#", low_memory=False, **kw)
    return pd.read_csv(p, sep="\t", comment="#", low_memory=False, **kw)


def write_zst(df: pd.DataFrame, path: Path):
    plain = str(path)[:-4]
    df.to_csv(plain, sep="\t", index=False)
    subprocess.run(["zstd", "-q", "-f", "-T4", "--rm", plain, "-o", str(path)], check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", type=Path, required=True)
    ap.add_argument("--root", action="append", required=True)
    ap.add_argument("--search-dir", action="append", required=True, help="PATHWAY_SET=dir with searched.chunk*.tsv and candidates.chunk*.tsv.zst. PATHWAY_SET:STEP=dir overrides the folder of the candidates of one hit-only step (the searched genomes still come from PATHWAY_SET=dir).")
    ap.add_argument("--genomes", type=Path, required=True, help="genomes.tsv.zst (locustag, has_proteins, ...)")
    ap.add_argument("--prefix-aliases", type=Path, required=True)
    ap.add_argument("--pathway-set", action="append", required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    a = ap.parse_args()
    roots = dict(x.split("=", 1) for x in a.root)
    sdirs = dict(x.split("=", 1) for x in a.search_dir)
    cfg = pd.read_csv(a.config, sep="\t", dtype=str, keep_default_na=False)
    gen0 = read_tsv(a.genomes)
    al = pd.read_csv(a.prefix_aliases, sep="\t", dtype=str)
    alias = dict(zip(al.alias_prefix, al.locustag))
    a.out_dir.mkdir(parents=True, exist_ok=True)

    for ps in a.pathway_set:
        c = cfg[cfg.pathway_set == ps]
        sd = Path(sdirs[ps])
        st = pd.concat([pd.read_csv(f, sep="\t", dtype=str, comment="#") for f in sorted(glob.glob(str(sd / "searched.chunk*.tsv")))])
        status = st.groupby("locustag").status.agg(lambda s: set(s))
        searched = {g for g, s in status.items() if s == {"searched"}}
        gen = gen0[["locustag", "has_proteins"]].copy()
        gen["has_proteins"] = gen.locustag.isin(searched)
        print(f"[{ps}] genome table {len(gen)}; searched {len(searched)}; searched and in table {int(gen.has_proteins.sum())}", file=sys.stderr)

        frames, counts, hitrows = [], [], []
        for _, r in c.iterrows():
            if r.source == "hits":
                hd = Path(sdirs.get(f"{ps}:{r.step}", sd))
                cand = pd.concat([read_tsv(f, usecols=["protein_id", "step_id"]) for f in sorted(glob.glob(str(hd / "candidates.chunk*.tsv.zst")))])
                cand = cand[cand.step_id == r.step].drop_duplicates()
                cand["locustag"] = [alias.get(p.split("_")[0], p.split("_")[0]) for p in cand.protein_id]
                h = cand.groupby("locustag").protein_id.nunique().rename("hit_copies").reset_index()
                h["step_id"] = r.step
                hitrows.append(h)
                counts.append(dict(step=r.step, source="hits", rows_total=len(cand), rows_assigned=0, rows_dropped_unknown_prefix=0, genomes_with_call=h.locustag.nunique()))
                continue
            asg = read_tsv(Path(roots[r.root]) / r.source)
            asg = asg[asg.step_id == r.step].copy()
            n_tot = len(asg)
            asg = asg[asg.label == "assigned"].copy()
            # map alias prefixes: rewrite the protein id prefix to the genome table locus tag
            parts = asg.protein_id.str.partition("_")
            asg["protein_id"] = parts[0].map(lambda x: alias.get(x, x)) + parts[1] + parts[2]
            known = asg.protein_id.str.split("_").str[0].isin(set(gen.locustag))
            n_drop = int((~known).sum())
            asg = asg[known]
            frames.append(asg[["protein_id", "step_id", "label"]])
            counts.append(dict(step=r.step, source=r.source, rows_total=n_tot, rows_assigned=len(asg) + n_drop,
                               rows_dropped_unknown_prefix=n_drop, genomes_with_call=asg.protein_id.str.split("_").str[0].nunique()))
        if frames:
            asg_all = pd.concat(frames)
            steps = [s for s in c.step if s in set(asg_all.step_id) or (c[c.step == s].source.iloc[0] != "hits")]
            pw = SimpleNamespace(id=ps, steps=[SimpleNamespace(id=s) for s in steps])
            # assigned rows in a genome without has_proteins would raise; report instead
            lt = asg_all.protein_id.str.split("_").str[0]
            bad = lt[~lt.isin(searched)]
            if len(bad):
                print(f"[{ps}] assigned rows in not-searched genomes dropped: {len(bad)}", file=sys.stderr)
                asg_all = asg_all[lt.isin(searched)]
            flags = pd.DataFrame(columns=["protein_id", "step_id", "truncated", "contam_suspect", "hap_dup_suspect"])
            m = build_matrix(asg_all, flags, gen, pw, require=DEFAULT_REQUIRE)
            write_zst(m, a.out_dir / f"{ps}_copy_matrix.PROVISIONAL.tsv.zst")
            print(f"[{ps}] matrix rows {len(m)} = {m.locustag.nunique()} genomes x {m.step_id.nunique()} steps; "
                  f"searched genomes {int(m.drop_duplicates('locustag').has_proteins.sum())}", file=sys.stderr)
        if hitrows:
            write_zst(pd.concat(hitrows), a.out_dir / f"{ps}_hit_copies.PROVISIONAL.tsv.zst")
        pd.DataFrame(counts).to_csv(a.out_dir / f"{ps}_matrix_counts.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
