#!/usr/bin/env python3
"""Compare the code-12 (CUG=Ser) pilot antiSMASH runs with the v5 snapshot.

Inputs (all paths relative to the terpene_evolution folder unless absolute):
  cug_pilot/compare/v5_regions.tsv   v5 regions for the pilot genomes (DuckDB export)
  cug_pilot/compare/v5_genes.tsv     v5 region genes for the pilot genomes (DuckDB export)
  cug_pilot/results/<ID>.regions.tsv.gz, <ID>.cds.tsv.gz, <ID>.known.tsv.gz  pilot outputs
  EBC_share/antismash_v5_20261127/mibig_hits_v5.tsv.gz  v5 MIBiG hits (all genomes)
  pilot_genomes.tsv                  pilot manifest (first column = genome ID)

Outputs (cug_pilot/compare/):
  compare_by_genome.tsv   one row per genome: counts and match flags
  compare_regions.tsv     one row per region present in either run
  compare_genes.tsv       one row per gene present in either run
  compare_mibig.tsv       one row per (genome, record, region, MIBiG accession) present in either run

Matching keys:
  region: (genome, record, start, end) -- region numbers can change, coordinates should not
  gene:   gene ID (v5 gene_id = pilot locus_tag)
  MIBiG:  (genome, record, start, end, accession) via the region key

Gate (PLAN.md section 8a, D1): identical regions, products, subtype labels and MIBiG hits
in all pilot genomes -> no full rerun. Any difference -> rerun all terpene genomes with code 12.

Standard library only. Gzipped inputs are read directly.
"""
import csv
import gzip
import os
import re
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # analysis/terpene_evolution
# Defaults are the 10-genome pilot. Override with: --manifest FILE --results DIR --out DIR
MANIFEST = os.path.join(ROOT, "pilot_genomes.tsv")
PILOT = os.path.join(ROOT, "cug_pilot", "results")
COMP = os.path.join(ROOT, "cug_pilot", "compare")
V5 = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127"
MIBIG_TOPN = 3  # pilot extractor default (--minimal writes top-3 MIBiG hits per region)


def read_tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def norm_functions(s):
    """Sort the '|'-joined label list so order differences do not count."""
    return "|".join(sorted(x for x in (s or "").split("|") if x))


def main():
    global MANIFEST, PILOT, COMP
    args = sys.argv[1:]
    for flag, name in (("--manifest", "MANIFEST"), ("--results", "PILOT"), ("--out", "COMP")):
        if flag in args:
            i = args.index(flag)
            globals()[name] = os.path.abspath(args[i + 1])
            del args[i:i + 2]
    # the manifest may have a header; genome IDs are the first column of rows matching the ID pattern
    # genome ID = column 1, or column 2 when the manifest has a 'bundle' header (cug_full/manifest.tsv)
    with open(MANIFEST) as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    col = 1 if lines and lines[0][0] == "bundle" else 0
    genomes = [r[col] for r in lines if len(r) > col and re.fullmatch(r"F[0-9A-F]{6,8}", r[col])]

    # v5 exports for these genomes are written by scripts/export_v5_subset.sh into COMP
    v5_reg = read_tsv(os.path.join(COMP, "v5_regions.tsv"))
    v5_gene = read_tsv(os.path.join(COMP, "v5_genes.tsv"))
    v5_mibig = read_tsv(os.path.join(V5, "mibig_hits_v5.tsv.gz"))

    by_g_v5_reg = defaultdict(dict)
    for r in v5_reg:
        by_g_v5_reg[r["genome"]][(r["record"], int(r["start"]), int(r["end"]))] = r
    by_g_v5_gene = defaultdict(dict)
    for r in v5_gene:
        by_g_v5_gene[r["genome"]][r["gene_id"]] = r
    # The pilot extractor writes the top 3 MIBiG hits per region (extract_antismash_subset.py,
    # --minimal). Its `rank` column equals v5 `antismash_rank`. The v5 export keeps up to 5 hits
    # per region, so the v5 side is capped at antismash_rank <= 3 to compare like with like.
    by_g_v5_mibig = defaultdict(set)
    v5_mibig_all = defaultdict(int)
    for r in v5_mibig:
        if r["genome"] in genomes:
            v5_mibig_all[r["genome"]] += 1
            if int(r["antismash_rank"]) <= MIBIG_TOPN:
                by_g_v5_mibig[r["genome"]].add((r["record"], r["region"], r["mibig_accession"]))

    summary, reg_rows, gene_rows, mibig_rows = [], [], [], []

    for g in genomes:
        p_reg = read_tsv(os.path.join(PILOT, f"{g}.regions.tsv.gz"))
        p_cds = read_tsv(os.path.join(PILOT, f"{g}.cds.tsv.gz"))
        p_known = read_tsv(os.path.join(PILOT, f"{g}.known.tsv.gz"))

        p_reg_map = {}
        for r in p_reg:
            p_reg_map[(r["record"], int(r["start"]), int(r["end"]))] = r
        v_reg_map = by_g_v5_reg[g]

        keys = set(p_reg_map) | set(v_reg_map)
        n_match = n_prod_diff = n_edge_diff = 0
        for k in sorted(keys):
            v = v_reg_map.get(k)
            p = p_reg_map.get(k)
            status = "both" if (v and p) else ("v5_only" if v else "pilot_only")
            if status == "both":
                n_match += 1
                prod_same = v["products"] == p["products"]
                edge_same = (v["contig_edge"] or "").lower() == (p["contig_edge"] or "").lower()
                if not prod_same:
                    n_prod_diff += 1
                if not edge_same:
                    n_edge_diff += 1
            else:
                prod_same = edge_same = ""
            reg_rows.append({
                "genome": g, "record": k[0], "start": k[1], "end": k[2], "status": status,
                "v5_region": v["region"] if v else "", "pilot_region": p["region"] if p else "",
                "v5_products": v["products"] if v else "", "pilot_products": p["products"] if p else "",
                "products_same": prod_same, "contig_edge_same": edge_same,
            })

        # genes
        v_genes = by_g_v5_gene[g]
        p_genes = {r["locus_tag"]: r for r in p_cds}
        gkeys = set(v_genes) | set(p_genes)
        n_gene_both = n_gene_v5 = n_gene_pilot = n_kind_diff = n_fun_diff = 0
        for gid in sorted(gkeys):
            v = v_genes.get(gid)
            p = p_genes.get(gid)
            if v and p:
                status = "both"
                n_gene_both += 1
                kind_same = v["gene_kind"] == p["gene_kind"]
                fun_same = norm_functions(v["functions"]) == norm_functions(p["functions"])
                n_kind_diff += (not kind_same)
                n_fun_diff += (not fun_same)
            else:
                status = "v5_only" if v else "pilot_only"
                kind_same = fun_same = ""
                if v:
                    n_gene_v5 += 1
                else:
                    n_gene_pilot += 1
            gene_rows.append({
                "genome": g, "gene_id": gid, "status": status,
                "v5_kind": v["gene_kind"] if v else "", "pilot_kind": p["gene_kind"] if p else "",
                "kind_same": kind_same,
                "v5_functions": v["functions"] if v else "",
                "pilot_functions": p["functions"] if p else "",
                "functions_same": fun_same,
            })

        # MIBiG (pilot: accession by record and region number; v5: same keys)
        p_mibig = set()
        for r in p_known:
            if r.get("mibig_accession"):
                p_mibig.add((r["record"], r["region"], r["mibig_accession"]))
        v_mibig = by_g_v5_mibig[g]
        mkeys = v_mibig | p_mibig
        n_mibig_both = 0
        for k in sorted(mkeys):
            status = "both" if (k in v_mibig and k in p_mibig) else ("v5_only" if k in v_mibig else "pilot_only")
            if status == "both":
                n_mibig_both += 1
            mibig_rows.append({"genome": g, "record": k[0], "region": k[1], "mibig_accession": k[2], "status": status})

        n_v5_reg = len(v_reg_map)
        n_p_reg = len(p_reg_map)
        summary.append({
            "genome": g,
            "v5_regions": n_v5_reg, "pilot_regions": n_p_reg,
            "regions_both": n_match,
            "regions_v5_only": sum(1 for r in reg_rows if r["genome"] == g and r["status"] == "v5_only"),
            "regions_pilot_only": sum(1 for r in reg_rows if r["genome"] == g and r["status"] == "pilot_only"),
            "products_diff": n_prod_diff, "contig_edge_diff": n_edge_diff,
            "v5_genes": len(v_genes), "pilot_genes": len(p_genes),
            "genes_both": n_gene_both, "genes_v5_only": n_gene_v5, "genes_pilot_only": n_gene_pilot,
            "gene_kind_diff": n_kind_diff, "functions_diff": n_fun_diff,
            "mibig_v5": len(v_mibig), "mibig_pilot": len(p_mibig), "mibig_both": n_mibig_both,
            "mibig_diff": len(mkeys) - n_mibig_both,
        })

    os.makedirs(COMP, exist_ok=True)

    def write(name, rows):
        with open(os.path.join(COMP, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write("compare_by_genome.tsv", summary)
    write("compare_regions.tsv", reg_rows)
    write("compare_genes.tsv", gene_rows)
    write("compare_mibig.tsv", mibig_rows)

    # gate verdict
    any_diff = []
    for s in summary:
        bad = {k: s[k] for k in ("regions_v5_only", "regions_pilot_only", "products_diff", "contig_edge_diff",
                                 "genes_v5_only", "genes_pilot_only", "gene_kind_diff", "functions_diff",
                                 "mibig_diff") if s[k]}
        if bad:
            any_diff.append((s["genome"], bad))
    print(f"genomes compared: {len(summary)}")
    for s in summary:
        print(f"{s['genome']}\tregions v5={s['v5_regions']} pilot={s['pilot_regions']} both={s['regions_both']}"
              f"\tgenes v5={s['v5_genes']} pilot={s['pilot_genes']} both={s['genes_both']}"
              f"\tmibig v5={s['mibig_v5']} pilot={s['mibig_pilot']} both={s['mibig_both']}")
    if any_diff:
        print("\nDIFFERENCES (D1 gate fails for these genomes):")
        for g, bad in any_diff:
            print(f"  {g}: {bad}")
        print("D1 gate: FAILED -> rerun all terpene genomes with code 12")
    else:
        print("\nD1 gate: PASSED -> no full rerun needed for the sampled genomes")


if __name__ == "__main__":
    sys.exit(main())
