#!/usr/bin/python3.12
"""Stage E: how the sharing results change with the MMseqs2 identity level (30, 50, 70% identity; 80% coverage).
Unit of counting = protein cluster of core PKS/NRPS/terpene/DMATS proteins (all core proteins, edge regions included, so the 50% row differs from the census family table)."""
import duckdb, pandas as pd, numpy as np, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
CEN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/gcf_census_20261206"; R = "results"; F = "figures/out"
rd = lambda p: f"read_csv('{p}',delim='\t',header=true,all_varchar=true,quote='')"
c = duckdb.connect(); c.execute("set threads=8; set memory_limit='20GB'")
c.execute(f"create table ug as select g.genome, g.unit, u.genus, u.\"order\" ord, u.phylum from {rd(R+'/unit_genome.tsv.gz')} g join {rd(R+'/units.tsv.gz')} u using(unit)")
files = {30: "mmseqs_thr/clu30_cluster.tsv.gz", 50: CEN + "/clu50_cluster.tsv.gz", 70: "mmseqs_thr/clu70_cluster.tsv.gz"}; rows = []
for pid, f in files.items():
    c.execute(f"create or replace table m as select column0 rep, column1 mem from read_csv('{f}',delim='\t',header=false,all_varchar=true,quote='')")
    c.execute("create or replace table s as select rep, count(*) n_prot, count(distinct unit) n_units, count(distinct genus) n_genus, count(distinct ord) n_order, count(distinct phylum) n_phylum from (select m.rep, ug.* from m join ug on ug.genome = regexp_replace(m.mem,'_[0-9]+$','')) group by rep")
    r = c.sql("select count(*) n_clusters, avg((n_units=1)::int) in_1_unit, avg((n_genus>=2)::int) in_2plus_genera, avg((n_order>=2)::int) in_2plus_orders, avg((n_phylum>=2)::int) in_2plus_phyla, median(n_units) median_units, sum((n_units=1)::int*n_prot)*1.0/sum(n_prot) proteins_in_1_unit_clusters from s").df().iloc[0].to_dict()
    r["identity"] = pid; r["n_proteins"] = c.sql("select count(*) from m").fetchone()[0]; rows.append(r)
d = pd.DataFrame(rows)[["identity", "n_proteins", "n_clusters", "in_1_unit", "proteins_in_1_unit_clusters", "in_2plus_genera", "in_2plus_orders", "in_2plus_phyla", "median_units"]]
d.to_csv(f"{R}/mmseqs_identity_levels.tsv", sep="\t", index=False); print(d.round(4).to_string())
fig, ax = plt.subplots(figsize=(10, 6)); x = np.arange(3)
for col, lab, cl in [("in_1_unit", "clusters seen in 1 species unit", "#d95f02"), ("in_2plus_genera", "clusters in 2+ genera", "#7570b3"), ("in_2plus_orders", "clusters in 2+ orders", "#1b9e77"), ("in_2plus_phyla", "clusters in 2+ phyla", "#4292c6")]:
    ax.plot(x, d[col], "o-", color=cl, label=lab, lw=2.5, ms=9)
    for xi, v in zip(x, d[col]): ax.text(xi, v, f" {v:.1%}", fontsize=12, va="bottom")
ax.set_xticks(x); ax.set_xticklabels([f"{i}% identity\n({int(n):,} clusters)" for i, n in zip(d.identity, d.n_clusters)], fontsize=13); ax.set_ylabel("share of protein clusters", fontsize=14); ax.tick_params(axis="y", labelsize=12); ax.legend(fontsize=12)
plt.tight_layout(); plt.savefig(f"{F}/fig21_identity_levels.png", dpi=130); plt.savefig(f"{F}/fig21_identity_levels.pdf"); plt.close()
