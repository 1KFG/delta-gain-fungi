#!/usr/bin/python3.12
"""Stage A summaries and figures from results/identity_stats_all.parquet. Writes tables and figures/out/*."""
import pandas as pd, numpy as np, sys, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = "results"; F = "figures/out"; os.makedirs(F, exist_ok=True)
df = pd.read_parquet(f"{R}/identity_stats_all.parquet")
ORD = ["single_unit","genus","family","order","class","phylum","multi_phylum"]
NAMES = {"U1a":"U1a MIBiG multigene (non-edge)","U1b":"U1b MIBiG one-protein (non-edge)","U2a":"U2a core-protein family","U2b":"U2b core-family set"}
rows = []
for t, g in df.groupby("typ"):
    for col in ["lca_rank","robust_rank"]:
        s = g.groupby(col).agg(identities=("id","size"), regions=("n_regions","sum")).reindex(ORD).fillna(0)
        s["id_share"] = s.identities/s.identities.sum(); s["region_share"] = s.regions/s.regions.sum()
        s.insert(0,"rank_def",col); s.insert(0,"typ",t); rows.append(s.reset_index().rename(columns={col:"span"}))
span = pd.concat(rows); span.to_csv(f"{R}/span_summary.tsv", sep="\t", index=False)
# three singleton definitions
sg = []
for t, g in df.groupby("typ"):
    sg.append(dict(typ=t, identities=len(g), regions=int(g.n_regions.sum()),
      one_region=(g.n_regions==1).mean(), one_genome=(g.n_genomes==1).mean(), one_unit=(g.n_units==1).mean(), one_genus=((g.n_genus<=1)).mean(),
      regions_in_one_unit_ids=g.loc[g.n_units==1,"n_regions"].sum()/g.n_regions.sum(), regions_in_one_genus_ids=g.loc[g.n_genus<=1,"n_regions"].sum()/g.n_regions.sum(),
      regions_in_one_region_ids=g.loc[g.n_regions==1,"n_regions"].sum()/g.n_regions.sum()))
pd.DataFrame(sg).to_csv(f"{R}/singleton_definitions.tsv", sep="\t", index=False)
col = {"single_unit":"#bbbbbb","genus":"#9ecae1","family":"#4292c6","order":"#fdae6b","class":"#e6550d","phylum":"#a63603","multi_phylum":"#54278f"}
# Fig 1: shares by robust span, ids and regions side by side
fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
types = list(NAMES)
for a, key, ttl in [(ax[0],"id_share","share of identities"),(ax[1],"region_share","share of regions")]:
    bottom = np.zeros(len(types))
    for sp in ORD:
        v = [span[(span.typ==t)&(span.rank_def=="robust_rank")&(span.span==sp)][key].sum() for t in types]
        a.bar(range(len(types)), v, bottom=bottom, color=col[sp], label=sp, width=.7); bottom += v
    a.set_xticks(range(len(types))); a.set_xticklabels([NAMES[t].replace(" (non-edge)","").replace(" ","\n",1) for t in types], fontsize=8); a.set_title(ttl, fontsize=10)
ax[1].legend(title="robust span", fontsize=8, bbox_to_anchor=(1.01,1), loc="upper left")
plt.tight_layout(); plt.savefig(f"{F}/fig1_span_shares.png", dpi=200); plt.savefig(f"{F}/fig1_span_shares.pdf"); plt.close()
span[span.rank_def=="robust_rank"].to_csv(f"{F}/fig1_span_shares.csv", index=False)
# Fig 2: 2-D hist n_units vs robust span
fig, ax = plt.subplots(1, 4, figsize=(15, 3.6), sharey=True)
bins = [1,2,3,5,10,30,100,300,1000,1e5]
for a, t in zip(ax, types):
    g = df[df.typ==t]; H = np.zeros((len(ORD), len(bins)-1))
    for i, sp in enumerate(ORD):
        H[i] = np.histogram(g.loc[g.robust_rank==sp,"n_units"], bins=bins)[0]
    a.imshow(np.log10(H+1), aspect="auto", cmap="Blues", origin="upper")
    for i in range(H.shape[0]):
        for j in range(H.shape[1]):
            if H[i,j]: a.text(j, i, f"{int(H[i,j]):,}", ha="center", va="center", fontsize=6)
    a.set_xticks(range(len(bins)-1)); a.set_xticklabels(["1","2","3-4","5-9","10-29","30-99","100-299","300-999","1000+"], rotation=60, fontsize=7)
    a.set_yticks(range(len(ORD))); a.set_yticklabels(ORD, fontsize=8); a.set_title(NAMES[t], fontsize=8); a.set_xlabel("carrier species units")
plt.tight_layout(); plt.savefig(f"{F}/fig2_span_by_size.png", dpi=200); plt.savefig(f"{F}/fig2_span_by_size.pdf"); plt.close()
# MIBiG map summary
m = pd.read_csv(f"{R}/u2a_to_mibig.tsv.gz", sep="\t")
mm = dict(families=len(m), with_any_hit=int((m.n_with_hit>0).sum()), with_multigene_hit=int((m.n_multigene>0).sum()), with_gt1_accession=int((m.n_acc>1).sum()),
  hit_frac_ge_half=int((m.n_with_hit/m.n_regions>=.5).sum()))
pd.Series(mm).to_csv(f"{R}/u2a_mibig_summary.tsv", sep="\t", header=False)
print(pd.read_csv(f"{R}/singleton_definitions.tsv", sep="\t").to_string()); print(span[span.rank_def=="robust_rank"].to_string()); print(mm)
