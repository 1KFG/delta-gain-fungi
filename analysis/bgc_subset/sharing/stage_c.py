#!/usr/bin/python3.12
"""Stage C (no tree): within-order and within-genus sharing, one-genome-per-unit control, Hypocreales|Glomerellales pair view, identity glossary figure.
Reads results/ from stages A and B and the census. Writes figures to figures/out/ and tables to results/."""
import duckdb, numpy as np, pandas as pd, scipy.sparse as sp, os, sys, collections
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, leaves_list
from upsetlib import upset
CEN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/gcf_census_20261206"
R = "results"; F = "figures/out"; rng = np.random.default_rng(7)
rd = lambda p: f"read_csv('{p}',delim='\t',header=true,all_varchar=true,quote='')"
c = duckdb.connect()
units = c.sql(f"select * from {rd(R+'/units.tsv.gz')}").df(); ug = c.sql(f"select genome, unit from {rd(R+'/unit_genome.tsv.gz')}").df()
uidx = {u: i for i, u in enumerate(units.unit)}; U = len(units)
fam = c.sql(f"select gcf_id, locustag genome from {rd(CEN+'/gcf_regions.tsv.gz')}").df().merge(ug, on="genome")
fids = pd.Index(sorted(fam.gcf_id.unique())); Fn = len(fids)
pr = fam[["unit", "gcf_id"]].drop_duplicates()
X = sp.csr_matrix((np.ones(len(pr), np.int8), (pr.unit.map(uidx).to_numpy(), fids.get_indexer(pr.gcf_id))), shape=(U, Fn))
pg = fam[["genome", "gcf_id"]].drop_duplicates(); gl = pd.Index(sorted(ug.genome)); gidx = gl.get_indexer
Xg = sp.csr_matrix((np.ones(len(pg), np.int8), (gidx(pg.genome), fids.get_indexer(pg.gcf_id))), shape=(len(gl), Fn))
g2u = ug.set_index("genome").unit.reindex(gl).map(uidx).to_numpy()
nf = np.asarray(X.sum(1)).ravel(); named = ~units.unit.str.startswith("G:").to_numpy(); usable = named & (nf >= 5)
genus = units.genus.fillna("unknown").to_numpy(); ordr = units["order"].fillna("unknown").to_numpy()
print("units", U, "usable", usable.sum(), file=sys.stderr)
FS = 15

def rare_patterns(getX, groups, depth, draws, minc=2):
    """groups: list of unit-index arrays. Per draw: sample `depth` units per group; a family is in the group if >= minc sampled units carry it."""
    bits = (1 << np.arange(len(groups))).astype(np.int64); cnt = collections.defaultdict(list)
    for d in range(draws):
        XX = getX(); M = np.zeros((Fn, len(groups)), bool)
        for j, ix in enumerate(groups): M[:, j] = np.asarray(XX[rng.choice(ix, depth, replace=False)].sum(0)).ravel() >= minc
        code = M.astype(np.int64) @ bits
        for k, v in collections.Counter(code[code > 0].tolist()).items(): cnt[k].append(v)
    return {tuple(bool(k >> j & 1) for j in range(len(groups))): float(np.median(v + [0]*(draws-len(v)))) for k, v in cnt.items() if np.median(v + [0]*(draws-len(v))) > 0}

# ---- C0 glossary figure: what the four identities are
rows = [("Known cluster", "U1a", "Region whose best MIBiG match is a multigene entry", "BGC0000930 nivalenol cluster", "293 identities"),
        ("Known enzyme", "U1b", "Region whose best MIBiG match is a one-protein entry", "BGC0001248 clavaric acid", "56 identities"),
        ("Enzyme family", "U2a", "Core PKS/NRPS/terpene/DMATS protein family (50% id, 80% cov)", "GCF000011 siderophore NRPS", "21,532 identities"),
        ("Enzyme combination", "U2b", "The set of enzyme families found together in one region", "{GCF000011 + GCF000008}", "25,311 identities")]
fig, ax = plt.subplots(figsize=(15, 5)); ax.axis("off")
for i, (nm, code, what, ex, n) in enumerate(rows):
    y = 3 - i; ax.add_patch(plt.Rectangle((0, y+.05), 2.6, .85, color=["#2ca02c", "#98df8a", "#4292c6", "#9ecae1"][i]))
    ax.text(.05, y+.47, f"{nm}  ({code})", fontsize=FS+1, va="center", weight="bold"); ax.text(2.75, y+.62, what, fontsize=FS-2, va="center"); ax.text(2.75, y+.27, f"example: {ex}   |   {n}", fontsize=FS-3, va="center", color="#444")
ax.set_xlim(0, 10); ax.set_ylim(0, 4); plt.tight_layout(); plt.savefig(f"{F}/fig0_identity_glossary.png", dpi=150); plt.savefig(f"{F}/fig0_identity_glossary.pdf"); plt.close()

# ---- C1 within-order UpSet, sets = genera (usable units; top 8 genera with >=8 usable units; depth 8; family counts if >=2 of 8 units carry it)
DEP = 8; summ1 = []
for o in ["Hypocreales", "Agaricales", "Eurotiales", "Pleosporales"]:
    gc = pd.Series(genus[usable & (ordr == o)]).value_counts(); gl_ = list(gc[gc >= DEP].index[:8])
    if len(gl_) < 3: continue
    groups = [np.flatnonzero(usable & (genus == g)) for g in gl_]
    pats = rare_patterns(lambda: X, groups, DEP, 100)
    upset(pats, [f"{g} (n={len(ix)})" for g, ix in zip(gl_, groups)], f"{o}: core enzyme families shared among genera ({DEP} species per genus, median of 100 draws)", "families (median)", f"fig10_upset_genera_{o}", top=22, fs=FS)
    tot = sum(pats.values()); only = sum(v for m, v in pats.items() if sum(m) == 1)
    summ1.append(dict(order=o, genera="; ".join(gl_), families_median_sum=tot, in_one_genus_only=only, share_one_genus_only=only/tot))
pd.DataFrame(summ1).to_csv(f"{R}/within_order_genus_summary.tsv", sep="\t", index=False); print(pd.DataFrame(summ1).to_string(), file=sys.stderr)

# ---- C2 occupancy spectrum within genera with >=30 usable units (rarefied to 30 units)
gc = pd.Series(genus[usable]).value_counts(); big = [g for g in gc.index if gc[g] >= 30 and g != "unknown"]
bins = [(1, 1), (2, 4), (5, 9), (10, 19), (20, 30)]; blab = ["1 species", "2-4", "5-9", "10-19", "20-30"]
fig, axs = plt.subplots(2, 4, figsize=(20, 9)); axs = axs.ravel(); sp_rows = []
for a, g in zip(axs, big):
    ix = np.flatnonzero(usable & (genus == g)); H = np.zeros((50, len(bins)))
    for d in range(50):
        cc = np.asarray(X[rng.choice(ix, 30, replace=False)].sum(0)).ravel()
        H[d] = [((cc >= lo) & (cc <= hi)).sum() for lo, hi in bins]
    m = H.mean(0); a.bar(range(len(bins)), m, color="#4292c6", yerr=[m-H.min(0), H.max(0)-m], capsize=4); a.set_xticks(range(len(bins))); a.set_xticklabels(blab, fontsize=FS-3)
    a.set_title(f"{g} ({len(ix)} species)", fontsize=FS); a.tick_params(labelsize=FS-3)
    for i, v in enumerate(m): a.text(i, v, f"{v:,.0f}", ha="center", va="bottom", fontsize=FS-4)
    sp_rows.append(dict(genus=g, n_usable_units=len(ix), **{f"fams_in_{l}": v for l, v in zip(blab, m)}))
for a in axs[len(big):]: a.axis("off")
fig.supxlabel("number of the 30 sampled species that carry the family (50 draws; bar = mean, whisker = min to max)", fontsize=FS-2); fig.supylabel("core enzyme families", fontsize=FS)
plt.tight_layout(); plt.savefig(f"{F}/fig11_genus_occupancy.png", dpi=150); plt.savefig(f"{F}/fig11_genus_occupancy.pdf"); plt.close()
pd.DataFrame(sp_rows).to_csv(f"{F}/fig11_genus_occupancy.csv", index=False)

# ---- C3 presence heatmaps within genera (rows = species, clustered by shared families; this is NOT a phylogeny)
for g in ["Fusarium", "Aspergillus", "Colletotrichum", "Penicillium", "Trichoderma"]:
    ix = np.flatnonzero(usable & (genus == g)); Xs = X[ix]; keepc = np.asarray(Xs.sum(0)).ravel() >= 2; M = Xs[:, keepc].toarray().astype(bool)
    cs = M.sum(0); M = M[:, np.argsort(-cs)]; lk = linkage(M, "average", metric="jaccard"); o = leaves_list(lk); M = M[o]
    fig, ax = plt.subplots(figsize=(15, 10)); ax.imshow(M, aspect="auto", cmap="Greys", interpolation="nearest")
    ax.set_xlabel(f"{M.shape[1]} core enzyme families carried by 2+ species, most widespread first", fontsize=FS); ax.set_xticks([])
    if len(ix) <= 60: ax.set_yticks(range(len(ix))); ax.set_yticklabels(units.unit.to_numpy()[ix][o], fontsize=9)
    else: ax.set_yticks([]); ax.set_ylabel(f"{len(ix)} species (rows ordered by similarity of family sets, not by phylogeny)", fontsize=FS)
    ax.set_title(f"{g}: which species carry which core enzyme families", fontsize=FS+1, loc="left"); plt.tight_layout(); plt.savefig(f"{F}/fig12_presence_{g}.png", dpi=130); plt.savefig(f"{F}/fig12_presence_{g}.pdf"); plt.close()

# ---- C4 shared fraction by genus (depth 15; >=24 genera with >=15 usable units)
tot_all = np.asarray(X.sum(0)).ravel(); res = []
gc15 = pd.Series(genus[usable]).value_counts(); gens = [g for g in gc15.index if gc15[g] >= 15 and g != "unknown"]
for g in gens:
    ix = np.flatnonzero(usable & (genus == g)); gm = genus == g; o_ = ordr[ix[0]]
    out_tot = np.asarray(X[~gm].sum(0)).ravel(); out_ord = np.asarray(X[(ordr == o_) & ~gm].sum(0)).ravel() if o_ != "unknown" else out_tot*0
    out_other_order = out_tot - out_ord; D = []
    for d in range(50):
        cc = np.asarray(X[rng.choice(ix, 15, replace=False)].sum(0)).ravel(); f = cc >= 2; n = f.sum()
        a1 = (f & (out_tot == 0)).sum(); a3 = (f & (out_other_order > 0)).sum(); a2 = n - a1 - a3; D.append([a1/n, a2/n, a3/n, n])
    D = np.array(D); res.append(dict(genus=g, order=o_, n_usable=len(ix), fams_median=np.median(D[:, 3]), genus_only=D[:, 0].mean(), order_only=D[:, 1].mean(), beyond_order=D[:, 2].mean(), go_lo=D[:, 0].min(), go_hi=D[:, 0].max()))
r4 = pd.DataFrame(res).sort_values(["order", "genus_only"]); r4.to_csv(f"{F}/fig13_genus_shared_fraction.csv", index=False)
fig, ax = plt.subplots(figsize=(13, 0.42*len(r4)+2)); y = np.arange(len(r4)); l = np.zeros(len(r4))
for col, lab, cc_ in [("genus_only", "seen in this genus only", "#d95f02"), ("order_only", "also in other genera of the order", "#7570b3"), ("beyond_order", "also in other orders", "#1b9e77")]:
    ax.barh(y, r4[col], left=l, color=cc_, label=lab); l += r4[col].to_numpy()
ax.set_yticks(y); ax.set_yticklabels([f"{g} ({o}, n={n})" for g, o, n in zip(r4.genus, r4.order, r4.n_usable)], fontsize=FS-4); ax.invert_yaxis()
ax.set_xlabel("share of core enzyme families found in 15 sampled species (50 draws, family needs 2+ species)", fontsize=FS-2); ax.legend(fontsize=FS-3, loc="lower center", bbox_to_anchor=(.5, 1.0), ncol=3); ax.tick_params(axis="x", labelsize=FS-3)
plt.tight_layout(); plt.savefig(f"{F}/fig13_genus_shared_fraction.png", dpi=150); plt.savefig(f"{F}/fig13_genus_shared_fraction.pdf"); plt.close()

# ---- C5 UpSet B control: one random genome per species unit; drop the orders with <100 families
big14 = [o for o, n in pd.Series(ordr).value_counts().items() if n >= 149 and o != "unknown"]
fo = {o: int((np.asarray(X[ordr == o].sum(0)).ravel() > 0).sum()) for o in big14}; keepo = [o for o in big14 if fo[o] >= 100]; print("order family totals", fo, file=sys.stderr)
groups = [np.flatnonzero(ordr == o) for o in keepo]
def one_genome():
    pick = pd.Series(np.arange(len(gl))).groupby(g2u).apply(lambda s: s.iloc[rng.integers(len(s))]).to_numpy();
    Z = sp.csr_matrix(Xg[pick]); order_ = np.argsort(g2u[pick]); inv = np.empty(U, int); inv[g2u[pick]] = np.arange(len(pick)); return Z[inv]
for tag, getX in [("unit_matrix", lambda: X), ("one_genome_per_unit", one_genome)]:
    pats = rare_patterns(getX, groups, 149, 40)
    upset(pats, keepo, f"Core enzyme families shared among orders ({tag.replace('_',' ')}; 149 species per order, median of 40 draws)", "families (median)", f"fig14_upsetB_{tag}", top=25, fs=FS)

# ---- C6 Hypocreales | Glomerellales pair view
H = np.asarray(X[ordr == "Hypocreales"].sum(0)).ravel(); G = np.asarray(X[ordr == "Glomerellales"].sum(0)).ravel(); shared = (H >= 2) & (G >= 2)
others = [o for o, n in pd.Series(ordr).value_counts().items() if n >= 10 and o not in ("Hypocreales", "Glomerellales", "unknown")]
n_other = np.zeros(Fn, int)
for o in others: n_other += (np.asarray(X[ordr == o].sum(0)).ravel() >= 2)
m = pd.read_csv(f"{R}/u2a_to_mibig.tsv.gz", sep="\t").set_index("gcf_id").reindex(fids)
t = pd.DataFrame(dict(gcf_id=fids, n_hypocreales=H, n_glomerellales=G, n_other_orders_with_2plus=n_other, n_regions=m.n_regions.to_numpy(), top_mibig=m.top_acc.to_numpy(), n_multigene_hits=m.n_multigene.to_numpy()))[shared]
t["mibig_class"] = np.select([t.n_multigene_hits > 0, t.top_mibig.notna()], ["multigene MIBiG hit", "only one-protein or weak hits"], "no MIBiG hit")
t.sort_values("n_other_orders_with_2plus").to_csv(f"{R}/hypocreales_glomerellales_shared_families.tsv", sep="\t", index=False)
fig, axs = plt.subplots(1, 2, figsize=(16, 6)); vals = np.where(t.n_other_orders_with_2plus >= 10, 10, t.n_other_orders_with_2plus)
axs[0].hist(vals, bins=np.arange(-.5, 11.5), color="#4292c6"); axs[0].set_xlabel("other orders (of %d with 10+ species) that also carry the family in 2+ species" % len(others), fontsize=FS-2); axs[0].set_ylabel(f"families shared by Hypocreales and Glomerellales (n={len(t)})", fontsize=FS-2)
axs[0].set_xticks(range(11)); axs[0].set_xticklabels([str(i) for i in range(10)] + ["10+"], fontsize=FS-3); axs[0].tick_params(labelsize=FS-3)
vc = t.mibig_class.value_counts(); axs[1].bar(vc.index, vc.values, color=["#2ca02c", "#bbbbbb", "#555555"][:len(vc)]); axs[1].tick_params(labelsize=FS-4); axs[1].set_ylabel("families", fontsize=FS-2)
for i, v in enumerate(vc.values): axs[1].text(i, v, str(v), ha="center", va="bottom", fontsize=FS-2)
plt.tight_layout(); plt.savefig(f"{F}/fig15_hypocreales_glomerellales.png", dpi=150); plt.savefig(f"{F}/fig15_hypocreales_glomerellales.pdf"); plt.close()
print(len(t), "shared families;", (t.n_other_orders_with_2plus == 0).sum(), "in no other order;", vc.to_dict(), file=sys.stderr); print("done", file=sys.stderr)
