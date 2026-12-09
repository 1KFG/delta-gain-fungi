#!/usr/bin/python3.12
"""Stage D (no tree): the follow-up analyses listed in REPORT section 8.
D1 rarefaction with one genome per species unit; D2 accessory share inside species (10+ genomes); D3 Chao2 richness per order and genus;
D4 per-family patchiness lead list; D5 key figures with enzyme combinations (U2b); D6 contig-edge sensitivity for the MIBiG identities."""
import duckdb, numpy as np, pandas as pd, scipy.sparse as sp, os, sys, collections
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from upsetlib import upset
EXP = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/results/antismash_merged/20261127/export"
CEN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/gcf_census_20261206"
R = "results"; F = "figures/out"; rng = np.random.default_rng(11); FS = 14
rd = lambda p: f"read_csv('{p}',delim='\t',header=true,all_varchar=true,quote='')"
c = duckdb.connect(); c.execute("set threads=8; set memory_limit='30GB'")
units = c.sql(f"select * from {rd(R+'/units.tsv.gz')}").df(); ug = c.sql(f"select genome, unit from {rd(R+'/unit_genome.tsv.gz')}").df()
uidx = {u: i for i, u in enumerate(units.unit)}; U = len(units)
fam = c.sql(f"select gcf_id, locustag genome, record, region::int region from {rd(CEN+'/gcf_regions.tsv.gz')}").df().merge(ug, on="genome")
fids = pd.Index(sorted(fam.gcf_id.unique())); Fn = len(fids)
pr = fam[["unit", "gcf_id"]].drop_duplicates()
X = sp.csr_matrix((np.ones(len(pr), np.int8), (pr.unit.map(uidx).to_numpy(), fids.get_indexer(pr.gcf_id))), shape=(U, Fn))
pg = fam[["genome", "gcf_id"]].drop_duplicates(); gl = pd.Index(sorted(ug.genome))
Xg = sp.csr_matrix((np.ones(len(pg), np.int8), (gl.get_indexer(pg.genome), fids.get_indexer(pg.gcf_id))), shape=(len(gl), Fn))
g2u = ug.set_index("genome").unit.reindex(gl).map(uidx).to_numpy(); gord = np.argsort(g2u, kind="stable"); cnt = np.bincount(g2u, minlength=U); gstart = np.r_[0, np.cumsum(cnt)[:-1]]
assert (cnt > 0).all()
def one_genome(): return Xg[gord[gstart + (rng.random(U) * cnt).astype(int)]]   # row u = one random genome of unit u
nf = np.asarray(X.sum(1)).ravel(); named = ~units.unit.str.startswith("G:").to_numpy(); usable = named & (nf >= 5)
genus = units.genus.fillna("unknown").to_numpy(); ordr = units["order"].fillna("unknown").to_numpy(); phy = units.phylum.fillna("unknown").to_numpy()
print("units", U, "genomes", len(gl), "families", Fn, file=sys.stderr)
ocount = pd.Series(ordr).value_counts(); ocount = ocount[ocount.index != "unknown"]
big = [o for o in ocount[ocount >= 149].index if (np.asarray(X[ordr == o].sum(0)).ravel() > 0).sum() >= 100]

# ---------------- D1 rarefaction, units vs one genome per unit
def first_two(Xo, pos):
    coo = Xo.tocoo(); p = pos[coo.row]; o = np.lexsort((p, coo.col)); col = coo.col[o]; pp = p[o]
    idx = np.flatnonzero(np.r_[True, col[1:] != col[:-1]]); first = pp[idx]; nxt = idx + 1; has2 = nxt < len(col); has2[has2] &= col[nxt[has2]] == col[idx[has2]]
    return first, np.where(has2, pp[np.minimum(nxt, len(col) - 1)], np.inf)
DR = 20; curves = {}; rows = []
for var in ["units", "one genome per unit"]:
    acc = {o: [] for o in big}
    for d in range(DR):
        M = X if var == "units" else one_genome()
        for o in big:
            ix = np.flatnonzero(ordr == o); n = len(ix); grid = np.unique(np.r_[np.arange(5, n, max(1, n // 40)), n]); pos = np.empty(n); pos[rng.permutation(n)] = np.arange(n) + 1
            f, s = first_two(M[ix], pos); acc[o].append(([(f <= g).sum() for g in grid], [(s <= g).sum() for g in grid], grid))
    for o in big:
        Dm = np.array([a[0] for a in acc[o]]); Sm = np.array([a[1] for a in acc[o]]); grid = acc[o][0][2]; n = grid[-1]; curves[(var, o)] = (grid, Dm, Sm)
        rows.append(dict(order=o, variant=var, n_units=n, families_seen=Dm[:, -1].mean(), singleton_share=1 - Sm[:, -1].mean() / Dm[:, -1].mean(), slope_last10pct=(Dm[:, -1].mean() - np.interp(0.9 * n, grid, Dm.mean(0))) / (0.1 * n)))
d1 = pd.DataFrame(rows); d1.to_csv(f"{F}/fig16_rarefaction_onegenome.csv", index=False)
fig, axs = plt.subplots(3, 4, figsize=(22, 13)); axs = axs.ravel()
for a, o in zip(axs, big):
    for var, ls in [("units", "-"), ("one genome per unit", "--")]:
        grid, Dm, Sm = curves[(var, o)]; a.plot(grid, Dm.mean(0), ls, color="#4292c6", label=f"families seen, {var}"); a.plot(grid, Sm.mean(0), ls, color="#e6550d", label=f"seen in 2+ units, {var}")
    a.set_title(f"{o} (n={len(grid) and grid[-1]})", fontsize=FS); a.tick_params(labelsize=FS - 3)
for a in axs[len(big):]: a.axis("off")
axs[0].legend(fontsize=FS - 5); fig.supxlabel("species units sampled (20 draws)", fontsize=FS); fig.supylabel("core enzyme families", fontsize=FS); plt.tight_layout()
plt.savefig(f"{F}/fig16_rarefaction_onegenome.png", dpi=130); plt.savefig(f"{F}/fig16_rarefaction_onegenome.pdf"); plt.close()
print(d1.pivot(index="order", columns="variant", values=["families_seen", "singleton_share", "slope_last10pct"]).round(3).to_string(), file=sys.stderr)

# ---------------- D2 accessory share inside species units with 10+ genomes (rarefied to 10 genomes)
rows = []
for u in np.flatnonzero(cnt >= 10):
    Xu = Xg[gord[gstart[u]:gstart[u] + cnt[u]]]; r = []
    for d in range(30):
        s = np.asarray(Xu[rng.choice(cnt[u], 10, replace=False)].sum(0)).ravel(); s = s[s > 0]; r.append([len(s), (s == 10).sum(), (s == 1).sum()])
    r = np.array(r).mean(0); rows.append(dict(unit=units.unit[u], genus=genus[u], order=ordr[u], n_genomes=int(cnt[u]), union_families=r[0], in_all_10=r[1], in_1_of_10=r[2], single_share=r[2] / r[0] if r[0] > 0 else np.nan))
d2 = pd.DataFrame(rows); d2.to_csv(f"{R}/accessory_within_species.tsv", sep="\t", index=False); dd = d2[d2.union_families >= 5]
fig, axs = plt.subplots(1, 2, figsize=(17, 6.5)); axs[0].hist(dd.single_share.dropna(), bins=20, color="#4292c6")
axs[0].set_xlabel("share of the species' families seen in 1 of 10 genomes", fontsize=FS); axs[0].set_ylabel(f"species units (n={len(dd)}, 5+ families)", fontsize=FS)
sc = axs[1].scatter(dd.n_genomes, dd.union_families, c=dd.single_share, cmap="viridis", s=45); axs[1].set_xscale("log"); axs[1].set_xlabel("genomes of the species unit", fontsize=FS); axs[1].set_ylabel("families in 10 sampled genomes", fontsize=FS)
plt.colorbar(sc, ax=axs[1], label="share in 1 of 10"); [a.tick_params(labelsize=FS - 2) for a in axs]; plt.tight_layout(); plt.savefig(f"{F}/fig17_accessory_within_species.png", dpi=130); plt.savefig(f"{F}/fig17_accessory_within_species.pdf"); plt.close()
print("D2 units>=10 genomes", len(d2), "with>=5 fams", len(dd), "median single share", dd.single_share.median(), "IQR", dd.single_share.quantile([.25, .75]).tolist(), "median in_all_10 share", (dd.in_all_10 / dd.union_families).median(), file=sys.stderr)
gg = dd.groupby("genus").filter(lambda x: len(x) >= 5).groupby("genus").single_share.agg(["size", "median"]); gg.to_csv(f"{R}/accessory_within_species_by_genus.tsv", sep="\t"); print(gg.to_string(), file=sys.stderr)

# ---------------- D3 Chao2 per order and genus (point estimate only; a bootstrap over units is biased low, so no interval is given)
def chao2(Xs):
    m = Xs.shape[0]; f = np.asarray(Xs.sum(0)).ravel(); S = (f > 0).sum(); Q1 = (f == 1).sum(); Q2 = (f == 2).sum(); return S, Q1, Q2, S + (m - 1) / m * Q1 * (Q1 - 1) / (2 * (Q2 + 1))
rows = []
groups = [("order", o, np.flatnonzero(ordr == o)) for o in ocount[ocount >= 30].index] + [("genus", g, np.flatnonzero(usable & (genus == g))) for g in pd.Series(genus[usable]).value_counts().loc[lambda s: s >= 15].index if g != "unknown"]
for kind, name, ix in groups:
    Xs = X[ix]; S, Q1, Q2, est = chao2(Xs)
    rows.append(dict(kind=kind, taxon=name, n_units=len(ix), S_obs=S, Q1=Q1, Q2=Q2, chao2=est, ratio=est / S if S else np.nan))
d3 = pd.DataFrame(rows); d3.to_csv(f"{R}/chao2_richness.tsv", sep="\t", index=False)
fig, axs = plt.subplots(1, 2, figsize=(20, 9))
for a, kind in zip(axs, ["order", "genus"]):
    t = d3[d3.kind == kind].sort_values("S_obs"); y = np.arange(len(t)); a.barh(y, t.S_obs, color="#4292c6", label="observed families"); a.plot(t.chao2, y, "o", color="#d95f02", label="Chao2 lower-bound estimate")
    a.set_yticks(y); a.set_yticklabels([f"{n} (n={k})" for n, k in zip(t.taxon, t.n_units)], fontsize=FS - 5); a.set_title(f"By {kind}", fontsize=FS); a.set_xlabel("core enzyme families", fontsize=FS); a.tick_params(axis="x", labelsize=FS - 3)
axs[0].legend(fontsize=FS - 3, loc="lower right"); plt.tight_layout(); plt.savefig(f"{F}/fig18_chao2.png", dpi=130); plt.savefig(f"{F}/fig18_chao2.pdf"); plt.close()
print(d3.sort_values("ratio").to_string(), file=sys.stderr)

# ---------------- D4 patchiness lead list
Xc = X.tocsc(); gsz = pd.Series(genus).value_counts().to_dict(); osz = pd.Series(ordr).value_counts().to_dict(); rows = []
for j in range(Fn):
    r = Xc.indices[Xc.indptr[j]:Xc.indptr[j + 1]]
    if len(r) < 5: continue
    gv, gc_ = np.unique(genus[r][genus[r] != "unknown"], return_counts=True)
    if len(gv) == 0: continue
    k = gc_.argmax(); g0 = gv[k]; Ng = gsz[g0]; o0 = ordr[r][genus[r] == g0][0]; out = r[genus[r] != g0]
    ov, oc = np.unique(ordr[out][ordr[out] != "unknown"], return_counts=True); ofrac = oc / np.array([osz[o] for o in ov]) if len(ov) else np.array([])
    rows.append(dict(gcf_id=fids[j], n_units=len(r), modal_genus=g0, modal_genus_order=o0, frac_in_modal_genus=gc_[k] / Ng, n_genus_units=Ng, n_units_outside=len(out), n_other_orders=len(ov), n_other_phyla=len(set(phy[out]) - {"unknown", phy[r][genus[r] == g0][0]}), max_frac_in_other_order=ofrac.max() if len(ofrac) else 0.0))
d4 = pd.DataFrame(rows); d4["patchy"] = (d4.frac_in_modal_genus >= .5) & (d4.n_genus_units >= 5) & (d4.n_other_orders >= 2) & (d4.max_frac_in_other_order <= .1)
mm = pd.read_csv(f"{R}/u2a_to_mibig.tsv.gz", sep="\t")[["gcf_id", "top_acc", "n_multigene", "n_regions"]]; comp = c.sql(f"select mibig_accession a, mode(mibig_compounds) n from {rd(EXP+'/regions_v5.tsv.gz')} where mibig_accession<>'' group by 1").df().set_index("a").n
d4 = d4.merge(mm, on="gcf_id", how="left"); d4["top_compound"] = d4.top_acc.map(comp).str[:40]; d4.sort_values(["patchy", "n_other_orders"], ascending=False).to_csv(f"{R}/patchy_families.tsv", sep="\t", index=False)
fig, ax = plt.subplots(figsize=(11, 8)); n0 = d4[~d4.patchy]; n1 = d4[d4.patchy]
ax.scatter(n0.frac_in_modal_genus, n0.n_other_orders, s=10, color="#bbb", label=f"other families with 5+ units (n={len(n0):,})"); ax.scatter(n1.frac_in_modal_genus, n1.n_other_orders, s=28, color="#d95f02", label=f"patchy leads (n={len(n1)})")
ax.set_xlabel("share of species units of the modal genus that carry the family", fontsize=FS); ax.set_ylabel("other orders with a carrier", fontsize=FS); ax.legend(fontsize=FS - 2); ax.tick_params(labelsize=FS - 2); plt.tight_layout(); plt.savefig(f"{F}/fig19_patchiness.png", dpi=130); plt.savefig(f"{F}/fig19_patchiness.pdf"); plt.close()
print("D4 families>=5 units", len(d4), "patchy", int(d4.patchy.sum()), "patchy with multigene hit", int((d4.patchy & (d4.n_multigene > 0)).sum()), file=sys.stderr); print(d4[d4.patchy].sort_values("n_units", ascending=False).head(15).to_string(), file=sys.stderr)

# ---------------- D5 enzyme combinations (U2b)
sig = fam.groupby(["genome", "record", "region"]).gcf_id.agg(lambda s: "+".join(sorted(set(s)))).reset_index().rename(columns={"gcf_id": "sig"}).merge(ug, on="genome")
us = sig[["unit", "sig"]].drop_duplicates(); sids = pd.Index(sorted(us.sig.unique())); S_ = len(sids)
X2 = sp.csr_matrix((np.ones(len(us), np.int8), (us.unit.map(uidx).to_numpy(), sids.get_indexer(us.sig))), shape=(U, S_)); print("combos", S_, file=sys.stderr)
def rare_patterns(XX, groups, depth, draws):
    bits = (1 << np.arange(len(groups))).astype(np.int64); cn = collections.defaultdict(list)
    for d in range(draws):
        M = np.zeros((XX.shape[1], len(groups)), bool)
        for j, ix in enumerate(groups): M[:, j] = np.asarray(XX[rng.choice(ix, depth, replace=False)].sum(0)).ravel() >= 2
        code = M.astype(np.int64) @ bits
        for k, v in collections.Counter(code[code > 0].tolist()).items(): cn[k].append(v)
    return {tuple(bool(k >> j & 1) for j in range(len(groups))): float(np.median(v + [0] * (draws - len(v)))) for k, v in cn.items() if np.median(v + [0] * (draws - len(v))) > 0}
big2 = [o for o in ocount[ocount >= 149].index if (np.asarray(X2[ordr == o].sum(0)).ravel() > 0).sum() >= 100]
pats = rare_patterns(X2, [np.flatnonzero(ordr == o) for o in big2], 149, 40)
upset(pats, big2, "Enzyme combinations shared among orders (149 species per order, median of 40 draws; combination counts if 2+ species carry it)", "combinations (median)", "fig20_upsetB_combinations", top=25, fs=FS + 1)
tot = sum(pats.values()); one = sum(v for m, v in pats.items() if sum(m) == 1); print("D5 combos: total", tot, "in one order only", one / tot, file=sys.stderr)
rows = []
for nm, XX in [("enzyme family", X), ("enzyme combination", X2)]:
    for o in big2:
        f = np.asarray(XX[ordr == o].sum(0)).ravel(); rows.append(dict(identity=nm, order=o, n_seen=(f > 0).sum(), share_in_1_unit=(f == 1).sum() / (f > 0).sum()))
d5 = pd.DataFrame(rows); d5.to_csv(f"{F}/fig20_family_vs_combination_singletons.csv", index=False); print(d5.pivot(index="order", columns="identity", values=["n_seen", "share_in_1_unit"]).round(3).to_string(), file=sys.stderr)
tax = units[["genus", "family", "order", "class", "phylum"]].to_numpy(object); nfz = np.asarray(X2.sum(1)).ravel(); has = np.flatnonzero(nfz > 0); samp = rng.choice(has, 1500, replace=False); res = []
I = (X2[samp] @ X2.T).toarray().astype(float)
for r_, i in enumerate(samp):
    ok = nfz > 0; ok[i] = False; j = np.flatnonzero(ok); jac = I[r_, j] / (nfz[i] + nfz[j] - I[r_, j]); rk = np.full(len(j), "different phylum", dtype=object)
    for lv, nm in [(4, "same phylum"), (3, "same class"), (2, "same order"), (1, "same family"), (0, "same genus")]: rk[(tax[j, lv] == tax[i, lv]) & pd.notna(tax[j, lv]) & pd.notna(tax[i, lv])] = nm
    unk = pd.isna(tax[j, 4]) | pd.isna(tax[i, 4]); res.append(pd.DataFrame(dict(rank=rk[~unk], jac=jac[~unk])))
RK = ["same genus", "same family", "same order", "same class", "same phylum", "different phylum"]; sm = pd.concat(res).groupby("rank").jac.agg(n_pairs="size", median="median", q25=lambda s: s.quantile(.25), q75=lambda s: s.quantile(.75)).reindex(RK); sm.to_csv(f"{F}/fig20_combination_pair_sharing.csv"); print(sm.to_string(), file=sys.stderr)

# ---------------- D6 contig-edge sensitivity for the MIBiG identities
reg = c.sql(f"select genome, contig_edge, evidence_class, mibig_accession acc from {rd(EXP+'/regions_v5.tsv.gz')}").df().merge(ug, on="genome").merge(units[["unit", "genus"]], on="unit"); rows = []
print(reg.groupby(["evidence_class", "contig_edge"]).size().to_string(), file=sys.stderr)
for ev, nm in [("known_multigene", "Known cluster"), ("known_single", "Known enzyme")]:
    for edge, lab in [(False, "non-edge only"), (True, "edge regions kept")]:
        d = reg[(reg.evidence_class == ev) & (reg.acc != "") & (reg.acc.notna())]
        if not edge: d = d[d.contig_edge == "false"]
        g = d.groupby("acc").agg(n_regions=("unit", "size"), n_units=("unit", "nunique"), n_genus=("genus", "nunique"))
        rows.append(dict(identity=nm, variant=lab, n_identities=len(g), n_regions=int(g.n_regions.sum()), share_in_1_unit=(g.n_units == 1).mean(), share_in_1_genus=(g.n_genus <= 1).mean(), regions_in_1_unit_identities=g.n_regions[g.n_units == 1].sum() / g.n_regions.sum(), median_units=g.n_units.median()))
d6 = pd.DataFrame(rows); d6.to_csv(f"{R}/edge_sensitivity.tsv", sep="\t", index=False); print(d6.round(4).to_string(), file=sys.stderr); print("done", file=sys.stderr)
