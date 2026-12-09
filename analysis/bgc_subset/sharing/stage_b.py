#!/usr/bin/python3.12
"""Stage B (no tree): rarefaction, order overlap, UpSets, MIBiG x order, pair sharing by taxonomic rank, U2a->MIBiG by family size.
Reads stage A outputs in results/ and the census/export tables. Writes tables to results/ and figures to figures/out/."""
import duckdb, numpy as np, pandas as pd, scipy.sparse as sp, os, sys, collections, itertools
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
EXP = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/results/antismash_merged/20261127/export"
CEN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/gcf_census_20261206"
R = "results"; F = "figures/out"; os.makedirs(F, exist_ok=True)
rng = np.random.default_rng(42)
rd = lambda p: f"read_csv('{p}',delim='\t',header=true,all_varchar=true,quote='')"
c = duckdb.connect(); c.execute("set threads=%s; set memory_limit='24GB'" % os.environ.get("SLURM_CPUS_PER_TASK", "8"))
units = c.sql(f"select * from {rd(R+'/units.tsv.gz')}").df(); ug = c.sql(f"select genome, unit from {rd(R+'/unit_genome.tsv.gz')}").df()
uidx = {u: i for i, u in enumerate(units.unit)}; U = len(units)
ordr = units["order"].fillna("unknown").to_numpy()
fam = c.sql(f"select gcf_id, locustag genome, record, region::int region from {rd(CEN+'/gcf_regions.tsv.gz')}").df()
fam = fam.merge(ug, on="genome")
pr = fam[["unit","gcf_id"]].drop_duplicates()
fids = pd.Index(sorted(pr.gcf_id.unique())); F_ = len(fids)
X = sp.csr_matrix((np.ones(len(pr), np.int8), (pr.unit.map(uidx).to_numpy(), fids.get_indexer(pr.gcf_id))), shape=(U, F_))
print("units", U, "families", F_, "nnz", X.nnz, file=sys.stderr)
ocount = pd.Series(ordr).value_counts(); ocount = ocount[ocount.index != "unknown"]
big = list(ocount[ocount >= 149].index); mid = list(ocount[ocount >= 10].index)
print("orders >=149 units:", len(big), ">=10:", len(mid), "of", len(ocount), file=sys.stderr)
ocount.rename("n_units").to_csv(f"{R}/order_unit_counts.tsv", sep="\t")

# ---- 1. rarefaction per large order
def first_two(Xo, perm_pos):
    coo = Xo.tocoo(); p = perm_pos[coo.row]; o = np.lexsort((p, coo.col)); col = coo.col[o]; pp = p[o]
    start = np.r_[True, col[1:] != col[:-1]]; idx = np.flatnonzero(start)
    first = pp[idx]; nxt = idx + 1; has2 = (nxt < len(col)); has2[has2] &= col[nxt[has2]] == col[idx[has2]]
    second = np.where(has2, pp[np.minimum(nxt, len(col)-1)], np.inf); return first, second
fig, axs = plt.subplots(3, 5, figsize=(17, 9)); axs = axs.ravel(); rar_rows = []
for a, o in zip(axs, big):
    ix = np.flatnonzero(ordr == o); Xo = X[ix]; n = len(ix); grid = np.unique(np.r_[np.arange(5, n, max(1, n//40)), n])
    D = np.zeros((20, len(grid))); S = np.zeros_like(D)
    for d in range(20):
        pos = np.empty(n); pos[rng.permutation(n)] = np.arange(n) + 1; f, s = first_two(Xo, pos)
        D[d] = [(f <= g).sum() for g in grid]; S[d] = [(s <= g).sum() for g in grid]
    for lab, M, colr in [("families seen", D, "#4292c6"), ("seen in >=2 units", S, "#e6550d")]:
        a.plot(grid, M.mean(0), color=colr, label=lab); a.fill_between(grid, M.min(0), M.max(0), color=colr, alpha=.25)
    a.set_title(f"{o} (n={n})", fontsize=9); a.tick_params(labelsize=7)
    rar_rows.append(dict(order=o, n_units=n, families_seen=D[:, -1].mean(), in_ge2=S[:, -1].mean(), singleton_share=1 - S[:, -1].mean()/D[:, -1].mean(),
        slope_last10pct=(D[:, -1].mean()-np.interp(0.9*n, grid, D.mean(0)))/(0.1*n)))
for a in axs[len(big):]: a.axis("off")
axs[0].legend(fontsize=7); fig.supxlabel("species units sampled (random order, 20 draws, band = min to max)"); fig.supylabel("core-protein families")
plt.tight_layout(); plt.savefig(f"{F}/fig7_rarefaction.png", dpi=170); plt.savefig(f"{F}/fig7_rarefaction.pdf"); plt.close()
pd.DataFrame(rar_rows).to_csv(f"{F}/fig7_rarefaction.csv", index=False)

# ---- 2. order x order Jaccard at depth 10 (orders >=10 units)
DEP = 10; O = len(mid); oix = {o: np.flatnonzero(ordr == o) for o in mid}; J = np.zeros((100, O, O), np.float32)
for d in range(100):
    rows = []
    for o in mid:
        s = rng.choice(oix[o], DEP, replace=False); rows.append(sp.csr_matrix((X[s].sum(0) > 0).astype(np.float32)))
    P = sp.vstack(rows).tocsr(); I = (P @ P.T).toarray(); n = np.asarray(P.sum(1)).ravel(); J[d] = I / (n[:, None] + n[None, :] - I)
Jm = np.median(J, 0); np.fill_diagonal(Jm, np.nan)
oc = units.drop_duplicates("order").set_index("order")[["class", "phylum"]]
ordered = sorted(mid, key=lambda o: (str(oc.loc[o, "phylum"]), str(oc.loc[o, "class"]), o)); k = [mid.index(o) for o in ordered]
Jo = Jm[np.ix_(k, k)]; pd.DataFrame(Jo, index=ordered, columns=ordered).to_csv(f"{F}/fig5_order_jaccard.csv")
fig, ax = plt.subplots(figsize=(13, 12)); im = ax.imshow(Jo, cmap="viridis"); ax.set_xticks(range(O)); ax.set_yticks(range(O))
lab = [f"{o} ({oc.loc[o,'class']})" for o in ordered]; ax.set_xticklabels(lab, rotation=90, fontsize=5); ax.set_yticklabels(lab, fontsize=5)
plt.colorbar(im, label=f"median Jaccard of core-protein families (depth {DEP} units, 100 draws)", shrink=.6); plt.tight_layout()
plt.savefig(f"{F}/fig5_order_jaccard.png", dpi=170); plt.savefig(f"{F}/fig5_order_jaccard.pdf"); plt.close()

# ---- upset helper
def upset(pats, names, title, ylabel, fn, top=25, total=None):
    items = sorted(pats.items(), key=lambda kv: -kv[1])[:top]; n = len(names)
    fig = plt.figure(figsize=(max(9, top*0.42+3), 6)); gs = fig.add_gridspec(2, 2, width_ratios=[1.3, 5], height_ratios=[3, 2], hspace=.05, wspace=.05)
    axb = fig.add_subplot(gs[0, 1]); axm = fig.add_subplot(gs[1, 1], sharex=axb); axs_ = fig.add_subplot(gs[1, 0], sharey=axm)
    axb.bar(range(len(items)), [v for _, v in items], color="#333"); axb.set_yscale("log"); axb.set_ylabel(ylabel, fontsize=8); axb.set_title(title, fontsize=10)
    for i, (m, v) in enumerate(items): axb.text(i, v, f"{v:,.0f}", ha="center", va="bottom", fontsize=5, rotation=90)
    plt.setp(axb.get_xticklabels(), visible=False)
    for i, (m, _) in enumerate(items):
        on = [j for j in range(n) if m[j]]
        axm.scatter([i]*n, range(n), s=18, color="#ddd"); axm.scatter([i]*len(on), on, s=18, color="#111")
        if len(on) > 1: axm.plot([i, i], [min(on), max(on)], color="#111")
    tot = [sum(v for m, v in pats.items() if m[j]) for j in range(n)]
    axs_.barh(range(n), tot, color="#888"); axs_.invert_xaxis(); axs_.tick_params(labelsize=6); axs_.set_xlabel("set size", fontsize=7)
    for j in range(n): axm.text(1.01, j, names[j], transform=axm.get_yaxis_transform(), ha="left", va="center", fontsize=7)
    axm.set_yticks([]); axm.set_ylim(-.5, n-.5); axs_.set_yticks([]); axm.set_xticks([])
    cut = 1 - sum(v for _, v in items)/sum(pats.values()); fig.text(.01, .01, f"top {min(top,len(pats))} of {len(pats)} intersections shown; the rest hold {cut:.1%} of the elements", fontsize=7)
    plt.savefig(f"{F}/{fn}.png", dpi=170, bbox_inches="tight"); plt.savefig(f"{F}/{fn}.pdf", bbox_inches="tight"); plt.close()
    pd.DataFrame([dict(pattern="|".join(nm for nm, b in zip(names, m) if b) or "none", value=v) for m, v in sorted(pats.items(), key=lambda kv: -kv[1])]).to_csv(f"{F}/{fn}.csv", index=False)

# ---- 3. UpSet B: families as elements, big orders as sets, rarefied to 149 units, family counts if >=2 units carry it
bigix = [np.flatnonzero(ordr == o) for o in big]; bits = (1 << np.arange(len(big))).astype(np.int64); cnt = collections.defaultdict(list); allpats = collections.Counter(); draws = 100
for d in range(draws):
    M = np.zeros((F_, len(big)), bool)
    for j, ix in enumerate(bigix): M[:, j] = np.asarray(X[rng.choice(ix, 149, replace=False)].sum(0)).ravel() >= 2
    code = M.astype(np.int64) @ bits; cc = collections.Counter(code[code > 0].tolist())
    for kx, v in cc.items(): cnt[kx].append(v)
med = {tuple(bool(kx >> j & 1) for j in range(len(big))): float(np.median(v + [0]*(draws-len(v)))) for kx, v in cnt.items()}
upset({m: v for m, v in med.items() if v > 0}, [f"{o}" for o in big], "UpSet B: families shared among orders (149 units per order, median of 100 draws; a family counts in an order if >=2 units carry it)", "families (median)", "fig4_upsetB_orders")

# ---- 4. UpSet A: regions as elements, six evidence sets (all 840,295 regions)
reg = c.sql(f"select genome record_g, record, region::int region, contig_edge, evidence_class from {rd(EXP+'/regions_v5.tsv.gz')}").df()
core = c.sql(f"select distinct locustag, record, region::int region from {rd(CEN+'/core_genes.tsv')}").df().assign(has_core=True)
st = pd.read_parquet(f"{R}/identity_stats_all.parquet"); u2 = st[st.typ == "U2a"].set_index("id")
fam["multi_genus"] = fam.gcf_id.map(u2.n_genus) >= 2; fam["one_unit"] = fam.gcf_id.map(u2.n_units) == 1
fr = fam.groupby(["genome", "record", "region"]).agg(multi_genus=("multi_genus", "max"), one_unit=("one_unit", "max")).reset_index()
reg = reg.rename(columns={"record_g": "genome"}).merge(fr, on=["genome", "record", "region"], how="left").merge(core.rename(columns={"locustag": "genome"}), on=["genome", "record", "region"], how="left")
reg[["multi_genus", "one_unit", "has_core"]] = reg[["multi_genus", "one_unit", "has_core"]].fillna(False).astype(bool)
S = pd.DataFrame({"MIBiG multigene": reg.evidence_class == "known_multigene", "MIBiG one-protein": reg.evidence_class == "known_single",
  "family in >=2 genera": reg.multi_genus, "family in one species unit": reg.one_unit, "no PKS/NRPS/terpene/DMATS core": ~reg.has_core, "contig edge": reg.contig_edge == "true"})
pc = S.value_counts().to_dict(); upset({tuple(k): v for k, v in pc.items()}, list(S.columns), "UpSet A: regions by evidence (all 840,295 regions)", "regions", "fig3_upsetA_regions")

# ---- 5. MIBiG (U1a) accession x order heatmap
acc = c.sql(f"select genome, mibig_accession acc, mibig_compounds comp from {rd(EXP+'/regions_v5.tsv.gz')} where evidence_class='known_multigene' and contig_edge='false'").df().merge(ug, on="genome")
comp = acc.groupby("acc").comp.agg(lambda s: s.mode().iat[0] if len(s.mode()) else "")
ua = acc[["unit", "acc"]].drop_duplicates(); nu = ua.groupby("acc").unit.nunique(); keep = nu[nu >= 3].sort_values(ascending=False).head(40).index
ua = ua[ua.acc.isin(keep)].assign(order=lambda d: d.unit.map(units.set_index("unit")["order"])); Nord = ocount[mid]
H = ua.groupby(["acc", "order"]).unit.nunique().unstack().reindex(index=keep, columns=[o for o in mid]).fillna(0)
Hf = H.div(Nord[H.columns], axis=1); Hf = Hf.loc[:, Hf.max(0) > 0]; Hf.to_csv(f"{F}/fig8_mibig_by_order.csv")
fig, ax = plt.subplots(figsize=(max(8, .3*Hf.shape[1]+4), 11)); im = ax.imshow(Hf.values, cmap="magma_r", aspect="auto")
ax.set_xticks(range(Hf.shape[1])); ax.set_xticklabels(Hf.columns, rotation=90, fontsize=6); ax.set_yticks(range(len(Hf))); ax.set_yticklabels([f"{a} {str(comp[a])[:28]} (n={nu[a]})" for a in Hf.index], fontsize=6)
plt.colorbar(im, label="fraction of species units in the order carrying the accession (non-edge, multigene)", shrink=.5); plt.tight_layout(); plt.savefig(f"{F}/fig8_mibig_by_order.png", dpi=170); plt.savefig(f"{F}/fig8_mibig_by_order.pdf"); plt.close()

# ---- 6. U2a -> MIBiG by family size
m = pd.read_csv(f"{R}/u2a_to_mibig.tsv.gz", sep="\t").merge(u2[["n_units"]], left_on="gcf_id", right_index=True)
m["cls"] = np.select([m.n_multigene > 0, m.n_with_hit > 0], ["multigene MIBiG hit", "only other hits"], "no MIBiG hit")
m["size"] = pd.cut(m.n_units, [0, 1, 4, 19, 99, 1e6], labels=["1", "2-4", "5-19", "20-99", "100+"])
t = m.groupby(["size", "cls"], observed=False).size().unstack(fill_value=0); t.to_csv(f"{F}/fig9_u2a_mibig_by_size.csv")
t.div(t.sum(1), axis=0)[["multigene MIBiG hit", "only other hits", "no MIBiG hit"]].plot.bar(stacked=True, figsize=(6, 4), color=["#2ca02c", "#bbbbbb", "#555555"])
plt.ylabel("share of core-protein families"); plt.xlabel("species units carrying the family"); plt.tight_layout(); plt.savefig(f"{F}/fig9_u2a_mibig_by_size.png", dpi=170); plt.savefig(f"{F}/fig9_u2a_mibig_by_size.pdf"); plt.close()

# ---- 7. pair sharing by taxonomic rank (2,000 random units against all)
nf = np.asarray(X.sum(1)).ravel(); has = np.flatnonzero(nf > 0); samp = rng.choice(has, 2000, replace=False)
common = np.asarray(X.sum(0)).ravel() > 0.05*U; Xc = X[:, ~common]; res = []
tax = units[["genus", "family", "order", "class", "phylum"]].to_numpy(object)
for lab, XX in [("all families", X), ("excluding families in >5% of units", Xc)]:
    n_ = np.asarray(XX.sum(1)).ravel(); I = (XX[samp] @ XX.T).toarray().astype(float)
    for r, i in enumerate(samp):
        ok = n_ > 0; ok[i] = False; j = np.flatnonzero(ok); jac = I[r, j] / (n_[i] + n_[j] - I[r, j])
        rk = np.full(len(j), "different phylum", dtype=object); unk = np.zeros(len(j), bool)
        for lv, nm in [(4, "same phylum"), (3, "same class"), (2, "same order"), (1, "same family"), (0, "same genus")]:
            same = (tax[j, lv] == tax[i, lv]) & (tax[i, lv] is not None) & pd.notna(tax[j, lv]) & pd.notna(tax[i, lv]); rk[same] = nm
        unk = pd.isna(tax[j, 4]) | pd.isna(tax[i, 4]); res.append(pd.DataFrame(dict(set=lab, rank=rk[~unk], jac=jac[~unk])))
pdf = pd.concat(res); RK = ["same genus", "same family", "same order", "same class", "same phylum", "different phylum"]
summ = pdf.groupby(["set", "rank"]).jac.agg(n_pairs="size", median="median", q25=lambda s: s.quantile(.25), q75=lambda s: s.quantile(.75), mean="mean").reset_index(); summ.to_csv(f"{F}/fig6_pair_sharing.csv", index=False)
fig, ax = plt.subplots(figsize=(7, 4))
for lab, colr in [("all families", "#4292c6"), ("excluding families in >5% of units", "#e6550d")]:
    s = summ[summ.set == lab].set_index("rank").reindex(RK); ax.errorbar(range(len(RK)), s["median"], yerr=[s["median"]-s.q25, s.q75-s["median"]], marker="o", color=colr, label=lab, capsize=3)
ax.set_xticks(range(len(RK))); ax.set_xticklabels(RK, rotation=30, fontsize=8); ax.set_ylabel("Jaccard of core-protein families (median, IQR)"); ax.legend(fontsize=8); ax.set_yscale("symlog", linthresh=.01)
plt.tight_layout(); plt.savefig(f"{F}/fig6_pair_sharing.png", dpi=170); plt.savefig(f"{F}/fig6_pair_sharing.pdf"); plt.close()
print(summ.to_string()); print(pd.DataFrame(rar_rows).to_string()); print(t.to_string()); print("done", file=sys.stderr)
