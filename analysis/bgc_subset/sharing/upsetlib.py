import pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

def upset(pats, names, title, ylabel, fn, top=25, total=None, fs=15, F="figures/out"):
    """Large UpSet. Bars on a log axis, count above each bar, set names on the right, linear set-size bars on the left."""
    items = sorted(pats.items(), key=lambda kv: -kv[1])[:top]; n = len(names)
    fig = plt.figure(figsize=(max(14, len(items)*0.75+6), 4.2+0.62*n+3)); gs = fig.add_gridspec(2, 2, width_ratios=[1.4, 6], height_ratios=[3, max(1.2, 0.5*n)], hspace=.04, wspace=.04)
    axb = fig.add_subplot(gs[0, 1]); axm = fig.add_subplot(gs[1, 1], sharex=axb); axs_ = fig.add_subplot(gs[1, 0], sharey=axm)
    axb.bar(range(len(items)), [v for _, v in items], color="#222"); axb.set_yscale("log"); axb.set_ylabel(ylabel, fontsize=fs); axb.set_title(title, fontsize=fs+1, loc="left"); axb.tick_params(labelsize=fs-2)
    for i, (m, v) in enumerate(items): axb.text(i, v*1.08, f"{v:,.0f}", ha="center", va="bottom", fontsize=fs-3, rotation=90)
    axb.set_ylim(top=max(v for _, v in items)*6)
    plt.setp(axb.get_xticklabels(), visible=False)
    for i, (m, _) in enumerate(items):
        on = [j for j in range(n) if m[j]]
        axm.scatter([i]*n, range(n), s=140, color="#e3e3e3"); axm.scatter([i]*len(on), on, s=140, color="#111")
        if len(on) > 1: axm.plot([i, i], [min(on), max(on)], color="#111", lw=3)
    tot = [sum(v for m, v in pats.items() if m[j]) for j in range(n)]
    axs_.barh(range(n), tot, color="#888"); axs_.invert_xaxis(); axs_.tick_params(labelsize=fs-3); axs_.set_xlabel("set size", fontsize=fs-2)
    axs_.set_xlim(max(tot)*1.45, 0)
    for j in range(n): axs_.text(tot[j]*1.03, j, f"{tot[j]:,.0f}", ha="right", va="center", fontsize=fs-3, color="#222")
    for j in range(n): axm.text(1.01, j, names[j], transform=axm.get_yaxis_transform(), ha="left", va="center", fontsize=fs)
    axm.set_yticks([]); axm.set_ylim(-.5, n-.5); axs_.set_yticks([]); axm.set_xticks([]); axm.set_xlim(-.7, len(items)-.3)
    cut = 1 - sum(v for _, v in items)/sum(pats.values()); fig.text(.01, -.01, f"top {min(top,len(pats))} of {len(pats)} intersections shown; the rest hold {cut:.1%} of the elements", fontsize=fs-3)
    plt.savefig(f"{F}/{fn}.png", dpi=150, bbox_inches="tight"); plt.savefig(f"{F}/{fn}.pdf", bbox_inches="tight"); plt.close()
    pd.DataFrame([dict(pattern="|".join(nm for nm, b in zip(names, m) if b) or "none", value=v) for m, v in sorted(pats.items(), key=lambda kv: -kv[1])]).to_csv(f"{F}/{fn}.csv", index=False)

