#!/usr/bin/env python3
"""Figure 6 for gcf_panel67/REPORT.md. Usage: make_figs_gcf.py   (run in gcf_panel67/; reads results/families_c*.tsv.gz)"""
import csv, gzip, collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
cuts = ['0.25', '0.3', '0.35', '0.4']
fig, axs = plt.subplots(1, 2, figsize=(10, 4)); rows = []
for c in cuts:
    r = list(csv.DictReader(gzip.open(f'results/families_c{c}.tsv.gz', 'rt'), delimiter='\t'))
    sizes = collections.Counter(int(x['n_regions']) for x in r); ks = sorted(sizes)
    axs[0].plot(ks, [sizes[k] for k in ks], marker='o', ms=3, label=f'cutoff {c}')
    sing = sum(1 for x in r if x['n_regions'] == '1')
    rows.append((c, len(r), sing, round(100 * sing / len(r), 1), max(int(x['n_regions']) for x in r)))
axs[0].set_xscale('log'); axs[0].set_yscale('log'); axs[0].set_xlabel('regions in the family'); axs[0].set_ylabel('number of families'); axs[0].legend(frameon=False, fontsize=8)
axs[1].bar([r[0] for r in rows], [r[3] for r in rows], color='#4f81bd')
for i, r in enumerate(rows): axs[1].text(i, r[3] + 1, f"{r[3]}%\n({r[2]:,} of {r[1]:,})", ha='center', fontsize=8)
axs[1].set_ylim(0, 100); axs[1].set_xlabel('distance cut-off'); axs[1].set_ylabel('% of families that are singletons')
for a in axs: a.spines[['top', 'right']].set_visible(False)
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'figures/out/fig6_gcf_size_by_cutoff.{e}', dpi=200)
with open('figures/out/fig6_gcf_size_by_cutoff.csv', 'w') as fh:
    w = csv.writer(fh); w.writerow(['cutoff', 'families', 'singleton_families', 'pct_singleton', 'largest_family_regions']); w.writerows(rows)
