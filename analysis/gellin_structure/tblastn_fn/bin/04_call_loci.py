#!/usr/bin/env python3.12
"""Cluster TBLASTN HSPs and six-frame Gll domains into loci and compare them with BFD gene models.

Usage: 04_call_loci.py <tblastn_fn dir>
Locus: hits on one contig and strand with <= GAP bp between neighbours. Evidence that enters a locus:
  TBLASTN HSP, E <= 1e-3 (fixed dbsize 5e7), and Gll domain (GllWide or GllMucor), i-E <= 1e-3 (fixed Z 1e6).
n_gll = number of non-overlapping genomic intervals with a Gll domain.
Decoy (reversed-query) HSPs are clustered separately, with the same rule.
"""
import csv, gzip, re, sys, os, collections
from multiprocessing import Pool
D = sys.argv[1]; GAP = 10000; EV = 1e-3
R = '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs'
CHY = ('F3B19FD7', 'F8CE6C00', 'F58B3FB2')
# last residue of the Gll array in each query (GllWide, queries.gll.domtbl)
ARR = collections.defaultdict(int)
for l in open(f'{D}/queries.gll.domtbl'):
    if l[0] != '#':
        f = l.split(); ARR[f[0]] = max(ARR[f[0]], int(f[18]))
prot = {r['protein_id']: int(r['n_gll_1e3']) for r in
        csv.DictReader(open(f'{D}/../all_ZZF/gll_bfd_wide/gll_proteins_annot.tsv'), delimiter='\t')}

def merge(iv, slack=0):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + slack: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out

def ndom(iv):
    """Count domains: intervals that overlap by > 50 % of the shorter one are one domain."""
    out = []
    for a, b in sorted(iv):
        if out and min(b, out[-1][1]) - a > 0.5 * min(b - a, out[-1][1] - out[-1][0]): out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return len(out)

def fa_lens(p):
    d = {}; n = None
    if os.path.exists(p):
        for l in gzip.open(p, 'rb'):
            if l[:1] == b'>': n = l[1:].split()[0].decode(); d[n] = 0
            else: d[n] += len(l) - 1
    return d

def genome(r):
    L = r['LOCUSTAG']; ev = collections.defaultdict(list); a = r['ASMID']
    slen = fa_lens(f'/bigdata/stajichlab/shared/projects/1KFG/2026/NCBI_fungi/source/NCBI_ASM/{a}/{a}_genomic.fna.gz')
    clean = fa_lens(f'{R}/input_clean_genomes/{a}.fa.gz')
    with gzip.open(f'{D}/hits/{L}.tblastn.tsv.gz', 'rt') as fh:
        for l in fh:
            q, s, pid, ln, qs, qe, ss, se, e, bits, sl = l.split('\t'); e = float(e)
            if e > EV: continue
            ss, se = int(ss), int(se); st = '+' if ss < se else '-'
            rev = q.startswith('REV_')
            ev[(rev, s, st)].append(dict(a=min(ss, se), b=max(ss, se), k='tb', q=q, e=e, pid=float(pid), ln=int(ln),
                                         arr=(not rev and int(qs) <= ARR[q])))
    with gzip.open(f'{D}/hits/{L}.domtbl.gz', 'rt') as fh:
        for l in fh:
            if l[0] == '#': continue
            f = l.split(); m = re.search(r'source=(\S+) coords=(\d+)\.\.(\d+)', l); s, c1, c2 = m[1], int(m[2]), int(m[3])
            ie = float(f[12]); x, y = int(f[17]), int(f[18])
            if ie > EV: continue
            if c1 < c2: st, a, b = '+', c1 + 3 * (x - 1), c1 + 3 * y - 1
            else: st, a, b = '-', c1 - 3 * y + 1, c1 - 3 * (x - 1)
            ev[(False, s, st)].append(dict(a=a, b=b, k='gll' if f[3].startswith('Gll') else 'ric', q=f[3], e=ie, sc=float(f[13])))
    genes = collections.defaultdict(list)
    g3 = f"{R}/genome_annotation/{r['outname']}/predict_results/{r['outname']}.gff3.gz"
    hasg = bool(r['outname']) and os.path.exists(g3)
    if hasg:
        with gzip.open(g3, 'rt') as fh:
            for l in fh:
                f = l.rstrip('\n').split('\t')
                if len(f) > 8 and f[2] == 'gene': genes[(f[0], f[6])].append((int(f[3]), int(f[4]), re.search(r'ID=([^;]+)', f[8])[1]))
    out = []
    for (rev, s, st), hs in ev.items():
        core = sorted((h for h in hs if h['k'] != 'ric'), key=lambda h: h['a'])
        cl = []
        for h in core:
            if cl and h['a'] - cl[-1]['b'] <= GAP: cl[-1]['h'].append(h); cl[-1]['b'] = max(cl[-1]['b'], h['b'])
            else: cl.append(dict(h=[h], a=h['a'], b=h['b']))
        for c in cl:
            H = c['h']; tb = [h for h in H if h['k'] == 'tb']; gl = [h for h in H if h['k'] == 'gll']
            best = lambda X: min((h['e'] for h in X), default='')
            tag = lambda h: h['q'].replace('REV_', '')[:8]
            # a query from the genome itself is not independent evidence
            ind = [h for h in tb if tag(h) != L]
            ric = [h for h in hs if h['k'] == 'ric' and h['a'] <= c['b'] and h['b'] >= c['a']]
            ov = [g for g in genes[(s, st)] if g[0] <= c['b'] and g[1] >= c['a']]
            # gene models that overlap an actual hit, not only the span
            ov = [g for g in ov if any(h['a'] <= g[1] and h['b'] >= g[0] for h in H)]
            pn = [(g[2], prot.get(g[2] + '-T1', 0)) for g in ov]
            sl = slen[s]
            out.append(dict(LOCUSTAG=L, PHYLUM=r['PHYLUM'], SPECIES=r['SPECIES'], decoy=int(rev), contig=s, contig_len=sl, start=c['a'], end=c['b'],
                strand=st, n_gll=ndom([(h['a'], h['b']) for h in gl]), gll_best_iE=best(gl),
                gll_best_score=max((h['sc'] for h in gl), default=''), ricin_pfam_best_score=max((h['sc'] for h in ric), default=''),
                n_hsp=len(tb), hsp_bp=sum(b - a + 1 for a, b in merge([(h['a'], h['b']) for h in tb])),
                best_E_zygo=best([h for h in ind if tag(h) not in CHY]), best_E_chytrid=best([h for h in ind if tag(h) in CHY]),
                best_E_array=best([h for h in ind if h['arr']]), best_E_postarray=best([h for h in ind if not h['arr']]),
                edge=int(bool(sl) and (c['a'] <= 1000 or c['b'] >= sl - 1000)),
                in_clean_assembly=int(s in clean), has_models=int(hasg), n_genes=len(ov), genes=';'.join(f'{g}:{n}' for g, n in pn), max_gene_gll=max((n for _, n in pn), default=0)))
    contigs = {k[0] for k in genes}
    return out, (L, len(contigs), sum(1 for c in {o['contig'] for o in out if not o['decoy']} if c not in contigs))

if __name__ == '__main__':
    T = [r for r in csv.DictReader(open(f'{D}/targets.tsv'), delimiter='\t') if os.path.exists(f"{D}/hits/{r['LOCUSTAG']}.done")]
    T.sort(key=lambda r: -float(r['bp'] or 0))
    with Pool(int(os.environ.get('NP', 7))) as p: res = p.map(genome, T, chunksize=1)
    rows = [o for x, _ in res for o in x]
    with open(f'{D}/loci.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, rows[0].keys(), delimiter='\t', lineterminator='\n'); w.writeheader()
        w.writerows(sorted(rows, key=lambda o: (o['decoy'], o['PHYLUM'], o['LOCUSTAG'], -o['n_gll'], o['contig'], o['start'])))
    print(len(T), 'genomes;', len(rows), 'loci,', sum(o['decoy'] for o in rows), 'decoy')
