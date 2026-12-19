#!/usr/bin/env python3
"""Per protein HAD-like call from ESMFold models of the last 300 aa (Tlast) and the window 50 aa earlier (T8), versus linker control windows (CTL).
Inputs: fs_refs.tsv (Foldseek vs 8wbk/1zrm/3qnm), fs_pdb.tsv, fs_cath.tsv, folds/plddt.tsv, windows.tsv. Columns of the Foldseek files:
query,target,alntmscore,qtmscore,ttmscore,lddt,fident,alnlen,evalue,bits[,theader].
qtmscore = TM normalised by the 300-aa query; alntmscore = TM over aligned residues only (more generous)."""
import csv, collections
meta={r['window']:r for r in csv.DictReader(open('windows.tsv'),delimiter='\t')}
pl={}
for l in open('folds/plddt.tsv'):
    p=l.rstrip('\n').split('\t')
    try: pl[p[0]]=float(p[2])/100
    except: pass
best={}
for l in open('fs_refs.tsv'):
    p=l.rstrip('\n').split('\t'); q=p[0].replace('.pdb','')
    a,qt,e=float(p[2]),float(p[3]),float(p[8])
    if q not in best or qt>best[q][1]: best[q]=(a,qt,e,p[1])
cath=collections.defaultdict(set)
for l in open('fs_cath.tsv'):
    p=l.split('\t'); cath[p[0].replace('.pdb','')].add(p[1])
pdbh={}
for l in open('fs_pdb.tsv'):
    p=l.rstrip('\n').split('\t'); q=p[0].replace('.pdb','')
    if q not in pdbh or float(p[3])>pdbh[q][0]: pdbh[q]=(float(p[3]),p[1],p[-1][:60])
rows=[]
for w,r in meta.items():
    b=best.get(w,(0,0,99,'-'))
    rows.append((r['protein'],r['kind'],pl.get(w,float('nan')),b[0],b[1],b[2],b[3],pdbh.get(w,(0,'-','-'))[2],len(cath.get(w,()))))
with open('had_window_scores.tsv','w') as o:
    o.write('protein\twindow\tplddt\tref_alntm\tref_qtm\tref_evalue\tref_target\tbest_pdb_by_qtm\tn_cath_hits\n')
    for r in sorted(rows): o.write('\t'.join(map(str,r))+'\n')
import numpy as np
def arr(kind,idx): return np.array([r[idx] for r in rows if r[1]==kind])
print('windows',collections.Counter(r[1] for r in rows))
print('\nbest hit to the 3 HAD references (qtm = TM normalised by the 300-aa window):')
for k in ('Tlast','T8','CTL'):
    q=arr(k,4); e=arr(k,5); a=arr(k,3); pl_=arr(k,2)
    print(f'  {k}: n={len(q)} median qtm {np.median(q):.2f}, 90th pct {np.percentile(q,90):.2f}, max {q.max():.2f}; median alntm {np.median(a):.2f}; median pLDDT {np.nanmedian(pl_):.2f}')
print('\nproteins called HAD-like at a threshold (either C-terminal window), and the same rule applied to linker control windows (false-positive rate):')
byp=collections.defaultdict(dict)
for r in rows: byp[r[0]][r[1]]=r
prots=[p for p in byp if 'Tlast' in byp[p]]
for qt in (0.3,0.4,0.5):
    for ev in (1e-3,):
        call=lambda r:(r[4]>=qt and r[5]<=ev)
        pos=sum(1 for p in prots if any(call(byp[p][k]) for k in ('Tlast','T8') if k in byp[p]))
        ctl=[byp[p]['CTL'] for p in prots if 'CTL' in byp[p]]
        fp=sum(1 for r in ctl if call(r))
        print(f'  qtm>={qt} & E<={ev}: {pos}/{len(prots)} proteins; control windows called: {fp}/{len(ctl)}')
print('\nproteins by best C-terminal qtm to a reference:')
mx={p:max(byp[p][k][4] for k in ('Tlast','T8') if k in byp[p]) for p in prots}
bins=[(0,0.3),(0.3,0.4),(0.4,0.5),(0.5,0.6),(0.6,1.01)]
print('  ',{f'{a}-{b}':sum(1 for v in mx.values() if a<=v<b) for a,b in bins})
