#!/usr/bin/python3.12
"""Cut both gellin proteins into repeat units; write units.fa and units.tsv.
Ento: units from Pfam Ricin_B_lectin hits (pfam.domtbl), padded 15 aa.
Mucor: units from a relaxed 'P[DEQ?]G.[FY]F[ILV]' repeat-start motif; unit = start-5 .. next start-5."""
import re,sys
def rd(f): return ''.join(l.strip() for l in open(f) if l[0]!='>')
m=rd('Muco_gellin.fa'); e=rd('Ento_Gellin.fa')
out=[];rows=[]
# Ento
hits=sorted((int(l.split()[17]),int(l.split()[18])) for l in open('pfam.domtbl') if not l.startswith('#') and l.split()[0]=='Ricin_B_lectin' and l.split()[3].startswith('FC41'))
for i,(s,t) in enumerate(hits,1):
    a=max(0,s-1-15);b=min(len(e),t+15)
    out.append((f'Ento_u{i:02d}',e[a:b]));rows.append((f'Ento_u{i:02d}',a+1,b))
# Mucor
st=[x.start() for x in re.finditer(r'[PS][DEQAS]?[GAS][WAGS][FY]F[ILV]',m)]
print('mucor starts',st,file=sys.stderr)
st=[s-5 for s in st]
# merge starts closer than 100 aa
mm=[]
for s in st:
    if not mm or s-mm[-1]>100: mm.append(s)
for i,s in enumerate(mm,1):
    t=mm[i] if i<len(mm) else s+190
    t=min(t,s+260)
    out.append((f'Muco_u{i:02d}',m[max(0,s):t]));rows.append((f'Muco_u{i:02d}',max(0,s)+1,t))
with open('units.fa','w') as f:
    for n,s in out: f.write(f'>{n}\n{s}\n')
with open('units.tsv','w') as f:
    for (n,a,b),(_,s) in zip(rows,out): f.write(f'{n}\t{a}\t{b}\t{len(s)}\n')
