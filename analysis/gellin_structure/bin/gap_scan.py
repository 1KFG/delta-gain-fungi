#!/usr/bin/python3.12
"""Scan the gaps between Gll domains (and a linker null) for undetected Gll domains.
Run from analysis/gellin_structure. Writes gap_scan/gaps.fa, gap_scan/null_windows.fa, gap_scan/*.tbl and gap_scan/gap_scan.tsv"""
import csv,subprocess,collections
from Bio import SeqIO
full={r.id:str(r.seq) for r in SeqIO.parse('report/full_pair.fa','fasta')}
dom=collections.defaultdict(list)
for r in csv.DictReader(open('report/gll_domains_pair.tsv'),delimiter='\t'): dom[r['prot']].append((int(r['start']),int(r['end'])))
HAD={'Muco':4935,'Crep':4818}
gaps=[]; null=[]
for k,s in full.items():
    d=sorted(dom[k]); end=d[-1][1]
    for (a1,b1),(a2,b2) in zip(d,d[1:]):
        if a2-b1-1>=40: gaps.append((f'{k}_gap_{b1+1}-{a2-1}',s[b1:a2-1]))
    # null: windows of 150 aa, step 75, in the linker (beyond last Gll + 100 aa, before HAD - 100)
    for a in range(end+100,HAD[k]-100-150,75): null.append((f'{k}_null_{a+1}-{a+150}',s[a:a+150]))
    # also the Mucor/chytrid N-terminal flank before d1 is empty (d1 starts at 7)
open('gap_scan/gaps.fa','w').write(''.join(f'>{n}\n{s}\n' for n,s in gaps)); open('gap_scan/null_windows.fa','w').write(''.join(f'>{n}\n{s}\n' for n,s in null))
print(len(gaps),'gaps',len(null),'null windows')
rows=[]
for name,fa in (('gap','gap_scan/gaps.fa'),('null','gap_scan/null_windows.fa')):
    subprocess.run(['hmmsearch','--max','-E','1000','--domE','1000','--domtblout',f'gap_scan/{name}.dom','-o','/dev/null','bfd/gll.hmm',fa],check=True)
    best={}
    for l in open(f'gap_scan/{name}.dom'):
        if l[0]=='#':continue
        x=l.split(); q=x[0]; sc=float(x[13])
        if q not in best or sc>best[q][0]: best[q]=(sc,int(x[17]),int(x[18]),x[12])
    seqs=dict(gaps if name=='gap' else null)
    for q,s in seqs.items():
        b=best.get(q,(0,0,0,'-')); rows.append((name,q,len(s),b[0],b[1],b[2],b[3]))
with open('gap_scan/gap_scan.tsv','w') as f:
    f.write('set\tid\tlen\tbest_domain_bits\tstart\tend\ti_evalue\n'); [f.write('\t'.join(map(str,r))+'\n') for r in rows]
nb=sorted(r[3] for r in rows if r[0]=='null'); print('null windows: n=%d max bits %.1f, 95th pct %.1f'%(len(nb),nb[-1],nb[int(.95*len(nb))]))
for r in rows:
    if r[0]=='gap': print(r[1],r[2],'aa  best bits',r[3],f'({r[4]}-{r[5]})',r[6])
