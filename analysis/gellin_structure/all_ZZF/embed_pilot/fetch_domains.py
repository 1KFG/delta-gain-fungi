#!/usr/bin/env python3
"""Cut domain sequences (candidate tables -> domains.faa) from the BFD seqdb proteomes. Header: grp|protein_id|from-to|subphylum|genus."""
import csv, hashlib, subprocess, collections, sys
P='/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/proteins/'
rows=[]
for f in ('cand_pos.tsv','cand_negA.tsv','cand_ambB.tsv'):
    rows+=list(csv.DictReader(open(f),delimiter='\t'))
by=collections.defaultdict(set)
for r in rows: by[r['protein_id'].split('_')[0]].add(r['protein_id'])
seq={}
for loc,ids in by.items():
    h=hashlib.sha1(loc.encode()).hexdigest()[:2]
    out=subprocess.run(['samtools','faidx',f'{P}{h}/{loc}.proteins.fa.gz',*sorted(ids)],capture_output=True,text=True).stdout
    k=None
    for l in out.splitlines():
        if l.startswith('>'): k=l[1:].split()[0]; seq[k]=[]
        elif k: seq[k].append(l)
seq={k:''.join(v) for k,v in seq.items()}
n=0; miss=0
with open('domains.faa','w') as o:
    for r in rows:
        s=seq.get(r['protein_id'])
        if not s: miss+=1; continue
        a,b=int(r['a']),int(r['b']); d=s[a-1:b]
        if len(d)<50: continue
        o.write(f">{r['grp']}|{r['protein_id']}|{a}-{b}|{r['subphylum']}|{r['genus']}\n{d}\n"); n+=1
print('written',n,'missing proteins',miss)
