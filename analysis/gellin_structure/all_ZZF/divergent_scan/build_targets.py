#!/usr/bin/env python3
"""Write targets.faa.gz: all proteins >= 2000 aa from the scan genomes (scan_genomes.tsv) + the 87 known gellins (calibration; header suffix |calib)."""
import csv, hashlib, gzip, subprocess, sys
P='/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/proteins/'
R='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/'
n=0; g=0; miss=0
with gzip.open('targets.faa.gz','wt') as o:
    for r in csv.DictReader(open('scan_genomes.tsv'),delimiter='\t'):
        loc=r['LOCUSTAG']; f=f'{P}{hashlib.sha1(loc.encode()).hexdigest()[:2]}/{loc}.proteins.fa.gz'
        try: txt=subprocess.run(['zcat',f],capture_output=True,text=True,check=True).stdout
        except Exception: miss+=1; continue
        k=None; s=[]
        def flush():
            global n
            if k and sum(map(len,s))>=2000:
                o.write(f">{k}|{r['subphylum']}|{r['genus']}|scan\n{''.join(s)}\n"); n+=1
        for l in txt.splitlines():
            if l.startswith('>'): flush(); k=l[1:].split()[0]; s=[]
            else: s.append(l)
        flush(); g+=1
    # calibration set: the 87 known gellins
    k=None; s=[]; meta={}
    for l in open(R+'alignment/selected.tsv'):
        f=l.rstrip('\n').split('\t')
        if f[0]!='protein_id': meta[f[0]]=(f[2],f[3])
    for l in open(R+'alignment/selected.faa'):
        l=l.strip()
        if l.startswith('>'):
            if k: o.write(f">{k}|{meta.get(k,('?','?'))[0]}|{meta.get(k,('?','?'))[1]}|calib\n{''.join(s)}\n")
            k=l[1:].split('|')[0]; s=[]
        else: s.append(l)
    o.write(f">{k}|{meta.get(k,('?','?'))[0]}|{meta.get(k,('?','?'))[1]}|calib\n{''.join(s)}\n")
print('genomes read',g,'missing',miss,'scan proteins',n)
