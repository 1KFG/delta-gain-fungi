#!/usr/bin/env python3
"""Score the di-phenylalanine motif of Gll domains (Nguyen et al. 2021: F124/F125 of GllA-1, loop between beta10 and beta11).
Position: match columns 113-114 (1-based) of domain_alignment/gll_domains_87.match.afa, checked on the 10 domains that contain GllA-1's 'SFFARR'.
Calls per domain: FF (strict), di-aromatic ([FYW][FYW]), partial (one aromatic [FYW]), none (two residues, no aromatic pair),
deleted (domain spans the columns but has a gap at one or both), truncated (the domain call ends before column 114).
Writes domain_alignment/diphe_scores.tsv (one row per domain) and diphe_by_protein.tsv. Usage: 07_score_diphe.py"""
import collections
R='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/'
A=R+'domain_alignment/'
def fa(f):
    d={};k=None
    for l in open(f):
        l=l.strip()
        if l.startswith('>'): k=l[1:].split()[0]; d[k]=[]
        elif k: d[k].append(l)
    return {a:''.join(b) for a,b in d.items()}
aln=fa(A+'gll_domains_87.match.afa')
idx={}
for l in open(A+'tree/domain_index.tsv'):
    f=l.rstrip('\n').split('\t')
    if f[0]!='tip': idx[f[0]]=f
sub={}
for l in open(R+'alignment/selected.tsv'):
    f=l.rstrip('\n').split('\t')
    if f[0]!='protein_id': sub[f[0].replace('-T1','')]=f[2]
def call(a,b,v=None):
    if a=='-' or b=='-':
        # 'truncated': the domain call ends before column 114; 'deleted': the domain spans these columns but has no residue in one or both
        last=max(i for i,c in enumerate(v) if c!='-') if v and any(c!='-' for c in v) else -1
        return 'truncated' if last<113 else 'deleted'
    if a=='F' and b=='F': return 'FF'
    if a in 'FYW' and b in 'FYW': return 'di-aromatic'
    if a in 'FYW' or b in 'FYW': return 'partial'
    return 'none'
rows=[]
for k,v in aln.items():
    tip=k.rsplit('/',1)[0]+'_at_'+k.rsplit('/',1)[1]; f=idx[tip]
    prot=f[1]; locus=prot.split('_')[0]+'_'+prot.split('_')[1]
    sp=sub.get(locus,'Chytridiomycotina' if locus=='F3B19FD7_011026' else '?')
    rows.append((locus,prot,sp,int(f[4]),int(f[5]),f[2],f[3],v[112]+v[113],call(v[112],v[113],v)))
with open(A+'diphe_scores.tsv','w') as o:
    o.write('protein_id\ttaxon\tsubphylum\tdomain_n\tn_domains\tfrom\tto\tcol113_114\tcall\n')
    for r in sorted(rows,key=lambda r:(r[0],r[3])): o.write('\t'.join(map(str,r))+'\n')
print('domains',len(rows),'calls',dict(collections.Counter(r[8] for r in rows)))
print('\nby domain number (FF / di-aromatic-not-FF / partial / none / gapped):')
for n in range(1,11):
    s=[r for r in rows if r[3]==n]
    if not s: continue
    c=collections.Counter(r[8] for r in s)
    print(f'  d{n}: n={len(s):3d}  FF {c["FF"]:3d}  di-aromatic {c["di-aromatic"]:3d}  partial {c["partial"]:3d}  none {c["none"]:3d}  deleted {c["deleted"]:3d}  truncated {c["truncated"]:3d}')
print('\ndomain 1 by subphylum:')
for g in sorted(set(r[2] for r in rows)):
    s=[r for r in rows if r[3]==1 and r[2]==g]
    if s: c=collections.Counter(r[8] for r in s); print(f'  {g}: n={len(s)} FF {c["FF"]} di-aromatic {c["di-aromatic"]} partial {c["partial"]} none {c["none"]} deleted {c["deleted"]} truncated {c["truncated"]}')
byp=collections.defaultdict(list)
for r in rows: byp[r[0]].append(r)
ntot=len(byp); has=sum(1 for v in byp.values() if any(x[8]=='FF' for x in v)); has1=sum(1 for v in byp.values() if any(x[3]==1 and x[8]=='FF' for x in v)); hasany=sum(1 for v in byp.values() if any(x[8] in('FF','di-aromatic') for x in v))
print(f'\nproteins {ntot}: >=1 domain with FF {has}; domain 1 with FF {has1}; >=1 FF or di-aromatic {hasany}')
with open(A+'diphe_by_protein.tsv','w') as o:
    o.write('protein_id\ttaxon\tsubphylum\tn_domains\tn_FF\tn_diaromatic\tdomains_with_FF\n')
    for p,v in sorted(byp.items()):
        o.write(f"{p}\t{v[0][1]}\t{v[0][2]}\t{len(v)}\t{sum(x[8]=='FF' for x in v)}\t{sum(x[8]=='di-aromatic' for x in v)}\t{','.join('d'+str(x[3]) for x in v if x[8]=='FF')}\n")
