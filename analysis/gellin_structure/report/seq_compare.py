#!/usr/bin/python3.12
"""Chytrid vs Mucor Gll domains at sequence level: identity matrix, paralog baseline, and Rhizopus ortholog baseline."""
import itertools,statistics as st
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
al=Align.PairwiseAligner(); al.mode='local'; al.substitution_matrix=substitution_matrices.load('BLOSUM62'); al.open_gap_score=-11; al.extend_gap_score=-1
D={r.id:str(r.seq) for r in SeqIO.parse('gll_domains_pair.fa','fasta')}
mu={k:v for k,v in D.items() if k.startswith('Muco')}; cr={k:v for k,v in D.items() if k.startswith('Crep')}
def ident(a,b):
    x=al.align(a,b)[0]; L=sum(e-s for s,e in x.aligned[0]); n=sum(1 for (s1,e1),(s2,e2) in zip(*x.aligned) for j in range(e1-s1) if a[s1+j]==b[s2+j])
    return 100*n/L,L,x.score
# Rhizopus domains (ortholog baseline) from the rep set, positions G1..G10
import csv
meta={r['id']:r for r in csv.DictReader(open('../bfd/gll_domains_rep.tsv'),delimiter='\t')}
seq={r.id:str(r.seq) for r in SeqIO.parse('../bfd/gll_domains_rep.fa','fasta')}
rh={int(m['domain_index']):seq[i] for i,m in meta.items() if m['species']=='Rhizopus microsporus' and m['n_gll_in_protein']=='10'}
print('Rhizopus microsporus rep domains',len(rh))
mk=sorted(mu,key=lambda s:int(s.split('_d')[1].split('_')[0]))
pi=lambda k:int(k.split('_d')[1].split('_')[0])
# 1. paralog baseline (Mucor Gi vs Gj, i!=j) and ortholog baseline (Mucor Gi vs Rhizopus Gi)
par=[ident(mu[a],mu[b])[0] for a,b in itertools.combinations(mk,2)]
orth=[ident(mu[k],rh[pi(k)])[0] for k in mk if pi(k) in rh]
print(f'Mucor paralog pairs (Gi vs Gj): n={len(par)} median identity {st.median(par):.0f}% (min {min(par):.0f}, max {max(par):.0f})')
print(f'Mucor vs Rhizopus same-position: n={len(orth)} median {st.median(orth):.0f}% (min {min(orth):.0f}, max {max(orth):.0f})')
# 2. chytrid domain vs all Mucor domains
ck=sorted(cr,key=pi)
print('chytrid domain: best Mucor domain (identity%, aligned aa, score) | second best')
rows=[]
for c in ck:
    r=sorted(((ident(cr[c],mu[m]),m) for m in mk),key=lambda t:-t[0][2])
    (i1,l1,s1),m1=r[0]; (i2,l2,s2),m2=r[1]
    rows.append((c,m1,i1,l1,s1,m2,i2,s2)); print(f'{c}\t{m1}\t{i1:.0f}%\t{l1}\t{s1:.0f}\t|\t{m2}\t{i2:.0f}%\t{s2:.0f}')
with open('seq_compare.tsv','w') as f:
    f.write('chytrid_domain\tbest_mucor\tidentity\taligned\tscore\tsecond\tidentity2\tscore2\n')
    for r in rows: f.write('\t'.join(str(x) for x in r)+'\n')
