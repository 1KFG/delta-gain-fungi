#!/usr/bin/python3.12
from Bio import Align
from Bio.Align import substitution_matrices
from collections import Counter
def rd(f): return ''.join(l.strip() for l in open(f) if l[0]!='>')
P={'Muco':rd('Muco_gellin.fa'),'Ento':rd('Ento_Gellin.fa'),'Rhiz':rd('ORE12156.fa')}
print('protein\tlen\t%T+S\t%D+E\t%K+R\t%C\t%N+Q\t%G+P')
for k,s in P.items():
    c=Counter(s);n=len(s);f=lambda a:100*sum(c[x] for x in a)/n
    print(f'{k}\t{n}\t{f("TS"):.1f}\t{f("DE"):.1f}\t{f("KR"):.1f}\t{f("C"):.1f}\t{f("NQ"):.1f}\t{f("GP"):.1f}')
al=Align.PairwiseAligner(); al.mode='local'; al.substitution_matrix=substitution_matrices.load('BLOSUM62')
al.open_gap_score=-11; al.extend_gap_score=-1
for a,b,ra,rb in [('Muco','Rhiz',(0,1000),(0,1000)),('Muco','Ento',(0,1000),(2300,4029)),('Rhiz','Ento',(0,1000),(2300,4029)),('Muco','Rhiz',(0,len(P['Muco'])),(0,len(P['Rhiz'])))]:
    x=P[a][ra[0]:ra[1]];y=P[b][rb[0]:rb[1]]
    aln=al.align(x,y)[0]
    idn=sum(1 for (s1,e1),(s2,e2) in zip(*aln.aligned) for i in range(e1-s1) if x[s1+i]==y[s2+i])
    L=sum(e-s for s,e in aln.aligned[0])
    print(f'{a}{ra} vs {b}{rb}: score {aln.score:.0f} aligned {L} aa identical {idn} ({100*idn/L:.0f}%) q {aln.aligned[0][0][0]+ra[0]+1}-{aln.aligned[0][-1][1]+ra[0]} t {aln.aligned[1][0][0]+rb[0]+1}-{aln.aligned[1][-1][1]+rb[0]}')
