#!/usr/bin/python3.12
"""Read HAD motif residues from structure alignments to three active HAD enzymes (8wbk, 1zrm, 3qnm).
Run from analysis/gellin_structure/had_motifs after the two foldseek searches (aln_to_refs.tsv, refs_vs_refs.tsv)."""
import csv,collections
three={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def seq(f):
    s=[]; seen=set()
    for l in open(f):
        if l.startswith('ATOM') and l[12:16]==' CA ':
            key=(l[22:27])            # residue number + insertion code; skips alternate-location duplicates
            if key in seen: continue
            seen.add(key); s.append(three.get(l[17:20],'X'))
    return ''.join(s)
ref={k:seq(f'refs/{k}_A.pdb') for k in ('8wbk','1zrm','3qnm')}
def pairs(qaln,taln,qs,ts,tname=None):
    # Locate the aligned target segment in the reference sequence itself, so numbering cannot drift.
    if tname:
        u=taln.replace('-','').replace('X','')
        k=ref[tname].find(taln.replace('-',''))
        if k>=0: ts=k+1
    out={}; i=qs; j=ts
    for a,b in zip(qaln,taln):
        if a!='-' and b!='-': out[j]=(i,a)  # target pos j -> (query pos i, query residue)
        if a!='-': i+=1
        if b!='-': j+=1
    return out
aln=collections.defaultdict(dict)
for r in csv.reader(open('aln_to_refs.tsv'),delimiter='\t'):
    q,t,qs,qe,ts,te,tm,qtm,ttm,qa,ta=r
    aln[(q,t[:4])]=pairs(qa,ta,int(qs),int(ts),t[:4])
rr={}
for r in csv.reader(open('refs_vs_refs.tsv'),delimiter='\t'):
    q,t,qs,qe,ts,te,tm,qa,ta=r
    if q!=t: rr[(q[:4],t[:4])]=pairs(qa,ta,int(qs),int(ts),t[:4])   # target pos -> (query pos, residue)
R='8wbk'; s=ref[R]
d18=s.index('LFDVQGT')+2  # 0-based index of the D in 'LFDVQGT'
print('8wbk reference length',len(s),'; motif I Asp (mutated to Asn in 8wbo, D18N) is residue',d18+1,'in this chain numbering; local sequence',s[d18-2:d18+7])
rows=[]
for p in range(1,len(s)+1):
    a=s[p-1]
    r1=rr.get(('1zrm',R),{}).get(p); r3=rr.get(('3qnm',R),{}).get(p)
    x1=r1[1] if r1 else '-'; x3=r3[1] if r3 else '-'
    cons = a in 'DESTKRNQH' and x1==a and x3==a
    cy=aln.get(('Crep_Tlast',R),{}).get(p); mu=aln.get(('Muco_Tlast',R),{}).get(p)
    cy8=aln.get(('Crep_T8',R),{}).get(p); mu8=aln.get(('Muco_T8',R),{}).get(p)
    rows.append((p,a,x1,x3,cons,cy[1] if cy else '-',mu[1] if mu else '-',cy8[1] if cy8 else '-',mu8[1] if mu8 else '-'))
print('\nPositions where 8wbk, 1zrm and 3qnm all carry the same polar/charged residue (structure-aligned):')
print('8wbk_pos res | 1zrm 3qnm | chytrid(Tlast,T8) | Mucor(Tlast,T8)')
for r in rows:
    if r[4]: print(f'{r[0]:4d} {r[1]} | {r[2]} {r[3]} | {r[5]} {r[7]} | {r[6]} {r[8]}')
cons=[r for r in rows if r[4]]
def agree(col): return sum(1 for r in cons if r[col]==r[1])
print(f'\nconserved reference positions: {len(cons)}; chytrid identical at {agree(5)} (Tlast) / {agree(7)} (T8); Mucor identical at {agree(6)} (Tlast) / {agree(8)} (T8)')
print('\nmotif I region (8wbk',d18-1,'to',d18+8,'):')
for r in rows[d18-2:d18+8]: print(f'{r[0]:4d} ref {r[1]} 1zrm {r[2]} 3qnm {r[3]} | chytrid {r[5]}/{r[7]} | Mucor {r[6]}/{r[8]}')
