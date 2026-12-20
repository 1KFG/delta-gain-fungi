#!/usr/bin/python3.12
"""Propagate the structure-derived HAD motif positions (had_motifs/) to the C-terminal 300 aa of every sampled gellin by multiple
sequence alignment. Run from analysis/gellin_structure after: module load mafft hmmer. Writes had_motifs/tails.fa, tails.aln, tail_motifs.tsv"""
import csv,collections,subprocess
from Bio import SeqIO,AlignIO
three={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def seq(f):
    s=[];seen=set()
    for l in open(f):
        if l.startswith('ATOM') and l[12:16]==' CA ':
            k=l[22:27]
            if k in seen: continue
            seen.add(k); s.append(three.get(l[17:20],'X'))
    return ''.join(s)
ref={k:seq(f'had_motifs/refs/{k}_A.pdb') for k in ('8wbk','1zrm','3qnm')}
def pairs(qaln,taln,qs,tname):
    k=ref[tname].find(taln.replace('-','')); ts=k+1 if k>=0 else None
    out={}; i=qs; j=ts
    for a,b in zip(qaln,taln):
        if a!='-' and b!='-': out[j]=i
        if a!='-': i+=1
        if b!='-': j+=1
    return out
m={}
for r in csv.reader(open('had_motifs/aln_to_refs.tsv'),delimiter='\t'):
    q,t,qs,qe,ts,te,tm,qtm,ttm,qa,ta=r
    if q in ('Crep_Tlast','Muco_Tlast') and t[:4]=='8wbk': m[q]=pairs(qa,ta,int(qs),'8wbk')
SITES={8:'motif I Asp',12:'motif I Thr/Ser',124:'N124',154:'K154',183:'D183',223:'S223'}
# tails
want={r.id:str(r.seq) for r in SeqIO.parse('tree8/want_prot.fa','fasta')}
cr=str(next(SeqIO.parse('corrected_fold/Crep_corrected.faa','fasta')).seq)
meta={}
for r in csv.DictReader(open('tree8/domains.tsv'),delimiter='\t'):
    if r['phylum'] in ('Mucoromycota','Mortierellomycota'): meta[r['protein']]=(r['phylum'][:4],r['species'])
tails={}
for pid,s in want.items():
    if pid in meta: tails[pid]=s[-300:]
tails['CHYTRID_F3B19FD7_013580']=cr[-300:]
open('had_motifs/tails.fa','w').write(''.join(f'>{k}\n{v}\n' for k,v in tails.items()))
subprocess.run('mafft --localpair --maxiterate 1000 --thread 8 had_motifs/tails.fa > had_motifs/tails.aln 2>/dev/null',shell=True,check=True)
aln={r.id:str(r.seq) for r in AlignIO.read('had_motifs/tails.aln','fasta')}
def col_of(pid,qpos):   # qpos 1-based in the 300-aa window
    k=0
    for c,ch in enumerate(aln[pid]):
        if ch!='-':
            k+=1
            if k==qpos: return c
cm=col_of('CHYTRID_F3B19FD7_013580',1); 
Mu=[p for p in aln if p.startswith('F750FE6D_010098')][0]
print('tails aligned:',len(aln),'; Mucor reference',Mu)
print('site | chytrid window pos -> col | Mucor window pos -> col | same column?')
cols={}
for s,lab in SITES.items():
    qc=m['Crep_Tlast'].get(s); qm=m['Muco_Tlast'].get(s)
    cc=col_of('CHYTRID_F3B19FD7_013580',qc) if qc else None; cmu=col_of(Mu,qm) if qm else None
    cols[s]=(cc,cmu); print(f'{s:4d} {lab:16s} chytrid {qc}->{cc}  Mucor {qm}->{cmu}  same: {cc==cmu}')
with open('had_motifs/tail_motifs.tsv','w') as f:
    f.write('protein\tphylum\tspecies\t'+'\t'.join(f'{s}_{SITES[s]}' for s in SITES)+'\n')
    for p in aln:
        ph,sp=meta.get(p,('Chyt','Cladochytrium replicatum'))
        f.write(f'{p}\t{ph}\t{sp}\t'+'\t'.join((aln[p][cols[s][1]] if cols[s][1] is not None else '?') for s in SITES)+'\n')
rows=[l.rstrip('\n').split('\t') for l in open('had_motifs/tail_motifs.tsv')][1:]
print('\nresidue at each structure-mapped site (read from the Mucor-derived column), by phylum:')
for i,s in enumerate(SITES):
    for ph in ('Muco','Mort'):
        c=collections.Counter(r[3+i] for r in rows if r[1]==ph); print(f'  {s:4d} {SITES[s]:16s} {ph}: {dict(c.most_common(5))}')
    print(f'       chytrid: {[r[3+i] for r in rows if r[1]=="Chyt"]}')
