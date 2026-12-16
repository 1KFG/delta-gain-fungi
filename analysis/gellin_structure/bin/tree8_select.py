#!/usr/bin/python3.12
"""Select a pared-down domain set for the Gll tree and write tree8/domains.fa + tree8/domains.tsv.
Run from analysis/gellin_structure after 'module load seqkit/2.4.0'.
Sampling rule (stated, not optimised): one species per chosen genus (the species whose best genome has the most gellin-like
proteins; ties -> the first alphabetically), every gellin-like protein (>=8 Gll hits) from that species' best genome, so both
copies are kept where a genome has two. Mortierellomycota: 4 species, one per genus. Chytrid: 7 profile domains + the
residue 227-355 domain. Outgroup: non-overlapping PF14200 domains >=100 aa from the non-gellin ricin-B protein FC41EFBB_001843-T1, and 6LCI_A."""
import csv,collections,subprocess,re
from Bio import SeqIO
GEN=['Mucor','Rhizopus','Rhizomucor','Lichtheimia','Absidia','Backusella','Cunninghamella','Phycomyces','Pilobolus','Syncephalastrum','Choanephora','Apophysomyces','Saksenaea','Mycotypha','Radiomycetaceae_placeholder']
GEN=GEN[:-1]
MORT=['Entomortierella','Podila','Mortierella','Actinomortierella']
cand=[r for r in csv.DictReader(open('bfd/gellin_candidates.tsv'),delimiter='\t') if int(r['n_gll'])>=8]
# strain -> proteins
by=collections.defaultdict(list)
for r in cand: by[(r['species'],r['strain'])].append(r)
sp=collections.defaultdict(list)
for (s,st),rs in by.items(): sp[s].append((len(rs),st,rs))
chosen=[]
for g in GEN+MORT:
    opts=[(s,max(v)) for s,v in sp.items() if s.split()[0]==g]
    if not opts: print('no species for',g); continue
    opts.sort(key=lambda x:(-x[1][0],x[0]))
    s,(n,st,rs)=opts[0]
    if s=='Mucor lusitanicus' or g=='Mucor':
        pass
    chosen.append((g,s,st,rs))
# extra species added because they were the best sequence neighbours of chytrid domains (tree8/neighbours.txt)
EXTRA=['Lobosporangium transversale','Linnemannia hyalina','Podila verticillata','Mucor mucedo','Backusella tuberculispora','Phycomyces nitens','Radiomyces spectabilis','Gongronella butleri','Cokeromyces recurvatus']
for s_ in EXTRA:
    if s_ not in sp: print('EXTRA species not in candidate list:',s_); continue
    n,st,rs=max(sp[s_]); chosen.append((s_.split()[0],s_,st,rs))
# force Mucor lusitanicus CBS 277.49 with both paralogs
for i,(g,s,st,rs) in enumerate(chosen):
    if g=='Mucor' and s not in EXTRA:
        ml=[r for r in cand if r['protein_id'].startswith('F750FE6D')]
        chosen[i]=(g,'Mucor lusitanicus','CBS 277.49',ml)
# domains from the hmmsearch domain table
dom=collections.defaultdict(list)
for l in open('bfd/targets_gll.dom'):
    if l[0]=='#': continue
    x=l.split()
    if float(x[12])<=1e-3: dom[x[0]].append((int(x[19]),int(x[20]),float(x[12])))
want={r['protein_id']:(g,s,st,r) for g,s,st,rs in chosen for r in rs}
open('tree8/want.txt','w').write('\n'.join(want)+'\n')
subprocess.run('seqkit grep -f tree8/want.txt bfd/targets.faa -o tree8/want_prot.fa',shell=True,check=True)
prot={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse('tree8/want_prot.fa','fasta')}
rows=[]; fa=open('tree8/domains.fa','w')
def emit(i,ph,sp_,pid,k,n,a,b,s):
    fa.write(f'>{i}\n{s}\n'); rows.append((i,ph,sp_,pid,k,n,a,b,len(s)))
for pid,(g,s,st,r) in want.items():
    d=sorted(dom[pid])
    # merge overlapping envelopes
    m=[]
    for a,b,e in d:
        if m and a<=m[-1][1]: continue
        m.append((a,b,e))
    tag=s.replace(' ','_')+('_'+pid.split('_')[1].split('-')[0] if sum(1 for q in want.values() if q[1]==s)>1 else '')
    for k,(a,b,e) in enumerate(m,1):
        emit(f'{tag}|G{k}of{len(m)}',r['phylum'],s,pid,k,len(m),a,b,prot[pid][a-1:b])
# chytrid
cr=[r for r in SeqIO.parse('report/full_pair.fa','fasta') if r.id=='Crep'][0].seq.__str__()
for r in csv.DictReader(open('report/gll_domains_pair.tsv'),delimiter='\t'):
    if r['prot']=='Crep': emit(f"Cladochytrium_replicatum|d{r['idx']}",'Chytridiomycota','Cladochytrium replicatum','F3B19FD7_013580-T1',int(r['idx']),8,int(r['start']),int(r['end']),cr[int(r['start'])-1:int(r['end'])])
emit('Cladochytrium_replicatum|dX_227-355','Chytridiomycota','Cladochytrium replicatum','F3B19FD7_013580-T1',0,8,227,355,cr[226:355])
# outgroup
op={r.id:str(r.seq) for r in SeqIO.parse('tree8/ctrl_prot.fa','fasta')}['FC41EFBB_001843-T1']
dd=sorted([(int(l.split()[17]),int(l.split()[18])) for l in open('tree8/ctrl.dom') if l[0]!='#' and float(l.split()[12])<=1e-3 and int(l.split()[18])-int(l.split()[17])>=99])
sel=[];last=0
for a,b in dd:
    if a>last: sel.append((a,b)); last=b
for k,(a,b) in enumerate(sel,1): emit(f'OUT_EparNG|r{k}','outgroup','Entomortierella parvispora (non-gellin)','FC41EFBB_001843-T1',k,len(sel),a,b,op[a-1:b])
three={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
s6=''.join(three.get(l[17:20],'X') for l in open('report/ctrl_folds/REF_6LCI_A.pdb') if l.startswith('ATOM') and l[12:16]==' CA ')
emit('OUT_6LCI_A|1','outgroup','6LCI mdaA-1 (PDB)','6LCI_A',1,1,1,len(s6),s6)
fa.close()
with open('tree8/domains.tsv','w') as f:
    f.write('id\tphylum\tspecies\tprotein\tidx\tn_in_protein\tstart\tend\tlen\n'); [f.write('\t'.join(map(str,r))+'\n') for r in rows]
print('species chosen:'); [print(' ',g,s,st,len(rs),'protein(s)') for g,s,st,rs in chosen]
print(len(rows),'domains;',collections.Counter(r[1] for r in rows))
