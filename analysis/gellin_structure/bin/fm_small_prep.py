#!/usr/bin/python3.12
"""Select the domains for the trimmed FoldMason/hmmalign trees (fm_small/) and extract the new chytrid domains.
Run from analysis/gellin_structure. Existing domains and their ESMFold models come from fm401/. New domains (two Nowakowskiella proteins and
two C. replicatum proteins) are cut from all_ZZF/had_check/full.faa with the HMM-hit coordinates in all_ZZF/domain_alignment/tree/domain_index.tsv."""
import csv
from Bio import SeqIO
KEEP_PROT={ # one protein per species
 'Mucoromycota':['F750FE6D_010098-T1','FE9C2CC8_008874-T1','FB622717_009365-T1','F5B74B37_009690-T1','F7842AA1_001130-T1','FE0889C4_004784-T1'],
 'Mortierellomycota':['F124EEE6_001440-T1','F4317B24_009824-T1'],
 'Chytridiomycota':['F3B19FD7_013580-T1']}
safe={r['original_id']:r['safe_id'] for r in csv.DictReader(open('fm401/id_map.tsv'),delimiter='\t')}
seq={r.id:str(r.seq) for r in SeqIO.parse('fm401/domains_safe.fa','fasta')}
sel=[]
for r in csv.DictReader(open('tree9/domains.tsv'),delimiter='\t'):
    if r['phylum']=='outgroup' or r['protein'].startswith('6LCI') or r['protein'] in KEEP_PROT.get(r['phylum'],[]): sel.append(r['id'])
# the 6LCI row has its own phylum label; keep any row whose id is not Mucoromycota/Mortierellomycota/Chytridiomycota already handled
old=[safe[i] for i in sel]
full={r.id:str(r.seq) for r in SeqIO.parse('all_ZZF/had_check/full.faa','fasta')}
NEW={'F3B19FD7_002675-T1':('Cladochytrium_replicatum_002675','F3B19FD7_002675_Cladochytrium_replicatum'),
     'F8CE6C00_006403-T1':('Nowakowskiella_JEL0078_006403','F8CE6C00_006403_Nowakowskiella_sp_JEL0078'),
     'F58B3FB2_008053-T1':('Nowakowskiella_JEL0407_008053','F58B3FB2_008053_Nowakowskiella_sp_JEL0407')}
# F3B19FD7_011026 is not in full.faa under that name? handle below
new=[]
for r in csv.DictReader(open('all_ZZF/domain_alignment/tree/domain_index.tsv'),delimiter='\t'):
    for pid,(short,dn) in list(NEW.items())+[('F3B19FD7_011026-T1',('Cladochytrium_replicatum_011026','F3B19FD7_011026_Cladochytrium_replicatum'))]:
        if r['protein']==dn:
            a,b=int(r['from']),int(r['to']); sid=f"{short}__d{r['domain_n']}of{r['n_domains']}"
            new.append((sid,full[pid][a-1:b],pid,a,b))
with open('fm_small/domains_all.fa','w') as f:
    for s in old: f.write(f'>{s}\n{seq[s]}\n')
    for s,q,*_ in new: f.write(f'>{s}\n{q}\n')
with open('fm_small/new_domains.fa','w') as f:
    for s,q,*_ in new: f.write(f'>{s}\n{q}\n')
with open('fm_small/selected_ids.tsv','w') as f:
    f.write('safe_id\tsource\tprotein\tfrom\tto\n')
    for s in old: f.write(f'{s}\tfm401\t\t\t\n')
    for s,q,pid,a,b in new: f.write(f'{s}\tnew\t{pid}\t{a}\t{b}\n')
print('existing',len(old),'new',len(new),'total',len(old)+len(new),'; new lengths',min(len(q) for _,q,*_ in new),max(len(q) for _,q,*_ in new))
