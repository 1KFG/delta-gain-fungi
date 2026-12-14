#!/usr/bin/python3.12
"""Per-species Gll counts and a Gll-domain FASTA (one representative gellin per species).
Inputs (this folder): gellin_candidates.tsv, targets_gll.dom (hmmsearch domtblout of gll.hmm), targets.faa, targets.tsv.
Outputs: species_gll_counts.tsv, gellin_proteins_all.tsv, gll_domains_rep.fa, gll_domains_rep.tsv"""
import csv,collections
from Bio import SeqIO
cand={r['protein_id']:r for r in csv.DictReader(open('gellin_candidates.tsv'),delimiter='\t')}
dom=collections.defaultdict(list)
for l in open('targets_gll.dom'):
    if l[0]=='#':continue
    x=l.split()
    if x[0] in cand: dom[x[0]].append((int(x[17]),int(x[18]),float(x[12])))
seq={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse('targets.faa','fasta') if r.id in cand}
# species table
sp=collections.defaultdict(list)
for p,r in cand.items(): sp[(r['phylum'],r['species'])].append(p)
strains=collections.defaultdict(set)
for r in csv.DictReader(open('targets.tsv'),delimiter='\t'): strains[r['SPECIES']].add(r['LOCUSTAG'])
with open('species_gll_counts.tsv','w') as f:
    f.write('phylum\tspecies\tgenomes_in_BFD\tgellin_like_proteins\tproteins_per_genome_max\tgll_count_mode\tgll_counts\tlengths_min\tlengths_max\n')
    for (ph,s),ps in sorted(sp.items()):
        per=collections.Counter(p.split('_')[0] for p in ps)
        gc=[cand[p]['n_gll'] for p in ps]; ln=[int(cand[p]['len']) for p in ps]
        mode=collections.Counter(gc).most_common(1)[0][0]
        f.write(f"{ph}\t{s}\t{len(strains[s])}\t{len(ps)}\t{max(per.values())}\t{mode}\t{','.join(sorted(set(gc)))}\t{min(ln)}\t{max(ln)}\n")
with open('gellin_proteins_all.tsv','w') as f:
    f.write('protein_id\tphylum\tspecies\tstrain\tlen\tn_gll\tgll_coords\n')
    for p,r in cand.items():
        d=sorted(dom[p]); f.write(f"{p}\t{r['phylum']}\t{r['species']}\t{r['strain']}\t{r['len']}\t{r['n_gll']}\t{';'.join(f'{a}-{b}' for a,b,_ in d)}\n")
# representative per species: most domains, then longest; only proteins with 8 or 10 domains get ordered domain labels
n=0
with open('gll_domains_rep.fa','w') as fa, open('gll_domains_rep.tsv','w') as ft:
    ft.write('id\tphylum\tspecies\tprotein\tdomain_index\tn_gll_in_protein\tstart\tend\n')
    for (ph,s),ps in sorted(sp.items()):
        ps=[p for p in ps if int(cand[p]['n_gll']) in (8,10)]
        if not ps: continue
        p=max(ps,key=lambda q:(int(cand[q]['n_gll']),int(cand[q]['len'])))
        d=sorted(dom[p]); ng=len(d); tag=s.replace(' ','_').replace('.','')
        for i,(a,b,e) in enumerate(d,1):
            id_=f'{tag}|G{i}of{ng}'; fa.write(f'>{id_}\n{seq[p][a-1:b]}\n'); n+=1
            ft.write(f'{id_}\t{ph}\t{s}\t{p}\t{i}\t{ng}\t{a}\t{b}\n')
print(len(sp),'species;',n,'domains written')
