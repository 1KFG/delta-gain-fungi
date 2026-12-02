import csv,glob,collections,subprocess
P='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_dnarepair/analysis/pathway_census/results/manifests/'
N='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/docs/superpowers/notes/'
rows=[]
for f in sorted(glob.glob('part.*.tsv')): rows+=list(csv.DictReader(open(f),delimiter='\t'))
t=subprocess.run(['zstd','-dc',P+'genomes.tsv.zst'],capture_output=True,text=True).stdout.splitlines()
h=t[0].split('\t'); g={}
for l in t[1:]:
    d=dict(zip(h,l.split('\t'))); g[d['locustag']]=d
al={l.split('\t')[0]:l.split('\t')[1] for l in list(open(P+'prefix_aliases.6rows.tsv'))[1:]}
z=subprocess.run(['zstd','-dc',N+'2026-11-27-extraction-failures-check.tsv.zst'],capture_output=True,text=True).stdout.splitlines()
hh=z[0].split('\t'); fails=set()
for l in z[1:]:
    d=dict(zip(hh,l.split('\t')))
    if d['reannotated_prefix']=='no': fails.add(d['genome_prefix'])
cols=['locustag','alias_new_prefix','species','phylum','class_content','protein_mtime','seqdb_mtime','mtime_newer','n_total_protein_file','n_total_seqdb','n_changed_proteins','n_seq_changed','n_id_added','n_id_removed','in_failing90','proteins_path']
out=[]
for r in rows:
    d=g[r['locustag']]
    out.append(dict(locustag=r['locustag'],alias_new_prefix=al.get(r['locustag'],''),species=d['species'],phylum=d['phylum'],class_content=r['class_'],
      protein_mtime=r['protein_mtime'],seqdb_mtime=r['seqdb_mtime'],mtime_newer='yes' if r['seqdb_mtime'] and r['protein_mtime']>r['seqdb_mtime'] else 'no',
      n_total_protein_file=r['n_total_protein_file'],n_total_seqdb=r['n_total_seqdb'],n_changed_proteins=r['n_changed_proteins'],n_seq_changed=r['n_seq_changed'],n_id_added=r['n_id_added'],n_id_removed=r['n_id_removed'],
      in_failing90='yes' if r['locustag'] in fails else 'no',proteins_path=r['proteins_path']))
out.sort(key=lambda r:(r['class_content']=='identical',r['locustag']))
with open('table.tsv','w') as o:
    w=csv.DictWriter(o,cols,delimiter='\t'); w.writeheader(); w.writerows(out)
ch=[r for r in out if r['class_content']!='identical']
print('classes',collections.Counter(r['class_content'] for r in out))
print('changed',len(ch),'alias',sum(1 for r in ch if r['alias_new_prefix']))
print('changed & mtime_newer',sum(r['mtime_newer']=='yes' for r in ch),'identical but mtime newer',[ (r['locustag'],r['protein_mtime'],r['species']) for r in out if r['class_content']=='identical' and r['mtime_newer']=='yes'])
print('fail90 subset of changed', all(r['class_content']!='identical' for r in out if r['in_failing90']=='yes'), sum(r['in_failing90']=='yes' for r in ch))
print('changed mtime dates',collections.Counter(r['protein_mtime'][:10] for r in ch))
print('seqdb mtime range',min(r['seqdb_mtime'] for r in out),max(r['seqdb_mtime'] for r in out))
tot=collections.Counter(r['phylum'] for r in out); cc=collections.Counter(r['phylum'] for r in ch)
for p,n in tot.most_common(): print(p,cc[p],n,f'{100*cc[p]/n:.2f}%')
print('ids_differ stats'); 
for r in ch[:0]: pass
import statistics
for c in ['ids_differ','ids_same_seq_differ']:
    xs=[r for r in ch if r['class_content']==c]
    print(c,len(xs),'changed/total sum',sum(int(r['n_changed_proteins']) for r in xs),sum(int(r['n_total_protein_file']) for r in xs))
print('added-only/removed-only/both',sum(1 for r in ch if r['class_content']=='ids_differ' and int(r['n_id_added'])>0 and int(r['n_id_removed'])==0),sum(1 for r in ch if r['class_content']=='ids_differ' and int(r['n_id_added'])==0 and int(r['n_id_removed'])>0),sum(1 for r in ch if r['class_content']=='ids_differ' and int(r['n_id_added'])>0 and int(r['n_id_removed'])>0))
fr=[int(r['n_changed_proteins'])/int(r['n_total_protein_file']) for r in ch if r['n_total_protein_file']]
print('frac changed median',statistics.median(fr),min(fr),max(fr))
