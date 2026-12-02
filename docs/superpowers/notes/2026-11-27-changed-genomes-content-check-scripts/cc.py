import sys, gzip, hashlib, os, time
from multiprocessing import Pool
SEQDB="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/proteins"
def load(p):
    d={}  # id -> list of hashes (sorted later)
    pairs=set(); n=0; cur=None; h=None
    def fin():
        nonlocal n
        if cur is not None:
            pairs.add((cur,h.hexdigest())); n+=1
    with gzip.open(p,'rt') as f:
        for line in f:
            if line.startswith('>'):
                fin(); cur=line[1:].split()[0] if line[1:].strip() else ''; h=hashlib.sha1()
            else:
                h.update(line.strip().encode())
        fin()
    return pairs,n
def mt(p):
    try: return time.strftime('%Y-%m-%dT%H:%M:%S',time.localtime(os.stat(p).st_mtime))
    except OSError: return ''
def work(a):
    chunk,tag,pp=a
    sp=f"{SEQDB}/{hashlib.sha1(tag.encode()).hexdigest()[:2]}/{tag}.proteins.fa.gz"
    r=dict(chunk_id=chunk,locustag=tag,proteins_path=pp,protein_mtime=mt(pp),seqdb_mtime=mt(sp))
    pe=os.path.exists(pp); se=os.path.exists(sp)
    r.update(class_='',n_total_protein_file='',n_total_seqdb='',n_seq_changed='',n_id_added='',n_id_removed='',n_changed_proteins='',err='')
    try:
        if not pe: r['class_']='protein_file_missing'
        elif not se:
            r['class_']='seqdb_file_missing'
        if pe and se:
            A,na=load(pp); B,nb=load(sp)
            ia={i for i,_ in A}; ib={i for i,_ in B}
            r['n_total_protein_file']=na; r['n_total_seqdb']=nb
            if A==B: c='identical'
            elif ia==ib: c='ids_same_seq_differ'
            else: c='ids_differ'
            added=len(ia-ib); removed=len(ib-ia)
            seqch=len({i for i,_ in A-B}&ib)
            r.update(class_=c,n_id_added=added,n_id_removed=removed,n_seq_changed=seqch,n_changed_proteins=added+seqch)
    except Exception as e:
        r['err']=repr(e); r['class_']='error'
    return r
if __name__=='__main__':
    man,k,K,out=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
    rows=[l.rstrip('\n').split('\t') for l in open(man)][1:]
    rows=[r for i,r in enumerate(rows) if i%K==k]
    cols=['chunk_id','locustag','proteins_path','protein_mtime','seqdb_mtime','class_','n_total_protein_file','n_total_seqdb','n_changed_proteins','n_seq_changed','n_id_added','n_id_removed','err']
    with Pool(int(os.environ.get('SLURM_CPUS_PER_TASK','8'))) as p, open(out,'w') as o:
        o.write('\t'.join(cols)+'\n')
        for r in p.imap(work,rows,chunksize=4):
            o.write('\t'.join(str(r[c]) for c in cols)+'\n')
