#!/usr/bin/env python3.12
"""Compare each raw NCBI assembly with the BFD cleaned assembly: contigs and bp that cleaning removed. Usage: 08_clean_vs_raw.py <tblastn_fn dir>"""
import csv, gzip, os, sys
from multiprocessing import Pool
D = sys.argv[1]; N = '/bigdata/stajichlab/shared/projects/1KFG/2026/NCBI_fungi/source/NCBI_ASM'
C = '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input_clean_genomes'
def lens(p):
    d = {}; n = None
    for l in gzip.open(p, 'rb'):
        if l[:1] == b'>': n = l[1:].split()[0].decode(); d[n] = 0
        else: d[n] += len(l) - 1
    return d
def one(r):
    a = r['ASMID']; raw = lens(f'{N}/{a}/{a}_genomic.fna.gz'); c = f'{C}/{a}.fa.gz'
    cl = lens(c) if os.path.exists(c) else {}
    dr = {k: v for k, v in raw.items() if k not in cl}; big = max(dr.items(), key=lambda x: x[1], default=('', 0))
    return [r['LOCUSTAG'], a, r['PHYLUM'], r['SPECIES'], len(raw), sum(raw.values()), int(bool(cl)), len(dr), sum(dr.values()), round(100 * sum(dr.values()) / sum(raw.values()), 2), sum(v >= 100000 for v in dr.values()), *big]
if __name__ == '__main__':
    T = sorted(csv.DictReader(open(f'{D}/targets.tsv'), delimiter='\t'), key=lambda r: -float(r['bp'] or 0))
    with Pool(7) as p: res = p.map(one, T, chunksize=1)
    with open(f'{D}/clean_vs_raw.tsv', 'w') as o:
        o.write('LOCUSTAG\tASMID\tPHYLUM\tSPECIES\traw_contigs\traw_bp\thas_clean\tremoved_contigs\tremoved_bp\tremoved_pct\tremoved_ge100kb\tlargest_removed\tlargest_removed_bp\n')
        for r in sorted(res, key=lambda r: -r[9]): o.write('\t'.join(map(str, r)) + '\n')
