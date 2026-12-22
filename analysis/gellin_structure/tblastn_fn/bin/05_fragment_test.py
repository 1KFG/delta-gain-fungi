#!/usr/bin/env python3.12
"""Detection rate for a real gellin locus after cutting it into contigs as short as those of the poor assemblies.

Usage: 05_fragment_test.py <tblastn_fn dir>   (needs hmmer/3.4, ncbi-blast/2.17.0+, $SCRATCH)
Sources: every locus with n_gll >= 3 that overlaps a gene model with >= 3 Gll domains, +- FLANK bp.
Contig lengths are drawn from the real contigs of the focal genomes in each N50 bin.
Queries from the source genus are ignored, so each test asks whether a relative finds the gene.
Not modelled: sequence that is absent from the assembly.
"""
import csv, gzip, os, random, re, subprocess, sys, collections
from concurrent.futures import ThreadPoolExecutor
D = sys.argv[1]; REP = 20; FLANK = 10000; NP = int(os.environ.get('NP', 7)); random.seed(1)
N = '/bigdata/stajichlab/shared/projects/1KFG/2026/NCBI_fungi/source/NCBI_ASM'
W = os.environ['SCRATCH'] + '/gellin_frag'; os.makedirs(W, exist_ok=True)
BINS = [(0, 5000), (5000, 8000), (8000, 15000), (15000, 30000), (30000, 100000)]
T = {r['LOCUSTAG']: r for r in csv.DictReader(open(f'{D}/targets.tsv'), delimiter='\t')}
def lens(L): return [int(x) for x in gzip.open(f'{D}/hits/{L}.contiglen.gz', 'rt')]
def n50(v):
    h = sum(v) / 2; c = 0
    for x in v:
        c += x
        if c >= h: return x
pool = collections.defaultdict(list); ng = collections.Counter()
for L, r in T.items():
    if r['why'] != 'focal': continue
    v = lens(L); k = n50(v)
    for b in BINS:
        if b[0] <= k < b[1]: ng[b] += 1; pool[b].append(v)
src = [r for r in csv.DictReader(open(f'{D}/loci.tsv'), delimiter='\t') if r['decoy'] == '0' and int(r['n_gll']) >= 3 and int(r['max_gene_gll']) >= 3]
def fasta(L):
    d = {}; n = None
    for l in gzip.open(f"{N}/{T[L]['ASMID']}/{T[L]['ASMID']}_genomic.fna.gz", 'rt'):
        if l[0] == '>': n = l[1:].split()[0]; d[n] = []
        else: d[n].append(l.strip())
    return {k: ''.join(v) for k, v in d.items()}
parts = [open(f'{W}/p{i}.fa', 'w') for i in range(NP)]; j = 0; meta = {}
for L in sorted({s['LOCUSTAG'] for s in src}):
    fa = fasta(L)
    for s in (x for x in src if x['LOCUSTAG'] == L):
        q = fa[s['contig']]; a = max(0, int(s['start']) - FLANK); reg = q[a:int(s['end']) + FLANK]
        sid = f"{L}@{s['contig']}@{s['start']}"; meta[sid] = s
        for b in BINS:
            for rep in range(REP):
                v = random.choice(pool[b]); n = random.choices(v, weights=v)[0]; p = -random.randrange(n); k = 0  # first contig is length-weighted
                while p < len(reg):
                    e = p + n
                    f = reg[max(p, 0):e]
                    if len(f) >= 200: parts[j % NP].write(f'>{sid}|{b[0]}|{rep}|{k}\n{f}\n'); j += 1
                    p = e; k += 1; n = random.choice(v)
[p.close() for p in parts]
def run(i):
    f = f'{W}/p{i}'
    subprocess.run(f'''makeblastdb -in {f}.fa -dbtype nucl -out {f} >/dev/null
tblastn -query {D}/queries.faa -db {f} -evalue 1e-3 -dbsize 50000000 -seg yes -max_target_seqs 100000 -outfmt "6 qseqid sseqid evalue" > {f}.tb
esl-translate -l 30 {f}.fa > {f}.orf
hmmsearch --cpu 1 --noali -Z 1000000 --domZ 1000000 -E 1e-3 --domE 1e-3 --domtblout {f}.dom {D}/profiles/GllWide.hmm {f}.orf >/dev/null''', shell=True, check=True, executable='/bin/bash')
with ThreadPoolExecutor(NP) as ex: list(ex.map(run, range(NP)))
genus = lambda t: T[t]['GENUS'] if t in T else {'F750FE6D': 'Mucor', 'F888095F': 'Phycomyces'}[t]
E = collections.defaultdict(lambda: 1.0); dom = collections.Counter()
for i in range(NP):
    for l in open(f'{W}/p{i}.tb'):
        q, s, e = l.split(); sid, b, rep, k = s.split('|'); t = q[:8]
        if genus(t) == genus(sid[:8]): continue
        cl = 'zygo' if t in ('F750FE6D', 'F888095F') else 'chytrid'
        E[(sid, b, rep, cl)] = min(E[(sid, b, rep, cl)], float(e))
    for l in open(f'{W}/p{i}.dom'):
        if l[0] != '#':
            sid, b, rep, k = re.search(r'source=(\S+)', l)[1].split('|'); dom[(sid, b, rep, k)] += 1
one = collections.Counter(); tot = collections.Counter()
for (sid, b, rep, k), n in dom.items(): one[(sid, b, rep)] = max(one[(sid, b, rep)], n); tot[(sid, b, rep)] += n
with open(f'{D}/fragment_test.tsv', 'w') as o:
    o.write('source\tphylum\tspecies\tlocus_n_gll\tn50_bin\tgenomes_in_bin\trep\tE_zygo\tE_chytrid\tmax_gll_one_contig\tsum_gll\n')
    for sid, s in meta.items():
        for b in BINS:
            for rep in range(REP):
                k = (sid, str(b[0]), str(rep))
                o.write('\t'.join(map(str, [sid, s['PHYLUM'], s['SPECIES'], s['n_gll'], f'{b[0]}-{b[1]}', ng[b], rep, E[k + ('zygo',)], E[k + ('chytrid',)], one[k], tot[k]])) + '\n')
print(len(meta), 'source loci', dict(ng))
subprocess.run(['rm', '-r', W])
