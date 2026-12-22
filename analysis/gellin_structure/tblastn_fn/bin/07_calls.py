#!/usr/bin/env python3.12
"""One call per genome from loci.tsv, domain hits and BUSCO. Usage: 07_calls.py <tblastn_fn dir>
Gll-type domain: GllWide i-E <= 1e-3 and score above any overlapping Pfam ricin-B hit.
gellin_annotated: locus with >= 3 Gll domains on a gene model with >= 3.
gellin_not_or_partly_annotated: locus with >= 3 Gll domains, Gll-type, gene model(s) with < 3 or none.
possible_fragments: no such locus, but >= 3 Gll-type domains genome-wide, in loci within 1 kb of a contig end.
isolated_domain: any other Gll-type domain (1-2 per locus).
none: 0.  For the last two: absence_supported if BUSCO complete+fragmented >= 80 %, else inconclusive."""
import csv, gzip, re, sys, collections
D = sys.argv[1]; L = collections.defaultdict(list)
for r in csv.DictReader(open(f'{D}/loci.tsv'), delimiter='\t'):
    if r['decoy'] == '0': L[r['LOCUSTAG']].append(r)
fl = lambda x: float(x) if x else 0.0
out = []
for t in csv.DictReader(open(f'{D}/targets.tsv'), delimiter='\t'):
    hit = collections.defaultdict(list)
    for l in gzip.open(f"{D}/hits/{t['LOCUSTAG']}.domtbl.gz", 'rt'):
        if l[0] != '#': f = l.split(); hit[f[0]].append((f[3], float(f[12]), float(f[13]), int(f[17]), int(f[18])))
    ng = nr = 0
    for hs in hit.values():
        for g in hs:
            if g[0] == 'GllWide' and g[1] <= 1e-3:
                ric = max((x[2] for x in hs if x[0].startswith('Ricin') and x[3] <= g[4] and x[4] >= g[3]), default=0)
                if g[2] > ric: ng += 1
                else: nr += 1  # generic ricin-B
    arr = [r for r in L[t['LOCUSTAG']] if int(r['n_gll']) >= 3 and fl(r['gll_best_score']) > fl(r['ricin_pfam_best_score'])]
    ann = [r for r in arr if int(r['max_gene_gll']) >= 3]; mis = [r for r in arr if int(r['max_gene_gll']) < 3]
    ed = sum(int(r['n_gll']) for r in L[t['LOCUSTAG']] if r['edge'] == '1' and fl(r['gll_best_score']) > fl(r['ricin_pfam_best_score']))
    ev = ann and 'gellin_annotated' or mis and 'gellin_not_or_partly_annotated' or (ed >= 3 and 'possible_fragments') or (ng and 'isolated_domain') or 'none'
    b = float(t['busco']) + float(t['busco_frag'] or 0) if t['busco'] else None
    call = ev if ev in ('gellin_annotated', 'gellin_not_or_partly_annotated', 'possible_fragments') else 'absence_supported' if b is not None and b >= 80 else 'inconclusive'
    out.append(dict(LOCUSTAG=t['LOCUSTAG'], ASMID=t['ASMID'], PHYLUM=t['PHYLUM'], ORDER=t['ord'], SPECIES=t['SPECIES'], STRAIN=t['STRAIN'], why=t['why'],
        n50=t['n50'], busco_c=t['busco'], busco_cf='' if b is None else round(b, 1), has_models=int(bool(t['outname'])), prot_max_gll=t['prot_max_gll'],
        arrays_annotated=len(ann), arrays_not_or_partly_annotated=len(mis), gll_type_domains=ng, ricin_type_domains=nr, gll_type_domains_at_contig_edge=ed, max_domains_one_locus=max((int(r['n_gll']) for r in L[t['LOCUSTAG']]), default=0),
        best_tblastn_E=min((float(r[k]) for r in L[t['LOCUSTAG']] for k in ('best_E_zygo', 'best_E_chytrid') if r[k]), default=''), evidence=ev, call=call))
w = csv.DictWriter(open(f'{D}/genome_calls.tsv', 'w', newline=''), out[0].keys(), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(out)
c = collections.Counter((o['PHYLUM'], o['call']) for o in out)
for k in sorted(c): print(*k, c[k], sep='\t')
