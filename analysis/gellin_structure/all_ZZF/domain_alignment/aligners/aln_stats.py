#!/usr/bin/env python3
"""Columns, gap fraction and columns with >=50% occupancy for each aligner output."""
import glob, os
D='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/domain_alignment/aligners/'
for f in sorted(glob.glob(D+'*.afa')):
    s=[];
    for l in open(f):
        if l.startswith('>'): s.append([])
        else: s[-1].append(l.strip())
    s=[''.join(x) for x in s]; n=len(s); L=len(s[0])
    print(f"{os.path.basename(f):20s} seqs={n} cols={L} gap={sum(x.count('-') for x in s)/(n*L):.3f} cols>=50%occ={sum(1 for i in range(L) if sum(x[i]!='-' for x in s)>=n/2)}")
