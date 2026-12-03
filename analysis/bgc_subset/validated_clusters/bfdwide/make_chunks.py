#!/usr/bin/env python3
"""List the BFD proteomes in input/pep (skipping missing or empty files, e.g. dangling symlinks) and write chunks of 1,000 genomes."""
import os
P = '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input/pep'
files = sorted(f for f in os.listdir(P) if f.endswith('.proteins.fa.gz'))
ok, bad = [], []
for f in files:
    try:
        (ok if os.path.getsize(os.path.join(P, f)) > 0 else bad).append(f)
    except OSError:
        bad.append(f)
print(len(files), 'listed;', len(ok), 'usable;', len(bad), 'missing or empty')
open('proteomes_skipped.txt', 'w').write('\n'.join(bad) + '\n')
n = 1000
for i in range(0, len(ok), n):
    open(f'chunks/chunk_{i // n + 1:02d}.txt', 'w').write('\n'.join(ok[i:i + n]) + '\n')
print(len(range(0, len(ok), n)), 'chunks')
