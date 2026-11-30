#!/usr/bin/env python3
"""Pick genomes for the --cb-general check: stratified by class, random within class (seed 42), genetic code 1,
a v5 result with 3 to 120 regions, and the genome folder present. Writes selection.tsv."""
import csv, os, random, re, duckdb
V5 = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/genomes_v5.tsv.gz"
RUNS = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation"
SAMPLES = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv"
ALLOC = {"Sordariomycetes": 4, "Eurotiomycetes": 3, "Pichiomycetes": 2, "Dothideomycetes": 3, "Saccharomycetes": 2, "Agaricomycetes": 4,
         "Tremellomycetes": 2, "Lecanoromycetes": 1, "Leotiomycetes": 2, "Dipodascomycetes": 1, "Microbotryomycetes": 1, "Mucoromycetes": 2,
         "Kickxellomycetes": 1, "Pucciniomycetes": 1, "Ustilaginomycetes": 1, "Mortierellomycetes": 1, "Chytridiomycetes": 1, "Pezizomycetes": 1}
def clean(raw):
    s = (raw or "").strip().replace("'", "").replace('"', "").split(";")[0].strip().replace(":", " ")
    s = re.sub(r"^\s*\*+", "", s); s = re.sub(r"\*+\s*$", "", s); s = re.sub(r"\s*\*+\s*", "-", s)
    return re.sub(r"[&`$|<>()]+", " ", s).strip()
def tag(sp, st): return re.sub(r"[\s/#\[\]?{}]+", "_", "_".join(p for p in ((sp or "").strip().replace("'", "").replace('"', ""), clean(st)) if p))
c = duckdb.connect()
ok = {r[0]: r for r in c.execute(f"select genome,class,transl_table,n_regions_table,species from read_csv('{V5}',delim='\t',header=true,sample_size=-1) where run_status='ok' and n_regions_table between 3 and 120 and transl_table=1").fetchall()}
by = {}
for r in csv.DictReader(open(SAMPLES)):
    g = r["LOCUSTAG"]
    if g not in ok: continue
    for t in (tag(r["SPECIES"], r["STRAIN"]), tag(r["SPECIES_IN"], r["STRAIN"])):
        d = f"{RUNS}/{t}/predict_results"
        if os.path.exists(f"{d}/{t}.gff3.gz") and os.path.exists(f"{d}/{t}.scaffolds.fa.gz"):
            by.setdefault(ok[g][1], []).append((g, t, ok[g][3], ok[g][4])); break
random.seed(42); rows = []
for cl, n in ALLOC.items():
    pool = sorted(by.get(cl, []))
    for g, t, nr, sp in random.sample(pool, min(n, len(pool))): rows.append((cl, g, t, nr, sp))
with open("selection.tsv", "w") as fh:
    fh.write("class\tlocustag\tfolder\tv5_regions\tspecies\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")
print(len(rows), "genomes")
