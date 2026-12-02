#!/usr/bin/env python3
"""Clock (FRQ, FRH) and light-sensing (WC-1, WC-2, VVD, phytochromes, cryptochrome/photolyase, opsin) machinery in Arthrobotrys vs relatives and controls.
Reads hits_all.tsv (DIAMOND, N. crassa references) and the BFD Pfam hmmscan domtblout of each subject genome. Writes per_genome.tsv and group_summary.tsv."""
import csv, gzip, hashlib, collections, os
W = os.path.dirname(os.path.abspath(__file__))
subj = {r["locustag"]: r for r in csv.DictReader(open(f"{W}/subjects.tsv"), delimiter="\t")}
refs = {}
for l in open(f"{W}/refs_ncrassa.faa"):
    if l[0] == ">": a = l[1:].strip().split("|"); refs[l[1:].strip()] = a[0]
best = {}
for l in (open(f"{W}/hits_all.tsv") if os.path.exists(f"{W}/hits_all.tsv") else []):
    f = l.rstrip("\n").split("\t"); g = f[1].split("_")[0]
    if g not in subj: continue
    k = (g, f[0]); cur = best.get(k)
    if cur is None or float(f[7]) > float(cur[7]): best[k] = f
PF = {"FRQ": ["PF09421"], "GATA": ["PF00320"], "PAS": ["PF00989", "PF08447", "PF13426", "PF08448", "PF13188"], "photolyase": ["PF00875"], "FAD7": ["PF03441"],
      "opsin": ["PF01036"], "phytochrome_PHY": ["PF00360"], "GAF": ["PF01590", "PF13185"], "HisKA": ["PF00512"], "HATPase": ["PF02518"]}
rev = {a: k for k, v in PF.items() for a in v}
def domains(g):
    p = f"/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/results/function/pfam_hmmscan/{hashlib.sha1(g.encode()).hexdigest()[:2]}/{g}.domtblout.gz"
    prot = collections.defaultdict(set)
    if not os.path.exists(p): return None
    for l in gzip.open(p, "rt"):
        if l[0] == "#": continue
        f = l.split(); acc = f[4].split(".")[0]   # hmmscan domtblout of the BFD run: protein, -, len, pfam name, pfam acc, ...
        if acc in rev and float(f[6]) <= 1e-5: prot[f[0]].add(rev[acc])
    return prot
rows = []; names = list(dict.fromkeys(refs.values()))
for g, s in subj.items():
    d = domains(g); row = {"group": s["group"], "genome": g, "species": s["species"], "strain": s["strain"], "pfam_available": "yes" if d is not None else "no"}
    for n in names:
        h = next((v for (gg, q), v in best.items() if gg == g and refs.get(q) == n), None)
        row[n] = f"{float(h[2]):.0f}%/{float(h[8]):.0f}" if h and float(h[8]) >= 30 else ""
    if d is not None:
        row["FRQ_domain_proteins"] = sum(1 for v in d.values() if "FRQ" in v)
        row["WC1_like(GATA+PAS)"] = sum(1 for v in d.values() if "GATA" in v and "PAS" in v)
        row["GATA_only"] = sum(1 for v in d.values() if "GATA" in v and "PAS" not in v)
        row["photolyase_FAD"] = sum(1 for v in d.values() if "photolyase" in v)
        row["opsin"] = sum(1 for v in d.values() if "opsin" in v)
        row["phytochrome_like(PHY+GAF or HisKA)"] = sum(1 for v in d.values() if ("phytochrome_PHY" in v or "GAF" in v) and ("HisKA" in v or "HATPase" in v))
    rows.append(row)
cols = list(rows[0].keys())
for r in rows:
    for c in cols: r.setdefault(c, "")
with open(f"{W}/per_genome.tsv", "w") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)
print(len(rows), "genomes")
for grp in ["Arthrobotrys", "Orbiliomycetes_other", "control_Ncrassa", "control_Anidulans", "control_Scerevisiae"]:
    rs = [r for r in rows if r["group"] == grp]
    line = [f"{grp} (n={len(rs)})"]
    for n in names: line.append(f"{n}:{sum(1 for r in rs if r[n])}")
    for c in ["FRQ_domain_proteins", "WC1_like(GATA+PAS)", "photolyase_FAD", "opsin", "phytochrome_like(PHY+GAF or HisKA)"]:
        line.append(f"{c}:{sum(1 for r in rs if r[c] not in ('', 0, '0'))}")
    print(" | ".join(line))
