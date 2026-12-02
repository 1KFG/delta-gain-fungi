#!/usr/bin/env python3
"""Search a cluster's query proteins in the proteomes of chosen species; call clusters by the G3 2024 criteria.
Criteria (Balamurugan et al., G3 2024, methods): BLASTP-type hit with e-value <= 1e-4 and query coverage >= 50%;
a cluster = homologs on one scaffold with at most 4 genes between adjacent homologs; 'lesser fragmented' = at least
MINGENES queries present including the core gene; 'fragmented' = 3 to MINGENES-1 genes.
Usage: cluster_search.py --queries q.faa --core gliP --species "Aspergillus fumigatus" [--species ...] --samples samples.csv --pepdir D --gffdir D --out DIR
"""
import argparse, csv, gzip, os, re, subprocess, sys, collections

EVAL_MAX, QCOV_MIN, MAX_BETWEEN = 1e-4, 50.0, 4

def opent(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)
def clean_strain(raw):
    s = (raw or "").strip().replace("'", "").replace('"', "")
    s = s.split(";")[0].strip().replace(":", " ")
    s = re.sub(r"^\s*\*+", "", s); s = re.sub(r"\*+\s*$", "", s); s = re.sub(r"\s*\*+\s*", "-", s)
    s = re.sub(r"[&`$|<>()]+", " ", s)
    return s.strip()
def make_tag(species, strain):
    sp = (species or "").strip().replace("'", "").replace('"', "")
    return re.sub(r"[\s/#\[\]?{}]+", "_", "_".join(p for p in (sp, clean_strain(strain)) if p))
def read_fasta(path):
    name, seq = None, []
    with opent(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name: yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else: seq.append(line.strip())
    if name: yield name, "".join(seq)

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--queries", required=True); ap.add_argument("--core", required=True)
    ap.add_argument("--species", action="append", default=[]); ap.add_argument("--locustags", default=None); ap.add_argument("--samples", required=True)
    ap.add_argument("--pepdir", required=True); ap.add_argument("--gffdir", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--min-genes", type=int, default=7)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    qnames = [n for n, _ in read_fasta(a.queries)]
    if a.core not in qnames: sys.exit("ERROR: core gene not among queries")
    lt = set(l.strip() for l in open(a.locustags)) if a.locustags else None
    rows = [r for r in csv.DictReader(open(a.samples)) if (r["LOCUSTAG"] in lt if lt else r["SPECIES"] in set(a.species))]
    genomes, skipped = {}, []
    for r in rows:
        tags = [make_tag(r[k], r["STRAIN"]) for k in ("SPECIES", "SPECIES_IN")]
        t = next((t for t in tags if os.path.exists(f"{a.pepdir}/{t}.proteins.fa.gz") and os.path.exists(f"{a.gffdir}/{t}.gff3.gz")), None)
        (genomes.__setitem__(r["LOCUSTAG"], (t, r)) if t else skipped.append(r["LOCUSTAG"]))
    print(f"genomes selected {len(rows)}, with files {len(genomes)}, skipped {len(skipped)}")
    db_fa = f"{a.out}/db.faa"
    with open(db_fa, "w") as db:
        for g, (t, r) in genomes.items():
            for name, seq in read_fasta(f"{a.pepdir}/{t}.proteins.fa.gz"): db.write(f">{name}\n{seq}\n")
    subprocess.run(["diamond", "makedb", "--in", db_fa, "-d", f"{a.out}/db", "--threads", str(a.threads)], check=True, capture_output=True)
    fmt = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore", "qcovhsp"]
    tsv = f"{a.out}/diamond.tsv"
    subprocess.run(["diamond", "blastp", "-q", a.queries, "-d", f"{a.out}/db", "-o", tsv, "--outfmt", "6"] + fmt +
                   ["--sensitive", "-e", "1e-4", "--max-target-seqs", "0", "--threads", str(a.threads)], check=True, capture_output=True)
    best = {}
    for line in open(tsv):
        row = dict(zip(fmt, line.rstrip("\n").split("\t")))
        key = (row["sseqid"].split("_")[0], row["qseqid"])
        if key not in best or float(row["bitscore"]) > float(best[key]["bitscore"]): best[key] = row
    def gene_of(r): return re.sub(r"-T\d+$", "", r["sseqid"])
    def called(r): return bool(r) and float(r["evalue"]) <= EVAL_MAX and float(r["qcovhsp"]) >= QCOV_MIN
    cols = ["genome", "species", "strain", "assembly", "ncbi_taxid"]
    for q in qnames: cols += [f"{q}_gene", f"{q}_pident", f"{q}_qcov", f"{q}_evalue", f"{q}_scaffold", f"{q}_start"]
    cols += ["n_called", "core_called", "longest_chain", "chain_has_core", "chain_scaffold", "chain_span_bp", "class"]
    out = []
    for g, (t, r) in genomes.items():
        hits = {q: best.get((g, q)) for q in qnames}
        need = {gene_of(h) for h in hits.values() if h}
        order, coords = collections.defaultdict(list), {}
        with opent(f"{a.gffdir}/{t}.gff3.gz") as fh:
            for line in fh:
                if line.startswith("#"): continue
                p = line.split("\t")
                if len(p) > 8 and p[2] == "gene":
                    m = re.search(r"(?:^|;)ID=([^;]+)", p[8])
                    if m: order[p[0]].append((int(p[3]), int(p[4]), m.group(1)))
        idx = {}
        for scaf, lst in order.items():
            lst.sort()
            for i, (s, e, gid) in enumerate(lst):
                if gid in need: idx[gid] = (scaf, i, s, e)
        row = {"genome": g, "species": r["SPECIES"], "strain": r["STRAIN"], "assembly": r["ASMID"], "ncbi_taxid": r["NCBI_TAXONID"]}
        called_genes = []
        for q in qnames:
            h = hits[q]; pos = idx.get(gene_of(h)) if h else None
            row.update({f"{q}_gene": gene_of(h) if h else "", f"{q}_pident": h["pident"] if h else "", f"{q}_qcov": h["qcovhsp"] if h else "",
                        f"{q}_evalue": h["evalue"] if h else "", f"{q}_scaffold": pos[0] if pos else "", f"{q}_start": pos[2] if pos else ""})
            if called(h) and pos: called_genes.append((q, pos))
        row["n_called"] = sum(called(hits[q]) for q in qnames); row["core_called"] = "yes" if called(hits[a.core]) else "no"
        # chains: per scaffold, called hits sorted by gene index; adjacent if index gap <= MAX_BETWEEN + 1; distinct genes only
        best_chain = []
        by_scaf = collections.defaultdict(dict)
        for q, (scaf, i, s, e) in called_genes: by_scaf[scaf].setdefault(i, []).append((q, s, e))
        for scaf, d in by_scaf.items():
            cur, last = [], None
            for i in sorted(d):
                if last is not None and i - last > MAX_BETWEEN + 1:
                    if len(cur) > len(best_chain[0] if best_chain else []): best_chain = [cur, scaf]
                    cur = []
                cur += [(q, s, e) for q, s, e in d[i]]; last = i
            if len(cur) > len(best_chain[0] if best_chain else []): best_chain = [cur, scaf]
        chain, scaf = (best_chain if best_chain else ([], ""))
        qs = {q for q, s, e in chain}
        row["longest_chain"] = len(qs); row["chain_has_core"] = "yes" if a.core in qs else "no"
        row["chain_scaffold"] = scaf; row["chain_span_bp"] = (max(e for q, s, e in chain) - min(s for q, s, e in chain)) if chain else ""
        row["class"] = ("cluster" if len(qs) >= a.min_genes and a.core in qs else
                        "fragmented" if len(qs) >= 3 else "none_or_isolated")
        out.append(row)
    with gzip.open(f"{a.out}/cluster_search_by_genome.tsv.gz", "wt") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(out)
    cnt = collections.Counter((r["species"], r["class"]) for r in out)
    with open(f"{a.out}/summary.txt", "w") as fh:
        fh.write(f"genomes_searched\t{len(out)}\nskipped_no_files\t{len(skipped)}\n")
        for (sp, c), n in sorted(cnt.items()): fh.write(f"{sp}\t{c}\t{n}\n")
    print(open(f"{a.out}/summary.txt").read())
if __name__ == "__main__": main()
