#!/usr/bin/env python3
"""Count Pfam domains per protein with hmmsearch --cut_ga, for a small set of Pfam models.

Used for the `gst_family` observable of the antioxidant/ROS census: "number of proteins with a GST Pfam domain".
This is a DIFFERENT observable from the step profile (one HMM built from the references of the step): a domain
count keeps every protein that carries a GST domain, including cluster GSTs, EF1-gamma and maiA. It has no
reference-based floor. The gathering threshold (GA) of each Pfam model is the only cutoff.

Input : one or more protein FASTA files (plain, .gz, or .zst through `zstd -dc`).
Pfam  : an offline Pfam-A.hmm (default: the db-pfam/38.2 copy below) and a list of accessions.
        The subset is cut out of Pfam-A.hmm by the ACC line (version suffix ignored).
Output: --out  one row per protein: protein, n_domain_hits, n_regions (overlapping envelopes of different
                models merged, so GST_N and GST_N_2 on the same stretch count once), n_models, best_by_model.
        --out-models  one row per protein and model: n_hits, best_score, ali_from, ali_to of the best domain.
Proteins without a domain are in --out with n_domain_hits 0. No BASH_SOURCE; paths come from arguments.

Default models (Pfam 38.2, /srv/projects/db/pfam/2026-01-27-Pfam38.2/Pfam-A.hmm; module db-pfam/38.2):
PF02798 GST_N, PF00043 GST_C, PF13409 GST_N_2, PF13410 GST_C_2, PF13417 GST_N_3, PF14497 GST_C_3.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pathway_census import hits  # noqa: E402

DEFAULT_PFAM = "/srv/projects/db/pfam/2026-01-27-Pfam38.2/Pfam-A.hmm"
GST_MODELS = ["PF02798", "PF00043", "PF13409", "PF13410", "PF13417", "PF14497"]


def open_text(path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    if path.endswith(".zst"):
        return subprocess.run(["zstd", "-dc", path], check=True, capture_output=True, text=True).stdout.splitlines(True)
    return open(path)


def read_fasta(path):
    name, seq = None, []
    for line in open_text(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def extract_models(pfam_hmm, accessions):
    """Return the text of the HMM records of Pfam-A.hmm whose ACC (without version) is in accessions, and the set found."""
    want, found, out, rec = set(accessions), set(), [], []
    with open(pfam_hmm) as fh:
        for line in fh:
            rec.append(line)
            if line.startswith("ACC "):
                acc = line.split()[1].split(".")[0]
                keep = acc in want
            if line.startswith("//"):
                if keep:
                    out.extend(rec)
                    found.add(acc)
                rec, keep = [], False
    return "".join(out), found


def merge_regions(intervals):
    """Number of regions after merging overlapping (start, end) intervals."""
    n, end = 0, None
    for s, e in sorted(intervals):
        if end is None or s > end:
            n, end = n + 1, e
        else:
            end = max(end, e)
    return n


def summarise(domains, proteins):
    """domains: list of dicts protein, model, score, env_from, env_to. Returns (per_protein rows, per_model rows)."""
    by = {}
    for d in domains:
        by.setdefault(d["protein"], []).append(d)
    per_protein, per_model = [], []
    for p in proteins:
        ds = by.get(p, [])
        models = {}
        for d in ds:
            models.setdefault(d["model"], []).append(d)
        for m, v in sorted(models.items()):
            b = max(v, key=lambda x: x["score"])
            per_model.append(dict(protein=p, model=m, n_hits=len(v), best_score=b["score"], ali_from=b["env_from"], ali_to=b["env_to"]))
        best = ";".join(f"{m}:{max(x['score'] for x in v)}" for m, v in sorted(models.items()))
        per_protein.append(dict(protein=p, n_domain_hits=len(ds), n_regions=merge_regions([(d["env_from"], d["env_to"]) for d in ds]),
                                n_models=len(models), best_by_model=best))
    return per_protein, per_model


def parse_domtbl(path):
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        rows.append(dict(protein=f[0], model=f[3], score=float(f[13]), env_from=int(f[19]), env_to=int(f[20])))
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, nargs="+", type=Path)
    ap.add_argument("--pfam-hmm", type=Path, default=Path(DEFAULT_PFAM))
    ap.add_argument("--accessions", nargs="+", default=GST_MODELS, help="Pfam accessions without version")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--out-models", type=Path)
    ap.add_argument("--cpus", type=int, default=2)
    a = ap.parse_args(argv)
    text, found = extract_models(a.pfam_hmm, a.accessions)
    missing = sorted(set(a.accessions) - found)
    if missing:
        raise SystemExit(f"Pfam models not found in {a.pfam_hmm}: {missing}")
    proteins, seqs = [], []
    for f in a.fasta:
        for name, seq in read_fasta(f):
            proteins.append(name)
            seqs.append((name, seq))
    if len(set(proteins)) != len(proteins):
        raise SystemExit("duplicate protein ids in the input; make the ids unique")
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        (td / "models.hmm").write_text(text)
        (td / "t.faa").write_text("".join(f">{n}\n{s}\n" for n, s in seqs))
        hits.run_tool(["hmmsearch", "--cut_ga", "--cpu", str(a.cpus), "--domtblout", str(td / "d.tbl"), "-o", "/dev/null",
                       str(td / "models.hmm"), str(td / "t.faa")])
        domains = parse_domtbl(td / "d.tbl")
    pp, pm = summarise(domains, proteins)
    for path, rows, cols in ((a.out, pp, ["protein", "n_domain_hits", "n_regions", "n_models", "best_by_model"]),
                             (a.out_models, pm, ["protein", "model", "n_hits", "best_score", "ali_from", "ali_to"])):
        if path is None:
            continue
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {a.out}: {len(pp)} proteins, {sum(1 for r in pp if r['n_domain_hits'])} with at least one domain")
    return 0


if __name__ == "__main__":
    sys.exit(main())
