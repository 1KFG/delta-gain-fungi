#!/usr/bin/env python3.12
"""Pfam domain table for a reference FASTA (basis of a PROPOSED domain cut).

One-off curation helper (not tested code). Runs `hmmscan --cut_ga` (module hmmer/3.4) against the offline
Pfam-A of the cluster and writes one row per domain. The Pfam directory comes from the environment variable
PFAM_DB (set by `module load db-pfam/38.2`: /srv/projects/db/pfam/2026-01-27-Pfam38.2). No BASH_SOURCE.

Usage, from analysis/pathway_census (login node; the scan of 2 proteins took under 2 minutes):
  module load db-pfam/38.2
  /usr/bin/python3.12 curation_scripts/dna_repair/pfam_domains.py \
      refs/dna_repair_tls/full_length/polh.faa curation_scripts/dna_repair/polh_pfam_domains.tsv
"""
import csv, os, subprocess, sys, tempfile
from pathlib import Path


def main():
    fasta, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    db = Path(os.environ["PFAM_DB"]) / "Pfam-A.hmm"
    if not db.exists():
        raise SystemExit(f"no Pfam-A.hmm in PFAM_DB={os.environ['PFAM_DB']}")
    with tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as tmp:
        dom = Path(tmp) / "dom.tbl"
        subprocess.run(["bash", "-lc", f"module load hmmer/3.4 && hmmscan --cut_ga --cpu 2 --domtblout '{dom}' '{db}' '{fasta}' > /dev/null"],
                       check=True)
        rows = []
        for line in dom.read_text().splitlines():
            if line.startswith("#"):
                continue
            f = line.split()
            rows.append([f[3], f[5], f[0], f[1], f[2], f[13], f[12], f[15], f[16], f[17], f[18], f[19], f[20]])
    rows.sort(key=lambda r: (r[0], int(r[11])))
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["protein", "protein_length", "pfam_name", "pfam_id", "pfam_length", "domain_score", "domain_i_evalue",
                    "hmm_from", "hmm_to", "ali_from", "ali_to", "env_from", "env_to"])
        w.writerows(rows)
    print(f"{len(rows)} domains (hmmscan --cut_ga, {db})")


if __name__ == "__main__":
    main()
