"""Find the adenylation (A) domains of the NRPS references with the Pfam AMP-binding HMM (PF00501) and write the cut table.

Run before build.py (build.py reads the table). Needs hmmsearch and hmmfetch (module hmmer/3.4) and a Pfam-A.hmm.
Sequences come from the UniProt cache that build.py uses (h.uniprot). Pfam: /srv/projects/db/pfam/2026-01-27-Pfam38.2/Pfam-A.hmm
(Pfam 38.2, offline copy on the HPCC); override with the environment variable PFAM_HMM.

Rule (PROPOSED, owner accepted the adenylation-domain cut 2026-11-26): the cut keeps the FIRST A domain, in N to C order, that
passes the Pfam gathering threshold (hmmsearch --cut_ga, GA 29.9). The cut is the alignment of that domain (ali_from..ali_to)
plus PAD residues on each side, clamped to the protein ends (the pad of the step 5 cut, bin/step5_place.py). All A domains
are listed in the table (a_domain_index, n_a_domains) so that a later step can place every one of them.
Output: refs/metal_topic/nrps_a_domains.tsv
"""
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import plan
from h import ROOT, uniprot

PAD = 20
PFAM = os.environ.get("PFAM_HMM", "/srv/projects/db/pfam/2026-01-27-Pfam38.2/Pfam-A.hmm")
OUT = ROOT / "refs" / "metal_topic" / "nrps_a_domains.tsv"
COLS = ["step_id", "accession", "gene_name", "length", "n_a_domains", "a_domain_index", "ali_from", "ali_to", "domain_score",
        "domain_ievalue", "is_cut_domain", "cut_from", "cut_to", "cut_length"]


def main():
    refs = [(st["id"], a, g) for pw in plan.PATHWAYS if pw["id"] == "siderophore_iron" for st in pw["steps"]
            if st["id"].startswith("nrps_") for a, g in st["refs"]]
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        fa, hmm, dt = td / "q.faa", td / "a.hmm", td / "q.domtbl"
        seqs = {}
        for _, acc, _ in refs:
            seqs[acc] = "".join(uniprot(acc)["sequence"]["value"].split())
        fa.write_text("".join(f">{a}\n{s}\n" for a, s in seqs.items()))
        with open(hmm, "w") as fh:
            subprocess.run(["hmmfetch", PFAM, "PF00501.35"], check=True, stdout=fh)
        subprocess.run(["hmmsearch", "--cut_ga", "--domtblout", str(dt), "-o", "/dev/null", str(hmm), str(fa)], check=True)
        doms = {}
        for line in open(dt):
            if line.startswith("#"):
                continue
            f = line.split()
            doms.setdefault(f[0], []).append((int(f[17]), int(f[18]), float(f[13]), float(f[12])))
    rows = []
    for step, acc, gene in refs:
        d = sorted(doms.get(acc, []))
        if not d:
            sys.exit(f"{acc} ({step}): no PF00501 domain at the gathering threshold; no cut possible")
        n = len(seqs[acc])
        for i, (s, e, sc, ie) in enumerate(d, 1):
            cut = i == 1
            cs, ce = (max(1, s - PAD), min(n, e + PAD)) if cut else ("", "")
            rows.append(dict(step_id=step, accession=acc, gene_name=gene, length=n, n_a_domains=len(d), a_domain_index=i, ali_from=s,
                             ali_to=e, domain_score=sc, domain_ievalue=ie, is_cut_domain=str(cut).lower(), cut_from=cs, cut_to=ce,
                             cut_length=(ce - cs + 1) if cut else ""))
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT}: {len(rows)} domains in {len(refs)} references")


if __name__ == "__main__":
    main()
