#!/usr/bin/python3.12
"""New decoys for the steps with listed decoys but none alignable (owner approval 2026-11-27, PROVISIONAL). Run from analysis/pathway_census with hmmer/3.4 loaded.
Per step (rules PROPOSED, as in the ROS/metal leaf work):
  1. Fetch reviewed UniProt entries of the Pfam ids of the step references (fetch_family.py: fungal entries and up to --max-other non-fungal entries per Pfam).
  2. Screen them on the step HMM (bin/screen_outgroups.py: best domain >= 10 bits and >= 0.5 of the HMM).
  3. select_family_leaves.py: drop the references and the already listed decoys, drop entries that score at or above the step floor (they would be hits),
     drop entries with a gene name of a reference (S. cerevisiae, S. pombe, human gene of the step). Take up to 3 fungal and up to 3 other entries
     (one per organism, evenly spaced score ranks for the others).
  4. Cut the kept entries to the domain of the step HMM.
Nothing under refs/ is changed. Output: results/step5/dna_repair3_decoys/<step>/ and new_decoys.provenance.PROVISIONAL.tsv (uniprot_checked true: the entry is reviewed
and was fetched with its own gene name and organism; verified false)."""
import csv, subprocess, sys
from datetime import date
from pathlib import Path
PY = "/usr/bin/python3.12"
steps = sys.argv[1:]
pw = {r["step"]: r["pathway"] for r in csv.DictReader(open("results/step3/dna_repair_all/step_pathway.tsv"), delimiter="\t")}
floor = {r["step"]: r["min_score"] for r in csv.DictReader(open("results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv"), delimiter="\t")}
sd = {}
import glob
for f in glob.glob("refs/dna_*/step_design.tsv"):
    for r in csv.DictReader(open(f), delimiter="\t"): sd[r["step_id"]] = r
EXTRA = {"endo4": ["endonuclease4", "endonucleaseiv", "endodeoxyribonucleaseiv", "nfo", "apn1"], "rpa1": ["replicationproteina", "replicationfactora", "rpa70", "rpa1", "rfa1"],
         "mre11": ["mre11", "rad32"], "rad50": ["rad50"], "rad23": ["rad23", "ubiquitinlike"] if False else ["rad23"]}
def fa_ids(p):
    return [l[1:].split()[0] for l in open(p) if l.startswith(">")] if Path(p).exists() else []
base = Path("results/step5/dna_repair3_decoys"); base.mkdir(parents=True, exist_ok=True)
prov_rows, summ = [], []
for s in steps:
    o = base / s; o.mkdir(exist_ok=True)
    pfams = [p for p in sd[s]["pfam_common"].split(",") if p]
    hmm = f"results/step3/dna_repair_all/hmms_all/{s}.PROVISIONAL.hmm"
    if not pfams:
        summ.append([s, "", 0, 0, 0, "no Pfam id shared by the references: no family fetch"]); continue
    subprocess.run([PY, "curation_scripts/dna_repair_placement/fetch_family.py", "--out", str(o / "family"), "--max-other", "300", *pfams], check=True, stdout=subprocess.DEVNULL)
    recs = []
    for pf in pfams:
        for k in ("fungal", "other"):
            p = o / "family" / f"{pf}.{k}.faa"
            if p.exists(): recs.append(p.read_text())
    seen, out = set(), []
    for blk in "".join(recs).split(">")[1:]:
        acc = blk.split()[0].split("|")[1] if "|" in blk.split()[0] else blk.split()[0]
        if acc in seen: continue
        seen.add(acc); out.append(">" + blk)
    (o / "family.faa").write_text("".join(out))
    subprocess.run([PY, "bin/screen_outgroups.py", "--fasta", str(o / "family.faa"), "--hmm", hmm, "--out", str(o / "screen_family.tsv")], check=True, stdout=subprocess.DEVNULL)
    refs = fa_ids(f"refs/{pw[s]}/{s}.faa"); listed = fa_ids(f"refs/{pw[s]}/decoys/{s}.faa")
    allref = set()
    for f in glob.glob("refs/dna_*/*.faa"):
        if "/decoys/" not in f and "/parked/" not in f: allref |= set(fa_ids(f))
    genes = ",".join(sorted({g for g in (sd[s]["s_cerevisiae_gene"], sd[s]["s_pombe_gene"], sd[s]["human_gene"]) if g}))
    meta = [str(p) for pf in pfams for k in ("fungal", "other") for p in [o / "family" / f"{pf}.{k}.tsv"] if p.exists()]
    faas = [str(p) for pf in pfams for k in ("fungal", "other") for p in [o / "family" / f"{pf}.{k}.faa"] if p.exists()]
    (o / "leaves").mkdir(exist_ok=True)
    # name filter (PROPOSED): drop entries whose gene or protein name contains a gene name of a reference (any species, hyphens and case ignored) or an extra
    # name token of the step: they are the same protein in another species, not a decoy. EC of the step is also used when the yaml has a complete EC.
    import re
    norm = lambda x: re.sub(r"[^a-z0-9]", "", x.lower())
    toks = {norm(g) for gg in (sd[s]["s_cerevisiae_gene"], sd[s]["s_pombe_gene"], sd[s]["human_gene"]) for g in re.split(r"[;,()\s]+", gg) if len(norm(g)) >= 4}
    toks |= set(EXTRA.get(s, []))
    metarows = {}
    for mp in meta:
        for r in csv.DictReader(open(mp), delimiter="\t"): metarows[r["Entry"]] = r
    kept_rows, dropped = [], []
    with open(o / "screen_family.tsv") as fh:
        rd = csv.DictReader(fh, delimiter="\t"); cols = rd.fieldnames
        for r in rd:
            acc = r["protein"].split("|")[1] if "|" in r["protein"] else r["protein"]
            m = metarows.get(acc, {}); txt = norm(m.get("Gene Names", "") + " " + m.get("Protein names", ""))
            hit = [t for t in toks if t in txt]
            if hit: dropped.append((acc, "name matches the step: " + ",".join(sorted(hit))))
            else: kept_rows.append(r)
    with open(o / "screen_family.namefiltered.tsv", "w") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(kept_rows)
    (o / "leaves/name_filter_dropped.tsv").write_text("accession\treason\n" + "".join(f"{a}\t{b}\n" for a, b in dropped))
    subprocess.run([PY, "bin/select_family_leaves.py", "--screen", str(o / "screen_family.namefiltered.tsv"), "--meta", *meta, "--fasta", *faas, "--hmm", s, "--mode", "best",
                    "--max-score", floor[s], "--exclude-ids", ",".join(sorted(set(refs) | set(listed) | allref)), "--exclude-gene", genes,
                    "--n-named", "3", "--n-outgroup", "3", "--out-named", str(o / "leaves/named.faa"), "--out-outgroups", str(o / "leaves/outgroups.faa"),
                    "--out-provenance", str(o / "leaves/provenance.tsv"), "--out-exclusions", str(o / "leaves/exclusions.tsv")], check=True, stdout=subprocess.DEVNULL)
    allc = (o / "leaves/named.faa").read_text() + (o / "leaves/outgroups.faa").read_text()
    (o / "leaves/all.faa").write_text(allc)
    n = allc.count(">")
    if n:
        subprocess.run([PY, "bin/cut_leaves_to_domain.py", "--fasta", str(o / "leaves/all.faa"), "--hmm", hmm, "--out-fasta", str(o / "kept.faa"), "--out-table", str(o / "cut.tsv")], check=True, stdout=subprocess.DEVNULL)
    else:
        (o / "kept.faa").write_text("")
    ids = fa_ids(o / "kept.faa")
    # provenance rows
    prov = {r["accession"]: r for r in csv.DictReader(open(o / "leaves/provenance.tsv"), delimiter="\t")}
    for a in ids:
        r = prov.get(a.split("|")[-1] if "|" in a else a) or prov.get(a, {})
        prov_rows.append([s, a, r.get("organism", ""), r.get("gene", ""), r.get("name", ""), r.get("fungal", ""), r.get("length", ""),
                          ",".join(pfams), date.today().isoformat()])
    nex = len(list(csv.DictReader(open(o / "leaves/exclusions.tsv"), delimiter="\t")))
    summ.append([s, ",".join(pfams), sum(1 for _ in open(o / "family.faa") if _.startswith(">")), n, len(ids), f"excluded {nex}"])
    print(s, pfams, "family", summ[-1][2], "kept", len(ids), flush=True)
with open(base / "new_decoys.summary.PROVISIONAL.tsv", "a") as fo:
    for r in summ: fo.write("\t".join(map(str, r)) + "\n")
with open(base / "new_decoys.provenance.PROVISIONAL.tsv", "a") as fo:
    for r in prov_rows: fo.write("\t".join(map(str, r + ["UniProtKB/Swiss-Prot (reviewed)", "false", "true"])) + "\n")
