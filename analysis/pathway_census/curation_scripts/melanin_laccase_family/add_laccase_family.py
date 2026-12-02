#!/usr/bin/env python3.12
"""Write the family-level search definition `melanin_laccase` (one step, `laccase_agaricomycotina`) (owner request 2026-12-02).

One-off build helper (not tested code). Needs network access to rest.uniprot.org.
Why: the step `laccase_diphenol` has only three Cryptococcus references and a leave-one-out cutoff of 1127.7, so it finds
Cryptococcus only (0 of 1,844 Agaricomycetes genomes). This step adds reviewed, full-length laccases of Agaricomycetes next to the
three Cryptococcus ones, so that the search covers laccases of Agaricomycotina. It is a laccase-FAMILY step, not a melanin call:
most Agaricomycete laccases are known for lignin or xenobiotic oxidation, and nothing here ties them to melanin.

For every accession the script fetches the UniProt JSON and FASTA and checks: reviewed entry, length equal in both,
organism in the FASTA header, EC 1.10.3.2, and that the PMID written here is cited by the entry. Nothing comes from memory.
It writes pathways/melanin_laccase.yaml and, under refs/melanin_laccase/, the reference FASTA, provenance.tsv, and the decoy FASTA
and provenance. This is a separate pathway file on purpose: it is a laccase-family search, not a curated pathway, and it has no
knowledge-base tables. The curated L-DOPA pathway (pathways/melanin_ldopa.yaml, step laccase_diphenol) is not changed.
Evidence review of the references: docs/superpowers/notes/2026-12-02-laccase-family-references.md.
Run from analysis/pathway_census:  /usr/bin/python3.12 curation_scripts/melanin_laccase_family/add_laccase_family.py
"""
import csv, json, sys, time, urllib.request
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
UA = {"User-Agent": "pathway-census-curation"}
STEP = "laccase_agaricomycotina"
PATHWAY = "melanin_laccase"

# (accession, gene name as UniProt gives it, PMID cited by the UniProt entry, short note)
REFS = [
    ("Q55P57", "LAC1", "8300520", "Cryptococcus; also a reference of laccase_diphenol"),
    ("J9VY90", "LAC1", "12581355", "Cryptococcus; also a reference of laccase_diphenol"),
    ("J9VQZ4", "LAC2", "24743168", "Cryptococcus; also a reference of laccase_diphenol"),
    ("S8FIE4", "LCC1", "34116754", "Polyporales (Fomitopsis); strict-rule evidence in the abstract (recombinant, purified, assays)"),
    ("S8FGV1", "LCC2", "34116754", "Polyporales (Fomitopsis); strict-rule evidence in the abstract (recombinant, purified, assays)"),
    ("P56193", "LCC1", "8598061", "Cantharellales (Rhizoctonia solani); lcc1 purified and characterised in the abstract"),
    ("Q12739", "POX2", "8654395", "Agaricales (Pleurotus ostreatus); gene product called a laccase isoenzyme, borderline"),
    ("Q12729", "POX1", "7793961", "Agaricales (Pleurotus ostreatus); sequence and expression only, family inference"),
    ("Q12541", "lcc1", "8360614", "Agaricales (Agaricus bisporus); sequence and expression only, family inference"),
    ("D0VWU3", "", "17012782", "Polyporales (Trametes maxima, paper says Cerrena maxima); crystal structures, family inference"),
    ("Q12718", "LCC2", "9322748", "Polyporales (Trametes versicolor); sequence and expression only, family inference"),
    ("O59896", "LCC3-1", "9572949", "Polyporales (Pycnoporus cinnabarinus); names lcc3-1, no assay in the abstract, family inference"),
    ("Q01679", "LAC", "1955850", "Polyporales (Phlebia radiata); sequence only, family inference"),
]
# decoys: other multicopper oxidases (same Pfam domains PF00394, PF07731, PF07732) that are not laccases of Agaricomycotina
DECOYS = [
    ("P38993", "FET3 of Saccharomyces cerevisiae, a ferroxidase"),
    ("Q8LPL3", "ascorbate oxidase AAO of Arabidopsis thaliana"),
    ("Q4WZB4", "Abr1 of Aspergillus fumigatus, a Fet3-like multicopper oxidase of DHN-melanin polymerisation"),
    ("Q0CCX6", "gedJ of Aspergillus terreus, an ascomycete laccase of the geodin pathway (other lineage)"),
    ("P0DYC3", "phlC of Talaromyces, an ascomycete laccase (other lineage)"),
    ("P00450", "human ceruloplasmin, a ferroxidase (multicopper oxidase of animals)"),
]
REF_COLS = ["step_id", "accession", "species", "gene_name", "region", "pmid", "source_database", "retrieved_on", "verified"]
DEC_COLS = ["step_id", "accession", "species", "gene_name", "pmid", "reason", "source_database", "retrieved_on", "verified"]


def get(url):
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return r.read().decode()
        except Exception:
            time.sleep(2 * (i + 1))
    raise RuntimeError(url)


def fetch(acc):
    j = json.loads(get(f"https://rest.uniprot.org/uniprotkb/{acc}.json"))
    fasta = get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta")
    seq = "".join(fasta.splitlines()[1:])
    assert j["primaryAccession"] == acc, acc
    assert j["entryType"].startswith("UniProtKB reviewed"), (acc, j["entryType"])
    assert j["sequence"]["length"] == len(seq) == len(j["sequence"]["value"]), acc
    org = j["organism"]["scientificName"]
    assert f"OS={org}" in fasta.splitlines()[0], (acc, org)
    genes = j.get("genes") or []
    gene = genes[0]["geneName"]["value"] if genes and "geneName" in genes[0] else ""
    cited = {x["id"] for r in j.get("references", []) for x in r.get("citation", {}).get("citationCrossReferences", []) if x["database"] == "PubMed"}
    a = j["entryAudit"]
    src = f"UniProtKB/Swiss-Prot (entry v{a['entryVersion']}, sequence v{a['sequenceVersion']})"
    ecs = [e["value"] for e in j["proteinDescription"].get("recommendedName", {}).get("ecNumbers", [])]
    pn = j["proteinDescription"]["recommendedName"]["fullName"]["value"]
    hdr, body = fasta.split("\n", 1)
    rec = f">{acc} {hdr[1:]}\n{body}" if body.endswith("\n") else f">{acc} {hdr[1:]}\n{body}\n"
    return dict(j=j, org=org, gene=gene, cited=cited, src=src, ecs=ecs, pn=pn, rec=rec, n=len(seq))


def main():
    today = date.today().isoformat()
    ref_fa, ref_rows, dec_fa, dec_rows = [], [], [], []
    for acc, gene_expect, pmid, note in REFS:
        d = fetch(acc)
        assert "1.10.3.2" in d["ecs"], (acc, d["ecs"])
        assert pmid in d["cited"], (acc, pmid, sorted(d["cited"]))
        assert d["gene"] == gene_expect, (acc, d["gene"], gene_expect)
        assert d["n"] >= 450, (acc, "not full length", d["n"])
        ref_fa.append(d["rec"])
        ref_rows.append(dict(step_id=STEP, accession=acc, species=d["org"], gene_name=d["gene"] or "", region="", pmid=pmid,
                             source_database=d["src"] + "; PubMed (cited by the entry)", retrieved_on=today, verified="true"))
        print("ref", acc, d["org"], d["gene"] or "-", d["n"], note, sep="\t")
        time.sleep(0.3)
    for acc, note in DECOYS:
        d = fetch(acc)
        dec_fa.append(d["rec"])
        pf = sorted({x["id"] for x in d["j"].get("uniProtKBCrossReferences", []) if x["database"] == "Pfam"})
        reason = (f"Not a laccase of Agaricomycotina. {note}. UniProt reviewed entry: {d['pn']}"
                  + (f" (EC {', '.join(d['ecs'])})" if d["ecs"] else "") + f"; Pfam in the record: {', '.join(pf) or 'none'}")
        dec_rows.append(dict(step_id=STEP, accession=acc, species=d["org"], gene_name=d["gene"] or "", pmid="", reason=reason,
                             source_database=d["src"], retrieved_on=today, verified="true"))
        print("decoy", acc, d["org"], d["gene"] or "-", d["n"], note, sep="\t")
        time.sleep(0.3)
    rdir = ROOT / "refs" / PATHWAY
    (rdir / "decoys").mkdir(parents=True, exist_ok=True)
    (rdir / f"{STEP}.faa").write_text("".join(ref_fa))
    (rdir / "decoys" / f"{STEP}.faa").write_text("".join(dec_fa))
    for path, cols, rows in ((rdir / "provenance.tsv", REF_COLS, ref_rows), (rdir / "decoys" / "provenance.tsv", DEC_COLS, dec_rows)):
        have = [r for r in csv.DictReader(open(path), delimiter="\t") if r["step_id"] != STEP] if path.exists() else []
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader(); w.writerows(have + rows)
    add_to_yaml(ref_rows, dec_rows)


def add_to_yaml(ref_rows, dec_rows):
    """Write pathways/melanin_laccase.yaml (one pathway, one step, no routes). verified: false."""
    path = ROOT / "pathways" / f"{PATHWAY}.yaml"
    head = ["# Laccase-family search for the melanin census (owner request 2026-12-02). Pathway-level verified: false.",
            "#",
            "# Why: laccase_diphenol (pathways/melanin_ldopa.yaml) has only three Cryptococcus references, so its cutoff finds",
            "# Cryptococcus only. This one-step definition adds reviewed, full-length laccases of Agaricomycetes. It is a laccase-FAMILY",
            "# search. A hit is not a melanin call: most Agaricomycete laccases are known for lignin or xenobiotic oxidation, and no",
            "# reference here is tied to melanin. Evidence review: docs/superpowers/notes/2026-12-02-laccase-family-references.md.",
            "# Built by curation_scripts/melanin_laccase_family/add_laccase_family.py from fetched UniProt records.",
            f"id: {PATHWAY}", "verified: false", "routes: []", "steps:",
            f"  - id: {STEP}",
            '    name: "laccase family of Agaricomycotina: reviewed laccases of Agaricomycetes plus LAC1 and LAC2 of Cryptococcus (family-level; not a melanin call)"',
            '    ec: "1.10.3.2"', "    refs:"]
    new = []
    for r in ref_rows:
        new += [f"      - accession: {r['accession']}", f"        species: {json.dumps(r['species'])}",
                f"        gene_name: {json.dumps(r['gene_name'])}", f"        pmid: \"{r['pmid']}\"", "        verified: true"]
    new += ["    decoys:"]
    for r in dec_rows:
        new += [f"      - accession: {r['accession']}", f"        species: {json.dumps(r['species'])}",
                f"        gene_name: {json.dumps(r['gene_name'])}", "        pmid: null", "        verified: true"]
    new += ["    domains_any: [PF07732, PF00394, PF07731]", "    copy_expect: multi", "    role: catalytic", "    fused_with: []", "    optional: true"]
    path.write_text("\n".join(head + new) + "\n")


if __name__ == "__main__":
    main()
