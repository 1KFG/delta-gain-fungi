#!/usr/bin/env python3.12
"""Build the antioxidant / ROS candidate gene set from plan.py and UniProt.

One-off curation helper (not tested code). Needs network access to rest.uniprot.org,
www.ebi.ac.uk (QuickGO) and eutils.ncbi.nlm.nih.gov. It runs no HMM build and no search.

For every accession of plan.py it fetches the UniProt JSON record (cached in
curation_scripts/antioxidant_ros/cache/, git-ignored) and takes from it: organism, reviewed
status, gene names, protein name, EC numbers, Pfam ids, GO terms, the papers the entry cites with
UniProt's scope labels, signal and transit peptide features, entry version and the sequence.
Nothing about a protein is taken from memory. The script stops when
  - the expected gene name of plan.py is not among the gene names of the record,
  - a Pfam id of `domains_any` is not in survey/pfam_families.tsv (names fetched from InterPro),
  - a GO id of `expect_go` is not found in QuickGO or is obsolete (GO:0008379 is allowed and flagged),
  - an accession is both a reference and a decoy of one step.

Evidence level of a reference. It is read from two places of the UniProt record: the scope label
of each cited paper, and the evidence tags (ECO:0000269, experimental, with a PubMed id) on the
FUNCTION, CATALYTIC ACTIVITY, COFACTOR, BIOPHYSICOCHEMICAL PROPERTIES and DISRUPTION PHENOTYPE
comments. The curator did not read the papers unless the abstract is in survey/abstracts.txt.
  biochemical       a cited paper has the scope CATALYTIC ACTIVITY, BIOPHYSICOCHEMICAL PROPERTIES,
                    COFACTOR, ACTIVITY REGULATION, SUBSTRATE SPECIFICITY, ENZYME ACTIVITY,
                    CHARACTERIZATION, X-RAY CRYSTALLOGRAPHY or STRUCTURE BY NMR; or a CATALYTIC
                    ACTIVITY, COFACTOR or BIOPHYSICOCHEMICAL PROPERTIES comment has an experimental tag
  mutant_phenotype  else: scope DISRUPTION PHENOTYPE or MUTAGENESIS, or a DISRUPTION PHENOTYPE
                    comment with an experimental tag
  function_cited    else: scope FUNCTION or "ROLE IN ...", or a FUNCTION comment with an experimental tag
  annotation_only   else, and every unreviewed entry. For a reviewed entry it means that UniProt
                    holds no experimental tag for the function (often "by similarity"). It does NOT
                    mean that no experiment exists in the literature.

`verified: true` for a reference needs ALL of: the entry is reviewed (Swiss-Prot); the evidence
level is not annotation_only; the entry carries an EC number or a GO id that plan.py expects for
the step; the chosen PMID is cited by the entry and PubMed returns a record for it.
`verified: true` for a decoy needs: the entry is reviewed and the expected gene name matched.
It never means that a person reviewed the entry.

Outputs
  pathways/antioxidant_ros.yaml
  refs/antioxidant_ros/<step>.faa, refs/antioxidant_ros/decoys/<step>.faa
  refs/antioxidant_ros/provenance.tsv, refs/antioxidant_ros/decoys/provenance.tsv   (9 columns, as the other pathways)
  refs/antioxidant_ros/reference_details.tsv, refs/antioxidant_ros/decoys/decoy_details.tsv
      the same rows plus reviewed status, evidence level and basis, PubMed title, protein name, length,
      EC, Pfam, GO terms, signal and transit peptide, phylum, subphylum and class
  refs/antioxidant_ros/step_summary.tsv   one row per step with counts used by the review note
  refs/antioxidant_ros/UNVERIFIED.md      bin/list_unverified_refs.py output plus generated lists

Run from analysis/pathway_census:
  /usr/bin/python3.12 curation_scripts/antioxidant_ros/build.py
"""
import csv
import json
import sys
import time
import urllib.request
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))
import plan  # noqa: E402

UA = {"User-Agent": "pathway-census-curation"}
PID = "antioxidant_ros"
REFS = ROOT / "refs" / PID
CACHE = HERE / "cache"
TODAY = date.today().isoformat()

BIOCHEM = ("CATALYTIC ACTIVITY", "BIOPHYSICOCHEMICAL PROPERTIES", "COFACTOR", "ACTIVITY REGULATION",
           "SUBSTRATE SPECIFICITY", "ENZYME ACTIVITY", "CHARACTERIZATION", "X-RAY CRYSTALLOGRAPHY",
           "STRUCTURE BY NMR")
COMMENT_LEVEL = {"CATALYTIC ACTIVITY": 0, "COFACTOR": 0, "BIOPHYSICOCHEMICAL PROPERTIES": 0,
                 "DISRUPTION PHENOTYPE": 1, "FUNCTION": 2}
MUTANT = ("DISRUPTION PHENOTYPE", "MUTAGENESIS")
LEVELS = ["biochemical", "mutant_phenotype", "function_cited", "annotation_only"]
PHYLA = ("mycota", "Microsporidia")
# Owner gene-name rule (2026-11-22): an entry without a gene name gets <accession>_<role>_<species code>.
NO_GENE_NAME = {"P56577": "P56577_Prx_Mfurf", "Q1RQI9": "Q1RQI9_Trx_Msymp", "Q03331": "Q03331_FHb_Cnorv"}


def get(url, accept=None):
    last = None
    for i in range(6):
        try:
            h = dict(UA)
            if accept:
                h["Accept"] = accept
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=120) as r:
                return r.read().decode()
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(15 * (i + 1))  # UniProt answers 429 when several clients share one address
    raise RuntimeError(f"{url}: {last}")


def fetch(acc):
    CACHE.mkdir(exist_ok=True)
    f = CACHE / f"{acc}.json"
    if not f.exists():
        f.write_text(get(f"https://rest.uniprot.org/uniprotkb/{acc}.json"))
        time.sleep(1.0)
    d = json.loads(f.read_text())
    if d.get("primaryAccession") != acc:
        raise SystemExit(f"{acc}: UniProt returned primary accession {d.get('primaryAccession')}")
    return d


def walk_ec(o, out):
    if isinstance(o, dict):
        for k, v in o.items():
            if k == "ecNumbers":
                out.update(x["value"] for x in v)
            elif k == "ecNumber" and isinstance(v, str):
                out.add(v)
            else:
                walk_ec(v, out)
    elif isinstance(o, list):
        for x in o:
            walk_ec(x, out)


def parse(d):
    names = []
    for g in d.get("genes", []):
        if "geneName" in g:
            names.append(g["geneName"]["value"])
        for k in ("synonyms", "orderedLocusNames", "orfNames"):
            names += [x["value"] for x in g.get(k, [])]
    pd = d["proteinDescription"]
    pname = (pd.get("recommendedName") or (pd.get("submissionNames") or [{}])[0]).get("fullName", {}).get("value", "")
    ec = set()
    walk_ec(pd, ec)
    walk_ec(d.get("comments", []), ec)
    pfam, go = [], []
    for x in d.get("uniProtKBCrossReferences", []):
        if x["database"] == "Pfam":
            pfam.append(x["id"])
        elif x["database"] == "GO":
            term = next((p["value"] for p in x.get("properties", []) if p["key"] == "GoTerm"), "")
            go.append((x["id"], term))
    papers = []
    for r in d.get("references", []):
        pm = next((c["id"] for c in r["citation"].get("citationCrossReferences", []) if c["database"] == "PubMed"), None)
        if pm:
            papers.append((pm, [p.upper() for p in r.get("referencePositions", [])]))
    tags = []  # (level, pmid, comment type) for experimental evidence tags on comments

    def walk_ev(o, ctype):
        if isinstance(o, dict):
            if o.get("evidenceCode") == "ECO:0000269" and o.get("source") == "PubMed":
                tags.append((COMMENT_LEVEL[ctype], o["id"], ctype))
            for v in o.values():
                walk_ev(v, ctype)
        elif isinstance(o, list):
            for v in o:
                walk_ev(v, ctype)
    for c in d.get("comments", []):
        if c["commentType"] in COMMENT_LEVEL:
            walk_ev(c, c["commentType"])
    feats = {f["type"] for f in d.get("features", [])}
    lin = d["organism"].get("lineage", [])
    phylum = next((x for x in lin if x.endswith(PHYLA[0]) or x == PHYLA[1]), lin[0] if lin else "")
    sub = next((x for x in lin if x.endswith("mycotina")), "")
    cls = next((x for x in lin if x.endswith("mycetes")), "")
    return dict(
        accession=d["primaryAccession"], reviewed="reviewed" in d["entryType"].lower() and "unreviewed" not in d["entryType"].lower(),
        species=d["organism"]["scientificName"], taxid=str(d["organism"]["taxonId"]),
        genes=names, protein_name=pname, ec=sorted(ec), pfam=pfam, go=go, papers=papers, tags=tags,
        signal="Signal" in feats, transit="Transit peptide" in feats,
        phylum=phylum, subphylum=sub, cls=cls, length=d["sequence"]["length"], seq=d["sequence"]["value"],
        entry_v=d["entryAudit"]["entryVersion"], seq_v=d["entryAudit"]["sequenceVersion"],
        db="UniProtKB/Swiss-Prot" if "unreviewed" not in d["entryType"].lower() else "UniProtKB/TrEMBL",
    )


def gene_label(rec, expected):
    """Name written to the tables: the expected name as UniProt spells it, or the pattern name."""
    if rec["accession"] in NO_GENE_NAME:
        if rec["genes"]:
            raise SystemExit(f"{rec['accession']}: a pattern name is planned but UniProt has gene names {rec['genes']}")
        if NO_GENE_NAME[rec["accession"]] != expected:
            raise SystemExit(f"{rec['accession']}: plan name {expected} differs from NO_GENE_NAME")
        return expected
    for g in rec["genes"]:
        if g.lower() == expected.lower():
            return g
    raise SystemExit(f"{rec['accession']}: expected gene '{expected}' not in UniProt gene names {rec['genes']} "
                     f"({rec['species']}; {rec['protein_name']})")


def evidence(rec):
    """Return (level, pmid, basis text) of the strongest evidence that UniProt records."""
    if not rec["reviewed"]:
        pm = rec["papers"][0][0] if rec["papers"] else None
        return "annotation_only", pm, "unreviewed entry; first paper cited by the entry"
    cited = {pm for pm, _ in rec["papers"]}
    cands = []  # (level, order, pmid, basis)
    for n, (pm, pos) in enumerate(rec["papers"]):
        txt = "; ".join(pos)
        if any(k in txt for k in BIOCHEM):
            lv = 0
        elif any(k in txt for k in MUTANT):
            lv = 1
        elif "FUNCTION" in txt or "ROLE IN" in txt:
            lv = 2
        else:
            lv = 3
        cands.append((lv, n, pm, "paper scope: " + txt))
    for lv, pm, ctype in rec["tags"]:
        if pm in cited:
            cands.append((lv, 10000, pm, f"experimental tag (ECO:0000269) on the {ctype} comment"))
    if not cands:
        return "annotation_only", None, "no paper with a PubMed id on the entry"
    lv, _, pm, basis = min(cands)
    return LEVELS[lv], pm, basis


def fasta(rec, label):
    seq = rec["seq"]
    head = (f">{rec['accession']} {'sp' if rec['reviewed'] else 'tr'}|{rec['accession']}| {rec['protein_name']} "
            f"OS={rec['species']} OX={rec['taxid']} GN={label}")
    return head + "\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n"


def q(s):
    return json.dumps(s, ensure_ascii=False)


def main():
    pf_names = {r["pfam_id"]: r for r in csv.DictReader(open(HERE / "survey" / "pfam_families.tsv"), delimiter="\t")}
    lit = {r["pmid"] for r in csv.DictReader(open(HERE / "survey" / "literature.tsv"), delimiter="\t") if r["pmid"]}

    # GO names of every expect_go id
    go_ids = sorted({g for s in plan.STEPS for g in s["expect_go"]})
    gd = json.loads(get("https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/" + ",".join(go_ids),
                        accept="application/json"))
    go_name = {r["id"]: (r["name"], r["isObsolete"]) for r in gd["results"]}
    for g in go_ids:
        if g not in go_name:
            raise SystemExit(f"{g}: not found in QuickGO")
        if go_name[g][1] and g != "GO:0008379":
            raise SystemExit(f"{g}: obsolete in QuickGO ({go_name[g][0]})")

    ids = [s["id"] for s in plan.STEPS]
    assert len(ids) == len(set(ids)), "duplicate step id"
    route_ids = [r[0] for r in plan.ROUTES]
    recs = {}
    for s in plan.STEPS:
        assert s["route"] in route_ids, s["id"]
        for p in s["domains_any"]:
            if p not in pf_names or pf_names[p]["name"].startswith("NOT FOUND"):
                raise SystemExit(f"{s['id']}: Pfam {p} is not in survey/pfam_families.tsv")
        ra = [a for a, _ in s["refs"]]
        da = [x[0] for x in s["decoys"]]
        if set(ra) & set(da) or len(set(da)) != len(da) or len(set(ra)) != len(ra):
            raise SystemExit(f"{s['id']}: duplicate or shared accession in refs and decoys")
        for a in ra + da:
            if a not in recs:
                recs[a] = parse(fetch(a))

    # PubMed check of every chosen PMID
    chosen = {}
    for s in plan.STEPS:
        for a, _ in s["refs"]:
            chosen[(s["id"], a)] = evidence(recs[a])
    pmids = sorted({v[1] for v in chosen.values() if v[1]}, key=int)
    titles = {}
    for i in range(0, len(pmids), 100):
        d = json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="
                           + ",".join(pmids[i:i + 100])))["result"]
        for p in pmids[i:i + 100]:
            if p in d and "error" not in d[p]:
                titles[p] = d[p].get("title", "")
        time.sleep(0.4)

    REFS.mkdir(parents=True, exist_ok=True)
    (REFS / "decoys").mkdir(exist_ok=True)
    for old in list(REFS.glob("*.faa")) + list((REFS / "decoys").glob("*.faa")):
        old.unlink()
    ref_rows, dec_rows, sum_rows, yaml_steps = [], [], [], []
    for s in plan.STEPS:
        sid = s["id"]
        expect_go = set(s["expect_go"])
        fa, y_refs = "", []
        n_ver = 0
        phyla, lens, n_nopfam, levels = set(), [], 0, []
        for a, gexp in s["refs"]:
            r = recs[a]
            label = gene_label(r, gexp)
            level, pmid, scope = chosen[(sid, a)]
            on_ec = sorted(set(r["ec"]) & set(s["expect_ec"]))
            on_go = sorted({g for g, _ in r["go"]} & expect_go)
            pm_ok = bool(pmid) and pmid in titles
            ver = bool(r["reviewed"] and level != "annotation_only" and (on_ec or on_go) and pm_ok)
            has_pf = bool(set(r["pfam"]) & set(s["domains_any"]))
            n_ver += ver
            n_nopfam += not has_pf
            phyla.add(r["phylum"])
            lens.append(r["length"])
            levels.append(level)
            fa += fasta(r, label)
            y_refs.append((a, r["species"], label, pmid, ver, level, r["reviewed"]))
            ref_rows.append(dict(
                step_id=sid, accession=a, species=r["species"], gene_name=label, region="", pmid=pmid or "",
                source_database=f"{r['db']} (entry v{r['entry_v']}, sequence v{r['seq_v']}); PubMed (cited by the entry)",
                retrieved_on=TODAY, verified=str(ver).lower(), reviewed=str(r["reviewed"]).lower(),
                evidence_level=level, evidence_scope=scope, pmid_in_pubmed=str(pm_ok).lower(),
                pmid_title=titles.get(pmid or "", ""), pmid_abstract_read=str(pmid in lit).lower(),
                protein_name=r["protein_name"], length=r["length"], ec=";".join(r["ec"]),
                step_ec_on_entry=";".join(on_ec), step_go_on_entry=";".join(on_go),
                pfam=";".join(r["pfam"]), step_pfam_on_entry=str(has_pf).lower(),
                go_terms=";".join(f"{g} {t}" for g, t in r["go"]),
                signal_peptide=str(r["signal"]).lower(), transit_peptide=str(r["transit"]).lower(),
                phylum=r["phylum"], subphylum=r["subphylum"], taxon_class=r["cls"], taxid=r["taxid"]))
        (REFS / f"{sid}.faa").write_text(fa)
        fa, y_dec = "", []
        for a, gexp, kind, reason in s["decoys"]:
            r = recs[a]
            label = gene_label(r, gexp)
            on_ec = sorted(set(r["ec"]) & set(s["expect_ec"]))
            on_go = sorted({g for g, _ in r["go"]} & expect_go)
            shared_pf = sorted(set(r["pfam"]) & set(s["domains_any"]))
            ver = bool(r["reviewed"])
            fa += fasta(r, label)
            y_dec.append((a, r["species"], label, ver))
            dec_rows.append(dict(
                step_id=sid, accession=a, species=r["species"], gene_name=label, pmid="",
                reason=f"{kind}: {reason}. UniProt: {r['protein_name']}; EC {';'.join(r['ec']) or 'none'}; "
                       f"Pfam {';'.join(r['pfam']) or 'none'}",
                source_database=f"{r['db']} (entry v{r['entry_v']}, sequence v{r['seq_v']})",
                retrieved_on=TODAY, verified=str(ver).lower(), kind=kind, reviewed=str(r["reviewed"]).lower(),
                step_ec_on_entry=";".join(on_ec), step_go_on_entry=";".join(on_go),
                step_pfam_shared=";".join(shared_pf), length=r["length"], phylum=r["phylum"]))
        if fa:
            (REFS / "decoys" / f"{sid}.faa").write_text(fa)
        n_shared = sum(1 for x in dec_rows if x["step_id"] == sid and x["step_pfam_shared"])
        sum_rows.append(dict(
            step_id=sid, route=s["route"], n_refs=len(s["refs"]), n_refs_verified=n_ver,
            n_refs_reviewed=sum(1 for x in y_refs if x[6]),
            n_biochemical=levels.count("biochemical"), n_mutant_phenotype=levels.count("mutant_phenotype"),
            n_function_cited=levels.count("function_cited"), n_annotation_only=levels.count("annotation_only"),
            n_refs_without_step_pfam=n_nopfam, ref_phyla=";".join(sorted(phyla)), n_ref_phyla=len(phyla),
            ref_length_min=min(lens), ref_length_max=max(lens),
            n_decoys=len(s["decoys"]), n_decoys_verified=sum(1 for x in y_dec if x[3]),
            n_decoys_sharing_step_pfam=n_shared, copy_expect=s["copy_expect"], role=s["role"],
            optional=str(s["optional"]).lower(), domains_any=";".join(s["domains_any"])))
        yaml_steps.append((s, y_refs, y_dec))

    def write_tsv(path, rows):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    # provenance.tsv keeps the 9 columns of the other pathways; the extra fields go to *_details.tsv
    ref_std = ["step_id", "accession", "species", "gene_name", "region", "pmid", "source_database",
               "retrieved_on", "verified"]
    dec_std = ["step_id", "accession", "species", "gene_name", "pmid", "reason", "source_database",
               "retrieved_on", "verified"]
    write_tsv(REFS / "provenance.tsv", [{k: r[k] for k in ref_std} for r in ref_rows])
    write_tsv(REFS / "decoys" / "provenance.tsv", [{k: r[k] for k in dec_std} for r in dec_rows])
    write_tsv(REFS / "reference_details.tsv", ref_rows)
    write_tsv(REFS / "decoys" / "decoy_details.tsv", dec_rows)
    write_tsv(REFS / "step_summary.tsv", sum_rows)

    # ---------------------------------------------------------------- YAML
    L = [
        "# Reactive oxygen species (ROS) metabolism and antioxidant defence, candidate step set v1 (2026-11-26).",
        "#",
        "# Status: DRAFT for the owner's review gate. Pathway-level verified: false.",
        "# No HMM was built and no search was run. Do not run a census against this file before the review.",
        "#",
        "# GENERATED FILE: written by curation_scripts/antioxidant_ros/build.py from plan.py and UniProt.",
        "# Edit plan.py and run build.py again; do not edit this file by hand.",
        "#",
        "# This is a set of enzyme families, not a linear pathway. A `route` is a functional system",
        "# (for example all superoxide dismutase types). A genome does not need every step of a route.",
        "# The census question is the COMPOSITION: which subfamilies are present and in how many copies.",
        "#",
        "# Bounding rule (PROPOSED). A step is included when the protein",
        "#   1. acts directly on superoxide, hydrogen peroxide, an organic hydroperoxide or nitric oxide, or",
        "#      makes superoxide as its main reaction (NADPH oxidase); or",
        "#   2. supplies or recycles the thiol carrier those enzymes need (thioredoxin, glutaredoxin,",
        "#      glutathione), or repairs a protein residue that ROS oxidised (methionine sulfoxide,",
        "#      hyperoxidised peroxiredoxin); or",
        "#   3. makes a low-molecular-weight antioxidant of fungi (glutathione, erythroascorbate, ergothioneine);",
        "# AND a UniProt entry of a fungus exists for it, AND the protein has a Pfam family.",
        "# Not included: transcription factors and kinases of the response, NADPH supply, metal handling",
        "# (sibling topic; CCS is listed as an accessory), lignin-type secreted peroxidases, secondary metabolism.",
        "#",
        "# A ref has verified: true only when, on " + TODAY + ", the UniProt entry was fetched, the expected gene",
        "# name matched, the entry is reviewed (Swiss-Prot), UniProt gives a cited paper with a functional scope",
        "# (not only a sequence paper), the entry carries an EC number or GO term of the step, and PubMed",
        "# returned a record for the PMID. It never means that a person reviewed it. The evidence level of",
        "# each ref (biochemical, mutant_phenotype, function_cited, annotation_only) is in",
        "# refs/antioxidant_ros/reference_details.tsv; it comes from UniProt's scope labels and evidence tags,",
        "# not from reading papers. annotation_only on a reviewed entry means UniProt holds no experimental tag.",
        "# A decoy has verified: true when the entry was fetched, the gene name matched and the entry is reviewed.",
        "# A decoy of kind neighbour_subfamily does the same reaction class as the step and is a reference",
        "# of the neighbouring step; the kind and reason are in refs/antioxidant_ros/decoys/provenance.tsv.",
        "#",
        "# Field notes:",
        "# - species: the organism name of the UniProt entry, copied exactly.",
        "# - gene_name: a gene name of the record (valid only with the species). Three entries have no gene",
        "#   name; they use the owner's pattern <accession>_<role>_<species code>.",
        "# - pmid: a paper cited by the UniProt entry (the one with the strongest scope label).",
        "# - domains_any: Pfam ids; names checked against InterPro (curation_scripts/antioxidant_ros/survey/pfam_families.tsv).",
        "# - reactions: empty. No kb/ tables exist for this topic (not done).",
        "# - copy_expect, optional, role and every lineage_note are PROPOSED. No census data exists.",
        "# - lineage_note: Observable / Placement / Cut / Risk for the step.",
        f"id: {PID}",
        "verified: false",
        "routes:",
    ]
    for rid, rname, rnote in plan.ROUTES:
        L += [f"  - id: {rid}", f"    name: {q(rname)}",
              f"    step_ids: [{', '.join(s['id'] for s in plan.STEPS if s['route'] == rid)}]",
              f"    note: {q(rnote)}"]
    L.append("steps:")
    for s, y_refs, y_dec in yaml_steps:
        L += [f"  - id: {s['id']}", f"    name: {q(s['name'])}",
              f"    ec: {q(s['ec']) if s['ec'] else 'null'}", "    refs:"]
        for a, sp, g, pm, ver, level, rev in y_refs:
            L += [f"      # evidence: {level}; {'reviewed' if rev else 'UNREVIEWED entry'}",
                  f"      - accession: {a}", f"        species: {q(sp)}", f"        gene_name: {q(g)}",
                  f"        pmid: {q(pm) if pm else 'null'}", f"        verified: {str(ver).lower()}"]
        if y_dec:
            L.append("    decoys:")
            for a, sp, g, ver in y_dec:
                L += [f"      - accession: {a}", f"        species: {q(sp)}", f"        gene_name: {q(g)}",
                      "        pmid: null", f"        verified: {str(ver).lower()}"]
        else:
            L.append("    decoys: []")
        note = (f"Observable: {s['observable']}. Placement: {s['placement']} Cut: {s['cut']}. Risk: {s['risk']}.")
        L += [f"    domains_any: [{', '.join(s['domains_any'])}]", f"    copy_expect: {s['copy_expect']}",
              f"    role: {s['role']}", "    fused_with: []", f"    optional: {str(s['optional']).lower()}",
              f"    route: {s['route']}", "    reactions: []", f"    lineage_note: {q(note)}", ""]
    ypath = ROOT / "pathways" / f"{PID}.yaml"
    ypath.write_text("\n".join(L).rstrip("\n") + "\n")

    # ---------------------------------------------------------------- UNVERIFIED.md
    import os
    os.chdir(ROOT)
    sys.path.insert(0, str(ROOT / "bin"))
    from list_unverified_refs import report as unverified_report  # noqa: E402
    U = [unverified_report(Path("pathways") / f"{PID}.yaml")]
    U += ["", f"Generated by `curation_scripts/antioxidant_ros/build.py` on {TODAY}. Every count below is computed "
              "from the files this script wrote.", ""]
    nd = len(dec_rows)
    U += ["## Counts", "",
          f"- Steps: {len(plan.STEPS)} in {len(plan.ROUTES)} routes.",
          f"- Reference rows: {len(ref_rows)} ({len({r['accession'] for r in ref_rows})} distinct accessions); "
          f"{sum(r['verified'] == 'true' for r in ref_rows)} verified, "
          f"{sum(r['verified'] == 'false' for r in ref_rows)} not verified.",
          f"- Reference rows from reviewed entries: {sum(r['reviewed'] == 'true' for r in ref_rows)}; "
          f"from unreviewed entries: {sum(r['reviewed'] == 'false' for r in ref_rows)}.",
          "- Evidence level of the reference rows: "
          + ", ".join(f"{lv} {sum(r['evidence_level'] == lv for r in ref_rows)}" for lv in LEVELS) + ".",
          f"- Decoy rows: {nd} ({len({r['accession'] for r in dec_rows})} distinct accessions); "
          f"{sum(r['verified'] == 'true' for r in dec_rows)} verified, "
          f"{sum(r['verified'] == 'false' for r in dec_rows)} not verified.",
          f"- Decoy rows by kind: " + ", ".join(
              f"{k} {sum(r['kind'] == k for r in dec_rows)}" for k in ("neighbour_subfamily", "other_function", "domain_only")) + ".",
          ""]
    U += ["## Why each unverified reference is unverified", "",
          "| step | accession | gene | reviewed | evidence level | step EC or GO on entry | PMID in PubMed |", "|---|---|---|---|---|---|---|"]
    for r in ref_rows:
        if r["verified"] == "false":
            U.append(f"| {r['step_id']} | {r['accession']} | {r['gene_name']} | {r['reviewed']} | {r['evidence_level']} | "
                     f"{(r['step_ec_on_entry'] + ' ' + r['step_go_on_entry']).strip() or 'none'} | {r['pmid_in_pubmed']} |")
    U += ["", "## Steps with one reference (single-reference target rule; `min_score` needs a decoy score)", ""]
    U += [f"- {r['step_id']}: {r['n_decoys']} decoys" for r in sum_rows if r["n_refs"] == 1] or ["None."]
    U += ["", "## Steps with no decoy", ""]
    U += [f"- {r['step_id']} ({r['n_refs']} references)" for r in sum_rows if r["n_decoys"] == 0] or ["None."]
    U += ["", "## Steps whose decoys share no Pfam id of `domains_any` with the step", ""]
    U += [f"- {r['step_id']} ({r['n_decoys']} decoys)" for r in sum_rows
          if r["n_decoys"] and r["n_decoys_sharing_step_pfam"] == 0] or ["None."]
    U += ["", "## References whose UniProt entry lists no Pfam id of `domains_any`", ""]
    U += [f"- {r['step_id']}: {r['accession']} ({r['gene_name']}); Pfam on entry: {r['pfam'] or 'none'}"
          for r in ref_rows if r["step_pfam_on_entry"] == "false"] or ["None."]
    U += ["", "## Steps whose references come from one phylum", ""]
    U += [f"- {r['step_id']}: {r['ref_phyla']} ({r['n_refs']} references)" for r in sum_rows if r["n_ref_phyla"] == 1] or ["None."]
    U += ["", "## Decoys that carry an EC number or GO term of the step", "",
          "Expected for kind `neighbour_subfamily`. For another kind it is a flag to read.", "",
          "| step | accession | gene | kind | step EC on entry | step GO on entry |", "|---|---|---|---|---|---|"]
    for r in dec_rows:
        if r["step_ec_on_entry"] or r["step_go_on_entry"]:
            U.append(f"| {r['step_id']} | {r['accession']} | {r['gene_name']} | {r['kind']} | "
                     f"{r['step_ec_on_entry'] or '-'} | {r['step_go_on_entry'] or '-'} |")
    U += ["", "## GO ids used in the `verified` rule (names from QuickGO)", ""]
    U += [f"- {g}: {go_name[g][0]}{' (OBSOLETE in QuickGO; kept because UniProt entries still carry it)' if go_name[g][1] else ''}"
          for g in go_ids]
    U += ["", "## Not verified by this script", "",
          "- The evidence level is UniProt's scope label of a cited paper or UniProt's experimental evidence tag. "
          "The curator read no full text. `annotation_only` on a reviewed entry means that UniProt holds no "
          "experimental tag for the function; it does not mean that no experiment exists. "
          "Abstracts were read only for the PMIDs in `curation_scripts/antioxidant_ros/survey/literature.tsv` "
          "(column `pmid_abstract_read` of `reference_details.tsv`).",
          "- The subfamily of each reference (for example L1 or L2 catalase, typical 2-Cys or 1-Cys peroxiredoxin) "
          "is the curator's assignment from the gene name and the UniProt description. No tree was built.",
          "- `copy_expect`, `optional`, `role` and every `lineage_note` are PROPOSED.",
          "- No reference or decoy was scored against an HMM. Whether a decoy scores near its step is unknown.",
          ""]
    (REFS / "UNVERIFIED.md").write_text("\n".join(U))

    for r in sum_rows:
        print(r["step_id"], r["n_refs"], r["n_refs_verified"], r["n_decoys"], r["ref_length_min"], r["ref_length_max"],
              r["ref_phyla"], sep="\t")
    for g in go_ids:
        print(g, go_name[g])


if __name__ == "__main__":
    main()
