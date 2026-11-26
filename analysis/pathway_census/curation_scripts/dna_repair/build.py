#!/usr/bin/env python3.12
"""Build the DNA repair and DNA damage sensing pathway definitions from catalogue.py (2026-11-26).

One-off build helper (not tested code). Needs network access to rest.uniprot.org and
eutils.ncbi.nlm.nih.gov. Run go_terms.py first (it writes go_descendants.tsv, which this script reads).

For every reference and decoy of catalogue.py the script fetches the UniProtKB JSON record and takes
every field of the output from that record: accession, organism, review status, gene names, protein
name, sequence, Pfam ids, GO terms with their evidence codes and PubMed ids, entry version.
It checks the gene name and organism written in the catalogue against the record and stops on a
mismatch. It checks every PMID it writes against PubMed (esummary). Nothing is taken from memory
except the curator's notes, which the YAML labels as CURATOR NOTE.

Rules (PROPOSED, for the owner's review):
  evidence level of a protein, from the GO annotations of its entry that lie in the evidence set
  (go_descendants.tsv), by GO evidence code. No paper was read.
    A  biochemical assay         IDA or EXP on a molecular-function term
    B  mutant phenotype          IMP or IGI on any term, or IDA/EXP on a process term
    C  annotation only           other codes only (IBA, ISS, ISO, IEA, IC, NAS, TAS, IPI, HDA, HMP ...)
    D  none                      no GO term of the evidence set on the entry
  UniProt-checked (machine rule), key `uniprot_checked` (owner decision of 2026-11-26):
  a reference has uniprot_checked: true when (1) the entry is reviewed (Swiss-Prot), (2) gene name
  and organism match the catalogue, (3) the level is A or B, (4) the annotation that gives the level
  carries a PubMed id, and (5) that PMID exists in PubMed. `pmid` is then that PMID.
  Otherwise uniprot_checked: false, and `pmid` is the first PubMed id among the entry's citations.
  a decoy has uniprot_checked: true when the entry is reviewed and gene name and organism match.
  A decoy `pmid` is always null: no abstract was read.
  `verified` means that a person read the paper for that reference. No abstract or paper was read
  for any reference or decoy in this pass, so the script writes verified: false for every one.
  A step with `parked=True` in the catalogue is not written to the YAML. Its files go to
  refs/<id>/parked/ with a README.

Outputs, per pathway id: pathways/<id>.yaml, refs/<id>/<step>.faa, refs/<id>/decoys/<step>.faa,
refs/<id>/provenance.tsv, refs/<id>/decoys/provenance.tsv, refs/<id>/step_design.tsv,
refs/<id>/UNVERIFIED.md; and curation_scripts/dna_repair/summary.tsv (counts for the review note).

Run from analysis/pathway_census:
  /usr/bin/python3.12 curation_scripts/dna_repair/build.py --cache <dir for fetched JSON>
"""
from __future__ import annotations

import argparse, csv, json, sys, time, urllib.parse, urllib.request
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))
import catalogue as cat  # noqa: E402
from bin.list_unverified_refs import report as unverified_report  # noqa: E402
from pathway_census.defs import load_pathway, validate  # noqa: E402

UA = {"User-Agent": "pathway-census-curation", "Accept": "application/json"}
TODAY = date.today().isoformat()
DIRECT, MUTANT = {"IDA", "EXP"}, {"IMP", "IGI"}
LEVEL_TEXT = {"A": "biochemical assay (GO IDA/EXP on a molecular-function term)",
              "B": "mutant phenotype or process-level assay (GO IMP/IGI, or IDA/EXP on a process term)",
              "C": "annotation only (no experimental GO code in the evidence set)",
              "D": "none (no GO term of the evidence set on the entry)"}
PLACE_TEXT = {"tree": "tree placement with the decoys is needed for a step call (paralog-rich or promiscuous family)",
              "hit": "a search hit above the floor is PROPOSED as the call; a tree with the decoys is still advised",
              "family": "likely 'family present' only, or too poorly conserved for a reliable absence call"}
CACHE: Path


def get(url: str) -> str:
    err = None
    for attempt in range(7):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90) as r:
                body = r.read().decode()
                time.sleep(0.5)
                return body
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(5 + 10 * attempt)
    raise SystemExit(f"fetch failed: {url}: {err}")


def cached(name: str, url: str) -> str:
    f = CACHE / name
    if f.exists():
        return f.read_text(encoding="utf-8")
    body = get(url)
    f.write_text(body, encoding="utf-8")
    return body


def entry(acc: str) -> dict:
    return json.loads(cached(f"{acc}.json", f"https://rest.uniprot.org/uniprotkb/{acc}.json"))


def names_of(e: dict) -> list[str]:
    out = []
    for g in e.get("genes", []):
        if "geneName" in g:
            out.append(g["geneName"]["value"])
        for k in ("synonyms", "orderedLocusNames", "orfNames"):
            out += [x["value"] for x in g.get(k, [])]
    return out


def resolve(spec: str) -> tuple[dict, str]:
    """Return (entry, gene name to write). Stop on any mismatch."""
    if "@" in spec:
        gene, org = spec.split("@")
        taxid, orgname = cat.ORGS[org]
        q = f"(gene_exact:{gene}) AND (organism_id:{taxid}) AND (reviewed:true)"
        body = cached(f"search_{gene}_{taxid}.tsv",
                      "https://rest.uniprot.org/uniprotkb/search?format=tsv&fields=accession&size=10&query="
                      + urllib.parse.quote(q))
        accs = body.split()[1:]
        if len(accs) > 1:
            # gene_exact also matches synonyms; keep the entries whose PRIMARY gene name is the one asked
            accs = [a for a in accs
                    if (entry(a).get("genes") or [{}])[0].get("geneName", {}).get("value", "").lower() == gene.lower()]
        if len(accs) != 1:
            raise SystemExit(f"{spec}: expected exactly one reviewed entry, got {accs}")
        e = entry(accs[0])
        if e["organism"]["scientificName"] != orgname:
            raise SystemExit(f"{spec}: organism is {e['organism']['scientificName']!r}, catalogue says {orgname!r}")
    else:
        acc, gene = spec.split(":")
        e = entry(acc)
        if e["primaryAccession"] != acc:
            raise SystemExit(f"{spec}: record has primary accession {e['primaryAccession']}")
    names = names_of(e)
    if gene.lower() not in [n.lower() for n in names]:
        raise SystemExit(f"{spec}: gene {gene!r} is not a name of the record ({names})")
    primary = e["genes"][0].get("geneName", {}).get("value") if e.get("genes") else None
    return e, (primary or gene)


def protein_name(e: dict) -> str:
    d = e["proteinDescription"]
    n = d.get("recommendedName") or (d.get("submissionNames") or [{}])[0]
    return n.get("fullName", {}).get("value", "")


def ec_numbers(e: dict) -> list[str]:
    d = e["proteinDescription"]
    out = [x["value"] for x in (d.get("recommendedName") or {}).get("ecNumbers", [])]
    for inc in d.get("includes", []):
        out += [x["value"] for x in (inc.get("recommendedName") or {}).get("ecNumbers", [])]
    return out


def pfam(e: dict) -> list[str]:
    return sorted(x["id"] for x in e["uniProtKBCrossReferences"] if x["database"] == "Pfam")


def function_text(e: dict) -> str:
    for c in e.get("comments", []):
        if c.get("commentType") == "FUNCTION" and c.get("texts"):
            t = c["texts"][0]["value"]
            return t if len(t) <= 260 else t[:257].rsplit(" ", 1)[0] + " ..."
    return ""


def go_evidence(e: dict, goset: set[str]) -> list[tuple[str, str, str, str, list[str]]]:
    """(go id, aspect letter, term, code, pubmed ids) for the entry's GO terms inside the evidence set."""
    out = []
    for x in e["uniProtKBCrossReferences"]:
        if x["database"] != "GO" or x["id"] not in goset:
            continue
        props = {p["key"]: p["value"] for p in x.get("properties", [])}
        aspect, term = props.get("GoTerm", ":").split(":", 1)
        code = props.get("GoEvidenceType", "").split(":")[0]
        pm = [ev["id"] for ev in x.get("evidences", []) or [] if ev.get("source") == "PubMed"]
        out.append((x["id"], aspect, term, code, pm))
    return out


def level_of(ev) -> tuple[str, tuple | None]:
    """Evidence level and the annotation that gives it (with a PubMed id if one exists)."""
    def pick(rows):
        rows = sorted(rows, key=lambda r: (not r[4], r[0]))
        return rows[0] if rows else None
    a = pick([r for r in ev if r[1] == "F" and r[3] in DIRECT])
    if a:
        return "A", a
    b = pick([r for r in ev if r[3] in MUTANT or (r[1] == "P" and r[3] in DIRECT)])
    if b:
        return "B", b
    return ("C", None) if ev else ("D", None)


def first_citation_pmid(e: dict) -> str | None:
    for r in e.get("references", []):
        for x in r.get("citation", {}).get("citationCrossReferences", []) or []:
            if x["database"] == "PubMed":
                return x["id"]
    return None


def pubmed_titles(pmids: set[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    todo = sorted(pmids)
    for i in range(0, len(todo), 150):
        chunk = todo[i:i + 150]
        body = cached(f"pubmed_{chunk[0]}_{chunk[-1]}_{len(chunk)}.json",
                      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="
                      + ",".join(chunk))
        res = json.loads(body).get("result", {})
        for p in chunk:
            rec = res.get(p, {})
            if rec and "error" not in rec and rec.get("title"):
                out[p] = rec["title"]
    return out


def is_fungal(e: dict) -> bool:
    return "Fungi" in e["organism"].get("lineage", [])


def src(e: dict, with_pubmed: bool) -> str:
    db = "UniProtKB/Swiss-Prot" if "Swiss-Prot" in e["entryType"] else "UniProtKB/TrEMBL (unreviewed)"
    a = e["entryAudit"]
    s = f"{db} (entry v{a['entryVersion']}, sequence v{a['sequenceVersion']})"
    return s + ("; PubMed (PMID of the GO annotation, checked with esummary)" if with_pubmed else "")


def fasta(e: dict, gene: str, region: tuple[int, int] | None = None) -> str:
    tag = "sp" if "Swiss-Prot" in e["entryType"] else "tr"
    seq = e["sequence"]["value"]
    cut = ""
    if region:
        if not (1 <= region[0] <= region[1] <= len(seq)):
            raise SystemExit(f"{e['primaryAccession']}: region {region} is outside the sequence ({len(seq)} aa)")
        cut = f" region={region[0]}-{region[1]} (cut of the {len(seq)} aa protein, PROPOSED)"
        seq = seq[region[0] - 1:region[1]]
    head = (f">{e['primaryAccession']}{cut} {tag}|{e['primaryAccession']}|{e['uniProtkbId']} {protein_name(e)} "
            f"OS={e['organism']['scientificName']} OX={e['organism']['taxonId']} GN={gene}")
    return head + "\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n"


def q(s) -> str:
    return "null" if s is None else json.dumps(str(s), ensure_ascii=False)


def short_org(e: dict) -> str:
    return " ".join(e["organism"]["scientificName"].split()[:2])


def full_name(st: dict) -> str:
    """Step name plus the equivalent gene names of the family table (owner decision Q12)."""
    old, sc, sp, hs = cat.FAMILY[st["id"]]
    eq = "; ".join(f"{lab}: {v}" for lab, v in (("S. cerevisiae", sc), ("S. pombe", sp), ("human", hs)) if v)
    return st["name"] + (f" [{eq}]" if eq else "")


def write_parked(pid: str, parked: list[dict], goset: set[str], titles: dict) -> None:
    """Write refs/<pid>/parked/ for the steps the owner parked. They are not in the YAML."""
    import shutil
    refs_dir = ROOT / "refs" / pid
    pdir = refs_dir / "parked"
    if pdir.exists():
        shutil.rmtree(pdir)
    for st in parked:   # a parked step must leave no file in the live folders
        for f in (refs_dir / f"{st['id']}.faa", refs_dir / "decoys" / f"{st['id']}.faa"):
            if f.exists():
                f.unlink()
    if not parked:
        return
    (pdir / "decoys").mkdir(parents=True)
    rows, table, why = [], [], []
    for st in parked:
        R = [resolve(s) for s in st["refs"]]
        D = [resolve(s) for s in st["decoys"]]
        (pdir / f"{st['id']}.faa").write_text("".join(fasta(e, g) for e, g in R), encoding="utf-8")
        if D:
            (pdir / "decoys" / f"{st['id']}.faa").write_text("".join(fasta(e, g) for e, g in D), encoding="utf-8")
        for kind, items in (("reference", R), ("decoy", D)):
            for e, g in items:
                reviewed = "Swiss-Prot" in e["entryType"]
                lvl, ann = level_of(go_evidence(e, goset)) if kind == "reference" else ("", None)
                pm = ann[4][0] if ann and ann[4] else None
                chk = reviewed and (kind == "decoy" or (lvl in ("A", "B") and pm in titles))
                rows.append([st["id"], kind, e["primaryAccession"], e["organism"]["scientificName"], g,
                             (pm or "") if kind == "reference" else "", src(e, False), TODAY, "false",
                             str(chk).lower(), str(is_fungal(e)).lower(), e["sequence"]["length"], lvl, protein_name(e)])
                table.append(f"| `{st['id']}` | {kind} | {e['primaryAccession']} | {short_org(e)} | {g} | {e['sequence']['length']} | {str(is_fungal(e)).lower()} |")
        why.append(f"- `{st['id']}` ({st['name']}). Why parked: {st['parked_why']} Unpark: {st['unpark']}")
    with open(pdir / "provenance.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["step_id", "kind", "accession", "species", "gene_name", "pmid", "source_database", "retrieved_on",
                    "verified", "uniprot_checked", "fungal", "length", "evidence_level", "protein_name"])
        w.writerows(rows)
    md = (f"# Parked steps of `{pid}`\n\n"
          f"Written by `curation_scripts/dna_repair/build.py` on {TODAY} from `catalogue.py`. Do not edit by hand.\n\n"
          f"The {len(parked)} entr{'y' if len(parked) == 1 else 'ies'} here {'is' if len(parked) == 1 else 'are'} **not** "
          f"in `pathways/{pid}.yaml`. No census tool reads this folder.\n\n"
          "Owner decision (2026-11-26): parked. The files are kept, not deleted, and they are not searched.\n\n"
          + "\n".join(why) + "\n\n"
          "`verified` (a person read the paper) is false for every row. `uniprot_checked` (machine rule of the build script, "
          f"no paper read) is true for {sum(r[9] == 'true' for r in rows)} of {len(rows)} rows. See `provenance.tsv`.\n\n"
          "| entry | kind | accession | organism | gene | length | fungal |\n|---|---|---|---|---|---|---|\n" + "\n".join(table) + "\n")
    (pdir / "README.md").write_text(md, encoding="utf-8")


def build_pathway(pid: str, pw: dict, goset: set[str], titles_needed: set[str], pass_no: int, titles: dict):
    """pass 1 collects PMIDs; pass 2 writes files. Returns rows for the summary."""
    refs_dir = ROOT / "refs" / pid
    y: list[str] = []
    prov, dprov, design, summ, extra = [], [], [], [], []
    parked = [st for st in pw["steps"] if st.get("parked")]
    if pass_no == 2:
        write_parked(pid, parked, goset, titles)
    for st in pw["steps"]:
        if st.get("parked"):
            continue
        R = [(resolve(s), s) for s in st["refs"]]
        D = [(resolve(s), s) for s in st["decoys"]]
        ref_rows = []
        for (e, gene), spec in R:
            ev = go_evidence(e, goset)
            lvl, ann = level_of(ev)
            reviewed = "Swiss-Prot" in e["entryType"]
            pm = ann[4][0] if ann and ann[4] else None
            if pm:
                titles_needed.add(pm)
            fallback = first_citation_pmid(e)
            if fallback:
                titles_needed.add(fallback)
            reasons = []
            if not reviewed:
                reasons.append("unreviewed entry")
            if lvl in ("C", "D"):
                reasons.append(LEVEL_TEXT[lvl])
            elif pm is None:
                reasons.append("the experimental GO annotation has no PubMed id")
            elif pass_no == 2 and pm not in titles:
                reasons.append(f"PMID {pm} not found in PubMed")
            checked = not reasons   # UniProt-checked (machine rule); `verified` (paper read) is always false
            pmid = pm if (pm and lvl in ("A", "B")) else fallback
            if pass_no == 2 and pmid and pmid not in titles:
                pmid = None
            ref_rows.append(dict(e=e, gene=gene, spec=spec, ev=ev, lvl=lvl, ann=ann, checked=checked,
                                 pmid=pmid, reasons=reasons, fungal=is_fungal(e), reviewed=reviewed))
        if pass_no == 1:
            continue
        ref_pf = [set(pfam(r["e"])) for r in ref_rows]
        common = sorted(set.intersection(*ref_pf)) if ref_pf else []
        union = set.union(*ref_pf) if ref_pf else set()
        ecs = [set(x for x in ec_numbers(r["e"]) if "-" not in x) for r in ref_rows]
        ecs = [x for x in ecs if x]
        ec = sorted(set.intersection(*ecs))[0] if ecs and len(set.intersection(*ecs)) == 1 else None
        n_fungal = sum(r["fungal"] for r in ref_rows)
        n_fungal_exp = sum(r["fungal"] and r["lvl"] in ("A", "B") for r in ref_rows)
        # ---- files
        (refs_dir / "decoys").mkdir(parents=True, exist_ok=True)
        regions = st.get("regions", {})
        unknown = set(regions) - {r["e"]["primaryAccession"] for r in ref_rows}
        if unknown:
            raise SystemExit(f"step {st['id']}: regions for accessions that are not references: {sorted(unknown)}")
        (refs_dir / f"{st['id']}.faa").write_text(
            "".join(fasta(r["e"], r["gene"], regions.get(r["e"]["primaryAccession"])) for r in ref_rows), encoding="utf-8")
        if regions:
            (refs_dir / "full_length").mkdir(exist_ok=True)
            (refs_dir / "full_length" / f"{st['id']}.faa").write_text(
                "".join(fasta(r["e"], r["gene"]) for r in ref_rows), encoding="utf-8")
        if D:
            (refs_dir / "decoys" / f"{st['id']}.faa").write_text("".join(fasta(e, g) for (e, g), _ in D), encoding="utf-8")
        # ---- yaml
        y.append(f"  - id: {st['id']}")
        y.append(f"    name: {q(full_name(st))}")
        y.append(f"    ec: {q(ec)}")
        y.append("    refs:")
        for r in ref_rows:
            e = r["e"]
            tag = "" if r["fungal"] else "NON-FUNGAL reference: for tree placement only, never fungal evidence. "
            tag += "" if r["reviewed"] else "UNREVIEWED entry. "
            annt = (f" GO {r['ann'][0]} '{r['ann'][2]}' {r['ann'][3]}" + (f", PMID {r['ann'][4][0]}" if r['ann'][4] else ", no PubMed id")) if r["ann"] else ""
            y.append(f"      # {tag}Evidence level {r['lvl']}: {LEVEL_TEXT[r['lvl']]}.{annt}")
            if not r["checked"]:
                y.append(f"      # uniprot_checked: false because: {'; '.join(r['reasons'])}. pmid is the first PubMed citation of the entry, not evidence for the step.")
            y.append(f"      - accession: {e['primaryAccession']}")
            y.append(f"        species: {q(e['organism']['scientificName'])}")
            y.append(f"        gene_name: {q(r['gene'])}")
            y.append(f"        pmid: {q(r['pmid'])}")
            y.append("        verified: false")
            y.append(f"        uniprot_checked: {str(r['checked']).lower()}")
            reg = regions.get(e["primaryAccession"])
            if reg:
                y.append(f"        # PROPOSED cut: residues {reg[0]}-{reg[1]} of the {e['sequence']['length']} aa protein. The FASTA record is the cut;")
                y.append(f"        # region [1, {reg[1] - reg[0] + 1}] is the whole cut record. Basis: {st['region_basis']}.")
                y.append(f"        region: [1, {reg[1] - reg[0] + 1}]")
            prov.append([st["id"], e["primaryAccession"], e["organism"]["scientificName"], r["gene"],
                         f"{reg[0]}-{reg[1]}" if reg else "", r["pmid"] or "",
                         src(e, r["checked"]), TODAY, "false", str(r["reviewed"]).lower(),
                         str(r["fungal"]).lower(), " > ".join(e["organism"].get("lineage", [])[1:6]), e["sequence"]["length"],
                         r["lvl"], "; ".join(f"{g} {t} {c} {','.join(p) or '-'}" for g, a, t, c, p in r["ev"]),
                         ",".join(pfam(e)), protein_name(e), titles.get(r["pmid"] or "", ""), "; ".join(r["reasons"]),
                         str(r["checked"]).lower()])
        if D:
            y.append("    decoys:")
        else:
            y.append("    decoys: []")
        for (e, gene), spec in D:
            reviewed = "Swiss-Prot" in e["entryType"]
            shared = sorted(set(pfam(e)) & union)
            reason = (f"UniProt protein name: {protein_name(e)}. Pfam ids shared with the references of the step: "
                      f"{', '.join(shared) or 'none'}. Pfam ids of the decoy: {', '.join(pfam(e)) or 'none'}. "
                      "annotation only: no abstract was read for this entry.")
            y.append(f"      - accession: {e['primaryAccession']}")
            y.append(f"        species: {q(e['organism']['scientificName'])}")
            y.append(f"        gene_name: {q(gene)}")
            y.append("        pmid: null")
            y.append("        verified: false")
            y.append(f"        uniprot_checked: {str(reviewed).lower()}")
            dprov.append([st["id"], e["primaryAccession"], e["organism"]["scientificName"], gene, "", reason,
                          src(e, False), TODAY, "false", str(is_fungal(e)).lower(), e["sequence"]["length"],
                          str(reviewed).lower()])
        y.append(f"    domains_any: [{', '.join(common)}]")
        y.append(f"    copy_expect: {st['copy']}")
        y.append(f"    role: {st['role']}")
        y.append("    fused_with: []")
        y.append("    optional: true")
        y.append("    reactions: []")
        first = ref_rows[0]
        ftxt = function_text(first["e"])
        evid = "; ".join(f"{r['e']['primaryAccession']} {r['gene']} ({short_org(r['e'])}{'' if r['reviewed'] else ', unreviewed'}"
                         f"{'' if r['fungal'] else ', non-fungal'}) level {r['lvl']}" for r in ref_rows)
        pf_per = "; ".join(f"{r['e']['primaryAccession']} {','.join(pfam(r['e'])) or 'none'} ({r['e']['sequence']['length']} aa)" for r in ref_rows)
        gnames = "; ".join(f"{r['gene']} ({short_org(r['e'])})" for r in ref_rows)
        note = (f"CURATOR NOTE (general knowledge, not checked against a paper in this pass): {st['note']} "
                f"UniProt function text of {first['e']['primaryAccession']} ({first['gene']}, {short_org(first['e'])}), quoted: \"{ftxt}\" "
                f"EVIDENCE (GO evidence codes of the UniProt entries, retrieved {TODAY}; no paper was read; levels A-D are defined in the file header): {evid}. "
                f"DOMAINS (Pfam ids of the UniProt entries): common to all references: {', '.join(common) or 'none'}; per reference: {pf_per}. "
                f"CUT (PROPOSED): {st['cut']}. No reference is cut in this pass. "
                f"PLACEMENT (PROPOSED): {PLACE_TEXT[st['place']]}. "
                f"RISK: {st['risk']} "
                f"CLASS: {st['cls']}. PROTECTANT LINK (PROPOSED): {st['prot'] or 'none proposed'}. "
                f"Gene names: {gnames}. A gene name is valid only with its organism.")
        y.append(f"    lineage_note: {q(note)}")
        y.append("")
        design.append([st["id"], full_name(st), st["cls"], st["copy"], st["role"], st["place"], st["prot"],
                       len(ref_rows), n_fungal, n_fungal_exp, sum(r["checked"] for r in ref_rows), len(D),
                       ",".join(common), "/".join(r["lvl"] for r in ref_rows), st["cut"], st["risk"],
                       *cat.FAMILY[st["id"]]])
        for r in ref_rows:
            summ.append([pid, st["id"], "ref", r["e"]["primaryAccession"], "false", str(r["checked"]).lower(), str(r["reviewed"]).lower(),
                         str(r["fungal"]).lower(), r["lvl"]])
            if not r["checked"]:
                extra.append(f"| {st['id']} | {r['e']['primaryAccession']} | {r['gene']} | {short_org(r['e'])} | {r['lvl']} | {'; '.join(r['reasons'])} |")
        for (e, gene), spec in D:
            rv = "Swiss-Prot" in e["entryType"]
            summ.append([pid, st["id"], "decoy", e["primaryAccession"], "false", str(rv).lower(), str(rv).lower(), str(is_fungal(e)).lower(), ""])
    if pass_no == 1:
        return []
    # ---- write pathway yaml
    head = f"""# {pw['title']}: candidate step set v1 (DNA repair and genome maintenance topic, {TODAY}).
#
# Status: DRAFT for the owner's review gate. Pathway-level verified: false.
# Do not build HMMs or run a census against this file until the owner has reviewed the step list.
# Generated by curation_scripts/dna_repair/build.py from curation_scripts/dna_repair/catalogue.py.
# Do not edit by hand: edit the catalogue and run the build again.
#
# Scope of the file: {pw['why']}
#
# What comes from where:
# - accession, species, gene_name, the sequence, Pfam ids, GO terms, evidence codes and PMIDs come
#   from the UniProtKB record fetched on {TODAY}. Checks: refs/{pid}/provenance.tsv.
# - The step list, copy_expect, role, optional, the cut, placement and risk text are PROPOSED by the
#   curator. No census data exists. Every step has optional: true: absence is the signal, not a defect.
# - "CURATOR NOTE" text in lineage_note is general knowledge of the field. It was not checked against a
#   paper in this pass. Treat it as UNVERIFIED.
# - Evidence level of a reference (from GO evidence codes of its entry inside the evidence set of
#   curation_scripts/dna_repair/go_descendants.tsv; no paper was read):
#     A biochemical assay (IDA or EXP on a molecular-function term)
#     B mutant phenotype or process-level assay (IMP or IGI, or IDA/EXP on a process term)
#     C annotation only (IBA, ISS, IEA and other non-experimental codes)
#     D none (no GO term of the evidence set on the entry)
# - `verified` means that a person read the paper for that reference (repository rule). No abstract
#   or paper was read for any reference or decoy of this file, so verified is false for every one.
# - UniProt-checked (machine rule), key `uniprot_checked`: a ref has uniprot_checked: true only when
#   the entry is reviewed, gene name and organism match the catalogue, the level is A or B, the
#   annotation carries a PubMed id and the PMID exists in PubMed (esummary). `pmid` is then the PMID
#   of that GO annotation. For a ref with uniprot_checked: false, `pmid` is the first PubMed citation
#   of the entry (often the genome paper); it is not evidence for the step.
# - A decoy has uniprot_checked: true when its entry is reviewed and gene name and organism match.
#   A decoy pmid is always null (no abstract was read). A decoy is a named non-target leaf for tree placement
#   and for the decoy-calibrated min_score; it is not a claim that the protein has no repair function.
#   A decoy of one step can be a reference of another step.
# - species: the organism name of the UniProt entry, copied exactly. gene_name: the primary gene
#   name of the entry, or the catalogue's name when the entry has no primary name. A gene name is
#   valid only with its organism (owner rule of 2026-11-22).
# - domains_any: Pfam ids present in every reference of the step (UniProt cross-references). Empty
#   when the references share no Pfam id.
# - ec: set only when every reference that has a complete EC number has the same one.
# - reactions: empty. No kb/ tables were made for this topic (not done).
# - No `region` is set. Multi-domain references are full length; cuts are PROPOSED in lineage_note.
# - Routes group steps for reading. They are not ordered reaction chains.
id: {pid}
verified: false
routes:
"""
    live = {st["id"] for st in pw["steps"] if not st.get("parked")}
    for rid, rname, sids in pw["routes"]:
        sids = [x for x in sids if x in live]
        if not sids:
            continue
        head += f"  - id: {rid}\n    name: {q(rname)}\n    step_ids: [{', '.join(sids)}]\n"
        head += f"    note: {q('Grouping for reading. Not an ordered reaction chain; kb.path_possible does not apply.')}\n"
    head += "steps:\n"
    ypath = ROOT / "pathways" / f"{pid}.yaml"
    ypath.write_text(head + "\n".join(y).rstrip() + "\n", encoding="utf-8")

    def tsv(path, header, rows):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(rows)
    tsv(refs_dir / "provenance.tsv",
        ["step_id", "accession", "species", "gene_name", "region", "pmid", "source_database", "retrieved_on", "verified",
         "reviewed", "fungal", "lineage", "length", "evidence_level", "go_evidence_in_set", "pfam", "protein_name",
         "pmid_title_pubmed", "why_not_uniprot_checked", "uniprot_checked"], prov)
    tsv(refs_dir / "decoys" / "provenance.tsv",
        ["step_id", "accession", "species", "gene_name", "pmid", "reason", "source_database", "retrieved_on", "verified",
         "fungal", "length", "uniprot_checked"], dprov)
    tsv(refs_dir / "step_design.tsv",
        ["step_id", "name", "class", "copy_expect", "role", "placement", "protectant_link", "n_refs", "n_fungal_refs",
         "n_fungal_refs_level_A_or_B", "n_refs_uniprot_checked", "n_decoys", "pfam_common", "evidence_levels", "cut_PROPOSED", "risk",
         "step_id_before_rename", "s_cerevisiae_gene", "s_pombe_gene", "human_gene"], design)
    tsv(refs_dir / "step_id_map.tsv",
        ["old_step_id", "new_step_id", "s_cerevisiae_gene", "s_pombe_gene", "human_gene", "status"],
        [[cat.FAMILY[st["id"]][0], st["id"], *cat.FAMILY[st["id"]][1:], "parked" if st.get("parked") else "active"]
         for st in pw["steps"]])
    live_files = {f"{st['id']}.faa" for st in pw["steps"] if not st.get("parked")}
    for d in (refs_dir, refs_dir / "decoys", refs_dir / "full_length"):   # remove FASTA files of renamed or removed steps
        for f in (d.glob("*.faa") if d.is_dir() else []):
            if f.name not in live_files:
                f.unlink()
    p = load_pathway(ypath)
    errs = validate(p)
    if errs:
        raise SystemExit(f"{pid}: validate errors: {errs}")
    md = unverified_report(Path("pathways") / f"{pid}.yaml" if Path("pathways").is_dir() else ypath)
    n_chk = sum(d[10] for d in design)
    md += (f"\n## UniProt-checked (machine rule), generated {TODAY}\n\n"
           f"`verified` (a person read the paper) is false for every reference and decoy of this pathway. "
           f"`uniprot_checked` (the machine rule of `curation_scripts/dna_repair/build.py`) is true for "
           f"{n_chk} of {sum(d[7] for d in design)} references and for {sum(x[11] == 'true' for x in dprov)} of {len(dprov)} decoy rows.\n\n"
           "References with uniprot_checked: false, and why:\n\n")
    md += ("| step | accession | gene | organism | level | reason |\n|---|---|---|---|---|---|\n" + "\n".join(extra) + "\n") if extra else "None.\n"
    probes = [d for d in design if d[8] == 0]
    single = [d for d in design if d[7] == 1]
    noexp = [d for d in design if d[9] == 0 and d[8] > 0]
    nodec = [d for d in design if d[11] == 0]
    md += "\n## Steps to look at first\n\n"
    md += "- Steps with no fungal reference (probe steps): " + (", ".join(d[0] for d in probes) or "none") + "\n"
    md += "- Single-reference steps: " + (", ".join(d[0] for d in single) or "none") + "\n"
    md += "- Steps with fungal references and none at level A or B: " + (", ".join(d[0] for d in noexp) or "none") + "\n"
    md += "- Steps with no decoy: " + (", ".join(d[0] for d in nodec) or "none") + "\n"
    md += "- Steps flagged 'family present' or poorly conserved (placement = family): " + (", ".join(d[0] for d in design if d[5] == "family") or "none") + "\n"
    md += ("\n## Limits of this file\n\n"
           "- `uniprot_checked: true` is a rule on the UniProt record (reviewed, experimental GO code, PMID exists). No abstract or paper was read for any reference or decoy, so no entry is `verified`.\n"
           "- The CURATOR NOTE text in the YAML is unverified general knowledge.\n"
           "- Decoys are chosen by family membership from the curator's knowledge and confirmed only by the shared Pfam ids in `decoys/provenance.tsv`. A decoy with no shared Pfam id is a distant decoy.\n"
           "- No sequence was aligned, no HMM was built, no search was run.\n")
    (refs_dir / "UNVERIFIED.md").write_text(md, encoding="utf-8")
    return summ


def main():
    global CACHE
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path, required=True)
    a = ap.parse_args()
    CACHE = a.cache
    CACHE.mkdir(parents=True, exist_ok=True)
    goset = {r.split("\t")[1] for r in (HERE / "go_descendants.tsv").read_text(encoding="utf-8").splitlines()[1:]}
    need: set[str] = set()
    for pid, pw in cat.PATHWAYS.items():
        build_pathway(pid, pw, goset, need, 1, {})
    titles = pubmed_titles(need)
    missing = sorted(need - set(titles))
    print(f"PMIDs checked in PubMed: {len(need)}; found: {len(titles)}; not found: {missing}")
    summ = []
    for pid, pw in cat.PATHWAYS.items():
        summ += build_pathway(pid, pw, goset, set(), 2, titles)
    with open(HERE / "summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["pathway", "step_id", "kind", "accession", "verified", "uniprot_checked", "reviewed", "fungal", "evidence_level"])
        w.writerows(summ)
    print(f"wrote {len(cat.PATHWAYS)} pathways, {len({(r[0], r[1]) for r in summ})} steps with proteins, "
          f"{sum(r[2] == 'ref' for r in summ)} reference rows ({sum(r[2] == 'ref' and r[5] == 'true' for r in summ)} uniprot_checked, "
          f"{sum(r[2] == 'ref' and r[4] == 'true' for r in summ)} verified), {sum(r[2] == 'decoy' for r in summ)} decoy rows "
          f"({sum(r[2] == 'decoy' and r[5] == 'true' for r in summ)} uniprot_checked)")


if __name__ == "__main__":
    main()
