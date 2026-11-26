#!/usr/bin/env python3.12
"""Build the metal-topic pathway definitions from plan.py and the fetched UniProt records.

One-off build helper (not tested code). Needs network access to rest.uniprot.org and eutils.ncbi.nlm.nih.gov
unless the cache (analysis/pathway_census/.cache/metal_siderophore/, git-ignored) is full.
Run from this directory:  /usr/bin/python3.12 build.py

Writes, for each pathway of plan.PATHWAYS:
  pathways/<id>.yaml, refs/<id>/<step>.faa, refs/<id>/provenance.tsv,
  refs/<id>/decoys/<step>.faa, refs/<id>/decoys/provenance.tsv, refs/<id>/UNVERIFIED.md
and for the topic: refs/metal_topic/steps.tsv, considered_not_steps.tsv, nrps_domain_features.tsv,
counts_by_metal.tsv, counts_by_pathway.tsv.

Rules (applied by this script, never by hand):
- Every field of a row comes from the fetched record. The plan gives accession and expected gene name only.
- gene_name: the expected name must be a name of the record (gene name, synonym, ORF name or ordered locus
  name). A curator label is accepted only when the record has no name at all.
- pmid of a reference: a paper that the record cites with an experimental evidence code (ECO:0000269) on a
  CATALYTIC ACTIVITY, DISRUPTION PHENOTYPE or FUNCTION comment, in that order of preference; inside one
  comment type the lowest PMID. It must exist in PubMed (esummary returns a title). Else pmid is null.
- evidence_uniprot: assay (experimental code on a catalytic activity), mutant (experimental code on a
  disruption phenotype), function_exp (experimental code on the function text only), annotation_only.
  This is the evidence code of the record. No abstract was read to set it.
- uniprot_checked: true for a reference (the machine rule) when the entry is reviewed, the gene name is a name
  of the record, the evidence is not annotation_only, and the pmid exists in PubMed. No paper was read for it.
- uniprot_checked: true for a decoy when the entry is reviewed, the gene name rule holds, and the accession is
  not a reference of the same step. A decoy pmid is always null (no abstract was read for a decoy).
- verified: true only for the (step, accession) pairs of plan.READ_ABSTRACT: the abstract of the paper was read
  and supports the function of that protein in that organism, and the entry cites the paper. In this
  repository `verified` means that the paper was read (owner decision, 2026-11-26). Every decoy is false.
"""
import csv
import json
import os
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

import plan
from h import CACHE, ROOT, cached, pubmed_titles, uniprot

TOPIC = ROOT / "refs" / "metal_topic"
EXP = "ECO:0000269"
PROV = ["step_id", "accession", "species", "gene_name", "region", "pmid", "source_database", "retrieved_on", "verified",
        "uniprot_checked", "reviewed", "evidence_uniprot", "protein_name", "length", "pfam", "go_terms", "taxon_group"]
DPROV = ["step_id", "accession", "species", "gene_name", "pmid", "reason", "source_database", "retrieved_on", "verified", "uniprot_checked"]


def names_of(j):
    out = []
    for g in j.get("genes") or []:
        if "geneName" in g:
            out.append(g["geneName"]["value"])
        for k in ("synonyms", "orfNames", "orderedLocusNames"):
            out += [x["value"] for x in g.get(k, [])]
    return out


def pmids_exp(texts_or_reaction):
    return sorted({e["id"] for e in texts_or_reaction.get("evidences", [])
                   if e.get("evidenceCode") == EXP and e.get("source") == "PubMed"}, key=int)


def evidence(j):
    """(level, pmid or None) from the evidence codes of the record."""
    cat, dis, fun = [], [], []
    for c in j.get("comments", []):
        if c["commentType"] == "CATALYTIC ACTIVITY":
            cat += pmids_exp(c["reaction"])
        elif c["commentType"] == "DISRUPTION PHENOTYPE":
            for t in c.get("texts", []):
                dis += pmids_exp(t)
        elif c["commentType"] == "FUNCTION":
            for t in c.get("texts", []):
                fun += pmids_exp(t)
    for level, lst in (("assay", cat), ("mutant", dis), ("function_exp", fun)):
        if lst:
            return level, sorted(set(lst), key=int)[0]
    return "annotation_only", None


def record(acc, expected):
    j = uniprot(acc)
    assert j["primaryAccession"] == acc, (acc, j["primaryAccession"])
    fasta = cached(f"{acc}.fasta", f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", accept="text/plain")
    hdr, body = fasta.split("\n", 1)
    seq = body.replace("\n", "")
    assert len(seq) == j["sequence"]["length"] and seq == j["sequence"]["value"], acc
    org = j["organism"]["scientificName"]
    assert f"OS={org}" in hdr, (acc, org)
    names = names_of(j)
    if names:
        if expected not in names:
            sys.exit(f"{acc}: expected gene name {expected!r} is not a name of the record: {names}")
        label = False
    else:
        if not expected.startswith(acc + "_"):
            sys.exit(f"{acc}: the record has no gene name; use a curator label that starts with {acc}_")
        label = True
    d = j["proteinDescription"]
    pn = (d.get("recommendedName") or (d.get("submissionNames") or [{}])[0]).get("fullName", {}).get("value", "")
    ecs = [e["value"] for e in (d.get("recommendedName") or {}).get("ecNumbers", [])]
    x = j.get("uniProtKBCrossReferences", [])
    pfam = sorted({r["id"] for r in x if r["database"] == "Pfam"})
    go = sorted({r["id"] for r in x if r["database"] == "GO"})
    lin = j["organism"].get("lineage", [])
    group = "Fungi" if "Fungi" in lin else (lin[0] if lin else "")
    level, pmid = evidence(j)
    a = j["entryAudit"]
    reviewed = j["entryType"].startswith("UniProtKB reviewed")
    src = ("UniProtKB/Swiss-Prot" if reviewed else "UniProtKB/TrEMBL") + f" (entry v{a['entryVersion']}, sequence v{a['sequenceVersion']})"
    got = date.fromtimestamp(os.path.getmtime(CACHE / f"{acc}.json")).isoformat()
    cited = {c["id"] for ref in j.get("references", []) for c in ref["citation"].get("citationCrossReferences", [])
             if c["database"] == "PubMed"}
    return dict(cited=cited, acc=acc, species=org, gene=expected, label=label, names=names, pn=pn, ecs=ecs, pfam=pfam, go=go, group=group,
                level=level, pmid=pmid, reviewed=reviewed, src=src, got=got, seq=seq, hdr=hdr, length=len(seq), j=j)


def load_a_domain_cuts():
    """{(step, accession): (cut_from, cut_to)} from refs/metal_topic/nrps_a_domains.tsv (nrps_a_domains.py), first A domain."""
    p = TOPIC / "nrps_a_domains.tsv"
    if not p.exists():
        return {}
    return {(r["step_id"], r["accession"]): (int(r["cut_from"]), int(r["cut_to"]))
            for r in csv.DictReader(open(p), delimiter="\t") if r["is_cut_domain"] == "true"}


def fa(r):
    s = r["seq"]
    return f">{r['acc']} {r['hdr'][1:]}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n"


def q(s):
    return json.dumps(s, ensure_ascii=False)


def main():
    recs, all_pmids = {}, set()
    for pw in plan.PATHWAYS:
        for st in pw["steps"]:
            for acc, gene in st["refs"]:
                recs[(acc, gene)] = record(acc, gene)
            for acc, gene, _ in st["decoys"]:
                recs[(acc, gene)] = record(acc, gene)
    all_pmids = {r["pmid"] for r in recs.values() if r["pmid"]} | set(plan.READ_ABSTRACT.values())
    titles = pubmed_titles(all_pmids)
    missing = sorted(all_pmids - set(titles))
    if missing:
        print("PMIDs cited by UniProt and not returned by PubMed esummary:", missing)
    TOPIC.mkdir(parents=True, exist_ok=True)
    step_rows, nrps_rows = [], []
    cuts = load_a_domain_cuts()
    today = date.today().isoformat()
    for pw in plan.PATHWAYS:
        pid = pw["id"]
        rdir = ROOT / "refs" / pid
        (rdir / "decoys").mkdir(parents=True, exist_ok=True)
        aside = pw.get("set_aside", [])
        scan = {x for g in aside for x in g["steps"]}
        group_of = {x: g for g in aside for x in g["steps"]}
        for old in list(rdir.glob("*.faa")) + list((rdir / "decoys").glob("*.faa")):
            old.unlink()
        for g in aside:
            gdir = rdir / g["folder"]
            (gdir / "decoys").mkdir(parents=True, exist_ok=True)
            for old in list(gdir.glob("*.faa")) + list((gdir / "decoys").glob("*.faa")):
                old.unlink()
            g["rows"] = []
        route_of = {}
        for rid, _, sids, _ in pw["routes"]:
            for s in sids:
                route_of.setdefault(s, rid)
        prov, dprov, unv = [], [], []
        y = [f"# {pw['title']} (metal topic, candidate gene set, {today}).",
             "#",
             "# Status: DRAFT for the owner's review gate. Pathway-level verified: false.",
             "# Do not build HMMs and do not run a census against this file before the owner has reviewed the step list.",
             "#",
             "# Written by curation_scripts/metal_siderophore/build.py from plan.py and the fetched UniProt records.",
             "# Do not edit by hand: change plan.py and run build.py again.",
             f"# Reference checks: refs/{pid}/provenance.tsv, refs/{pid}/decoys/provenance.tsv, refs/{pid}/UNVERIFIED.md.",
             "# Review packet: docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md.",
             "#",
             "# Two flags, two meanings:",
             "# - uniprot_checked: true is a MACHINE RULE. For a ref: (1) the UniProt entry was fetched and is reviewed, (2) the",
             "#   gene name is a name of the entry, (3) the entry carries an experimental evidence code (ECO:0000269) on its",
             "#   catalytic activity, disruption phenotype or function text, and (4) the PMID of that evidence exists in PubMed.",
             "#   For a decoy: the reviewed entry was fetched, the gene name is a name of the entry, and the accession is not a",
             "#   reference of the same step. No paper was read for this flag.",
             "# - verified: true means that the paper of the reference was read (here: the abstract, by the curation agent on",
             "#   2026-11-26; it names the protein and the organism and states an assay or a mutant phenotype, and the entry",
             "#   cites it). Every other reference and every decoy has verified: false. A decoy pmid is always null.",
             "#",
             "# Field notes:",
             "# - Routes are modules (functional groups), not always chains (accepted by the owner, 2026-11-26). Only some are",
             "#   reaction chains; each route note says which. A route whose steps are all parked is not written.",
             "# - Parked and set-aside entries are not in this file (owner decisions, 2026-11-26): see the README.md of each",
             f"#   folder: {', '.join('refs/' + pid + '/' + g['folder'] + '/' for g in aside) or 'none for this pathway'}.",
             "# - species: the organism name of the UniProt entry, copied exactly (Ustilago maydis is 'Mycosarcoma maydis',",
             "#   Fusarium graminearum is 'Gibberella zeae', Histoplasma capsulatum is 'Ajellomyces capsulatus').",
             "# - gene_name: a name of the UniProt entry (gene name, synonym, ORF name or ordered locus name). A name of the",
             "#   form <accession>_<role>_<species code> is a curator label for an entry without any name. A gene name is",
             "#   valid only together with species.",
             "# - domains_any: Pfam ids present in every reference of the step (if none is shared: in any reference).",
             "# - reactions: empty. No kb tables (compounds, reactions, quotes) exist for this topic.",
             "# - copy_expect, optional, role and every rule in a lineage_note are PROPOSED. No census data exists.",
             "#   Every step is optional: absence of a metal system is not a defect of a genome.",
             "# - lineage_note holds, in this order: evidence, cut rule, tree placement, risks, gene names.",
             f"id: {pid}", "verified: false", "routes:"]
        for rid, rname, sids, rnote in pw["routes"]:
            sids = [x for x in sids if x not in scan]
            if not sids:  # every step of the route is set aside: the route is not written
                continue
            y += [f"  - id: {rid}", f"    name: {q(rname)}", f"    step_ids: [{', '.join(sids)}]", f"    note: {q(rnote)}"]
        y.append("steps:")
        for st in pw["steps"]:
            sid = st["id"]
            refs = [recs[(a, g)] for a, g in st["refs"]]
            if sid in scan:  # not a census step: FASTA and provenance only, in the set-aside folder
                g = group_of[sid]
                gdir = rdir / g["folder"]
                (gdir / f"{sid}.faa").write_text("".join(fa(r) for r in refs))
                sdec = [(recs[(a, gn)], why) for a, gn, why in st["decoys"]]
                if sdec:
                    (gdir / "decoys" / f"{sid}.faa").write_text("".join(fa(d) for d, _ in sdec))
                for kind, r, why in [("reference", r, "") for r in refs] + [("decoy", d, why) for d, why in sdec]:
                    pm = r["pmid"] if (kind == "reference" and r["pmid"] in titles) else None
                    uc = bool(r["reviewed"] and (kind == "decoy" or (r["level"] != "annotation_only" and pm)))
                    g["rows"].append(dict(step_id=sid, step_name=st["name"], metals=";".join(st["metals"]), kind=kind, accession=r["acc"],
                                          species=r["species"], gene_name=r["gene"], pmid=pm or "", source_database=r["src"],
                                          retrieved_on=r["got"], verified="false", uniprot_checked=str(uc).lower(),
                                          evidence_uniprot=r["level"] if kind == "reference" else "", length=r["length"],
                                          pfam=";".join(r["pfam"]), taxon_group=r["group"], decoy_reason=why, note=st["note"], risk=st["risk"]))
                continue
            decs = [(recs[(a, g)], why) for a, g, why in st["decoys"]]
            assert not {r["acc"] for r in refs} & {d["acc"] for d, _ in decs}, sid
            assert sid in route_of, sid
            shared = set.intersection(*[set(r["pfam"]) for r in refs if r["pfam"]]) if any(r["pfam"] for r in refs) else set()
            doms = sorted(shared) or sorted({p for r in refs for p in r["pfam"]})
            ecs = Counter(e for r in refs for e in r["ecs"])
            ec = ecs.most_common(1)[0][0] if ecs else None
            cutof = {r["acc"]: cuts[(sid, r["acc"])] for r in refs if (sid, r["acc"]) in cuts}
            assert not cutof or len(cutof) == len(refs), (sid, "A-domain cut for some references only")
            if cutof:  # NRPS step: the step FASTA holds the first A domain, the full sequences go to full_length/
                (rdir / "full_length").mkdir(exist_ok=True)
                (rdir / "full_length" / f"{sid}.faa").write_text("".join(fa(r) for r in refs))
                refs_fa = [dict(r, seq=r["seq"][cutof[r["acc"]][0] - 1:cutof[r["acc"]][1]],
                                hdr=f">region={cutof[r['acc']][0]}-{cutof[r['acc']][1]} " + r["hdr"][1:])
                           for r in refs]
            else:
                refs_fa = refs
            (rdir / f"{sid}.faa").write_text("".join(fa(r) for r in refs_fa))
            if decs:
                (rdir / "decoys" / f"{sid}.faa").write_text("".join(fa(d) for d, _ in decs))
            y += [f"  - id: {sid}", f"    name: {q(st['name'])}", f"    ec: {q(ec) if ec else 'null'}", f"    route: {route_of[sid]}", "    refs:"]
            nver = nuc = 0
            lv = Counter()
            for r in refs:
                pm = r["pmid"] if r["pmid"] in titles else None
                ok = bool(r["reviewed"] and not r["label"] and r["level"] != "annotation_only" and pm)
                # a curator label is allowed for a reviewed entry without any name; it does not block verification
                if r["label"] and r["reviewed"] and r["level"] != "annotation_only" and pm:
                    ok = True
                nuc += ok
                read = plan.READ_ABSTRACT.get((sid, r["acc"]))
                if read:
                    assert ok and read in r["cited"] and read in titles, (sid, r["acc"], read)
                    pm = read
                nver += bool(read)
                lv[r["level"]] += 1
                if not ok:
                    why = ("unreviewed entry" if not r["reviewed"] else
                           "no experimental evidence code on function, catalytic activity or disruption phenotype (annotation only)" if r["level"] == "annotation_only"
                           else "the PMID of the evidence was not returned by PubMed")
                    unv.append((sid, r, why))
                cr = cutof.get(r["acc"])
                if cr:
                    y.append(f"      # region 1-{cr[1] - cr[0] + 1} is the whole cut record; positions on the full protein: {cr[0]}-{cr[1]} (first A domain, PF00501, +/-20)")
                y += [f"      - accession: {r['acc']}", f"        species: {q(r['species'])}", f"        gene_name: {q(r['gene'])}"]
                if cr:
                    y.append(f"        region: [1, {cr[1] - cr[0] + 1}]")
                y += [f"        pmid: {q(pm) if pm else 'null'}", f"        verified: {'true' if read else 'false'}",
                      f"        uniprot_checked: {'true' if ok else 'false'}"]
                prov.append(dict(step_id=sid, accession=r["acc"], species=r["species"], gene_name=r["gene"], region=f"{cr[0]}-{cr[1]}" if cr else "", pmid=pm or "",
                                 source_database=r["src"] + ("; PubMed (abstract read; PMID cited by the entry)" if read else
                                                             "; PubMed esummary (PMID cited by the entry with ECO:0000269)" if pm else ""),
                                 retrieved_on=r["got"], verified=str(bool(read)).lower(), uniprot_checked=str(ok).lower(), reviewed=str(r["reviewed"]).lower(),
                                 evidence_uniprot=r["level"], protein_name=r["pn"], length=r["length"], pfam=";".join(r["pfam"]),
                                 go_terms=";".join(r["go"]), taxon_group=r["group"]))
                if sid.startswith("nrps_") or sid == "entf_nrps":
                    for f in r["j"].get("features", []):
                        if f["type"] in ("Region", "Domain") and any(w in f.get("description", "") for w in ("Adenylation", "Condensation", "Carrier")):
                            nrps_rows.append((pid, sid, r["acc"], r["gene"], r["length"], f["type"], f["location"]["start"]["value"],
                                              f["location"]["end"]["value"], f.get("description", "")))
            if decs:
                y.append("    decoys:")
            for d, why in decs:
                ok = bool(d["reviewed"])
                y += [f"      - accession: {d['acc']}", f"        species: {q(d['species'])}", f"        gene_name: {q(d['gene'])}",
                      "        pmid: null", "        verified: false", f"        uniprot_checked: {'true' if ok else 'false'}"]
                reason = (f"Not the step function. {why}. UniProt entry: {d['pn']}" + (f" (EC {', '.join(d['ecs'])})" if d["ecs"] else "")
                          + f"; Pfam in the record: {', '.join(d['pfam']) or 'none'}; annotation only: no abstract was read for this entry"
                          + ("; curator label, the record has no gene name" if d["label"] else ""))
                dprov.append(dict(step_id=sid, accession=d["acc"], species=d["species"], gene_name=d["gene"], pmid="", reason=reason,
                                  source_database=d["src"], retrieved_on=d["got"], verified="false", uniprot_checked=str(ok).lower()))
            fungal = sum(r["group"] == "Fungi" for r in refs)
            names = "; ".join(f"{r['gene']} ({r['species'].split(' (')[0]})" for r in refs)
            ev = ", ".join(f"{n} {k}" for k, n in sorted(lv.items()))
            note = (f"{st['note']} Evidence (UniProt evidence codes of the {len(refs)} references; no abstract read unless a PMID is named here): {ev}; "
                    f"{fungal} of {len(refs)} references are fungal. Cut: {st['cut']}. Tree placement needed: {st['placement']}. "
                    f"Risks: {st['risk']} Gene names: {names}. {plan.R}")
            y += [f"    domains_any: [{', '.join(doms)}]", f"    copy_expect: {st['copy']}", f"    role: {st['role']}", "    fused_with: []",
                  "    optional: true", "    reactions: []", f"    lineage_note: {q(note)}", ""]
            step_rows.append(dict(pathway=pid, step_id=sid, route=route_of[sid], metals=";".join(st["metals"]), n_refs=len(refs),
                                  n_refs_fungal=fungal, n_refs_uniprot_checked=nuc, n_refs_not_uniprot_checked=len(refs) - nuc,
                                  n_refs_verified=nver, n_decoys=len(decs),
                                  n_decoys_uniprot_checked=sum(d["reviewed"] for d, _ in decs), n_decoys_verified=0, n_assay=lv["assay"], n_mutant=lv["mutant"],
                                  n_function_exp=lv["function_exp"], n_annotation_only=lv["annotation_only"], copy_expect=st["copy"],
                                  role=st["role"], placement=st["placement"], domains_any=";".join(doms),
                                  ref_length_min=min(r["length"] for r in refs), ref_length_max=max(r["length"] for r in refs),
                                  cut=st["cut"], risk=st["risk"]))
        (ROOT / "pathways" / f"{pid}.yaml").write_text("\n".join(y).rstrip("\n") + "\n")
        for path, cols, rows in ((rdir / "provenance.tsv", PROV, prov), (rdir / "decoys" / "provenance.tsv", DPROV, dprov)):
            with open(path, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
        for g in aside:
            gdir, rows = rdir / g["folder"], g["rows"]
            if not any((gdir / "decoys").iterdir()):
                (gdir / "decoys").rmdir()
            with open(gdir / "provenance.tsv", "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
            nr = [r for r in rows if r["kind"] == "reference"]
            nd = [r for r in rows if r["kind"] == "decoy"]
            (gdir / "README.md").write_text("\n".join(
                [f"# {g['title']} (`{pid}`)", "",
                 f"Written by `curation_scripts/metal_siderophore/build.py` on {today} from `plan.py`. Do not edit by hand.", "",
                 f"The {len(g['steps'])} entries here are **not** steps of `pathways/{pid}.yaml`. No census tool reads this folder.", ""]
                + g["readme"]
                + ["", f"Content: one FASTA file per entry, `decoys/` where decoys were curated, and `provenance.tsv` "
                       f"({len(nr)} references and {len(nd)} decoys for {len(g['steps'])} entries).",
                   f"`uniprot_checked` (machine rule of the build script, no paper read) is true for {sum(r['uniprot_checked'] == 'true' for r in nr)} of {len(nr)} references"
                   + (f" and {sum(r['uniprot_checked'] == 'true' for r in nd)} of {len(nd)} decoys" if nd else "")
                   + "; `verified` (paper read) is false for all.", "",
                   "| Entry | Kind | Accession | Organism | Gene | Length |", "|---|---|---|---|---|---|"]
                + [f"| `{r['step_id']}` | {r['kind']} | {r['accession']} | {r['species'].split(' (')[0]} | {r['gene_name']} | {r['length']} |" for r in rows]) + "\n")
            print(pid, g["folder"], "entries", len(g["steps"]), "refs", len(nr), "decoys", len(nd))
        # UNVERIFIED.md: the tool listing plus the reasons found by this script
        listing = subprocess.run([sys.executable, str(ROOT / "bin" / "list_unverified_refs.py"), f"pathways/{pid}.yaml"],
                                 cwd=ROOT, check=True, capture_output=True, text=True).stdout
        extra = ["", f"## References with uniprot_checked: false (machine rule not met; written by build.py, {today})", ""]
        extra += [f"- **{r['acc']}** ({sid}; {r['gene']}, {r['species']}): {why}." for sid, r, why in unv] or ["None."]
        extra += ["", "## Decoys with uniprot_checked: false", ""]
        extra += [f"- **{d['accession']}** ({d['step_id']}): unreviewed entry." for d in dprov if d["uniprot_checked"] == "false"] or ["None."]
        nu = sum(p["uniprot_checked"] == "true" for p in prov)
        hv = [p for p in prov if p["verified"] == "true"]
        extra += ["", "## The two flags", "",
                  f"- `uniprot_checked: true` (machine rule, no paper read): {nu} of {len(prov)} references; "
                  f"{sum(d['uniprot_checked'] == 'true' for d in dprov)} of {len(dprov)} decoys.",
                  f"- `verified: true` (abstract read by the curation agent, 2026-11-26): {len(hv)} of {len(prov)} references; 0 decoys."]
        extra += [f"  - {p['accession']} ({p['step_id']}; {p['gene_name']}, {p['species']}), PMID {p['pmid']}." for p in hv]
        extra += ["- The listing at the top of this file counts `verified` only, so it lists nearly every reference. That is the intended reading: a person has not read the papers."]
        extra += ["", "## Not verified for every row of this pathway", "",
                  "- No abstract was read to set a `uniprot_checked` flag. It rests on the evidence codes of the UniProt record and on the existence of the PMID in PubMed.",
                  "- No quote, reaction or compound table exists (`kb/` has no folder for this pathway).",
                  "- `copy_expect`, `role`, the cut rule and the placement rule of each step are PROPOSED. Step HMMs and step 2 scores were made 2026-11-26 (results/, git-ignored); no genome search was run.",
                  "- The open decisions are in `docs/superpowers/notes/2026-11-26-metal-siderophore-candidate-set.md`.", ""]
        (rdir / "UNVERIFIED.md").write_text(listing + "\n".join(extra))
        print(pid, "steps", len(pw["steps"]) - len(scan), "refs", len(prov), "decoys", len(dprov))

    def write(name, cols, rows):
        with open(TOPIC / name, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(cols)
            w.writerows(rows)

    cols = list(step_rows[0])
    write("steps.tsv", cols, [[r[c] for c in cols] for r in step_rows])
    write("nrps_domain_features.tsv", ["pathway", "step_id", "accession", "gene_name", "length", "feature_type", "start", "end", "description"], nrps_rows)
    cons = []
    for acc, name, metal, why in plan.CONSIDERED:
        if acc != "-":
            j = uniprot(acc)
            cons.append((acc, name, metal, j["organism"]["scientificName"], str(j["entryType"].startswith("UniProtKB reviewed")).lower(),
                         j["sequence"]["length"], why))
        else:
            cons.append(("", name, metal, "", "", "", why))
    write("considered_not_steps.tsv", ["accession", "name", "metal", "species", "reviewed", "length", "reason_not_a_step"], cons)
    # counts per pathway and per metal (a step with two metals counts once for each metal)
    num = ["n_refs", "n_refs_fungal", "n_refs_uniprot_checked", "n_refs_not_uniprot_checked", "n_refs_verified", "n_decoys",
           "n_decoys_uniprot_checked", "n_decoys_verified"]
    byp, bym = defaultdict(Counter), defaultdict(Counter)
    for r in step_rows:
        for key, tab in [(r["pathway"], byp)] + [(m, bym) for m in r["metals"].split(";")]:
            tab[key]["n_steps"] += 1
            for c in num:
                tab[key][c] += r[c]
    write("counts_by_pathway.tsv", ["pathway", "n_steps"] + num, [[k, v["n_steps"]] + [v[c] for c in num] for k, v in byp.items()])
    write("counts_by_metal.tsv", ["metal", "n_steps"] + num, [[k, v["n_steps"]] + [v[c] for c in num] for k, v in sorted(bym.items())])


if __name__ == "__main__":
    main()
