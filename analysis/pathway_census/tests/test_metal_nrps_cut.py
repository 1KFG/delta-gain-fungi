"""The metal pathways: valid, no reference with verified: true, and the NRPS A-domain cut agrees with the full-length files."""
import csv
from pathlib import Path

import pytest

from pathway_census.defs import load_pathway, validate

ROOT = Path(__file__).resolve().parents[1]
IDS = ["siderophore_iron", "copper", "zinc", "manganese_nickel_cobalt", "heavy_metal_detox", "metallothionein"]
NRPS = ["nrps_ferrichrome_type", "nrps_fusarinine_type", "nrps_coprinoferrin_type"]


def fasta(path):
    out, name = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = ""
        elif name:
            out[name] += line.strip()
    return out


@pytest.mark.parametrize("pid", IDS)
def test_pathway_valid_and_no_verified_ref(pid):
    pw = load_pathway(ROOT / "pathways" / f"{pid}.yaml")
    assert validate(pw) == []
    assert not [r.accession for s in pw.steps for r in s.refs if r.verified]
    assert not [d.accession for s in pw.steps for d in s.decoys if d.verified]


def test_nrps_cut_matches_full_length():
    pw = load_pathway(ROOT / "pathways" / "siderophore_iron.yaml")
    prov = {(r["step_id"], r["accession"]): r["region"] for r in csv.DictReader(open(ROOT / "refs/siderophore_iron/provenance.tsv"), delimiter="\t")}
    for sid in NRPS:
        cut, full = fasta(ROOT / f"refs/siderophore_iron/{sid}.faa"), fasta(ROOT / f"refs/siderophore_iron/full_length/{sid}.faa")
        step = next(s for s in pw.steps if s.id == sid)
        assert set(cut) == set(full) == {r.accession for r in step.refs}
        for r in step.refs:
            a, b = map(int, prov[(sid, r.accession)].split("-"))
            assert cut[r.accession] == full[r.accession][a - 1:b]
            assert r.region == (1, len(cut[r.accession]))
            assert len(full[r.accession]) > len(cut[r.accession])


def test_a_domain_table_has_one_cut_domain_per_reference():
    rows = list(csv.DictReader(open(ROOT / "refs/metal_topic/nrps_a_domains.tsv"), delimiter="\t"))
    cuts = [r for r in rows if r["is_cut_domain"] == "true"]
    assert len({(r["step_id"], r["accession"]) for r in cuts}) == len(cuts) == 14
    assert all(r["a_domain_index"] == "1" for r in cuts)
