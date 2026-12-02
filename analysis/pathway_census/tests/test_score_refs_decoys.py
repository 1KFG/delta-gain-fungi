"""Tests for bin/score_refs_decoys.py: the own-reference decoy artefact (owner-approved fix, 2026-11-29)."""
import importlib.util
import sys
from pathlib import Path

import pandas as pd

BIN = Path(__file__).parents[1] / "bin"
sys.path.insert(0, str(BIN.parent))
SPEC = importlib.util.spec_from_file_location("score_refs_decoys", BIN / "score_refs_decoys.py")
srd = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(srd)


def meta_of(*rows):
    return {f"{k}|{s}|{i}|{a}": (k, s, a) for i, (k, s, a) in enumerate(rows)}


def test_own_reference_listed_as_decoy_of_other_step_is_not_a_decoy():
    meta = meta_of(("ref", "mlh2", "Q07980"), ("decoy", "mlh2", "P38920"), ("decoy", "mlh1", "Q07980"))
    sc = {"ref|mlh2|0|Q07980": 1661.9, "decoy|mlh2|1|P38920": 71.2, "decoy|mlh1|2|Q07980": 1661.9}
    max_dec, rows, n_dec, n_oth, n_skip = srd.floor_stats(sc, meta, "mlh1", set(), 10.0)
    assert max_dec == 1661.9  # for mlh1 the protein is a true decoy
    # for mlh2 the decoy record of Q07980 sits under another step id, but it is mlh2's own reference
    max_dec, rows, n_dec, n_oth, n_skip = srd.floor_stats(sc, meta, "mlh2", {"Q07980"}, 10.0)
    assert max_dec == 71.2
    assert n_skip == 1
    assert [r["accession"] for r in rows] == ["P38920"]


def test_own_accession_as_other_step_reference_is_skipped_too():
    meta = meta_of(("ref", "a", "X1"), ("ref", "b", "X1"), ("decoy", "a", "D1"))
    sc = {"ref|a|0|X1": 500.0, "ref|b|1|X1": 500.0, "decoy|a|2|D1": 30.0}
    max_dec, rows, n_dec, n_oth, n_skip = srd.floor_stats(sc, meta, "a", {"X1"}, 100.0)
    assert (max_dec, n_oth, n_skip, rows) == (30.0, 0, 1, [])


def test_duplicate_own_reference_record_does_not_enter_the_decoys():
    meta = {"ref|a|0|X1": ("ref", "a", "X1"), "ref|a|1|X1": ("ref", "a", "X1"), "decoy|a|2|D1": ("decoy", "a", "D1")}
    sc = {"ref|a|0|X1": 500.0, "ref|a|1|X1": 500.0, "decoy|a|2|D1": 30.0}
    assert srd.floor_stats(sc, meta, "a", {"X1"}, 100.0)[0] == 30.0


def test_no_own_accession_listed_gives_the_old_result():
    meta = meta_of(("ref", "a", "X1"), ("decoy", "a", "D1"), ("ref", "b", "Y1"))
    sc = {"ref|a|0|X1": 500.0, "decoy|a|1|D1": 30.0, "ref|b|2|Y1": 120.0}
    max_dec, rows, n_dec, n_oth, n_skip = srd.floor_stats(sc, meta, "a", {"X1"}, 100.0)
    assert (max_dec, n_dec, n_oth, n_skip) == (30.0, 0, 1, 0)


def test_cli_single_reference_floor_ignores_own_reference(tmp_path, monkeypatch):
    refs = tmp_path / "refs"
    (refs / "decoys").mkdir(parents=True)
    (refs / "mlh2.faa").write_text(">Q07980 MLH2\nAAAA\n")
    (refs / "mlh1.faa").write_text(">P38920 MLH1\nCCCC\n")
    (refs / "decoys" / "mlh2.faa").write_text(">Q07980 MLH2 again\nAAAA\n>P38920 MLH1\nCCCC\n")
    hmms = tmp_path / "hmm"
    hmms.mkdir()
    (hmms / "mlh2.hmm").write_text("x")
    (hmms / "mlh1.hmm").write_text("x")
    # fake search: every target that carries sequence AAAA scores 1000; CCCC scores 70
    def fake_search(hmm, tfa, dt, cpus):
        Path(dt).write_text(Path(tfa).read_text())

    def fake_parse(path):
        rows, name = [], None
        for ln in Path(path).read_text().splitlines():
            if ln.startswith(">"):
                name = ln[1:]
            else:
                rows.append((name, "q", 1000.0 if ln == "AAAA" else 70.0, 1e-5, 1, 4, 1, 4))
        return pd.DataFrame(rows, columns=["protein_id", "query", "score", "evalue", "hmm_from", "hmm_to",
                                           "ali_from", "ali_to"])
    monkeypatch.setattr(srd.hits, "search_step", fake_search)
    monkeypatch.setattr(srd.hits, "parse_domtbl", fake_parse)
    monkeypatch.setattr(sys, "argv", ["x", "--refs-dir", str(refs), "--hmm-dir", str(hmms),
                                      "--out-dir", str(tmp_path / "out")])
    assert srd.main() == 0
    t = pd.read_csv(tmp_path / "out" / "step_scores.tsv", sep="\t").set_index("step")
    # mlh2: the decoy table lists its own reference Q07980 (score 1000); the real decoy is P38920 (70)
    assert t.loc["mlh2", "max_decoy_score"] == 70.0
    assert t.loc["mlh2", "own_refs_listed_as_decoy"] == 1
    assert t.loc["mlh2", "n_decoys_at_or_above"] == 0
