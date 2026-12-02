"""Extraction from the protein file the search used (proteins_path), not from seqdb (2026-11-27)."""
import gzip
import importlib.util
from pathlib import Path

_SPEC = importlib.util.spec_from_file_location("step5_place", Path(__file__).parents[1] / "bin" / "step5_place.py")
sp = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(sp)


def _write(path, recs):
    with gzip.open(path, "wt") as fh:
        for n, s in recs:
            fh.write(f">{n} desc\n{s}\n")


def _cands(path, rows):
    cols = ["protein_id", "hmm_name", "score", "evalue", "ali_from", "ali_to", "hmm_from", "hmm_to", "step_id"]
    path.write_text("# PROVISIONAL\n" + "\t".join(cols) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))


def test_map_alias_and_causes(tmp_path):
    f1, f2 = tmp_path / "a.fa.gz", tmp_path / "b.fa.gz"
    _write(f1, [("AAA_1", "M" * 100), ("AAA_2", "K" * 50)])
    _write(f2, [("NEW_1", "L" * 200)])
    sf = tmp_path / "searched.chunk00000.tsv"
    sf.write_text(f"# chunk=0\nlocustag\tproteins_path\tstatus\nAAA\t{f1}\tsearched\nOLD\t{f2}\tsearched\nGONE\t{tmp_path/'none.fa.gz'}\tsearched\n")
    al = tmp_path / "alias.tsv"
    al.write_text("locustag\talias_prefix\nOLD\tNEW\n")
    pm = sp.load_proteins_map([sf], al)
    assert pm["NEW"] == pm["OLD"] == str(f2)
    cand = tmp_path / "c.tsv"
    _cands(cand, [("AAA_1", "h", 100, 0, 10, 60, 1, 50, "s"),      # ok
                  ("AAA_2", "h", 90, 0, 10, 80, 1, 50, "s"),       # hit end 80 > length 50
                  ("AAA_9", "h", 80, 0, 1, 20, 1, 20, "s"),        # id not in file
                  ("NEW_1", "h", 70, 0, 5, 150, 1, 100, "s"),      # alias genome ok
                  ("GONE_1", "h", 60, 0, 1, 10, 1, 10, "s"),       # file missing
                  ("ZZZ_1", "h", 50, 0, 1, 10, 1, 10, "s")])       # prefix not listed
    r = sp.extract([cand], "s", tmp_path, tmp_path / "o.faa", tmp_path / "o.tsv", tmp_path / "f.tsv", workers=2, proteins_map=pm)
    assert r["domains_extracted"] == 2 and r["failures"] == 4
    causes = {l.split("\t")[0]: l.split("\t")[1].split(":")[0] for l in (tmp_path / "f.tsv").read_text().splitlines()[1:]}
    assert causes == {"AAA_2": "hit_end_beyond_protein_length", "AAA_9": "id_not_in_protein_file", "GONE_1": "protein_file_missing",
                      "ZZZ_1": "no_protein_file_listed_for_prefix"}
    fa = (tmp_path / "o.faa").read_text()
    assert ">AAA_1" in fa and ">NEW_1" in fa


def test_newer_than_falls_back_to_seqdb(tmp_path, monkeypatch):
    """A protein file rewritten after the search start is not the file the search read: use seqdb for that genome."""
    import os
    f1 = tmp_path / "a.fa.gz"
    _write(f1, [("AAA_1", "M" * 30)])                       # current file: 30 aa
    os.utime(f1, (2_000_000_000, 2_000_000_000))             # mtime far in the future
    sf = tmp_path / "searched.chunk00000.tsv"
    sf.write_text(f"locustag\tproteins_path\tstatus\nAAA\t{f1}\tsearched\n")
    pm = sp.load_proteins_map([sf])
    calls = []
    def fake_fetch_tag(seqdb, tag, ids):
        calls.append(tag)
        return {"AAA_1": "K" * 100}, ""
    monkeypatch.setattr(sp, "fetch_tag", fake_fetch_tag)
    cand = tmp_path / "c.tsv"
    _cands(cand, [("AAA_1", "h", 100, 0, 10, 60, 1, 50, "s")])   # hit end 60 > 30 (file) but <= 100 (seqdb)
    r0 = sp.extract([cand], "s", tmp_path, tmp_path / "o0.faa", tmp_path / "o0.tsv", tmp_path / "f0.tsv", workers=1, proteins_map=pm)
    assert r0["domains_extracted"] == 0 and r0["failures"] == 1 and calls == []
    r1 = sp.extract([cand], "s", tmp_path, tmp_path / "o1.faa", tmp_path / "o1.tsv", tmp_path / "f1.tsv", workers=1, proteins_map=pm,
                    newer_than=1_000_000_000)
    assert r1["domains_extracted"] == 1 and r1["failures"] == 0 and calls == ["AAA"]
    assert r1["genomes_seqdb_fallback"] == 1 and r1["rows_seqdb_fallback"] == 1
    assert ">AAA_1" in (tmp_path / "o1.faa").read_text() and (tmp_path / "o1.faa").read_text().count("K") == 80
    r2 = sp.extract([cand], "s", tmp_path, tmp_path / "o2.faa", tmp_path / "o2.tsv", tmp_path / "f2.tsv", workers=1, proteins_map=pm,
                    newer_than=2_100_000_000)               # file older than the search start: read the file
    assert r2["genomes_seqdb_fallback"] == 0 and r2["failures"] == 1
