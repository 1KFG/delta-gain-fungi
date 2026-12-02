"""extract with the protein file of the chunk manifest (the file the search read), owner decision 2026-11-27."""
import gzip
import importlib.util
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[1] / "bin"
spec = importlib.util.spec_from_file_location("s5m", BIN / "step5_place.py")
s5 = importlib.util.module_from_spec(spec)
sys.modules["s5m"] = s5
spec.loader.exec_module(s5)

COLS = ["protein_id", "hmm_name", "score", "evalue", "ali_from", "ali_to", "hmm_from", "hmm_to", "step_id"]


def _tsv(path, cols, rows):
    path.write_text("\t".join(cols) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))


def test_extract_reads_the_search_file_not_seqdb(tmp_path):
    seqdb = tmp_path / "seqdb"
    old = s5.protein_path(seqdb, "FAAAAAAA")           # stale seqdb copy: a different protein with the same id
    old.parent.mkdir(parents=True)
    old.write_bytes(gzip.compress(b">FAAAAAAA_1-T1\n" + b"W" * 40 + b"\n"))
    new = tmp_path / "ga" / "g1.proteins.fa.gz"
    new.parent.mkdir()
    new.write_bytes(gzip.compress(b">FAAAAAAA_1-T1 x\n" + b"A" * 30 + b"\n>FAAAAAAA_2-T1\n" + b"C" * 20 + b"\n"))
    alias_file = tmp_path / "ga" / "g2.proteins.fa.gz"   # re-annotated genome: ids carry the alias prefix
    alias_file.write_bytes(gzip.compress(b">FBBBBBBB_1-T1\n" + b"G" * 25 + b"\n"))
    man = tmp_path / "man.tsv"
    _tsv(man, ["chunk_id", "locustag", "proteins_path"], [[0, "FAAAAAAA", new], [0, "FNEW00000", alias_file]])
    ali = tmp_path / "al.tsv"
    _tsv(ali, ["locustag", "alias_prefix"], [["FNEW00000", "FBBBBBBB"]])
    cand = tmp_path / "cand.tsv"
    rows = [["FAAAAAAA_1-T1", "h", 50, "1e-9", 5, 25, 1, 20, "S"],      # fits
            ["FAAAAAAA_2-T1", "h", 50, "1e-9", 5, 50, 1, 20, "S"],      # hit end 50 > length 20
            ["FAAAAAAA_3-T1", "h", 50, "1e-9", 5, 10, 1, 5, "S"],       # id not in file
            ["FBBBBBBB_1-T1", "h", 50, "1e-9", 1, 25, 1, 20, "S"],      # alias genome
            ["FCCCCCCC_1-T1", "h", 50, "1e-9", 1, 10, 1, 9, "S"]]       # genome not in manifest
    _tsv(cand, COLS, rows)
    pm = s5.load_path_map(man, ali)
    r = s5.extract([cand], "S", seqdb, tmp_path / "o.faa", tmp_path / "c.tsv", tmp_path / "f.tsv", pad=0, workers=2, path_map=pm)
    assert r["domains_extracted"] == 2 and r["failures"] == 3
    seqs = dict(s5.read_fasta_text((tmp_path / "o.faa").read_text()))
    assert set(seqs["FAAAAAAA_1-T1"]) == {"A"} and len(seqs["FAAAAAAA_1-T1"]) == 21   # not the W of seqdb
    assert len(seqs["FBBBBBBB_1-T1"]) == 25
    fails = {x["protein_id"]: x["reason"] for x in s5.read_tsv(tmp_path / "f.tsv")}
    assert fails["FAAAAAAA_2-T1"].startswith("hit_end_exceeds_protein_length")
    assert fails["FAAAAAAA_3-T1"] == "id_not_in_protein_file"
    assert fails["FCCCCCCC_1-T1"] == "genome_not_in_manifest"
    assert r["failures_by_cause"] == {"hit_end_exceeds_protein_length": 1, "id_not_in_protein_file": 1, "genome_not_in_manifest": 1}
