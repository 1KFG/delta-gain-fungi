"""Tests for bin/pfam_domain_count.py."""
import importlib.util
import shutil
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location("pdc", Path(__file__).parents[1] / "bin" / "pfam_domain_count.py")
pdc = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pdc)

HMM = ("HMMER3/f\nNAME  A\nACC   PF00001.5\nLENG 1\n//\n"
       "HMMER3/f\nNAME  B\nACC   PF00002.7\nLENG 1\n//\n"
       "HMMER3/f\nNAME  C\nACC   PF00003.1\nLENG 1\n//\n")


def test_extract_models_matches_accession_without_version(tmp_path):
    f = tmp_path / "p.hmm"
    f.write_text(HMM)
    text, found = pdc.extract_models(f, ["PF00001", "PF00003", "PF99999"])
    assert found == {"PF00001", "PF00003"}
    assert "NAME  A" in text and "NAME  C" in text and "NAME  B" not in text
    assert text.count("//") == 2


def test_merge_regions_counts_overlap_once():
    assert pdc.merge_regions([]) == 0
    assert pdc.merge_regions([(1, 100), (10, 90), (120, 200)]) == 2
    assert pdc.merge_regions([(1, 50), (50, 80)]) == 1


def test_summarise_counts_models_and_best_domain_and_keeps_zero_proteins():
    d = [dict(protein="p1", model="GST_N", score=50.0, env_from=1, env_to=80),
         dict(protein="p1", model="GST_N_2", score=30.0, env_from=5, env_to=70),
         dict(protein="p1", model="GST_C", score=40.0, env_from=100, env_to=200),
         dict(protein="p1", model="GST_C", score=60.0, env_from=300, env_to=400)]
    pp, pm = pdc.summarise(d, ["p1", "p2"])
    assert pp[0]["n_domain_hits"] == 4 and pp[0]["n_regions"] == 3 and pp[0]["n_models"] == 3
    assert pp[0]["best_by_model"] == "GST_C:60.0;GST_N:50.0;GST_N_2:30.0"
    assert pp[1] == dict(protein="p2", n_domain_hits=0, n_regions=0, n_models=0, best_by_model="")
    best_c = [r for r in pm if r["model"] == "GST_C"][0]
    assert (best_c["n_hits"], best_c["best_score"], best_c["ali_from"]) == (2, 60.0, 300)


def test_read_fasta_plain_and_gz(tmp_path):
    import gzip
    (tmp_path / "a.faa").write_text(">s1 d\nAA\nCC\n>s2\nG\n")
    with gzip.open(tmp_path / "b.faa.gz", "wt") as fh:
        fh.write(">s3\nTT\n")
    assert list(pdc.read_fasta(tmp_path / "a.faa")) == [("s1", "AACC"), ("s2", "G")]
    assert list(pdc.read_fasta(tmp_path / "b.faa.gz")) == [("s3", "TT")]


def test_default_models_are_the_six_gst_models():
    assert pdc.GST_MODELS == ["PF02798", "PF00043", "PF13409", "PF13410", "PF13417", "PF14497"]


def test_main_on_real_pfam_finds_a_gst_and_not_a_random_protein(tmp_path):
    pfam = Path(pdc.DEFAULT_PFAM)
    if not (shutil.which("hmmsearch") or hits_has_module()) or not pfam.exists():
        pytest.skip("hmmer or the offline Pfam copy is not available")
    ref = Path(__file__).parents[1] / "refs" / "antioxidant_ros" / "gst_family.faa"
    fa = tmp_path / "t.faa"
    rec = list(pdc.read_fasta(ref))[0]
    fa.write_text(f">gst\n{rec[1]}\n>poly\n{'A' * 200}\n")
    out, outm = tmp_path / "o.tsv", tmp_path / "m.tsv"
    assert pdc.main(["--fasta", str(fa), "--out", str(out), "--out-models", str(outm)]) == 0
    rows = {r.split("\t")[0]: r.split("\t") for r in out.read_text().splitlines()[1:]}
    assert int(rows["gst"][1]) >= 2 and int(rows["poly"][1]) == 0


def hits_has_module():
    return pdc.hits.tool_available("hmmsearch")
