import importlib.util
import sys
from pathlib import Path

import pandas as pd
import pytest

spec = importlib.util.spec_from_file_location("rmc", Path(__file__).resolve().parents[1] / "bin" / "ros_metal_calls.py")
rmc = importlib.util.module_from_spec(spec)
sys.modules["rmc"] = rmc
spec.loader.exec_module(rmc)


def test_current_labels_ignores_record_only():
    t = pd.DataFrame([
        {"step": "a", "tree": "t1", "rule_label": "target", "status": "RECORD ONLY (old)"},
        {"step": "a", "tree": "t2", "rule_label": "family present", "status": "carried forward (rebuilt)"},
    ])
    assert rmc.current_labels(t) == {"a": ("family present", "t2")}


def test_current_labels_two_current_rows_raise():
    t = pd.DataFrame([{"step": "a", "tree": "t1", "rule_label": "target", "status": "carried forward"},
                      {"step": "a", "tree": "t2", "rule_label": "target", "status": "carried forward"}])
    with pytest.raises(ValueError):
        rmc.current_labels(t)


def test_merge_sod_adds_only_new_rows(tmp_path):
    (tmp_path / "a.tsv").write_text("# PROVISIONAL\nprotein_id\tstep_id\tsupport\tlabel\tfusion_candidate\nP1_1\tsod_cuzn\t1.0\tassigned\tFalse\n")
    (tmp_path / "r.tsv").write_text("query\tour_clade\tour_lwr\nP1_1\ttarget\t0.9\nP2_1\ttarget\t0.8\nP3_1\tdecoy\t1.0\n")
    m, n_joint, n_rest = rmc.merge_sod(tmp_path / "a.tsv", tmp_path / "r.tsv")
    assert (n_joint, n_rest) == (1, 2)
    assert dict(zip(m["protein_id"], m["label"])) == {"P1_1": "assigned", "P2_1": "assigned", "P3_1": "unassigned"}


def test_class_table_hides_no_label_and_small_groups():
    rows = []
    for i in range(30):
        rows.append({"locustag": f"A{i}", "PHYLUM": "X", "SUBPHYLUM": "", "CLASS": "big", "searched": 1, "s": int(i < 15), "f__hit": 1})
    for i in range(5):
        rows.append({"locustag": f"B{i}", "PHYLUM": "X", "SUBPHYLUM": "", "CLASS": "small", "searched": 1, "s": 1, "f__hit": 1})
    for i in range(30):
        rows.append({"locustag": f"C{i}", "PHYLUM": "X", "SUBPHYLUM": "", "CLASS": "", "searched": 1, "s": 1, "f__hit": 1})
    rows.append({"locustag": "D0", "PHYLUM": "X", "SUBPHYLUM": "", "CLASS": "big", "searched": 0, "s": 0, "f__hit": 0})
    out, hidden = rmc.class_table(pd.DataFrame(rows), ["s"], ["f"], 25)
    assert [r["CLASS"] for r in out] == ["big"]
    assert out[0]["s_n"] == 15 and out[0]["s_pct"] == 50.0 and out[0]["n_searched"] == 30 and out[0]["n_no_protein_file"] == 1
    assert dict(hidden) == {"small": 5, "(no label)": 30}
