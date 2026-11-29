import importlib.util
from pathlib import Path

import pandas as pd

spec = importlib.util.spec_from_file_location("gec", Path(__file__).resolve().parents[1] / "bin" / "gainloss_events_by_clade.py")
gec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gec)


def test_by_clade_splits_tip_and_internal():
    # 3 tips (child ids 1..3), internal edge child 5 with parent 4+
    e = pd.DataFrame({"edge": [1, 2, 3, 4], "parent": [4, 4, 5, 5], "child": [1, 2, 3, 4],
                      "n_tips": [1, 1, 1, 2], "top_label": ["A", "A", None, "A"], "top_frac": [1, 1, 1, 0.5],
                      "s_event": ["loss", "loss", "loss", "gain"]})
    out = gec.by_clade(e)
    d = {(r.event, r.edge_kind, r.label): r.n_edges for r in out.itertuples()}
    assert d == {("loss", "tip", "A"): 2, ("loss", "tip", "(no label)"): 1, ("gain", "internal", "A"): 1}
