"""The melanin route diagrams: every reaction id and node of the hand-specified graphs exists in the knowledge-base tables."""
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("fpr", ROOT / "reports/melanin/figures/bin/fig_pathway_routes.py")
fpr = importlib.util.module_from_spec(spec)
sys.modules["fpr"] = fpr
spec.loader.exec_module(fpr)


def test_specs_match_the_tables():
    for key, (nodes, edges, kb, title, name) in fpr.SPECS.items():
        ids, best = fpr.reaction_tiers(ROOT / kb)
        fpr.check(edges, nodes, ids)           # raises on an unknown reaction, node or step
        assert edges and all(isinstance(fpr.dot_text(nodes, edges, best, title), str) for _ in [0])


def test_edge_tier_is_the_best_tier():
    assert fpr.edge_tier(["a", "b"], {"a": "T3", "b": "T1b"}) == "T1b"
    assert fpr.edge_tier(["x"], {}) is None


def test_every_step_in_the_edges_has_a_census_label():
    steps = {s for _, (_, edges, *_rest) in fpr.SPECS.items() for _e in edges for s in _e[2]}
    assert steps <= set(fpr.CENSUS)
