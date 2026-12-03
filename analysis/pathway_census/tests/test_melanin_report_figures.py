"""Melanin report figures: image files exist, caption numbers run in order, and every figure mention in the text has a caption."""
import re
from pathlib import Path

R = Path(__file__).resolve().parents[1] / "reports/melanin"
TEXT = (R / "REPORT.md").read_text()


def test_every_linked_figure_file_exists():
    links = re.findall(r"\]\((figures/out/[^)\s]+)\)", TEXT)
    assert links
    missing = [l for l in links if not (R / l).exists()]
    assert not missing, missing


def test_caption_numbers_run_in_order_without_duplicates():
    caps = re.findall(r"^!\[Figure (\d+)([ab]?)[ .(]", TEXT, flags=re.M)
    nums = [int(n) for n, suffix in caps if suffix == ""]
    assert nums == list(range(1, len(nums) + 1)), caps
    assert all(int(n) in nums for n, s in caps if s)


def test_every_figure_mentioned_in_the_text_has_a_caption():
    caps = {f"{n}{s}" for n, s in re.findall(r"^!\[Figure (\d+)([ab]?)[ .(]", TEXT, flags=re.M)}
    body = re.sub(r"^!\[.*$", "", TEXT, flags=re.M)               # leave the image caption lines out
    mentioned = set(re.findall(r"[Ff]igures? (\d+[ab]?)", body))
    assert mentioned <= caps, mentioned - caps
