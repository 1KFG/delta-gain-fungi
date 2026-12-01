"""Test for scripts/hooks/check_large_text.sh (warn only, always exit 0)."""
import shutil
import subprocess
from pathlib import Path

import pytest

HOOKS = Path(__file__).parents[3] / "scripts" / "hooks"


def git(cwd, *a):
    return subprocess.run(["git", *a], cwd=cwd, capture_output=True, text=True, check=True)


@pytest.mark.skipif(not (HOOKS / "check_large_text.sh").exists(), reason="hook script not found")
def test_hook_lists_large_uncompressed_text_and_exits_zero(tmp_path):
    git(tmp_path, "init", "-q", ".")
    for name, n in [("big one.tsv", 6_000_000), ("big.fa", 6_000_000), ("big.tsv.gz", 6_000_000),
                    ("big.zst", 6_000_000), ("big.bin", 6_000_000), ("small.txt", 100)]:
        (tmp_path / name).write_bytes(b"a" * n)
    git(tmp_path, "add", ".")
    r = subprocess.run(["bash", str(HOOKS / "check_large_text.sh")], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0
    assert "big one.tsv" in r.stderr and "big.fa" in r.stderr
    assert "big.tsv.gz" not in r.stderr and "big.zst" not in r.stderr
    assert "big.bin" not in r.stderr and "small.txt" not in r.stderr
    assert "zstd" in r.stderr


@pytest.mark.skipif(not (HOOKS / "check_large_text.sh").exists(), reason="hook script not found")
def test_hook_is_silent_when_nothing_is_large(tmp_path):
    git(tmp_path, "init", "-q", ".")
    (tmp_path / "a.tsv").write_text("x\n")
    git(tmp_path, "add", ".")
    r = subprocess.run(["bash", str(HOOKS / "check_large_text.sh")], cwd=tmp_path, capture_output=True, text=True)
    assert (r.returncode, r.stderr) == (0, "")
