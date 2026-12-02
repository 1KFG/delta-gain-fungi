#!/usr/bin/env python3
"""Apply old/new report text pairs to one REPORT.md in one pass.

Usage (use /usr/bin/python3.12):
  apply_report_text.py --pairs X.pairs.json --target REPORT.md [--write] [--full-diff]

Default is a dry run: no file is written. The script
  1. checks that every "apply" old text occurs exactly once in the target, and every "skip" old text
     occurs exactly once (skip pairs are asserted but not replaced); "optional" pairs are applied only
     if the old text occurs once, and are reported as absent if it occurs zero times (more than once is an error);
  2. checks that no two replaced spans overlap;
  3. applies all replacements in one pass on the text in memory;
  4. prints the number of replacements and a unified diff summary;
  5. checks the stale phrases of the pairs file against the new text (exit code 3 if any phrase is over its allowed count);
  6. only with --write: writes a backup copy next to the target (<name>.bak-<time>) and then the new file.
Any failed assertion (step 1 or 2) stops the script with exit code 2 before anything is written.
"""
import argparse
import datetime
import difflib
import json
import os
import re
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--write", action="store_true", help="write the target (a backup copy is written first)")
    ap.add_argument("--full-diff", action="store_true", help="print the complete unified diff (default: -U0, lines cut at 220 characters)")
    ap.add_argument("--no-backup", action="store_true", help="with --write: skip the backup (used by the wrapper on a scratch copy)")
    a = ap.parse_args()

    spec = json.load(open(a.pairs, encoding="utf-8"))
    text = open(a.target, encoding="utf-8").read()
    print(f"set: {spec['set']}   target: {a.target}   mode: {'WRITE' if a.write else 'dry run'}")

    spans = []  # (start, end, new, id)
    bad = []
    absent_opt = []
    n_skip = 0
    for p in spec["pairs"]:
        n = text.count(p["old"])
        act = p.get("action", "apply")
        if act == "optional" and n == 0:
            absent_opt.append(p["id"])
            continue
        if n != 1:
            bad.append((p["id"], n, p["section"], p["old"][:100].replace("\n", "\\n")))
            continue
        if act == "skip":
            n_skip += 1
            continue
        i = text.index(p["old"])
        spans.append((i, i + len(p["old"]), p["new"], p["id"]))
    if bad:
        print(f"\nASSERTION FAILED: {len(bad)} old text(s) do not occur exactly once. Nothing written.", file=sys.stderr)
        for b in bad:
            print(f"  {b[0]}: count {b[1]} | {b[2]} | {b[3]}", file=sys.stderr)
        sys.exit(2)
    spans.sort()
    for (s1, e1, _, id1), (s2, e2, _, id2) in zip(spans, spans[1:]):
        if s2 < e1:
            print(f"ASSERTION FAILED: pairs {id1} and {id2} overlap. Nothing written.", file=sys.stderr)
            sys.exit(2)

    out, pos = [], 0
    for s, e, new, _ in spans:
        out.append(text[pos:s])
        out.append(new)
        pos = e
    out.append(text[pos:])
    new_text = "".join(out)

    print(f"pairs: {len(spec['pairs'])} total; replacements made: {len(spans)}; skipped by design (asserted once): {n_skip}; optional pairs absent: {len(absent_opt)} {absent_opt}")

    old_lines = text.splitlines()
    new_lines = new_text.splitlines()
    diff = list(difflib.unified_diff(old_lines, new_lines, "a/" + os.path.basename(a.target), "b/" + os.path.basename(a.target), n=3 if a.full_diff else 0, lineterm=""))
    add = sum(1 for d in diff if d.startswith("+") and not d.startswith("+++"))
    rem = sum(1 for d in diff if d.startswith("-") and not d.startswith("---"))
    hunks = sum(1 for d in diff if d.startswith("@@"))
    print(f"diff: {hunks} hunks, {add} lines added, {rem} lines removed (old file {len(old_lines)} lines, new file {len(new_lines)} lines)")
    print("---- unified diff" + ("" if a.full_diff else " (-U0, lines cut at 220 characters)") + " ----")
    for d in diff:
        print(d if a.full_diff else (d if len(d) <= 220 else d[:217] + "..."))
    print("---- end of diff ----")

    # stale phrases
    stale_bad = 0
    print("\nstale phrase check on the new text:")
    for s in spec["stale"]:
        hits = [m.start() for m in re.finditer(re.escape(s["phrase"]), new_text)]
        cnt = len(hits)
        flag = "OK   " if cnt <= s["max"] else "STALE"
        if cnt > s["max"]:
            stale_bad += 1
        lines = [new_text.count("\n", 0, h) + 1 for h in hits]
        print(f"  {flag} {cnt} (allowed {s['max']}) {s['phrase']!r}" + (f" at lines {lines}" if cnt else "") + (f"  [{s['note']}]" if s.get("note") and cnt else ""))
    print(f"stale phrases over their allowed count: {stale_bad}")

    if a.write:
        if not a.no_backup:
            bak = a.target + ".bak-" + datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
            with open(bak, "w", encoding="utf-8") as f:
                f.write(text)
            print(f"backup written: {bak}")
        tmp = a.target + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            f.write(new_text)
        os.replace(tmp, a.target)
        print(f"written: {a.target}")
    else:
        print("dry run: nothing written (use --write)")
    sys.exit(3 if stale_bad else 0)


if __name__ == "__main__":
    main()
