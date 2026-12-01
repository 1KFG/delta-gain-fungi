#!/bin/bash
# Pre-commit warning: list staged text files larger than 5 MB that are not compressed.
# Warn only. This script always exits 0, so it never blocks a commit.
# Types checked: tsv, csv, fasta, fa, gff3, vcf, txt, log, json.
# A name that ends in .gz, .zst, .bz2 or .xz has a different last extension and is not checked.
# Override the limit for a test with LARGE_TEXT_LIMIT_BYTES.
LIMIT=${LARGE_TEXT_LIMIT_BYTES:-5242880}
found=0
while IFS= read -r -d '' f; do
  case "${f,,}" in
    *.tsv|*.csv|*.fasta|*.fa|*.gff3|*.vcf|*.txt|*.log|*.json) ;;
    *) continue ;;
  esac
  size=$(git cat-file -s ":$f" 2>/dev/null) || continue
  if [ "$size" -gt "$LIMIT" ]; then
    if [ "$found" -eq 0 ]; then
      echo "WARNING: staged text files over $((LIMIT / 1048576)) MB (limit $LIMIT bytes):" >&2
    fi
    found=1
    printf '  %s  (%s MB)\n' "$f" "$(awk -v s="$size" 'BEGIN{printf "%.1f", s/1048576}')" >&2
  fi
done < <(git diff --cached --name-only --diff-filter=ACM -z)
if [ "$found" -eq 1 ]; then
  echo "Compress these files with zstd before you commit, for example: zstd -T0 --rm <file>" >&2
  echo "Use gzip instead when a tool or collaborator needs .gz. This is a warning. The commit continues." >&2
fi
exit 0
