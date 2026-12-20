#!/usr/bin/env bash
# Recreate a removed pathway_census worktree: a detached worktree of origin/main plus
# the archived git-ignored results. Tracked files and scripts then find the
# absolute paths they were written with (.../DeltaGain_Fungi_wt_<name>/...).
# Usage: restore_archived_worktree.sh melanin|laccase|step5b|dnarepair|ros
# Optional env: DEST (target folder), REF (git ref, default origin/main).
# Light work (a checkout and a tar extract of at most 1.6 GB); run it in a job, not on a login node.
set -euo pipefail
NAME="${1:?usage: restore_archived_worktree.sh melanin|laccase|step5b|dnarepair|ros}"
case "$NAME" in melanin|laccase|step5b|dnarepair|ros) ;; *) echo "unknown name: $NAME" >&2; exit 2;; esac
BFD=/bigdata/stajichlab/shared/projects/BFD
REPO="$BFD/DeltaGain_Fungi"
ARCH="$BFD/DeltaGain_Fungi_archive_wt_${NAME}_20261220"
DEST="${DEST:-$BFD/DeltaGain_Fungi_wt_${NAME}}"
REF="${REF:-origin/main}"
TAR="$ARCH/${NAME}_ignored_results.tar.zst"
[ -f "$TAR" ] || { echo "archive not found: $TAR" >&2; exit 1; }
[ ! -e "$DEST" ] || { echo "destination exists, not overwriting: $DEST" >&2; exit 1; }
(cd "$ARCH" && sha256sum -c SHA256SUMS)
git -C "$REPO" fetch -q origin
git -C "$REPO" worktree add --detach "$DEST" "$REF"
(cd "$DEST" && zstd -dc "$TAR" | tar -xf -)
echo "restored $NAME at $DEST (tracked files from $REF, ignored results from the archive)"
