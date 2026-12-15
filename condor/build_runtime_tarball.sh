#!/bin/bash
# ==============================================================================
# build_runtime_tarball.sh - Package analyzer source tree for Condor transfer
# ==============================================================================
# Packages tracked files plus untracked non-ignored source files so current
# uncommitted workflow code is included.  Excludes editor swap files and
# everything covered by .gitignore (build outputs, logs, etc.).
# ==============================================================================

set -eo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

OUTPUT_DIR="${OUTPUT_DIR:-$SCRIPT_DIR/runtime}"
mkdir -p "$OUTPUT_DIR"

TIMESTAMP="$(date +%Y%m%d_%H%M%S)"
TARBALL_NAME="NtupleAnalyzer_runtime_${TIMESTAMP}.tar.gz"
RUNTIME_TARBALL="${OUTPUT_DIR}/${TARBALL_NAME}"

cd "$REPO_ROOT"

echo "[INFO] Packaging runtime tarball from: $PWD"
# The index still lists locally removed launchers until their deletion is staged.
git ls-files -co --exclude-standard -z ':!:condor/*.swp' ':!:.agent-handoffs/**' \
    | while IFS= read -r -d '' path; do
        if [[ -f "$path" || -L "$path" ]]; then
            printf '%s\0' "$path"
        fi
    done | tar --null -czf "$RUNTIME_TARBALL" --files-from=-

FILES_COUNT="$(tar -tzf "$RUNTIME_TARBALL" | wc -l)"
SIZE="$(du -h "$RUNTIME_TARBALL" | cut -f1)"

echo "[INFO] Wrote: $RUNTIME_TARBALL"
echo "[INFO] Files: $FILES_COUNT, Size: $SIZE"

echo "$RUNTIME_TARBALL"
