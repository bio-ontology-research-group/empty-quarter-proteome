#!/usr/bin/env bash
# Build the active paper and standalone supplement; the historical main.tex is archived.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
exec make -C "$ROOT/manuscript/sorting_draft" paper "$@"
