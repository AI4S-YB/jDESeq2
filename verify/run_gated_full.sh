#!/usr/bin/env bash
# (Kept for continuity: since the 2026-10-24 flip the R-faithful gated
# configuration IS the default — this script is equivalent to
# verify/run_java.sh now. Use verify/run_legacy.sh for the legacy A/B.)
set -u
exec "$(dirname "$0")/run_java.sh"
