#!/usr/bin/env bash
# Generate R reference outputs for every verify/corpus case (cached by mtime
# inside each generator). Runs Rscript inside WSL.
#   gen_reference.R          - 12-sample litchi-layout cases (4 comparisons each)
#   gen_reference_rep7x7.R   - rep7x7 (sample_info layout, replaceOutliers path)
#   gen_reference_apple.R    - apple85/107/128/145 (sample_info layout)
# The sample_info cases are skipped by gen_reference.R, so they need their own
# generators here or compare_results.py SKIPs them.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ROOTW="$(echo "$ROOT" | sed -e 's|^/\([A-Za-z]\)/|/mnt/\L\1/|' -e 's|^\([A-Za-z]\):|/mnt/\L\1|' -e 's|\\|/|g')"
rc=0

# Git Bash path -> WSL /mnt path (wsl_of idiom); MSYS_NO_PATHCONV stops arg mangling.
MSYS_NO_PATHCONV=1 wsl.exe -e bash -c "Rscript '${ROOTW}/verify/gen_reference.R' --all '${ROOTW}'" || rc=1
MSYS_NO_PATHCONV=1 wsl.exe -e bash -c "Rscript '${ROOTW}/verify/gen_reference_rep7x7.R' rep7x7" || rc=1
MSYS_NO_PATHCONV=1 wsl.exe -e bash -c "Rscript '${ROOTW}/verify/gen_reference_apple.R'" || rc=1
exit $rc
