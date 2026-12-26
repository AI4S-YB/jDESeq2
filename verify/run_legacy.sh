#!/usr/bin/env bash
# Run the LEGACY (pre-2026-10-24 default) configuration — StrictMath
# exp/log + EJML normal-equations solve + counts-based beta init — over the
# given cases, for A/B measurement against the R-faithful default.
# (Formerly verify/run_forensic.sh, which measured the gated configuration
# before the flip made it the default.)
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
CASES="${*:-sparse_peaks extreme_libsize fuzz_08}"
for case_name in $CASES; do
  counts="verify/corpus/$case_name/counts.csv"
  out="verify/java/$case_name.legacy"
  mkdir -p "$out"
  si="verify/corpus/$case_name/sample_info.csv"
  if [ -f "$si" ]; then
    ARGS=("$counts" "$out" "$si")
  else
    ARGS=("$counts" "$out")
  fi
  echo "LEGACY $case_name"
  java -Xmx6g -Ddeseq2.qrsolve=0 -Ddeseq2.glibcexp=0 \
    -Ddev.ludovic.netlib.blas.nativeLibPath=/nonexistent \
    -cp "build/classes;lib/*" org.deseq2.DESeqAnalysis \
    "${ARGS[@]}" > "$out.run.log" 2>&1 || echo "LEGACY_FAIL $case_name"
done
