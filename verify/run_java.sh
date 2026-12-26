#!/usr/bin/env bash
# Run the Java pipeline over every verify/corpus case.
# Pure-Java BLAS is forced (-Ddev.ludovic.netlib.blas.nativeLibPath=/nonexistent)
# so the Java side is deterministic regardless of native library availability.
# The default configuration IS the R-faithful one (glibc exp/log +
# augmented-QR solve + OLS beta init) since the 2026-10-24 flip; the legacy
# pre-flip behavior remains available per-run via -Ddeseq2.qrsolve=0
# -Ddeseq2.glibcexp=0 (see verify/run_legacy.sh).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

FAIL=0
for counts in verify/corpus/*/counts.csv; do
  case_name="$(basename "$(dirname "$counts")")"
  out="verify/java/$case_name"
  mkdir -p "$out"
  echo "JAVA $case_name"
  # cases with a sample_info.csv run in parameterized-layout mode (n>=7,
  # replaceOutliers path); litchi-layout cases use the default 4-group mode
  si="verify/corpus/$case_name/sample_info.csv"
  if [ -f "$si" ]; then
    ARGS=("$counts" "$out" "$si")
  else
    ARGS=("$counts" "$out")
  fi
  # Export protocol follows the reference generator, never the observed values.
  # gen_reference_apple.R uses write.csv defaults; main/rep7x7 use quote=FALSE.
  profile=main
  case "$case_name" in apple85|apple107|apple128|apple145) profile=quoted ;; esac
  if ! java -Xmx4g -Ddeseq2.csv.profile="$profile" \
        -cp "build/classes;lib/*" org.deseq2.DESeqAnalysis \
        "${ARGS[@]}" > "verify/java/$case_name.run.log" 2>&1; then
    echo "JAVA_FAIL $case_name (see verify/java/$case_name.run.log)"
    FAIL=$((FAIL + 1))
  fi
done
echo "JAVA_DONE cases_run_with_errors=$FAIL"
exit "$FAIL"
