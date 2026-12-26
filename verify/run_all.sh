#!/usr/bin/env bash
# DESeq2 Java differential verification — one-command regression.
# ALL GREEN requires successful stages, valid nonempty summaries and zero SKIPs.
# Feature coverage defaults to output/numeric smoke, NOT R feature parity;
# FEATURE_REFERENCE=r opts into the mandatory R feature reference checks.
# This full-corpus command is not used by verify/tests/test_acceptance_tools.py:
# its orchestration tests run in isolated fixture roots with stub producers.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
cd "$ROOT"
ROOTW="$ROOT"
if [[ "$ROOT" =~ ^/([A-Za-z])/(.*)$ ]]; then
    ROOTW="/mnt/${BASH_REMATCH[1],,}/${BASH_REMATCH[2]}"
elif [[ "$ROOT" =~ ^([A-Za-z]):/(.*)$ ]]; then
    ROOTW="/mnt/${BASH_REMATCH[1],,}/${BASH_REMATCH[2]}"
fi
mkdir -p "$HERE/work"
WORK="$(mktemp -d "$HERE/work/run.XXXXXX")"
WORKW="$ROOTW${WORK#"$ROOT"}"
printf 'VERIFY_LOG_DIR=%s\n' "$WORK"

wslpy() {
    local quoted
    printf -v quoted '%q ' "$@"
    MSYS_NO_PATHCONV=1 wsl.exe -e bash -c "python3 -I $quoted"
}
abort() { printf '%s\nVERIFY REGRESSIONS\n' "$*" >&2; exit 1; }

# Both classes and the feature JAR must come from this build, not a stale JAR.
echo "=== [1/7] ant compile + pure JAR ==="
ant -f build-pure-java.xml pure-java-fat-jar || abort "COMPILE/JAR FAILED"

echo "=== [2/7] corpus ==="
wslpy "$ROOTW/verify/gen_corpus.py" "$ROOTW" || abort "CORPUS FAILED"

echo "=== [3/7] R reference (DESeq2 baseline, cached) ==="
bash verify/run_ref.sh || abort "REFERENCE FAILED"

echo "=== [4/7] java runs ==="
bash verify/run_java.sh || abort "JAVA RUNS FAILED"

echo "=== [5/7] compare ==="
COMPARE_RC=0
wslpy "$ROOTW/verify/compare_results.py" --root "$ROOTW" --json "$WORKW/compare_summary.json" \
    2>&1 | tee "$WORK/compare_run.txt" || COMPARE_RC=$?

echo "=== [6/7] error paths ==="
ERROR_RC=0
bash verify/compare_errors.sh 2>&1 | tee "$WORK/errors_run.txt" || ERROR_RC=$?

echo "=== [7/7] Feature battery ==="
FEATURE_RC=0
bash "$ROOT/bench/run_feature_battery.sh" constant_expr 2>&1 \
    | tee "$WORK/features_run.txt" || FEATURE_RC=$?

# Read exactly one complete machine line. No sed/arithmetics on untrusted or
# missing text: empty, malformed, repeated and zero-check summaries fail closed.
read_summary() {
    local file="$1" kind="$2" prefix regex line count=0
    SUMMARY_PASS=0 SUMMARY_FAIL=0 SUMMARY_SKIP=0
    case "$kind" in
        compare)
            prefix='TOTAL '
            regex='^TOTAL PASS=([0-9]{1,9}) FAIL=([0-9]{1,9}) SKIP=([0-9]{1,9})$' ;;
        errors)
            prefix='ERRTOTAL'
            regex='^ERRTOTAL ERROPASS=([0-9]{1,9}) ERRFAIL=([0-9]{1,9}) ERRSKIP=([0-9]{1,9})$' ;;
        features)
            prefix='=== Feature battery: PASS='
            regex='^=== Feature battery: PASS=([0-9]{1,9}) FAIL=([0-9]{1,9}) ===$' ;;
        *) return 1 ;;
    esac
    [[ -f "$file" ]] || return 1
    while IFS= read -r line || [[ -n "$line" ]]; do
        line="${line%$'\r'}"
        if [[ "$line" == "$prefix"* ]]; then
            [[ "$line" =~ $regex ]] || return 1
            SUMMARY_PASS=$((10#${BASH_REMATCH[1]}))
            SUMMARY_FAIL=$((10#${BASH_REMATCH[2]}))
            SUMMARY_SKIP=$((10#${BASH_REMATCH[3]:-0}))
            count=$((count + 1))
        fi
    done < "$file"
    [[ "$count" -eq 1 ]] || return 1
    [[ $((SUMMARY_PASS + SUMMARY_FAIL + SUMMARY_SKIP)) -gt 0 ]] || return 1
    if [[ "$kind" == features ]]; then
        [[ $((SUMMARY_PASS + SUMMARY_FAIL)) -eq 5 ]] || return 1
    fi
}

TOTAL_PASS=0
TOTAL_FAIL=0
TOTAL_SKIP=0
for stage in compare errors features; do
    case "$stage" in
        compare) rc="$COMPARE_RC"; log="$WORK/compare_run.txt" ;;
        errors) rc="$ERROR_RC"; log="$WORK/errors_run.txt" ;;
        features) rc="$FEATURE_RC"; log="$WORK/features_run.txt" ;;
    esac
    if [[ "$rc" -ne 0 ]]; then
        printf '%s pipeline FAILED (exit=%s)\n' "$stage" "$rc" >&2
        TOTAL_FAIL=$((TOTAL_FAIL + 1))
    fi
    if read_summary "$log" "$stage"; then
        TOTAL_PASS=$((TOTAL_PASS + SUMMARY_PASS))
        TOTAL_FAIL=$((TOTAL_FAIL + SUMMARY_FAIL))
        TOTAL_SKIP=$((TOTAL_SKIP + SUMMARY_SKIP))
    else
        printf '%s: missing/malformed/duplicate/empty summary\n' "$stage" >&2
        TOTAL_FAIL=$((TOTAL_FAIL + 1))
    fi
done
printf 'VERIFY TOTAL PASS=%s FAIL=%s SKIP=%s\n' "$TOTAL_PASS" "$TOTAL_FAIL" "$TOTAL_SKIP"
if [[ "$TOTAL_FAIL" -gt 0 ]]; then
    echo "VERIFY REGRESSIONS"
    exit 1
elif [[ "$TOTAL_SKIP" -gt 0 ]]; then
    echo "VERIFY INCOMPLETE (required checks skipped)"
    exit 1
fi
printf 'Feature coverage: %s (smoke does not establish R numerical parity)\n' "${FEATURE_REFERENCE:-smoke}"
echo "VERIFY ALL GREEN"
