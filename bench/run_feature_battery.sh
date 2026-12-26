#!/usr/bin/env bash
# Feature output gate for the CLI's 12-sample, four-comparison layout.
# Default: strict output/numeric sanity checks, NOT R numerical parity.
# FEATURE_REFERENCE=r additionally runs verify/tests/check_feature_reference.R;
# absent R/packages or a numerical mismatch then fail, never silently skip.
# Overrides (single executable paths): FEATURE_JAVA, FEATURE_PYTHON, FEATURE_RSCRIPT.
# FEATURE_JAR selects the artifact; FEATURE_OUTDIR is a parent for fresh run dirs.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

fail() { printf 'FEATURE BATTERY FAILED: %s\n' "$*" >&2; exit 1; }
CASE="${1:-constant_expr}"
[[ $# -le 1 && "$CASE" =~ ^[A-Za-z0-9_-]+$ ]] || fail "expected one corpus case name"
COUNTS="$ROOT/verify/corpus/$CASE/counts.csv"
JAR="${FEATURE_JAR:-$ROOT/build/deseq2-pure-java.jar}"
JAVA="${FEATURE_JAVA:-java}"
PYTHON="${FEATURE_PYTHON:-python3}"
REFERENCE="${FEATURE_REFERENCE:-smoke}"
RSCRIPT="${FEATURE_RSCRIPT:-Rscript}"
[[ -f "$COUNTS" && -r "$COUNTS" ]] || fail "counts file missing/unreadable: $COUNTS"
[[ ! -e "$ROOT/verify/corpus/$CASE/sample_info.csv" ]] || fail "sample_info layout is not supported by this four-comparison gate"
[[ -f "$JAR" && -r "$JAR" ]] || fail "JAR missing/unreadable: $JAR"
for program in "$JAVA" "$PYTHON"; do
    command -v "$program" >/dev/null || fail "executable not found: $program"
done
case "$REFERENCE" in
    smoke) ;;
    r) command -v "$RSCRIPT" >/dev/null || fail "Rscript not executable: $RSCRIPT"
       [[ -f "$ROOT/verify/tests/check_feature_reference.R" ]] || fail "R checker missing" ;;
    *) fail "FEATURE_REFERENCE must be smoke or r" ;;
esac

# Check exact expected paths, not find's first match (which can be a directory).
# Requiring every key/column/row also rejects truncated, duplicate and stale output.
validate() {
    "$PYTHON" -I - "$COUNTS" "$1" "${2:-}" <<'PY'
import csv
import math
from pathlib import Path
import sys


def read_table(path):
    path = Path(path)
    if not path.is_file() or path.is_symlink():
        raise ValueError(f"missing regular file: {path}")
    with path.open(newline='', encoding='utf-8-sig') as stream:
        rows = list(csv.reader(stream, strict=True))
    if len(rows) < 2 or len(rows[0]) < 2:
        raise ValueError(f"empty/header-only output: {path}")
    header, data = rows[0], rows[1:]
    if len(set(header)) != len(header) or any(not key.strip() for key in header):
        raise ValueError(f"invalid header: {path}")
    if any(len(row) != len(header) for row in data):
        raise ValueError(f"ragged/blank row: {path}")
    keys = [row[0] for row in data]
    if len(set(keys)) != len(keys) or any(not key.strip() for key in keys):
        raise ValueError(f"empty/duplicate key: {path}")
    values = [[float(cell) for cell in row[1:]] for row in data]
    if not all(math.isfinite(value) for row in values for value in row):
        raise ValueError(f"non-finite numeric value: {path}")
    return header, keys, values


def main():
    header, genes, counts = read_table(sys.argv[1])
    samples = header[1:]
    if len(samples) != 12 or any(v < 0 or v != int(v) for row in counts for v in row):
        raise ValueError('expected 12 samples with nonnegative integer counts')
    feature, outdir = sys.argv[2], Path(sys.argv[3])
    if feature == 'input':
        print(f'INPUT OK: genes={len(genes)} samples={len(samples)}')
        return
    comparisons = {
        'J15_vs_J21': [0, 1, 2, 3, 4, 5],
        'T15_vs_T21': [6, 7, 8, 9, 10, 11],
        'J15_vs_T15': [0, 1, 2, 6, 7, 8],
        'J21_vs_T21': [3, 4, 5, 9, 10, 11],
    }
    suffix = {'vst': 'vst', 'rlog': 'rlog', 'poscounts': 'size_factors',
              'shrink_normal': 'shrink', 'shrink_apeglm': 'shrink'}[feature]
    expected_files = {f'{name}_{suffix}.csv' for name in comparisons}
    if {path.name for path in outdir.glob(f'*_{suffix}.csv')} != expected_files:
        raise ValueError(f'{feature}: expected all four comparison files in {outdir}')
    for name, indices in comparisons.items():
        path = outdir / f'{name}_{suffix}.csv'
        actual_header, keys, values = read_table(path)
        selected = [samples[i] for i in indices]
        if feature in ('vst', 'rlog'):
            expected_header, expected_keys = ['gene'] + selected, genes
        elif feature == 'poscounts':
            expected_header, expected_keys = ['sample', 'sizeFactors'], selected
        else:
            expected_header = ['gene', 'lfcShrink', 'lfcSEShrink']
            if feature == 'shrink_normal':
                expected_header += ['statShrink', 'pvalueShrink']
            expected_keys = genes
        if actual_header != expected_header or keys != expected_keys:
            raise ValueError(f'header/row count/ordered keys mismatch: {path}')
        for row in values:
            if feature == 'poscounts' and row[0] <= 0:
                raise ValueError(f'nonpositive size factor: {path}')
            if feature.startswith('shrink_') and row[1] <= 0:
                raise ValueError(f'nonpositive posterior SE: {path}')
            if feature == 'shrink_normal':
                lfc, se, stat, pvalue = row
                if not 0 <= pvalue <= 1:
                    raise ValueError(f'p-value outside [0,1]: {path}')
                if not math.isclose(stat, lfc / se, rel_tol=1e-8, abs_tol=1e-10):
                    raise ValueError(f'inconsistent shrink statistic: {path}')
        print(f'  OUTPUT OK {path.name}: rows={len(keys)} numeric_columns={len(actual_header)-1}')


try:
    main()
except (OSError, ValueError, KeyError, csv.Error) as error:
    print(f'OUTPUT FAIL: {error}', file=sys.stderr)
    sys.exit(1)
PY
}

validate input || fail "invalid input or unavailable Python"
OUTBASE="${FEATURE_OUTDIR:-$ROOT/build/gate-review/features}"
mkdir -p "$OUTBASE"
OUTDIR="$(mktemp -d "$OUTBASE/${CASE}.XXXXXX")"
printf '=== Feature battery: case=%s mode=%s ===\nOUTPUT_DIR=%s\n' "$CASE" "$REFERENCE" "$OUTDIR"
if [[ "$REFERENCE" == smoke ]]; then
    printf '%s\n' 'Scope: fresh output/schema/numeric sanity only; R numerical parity NOT checked.'
fi
PASS=0
FAIL=0
run_feature() {
    local feature="$1" prop="$2" out="$OUTDIR/$1"
    mkdir -p "$out" || return 1
    printf '%s\n' "--- $feature ---"
    if "$JAVA" -Xmx4g "$prop" \
        -Ddev.ludovic.netlib.blas.nativeLibPath=/nonexistent \
        -Ddev.ludovic.netlib.lapack.nativeLibPath=/nonexistent \
        -cp "$JAR" org.deseq2.DESeqAnalysis "$COUNTS" "$out" >"$out/run.log" 2>&1; then
        validate "$feature" "$out" || return 1
        if [[ "$REFERENCE" == r ]]; then
            "$RSCRIPT" "$ROOT/verify/tests/check_feature_reference.R" "$COUNTS" "$OUTDIR" "$feature" || return 1
        fi
    else
        local rc=$?
        printf '  %s: Java failed (exit=%s); see %s/run.log\n' "$feature" "$rc" "$out" >&2
        return "$rc"
    fi
}

for feature in vst rlog poscounts shrink_normal shrink_apeglm; do
    case "$feature" in
        vst) prop=-Ddeseq2.vst=1 ;;
        rlog) prop=-Ddeseq2.rlog=1 ;;
        poscounts) prop=-Ddeseq2.sizeFactors=poscounts ;;
        shrink_normal) prop=-Ddeseq2.shrink=normal ;;
        shrink_apeglm) prop=-Ddeseq2.shrink=apeglm ;;
    esac
    if run_feature "$feature" "$prop"; then
        printf '  %s: PASS (%s)\n' "$feature" "$REFERENCE"
        PASS=$((PASS + 1))
    else
        printf '  %s: FAIL\n' "$feature" >&2
        FAIL=$((FAIL + 1))
    fi
done
printf '=== Feature battery: PASS=%s FAIL=%s ===\n' "$PASS" "$FAIL"
[[ "$FAIL" -eq 0 && "$PASS" -eq 5 ]] || fail "required feature checks did not all pass; outputs: $OUTDIR"
printf 'FEATURE BATTERY PASSED (mode=%s)\n' "$REFERENCE"
