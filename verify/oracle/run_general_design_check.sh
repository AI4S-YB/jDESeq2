#!/usr/bin/env bash
# The general-design DESeq() equivalent with a gene-by-sample normalization
# factor matrix and observation weights (estimateSizeFactors, dispersions,
# Wald and LRT, outlier replacement and refit, results) against DESeq2 1.34.0:
# the compiled reference package dumps every intermediate, the port recomputes
# every value, raw bits (any NaN equals any NaN, signed zeros distinct).
set -euo pipefail
[[ $# == 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd "$(dirname "$0")" && pwd)
jar=$(realpath -e -- "$1")
[[ -f "$jar" && "$jar" != *:* ]] || exit 2
mkdir "$2"
out=$(realpath -e -- "$2")
cd "$out"
mkdir classes
export LC_ALL=C.UTF-8 TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export R_LIBS_USER="${R_LIBS_USER:-$HOME/Rlibs}"
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS CLASSPATH LD_PRELOAD
sha256sum "$jar" > jar.sha256
Rscript --vanilla "$here/general_design_oracle.R" "$out/general_design" 2>&1 | tail -1 | tee oracle.log
grep -qx 'ALL CASES DUMPED' oracle.log
[[ $(ls general_design/*.bin | wc -l) == 28 ]] || { printf 'Incomplete golden set\n' >&2; exit 1; }
(cd general_design && sha256sum -c "$here/general_design_golden.sha256" > ../oracle.sha256.log)
javac --release 11 -proc:none -encoding UTF-8 -nowarn -cp "$jar" -d classes "$here/GeneralDesignBitsCheck.java"
check() { java -Xmx6g -cp "$jar:$out/classes" GeneralDesignBitsCheck "$out/$1" "${2:-ALL}" "${3:-5}"; }
check general_design | tee check.log
python3 -IB - <<'PY'
import shutil
from pathlib import Path
src = Path('general_design')
for name in ('one-bit', 'truncated'):
    shutil.copytree(src, name)
# One mantissa bit of the last value of the last results section.
raw = bytearray(Path('one-bit/l_poscounts.out.bin').read_bytes())
raw[-1] ^= 1
Path('one-bit/l_poscounts.out.bin').write_bytes(raw)
raw = Path('truncated/a_batch.out.bin').read_bytes()
Path('truncated/a_batch.out.bin').write_bytes(raw[:-1])
PY
for name in one-bit truncated; do
    if check "$name" > "$name.log" 2>&1; then
        printf 'Incorrectly accepted %s\n' "$name" >&2
        exit 1
    fi
done
grep -qx 'CHECK_FAILED' one-bit.log
grep -Eq 'BufferUnderflowException|EOFException' truncated.log
grep -Exq 'TOTAL: values compared 1141285, mismatches 0' check.log
grep -qx 'CHECK_OK' check.log
[[ $(grep -c '^CASE .*: values compared [0-9]*, mismatches 0$' check.log) == 14 ]] || exit 1
sha256sum -c jar.sha256
(cd general_design && sha256sum --quiet -c "$here/general_design_golden.sha256")
printf 'GENERAL DESIGN PASS (1141285 values, 14 cases; two negative controls)\n'
