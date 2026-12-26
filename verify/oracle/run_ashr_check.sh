#!/usr/bin/env bash
# Linux/WSL: bash run_ashr_check.sh JAR NEW_OUTPUT
set -euo pipefail
[[ $# == 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
jar=$(realpath -- "$1")
[[ -f "$jar" && -r "$jar" ]] || { printf 'Missing JAR\n' >&2; exit 2; }
mkdir -- "$2"  # never reuse old evidence
out=$(realpath -- "$2")
cd -- "$out"
mkdir classes tmp
export LC_ALL=C.UTF-8 TZ=UTC TMPDIR="$out/tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS LD_PRELOAD
sha256sum "$jar" > jar.sha256
sha256sum "$here/ashr_bits_oracle.R" "$here/AshrBitsCheck.java" "$here/run_ashr_check.sh" > sources.sha256
java -version > java-version.log 2>&1
Rscript --vanilla "$here/ashr_bits_oracle.R" "$out/ashr.bits" 2>&1 | tee oracle.log
sha256sum ashr.bits > oracle.sha256
javac --release 11 -proc:none -encoding UTF-8 -cp "$jar" -d classes "$here/AshrBitsCheck.java"
check() {
    java -Djava.io.tmpdir="$TMPDIR" -cp "$out/classes:$jar" org.deseq2.analysis.AshrBitsCheck "$1"
}
status=0
check ashr.bits > check.log 2>&1 || status=$?
grep -v '^MISMATCH ' check.log

# Always run controls, even against a currently mismatching JAR. Require a
# diagnostic for the mutated field, not just a nonzero exit from another case.
python3 -IB - <<'PY'
from pathlib import Path
import struct
raw = Path('ashr.bits').read_bytes()
header = struct.Struct('>4sI4s4I')
if header.unpack_from(raw) != (b'AS01', 9, b'MISS', 10, 16, 5, 16):
    raise ValueError('unexpected AS01 first case')
n, k = 10, 16
for name, index in [('restored-mean', 2*n), ('one-bit-pi', 4*n + k + 1)]:
    copy = bytearray(raw)
    copy[header.size + 8*index + 7] ^= 1
    Path(name + '.bits').write_bytes(copy)
Path('truncated.bits').write_bytes(raw[:-1])
Path('trailing.bits').write_bytes(raw + b'\0')
PY
reject() {
    local name=$1 reason=$2
    if check "$name.bits" > "$name.log" 2>&1; then
        printf 'FAIL: accepted %s\n' "$name" >&2
        exit 1
    fi
    grep -Fq "$reason" "$name.log" || { printf 'FAIL: wrong rejection, see %s/%s.log\n' "$out" "$name" >&2; exit 1; }
    printf 'AS01 rejected %s\n' "$name"
}
reject restored-mean 'MISMATCH MISS PosteriorMean[1] R=0000000000000001 Java='
reject one-bit-pi 'MISMATCH MISS fitted_g.pi[2] R=0000000000000001 Java='
reject truncated 'java.io.IOException: Truncated AS01 data'
reject trailing 'java.io.IOException: Trailing AS01 data'
sha256sum --check jar.sha256 sources.sha256 oracle.sha256
if (( status != 0 )); then
    printf 'FAIL: AS01 comparison failed, see %s/check.log\n' "$out" >&2
    exit "$status"
fi
grep -Fxq 'AS01 cases=9 checked=1040 differences=0 errors=0' check.log
for name in restored-mean one-bit-pi; do
    grep -Fxq 'AS01 cases=9 checked=1040 differences=1 errors=0' "$name.log"
done
printf 'AS01 PASS: 360 posterior rows, 160 fitted components and four negative controls\n'
