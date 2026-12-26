#!/usr/bin/env bash
# Linux/WSL: compare the supplied JAR with a fresh R 4.1.2 TM01 stream.
set -euo pipefail
[[ $# == 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
jar=$(realpath -- "$1")
[[ -f "$jar" ]] || { printf 'Missing JAR\n' >&2; exit 2; }
mkdir -- "$2"
out=$(realpath -- "$2")
mkdir "$out/classes" "$out/tmp"
cd -- "$out"
export LC_ALL=C.UTF-8 TZ=UTC TMPDIR="$out/tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS LD_PRELOAD
sha256sum "$jar" > jar.sha256
java -version > java-version.log 2>&1
Rscript --vanilla "$here/transform_math_oracle.R" "$out/transform.bits" 2>&1 | tee oracle.log
sha256sum "$out/transform.bits" > oracle.sha256
javac --release 11 -proc:none -encoding UTF-8 -cp "$jar" -d "$out/classes" "$here/TransformMathCheck.java"
check() { java -Djava.io.tmpdir="$TMPDIR" -cp "$out/classes:$jar" TransformMathCheck "$1"; }

# Keep the original failure even when the controls also detect their own mutations.
status=0
check transform.bits 2>&1 | tee check.log || status=$?
python3 -IB - <<'PY'
from pathlib import Path
import struct

raw = Path('transform.bits').read_bytes()
assert struct.unpack_from('>4sI', raw) == (b'TM01', 1_000_000) and len(raw) == 32_000_008

def flip(name, row, column, mask):
    data = bytearray(raw)
    offset = 8 + 32 * row + 8 * column
    bits, = struct.unpack_from('>Q', raw, offset)
    struct.pack_into('>Q', data, offset, bits ^ mask)
    Path(name + '.bits').write_bytes(data)

flip('one-bit', 3, 1, 1)          # log2(2)
flip('nan-payload', 8, 3, 1)      # sinh(NaN): still an ordinary quiet NaN
flip('na-payload', 7, 2, 1 << 32) # asinh(NA): retain R's low word 1954 and quiet bit
Path('truncated.bits').write_bytes(raw[:-1])
PY
reject() {
    local name=$1 reason=$2
    if check "$name.bits" > "$name.log" 2>&1; then
        printf 'FAIL: accepted %s\n' "$name" >&2
        exit 1
    fi
    grep -Fq "$reason" "$name.log" || { printf 'FAIL: wrong rejection, see %s/%s.log\n' "$out" "$name" >&2; exit 1; }
    printf 'TM01 rejected %s\n' "$name"
}
reject one-bit 'row=3 log2 x=4000000000000000 R=3ff0000000000001 Java='
reject nan-payload 'row=8 sinh x=7ff8000000000000 R=7ff8000000000001 Java='
reject na-payload 'row=7 asinh x=7ff00000000007a2 R=7ff00001000007a2 Java='
reject truncated 'java.io.IOException: Truncated TM01 data after 2999999 results'
sha256sum --check jar.sha256 oracle.sha256
if (( status != 0 )); then
    printf 'FAIL: TM01 strict comparison failed, see %s/check.log\n' "$out" >&2
    exit "$status"
fi
grep -Fxq 'TRANSFORM MATH checked=3000000 differences=0 nanPayloads=0' check.log
for name in one-bit nan-payload na-payload; do
    grep -q 'AssertionError: Transform math mismatches=1$' "$name.log"
done
printf 'TRANSFORM MATH PASS (3000000 raw results and four negative controls)\n'
