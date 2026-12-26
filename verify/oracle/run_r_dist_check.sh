#!/usr/bin/env bash
# Linux/WSL: verify the supplied pure JAR against live R 4.1.2 raw bits.
# This gate covers pchisq and the implemented building blocks only, not qf.
# Usage: bash verify/oracle/run_r_dist_check.sh JAR NEW_OUTPUT
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
[[ $# -eq 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
jar=$(realpath "$1")
[[ -f "$jar" ]] || { printf 'Missing JAR\n' >&2; exit 2; }
mkdir "$2"
out=$(cd "$2" && pwd)
mkdir "$out/checker" "$out/reference"
export LC_ALL=C.UTF-8 TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS
sha256sum "$jar" > "$out/jar.sha256"
java -version > "$out/java-version.log" 2>&1
Rscript --vanilla "$root/verify/oracle/r_dist_bits_oracle.R" "$root" "$out/reference" \
    > "$out/reference.log" 2>&1
oracle="$out/reference/rdist.bits"
sha256sum "$oracle" > "$out/oracle.sha256"
javac --release 11 -encoding UTF-8 -cp "$jar" -d "$out/checker" \
    "$root/verify/oracle/RDistBitsCheck.java"
check() {
    java -Ddeseq2.rdist.coverage=true -cp "$out/checker:$jar" RDistBitsCheck "$1"
}
check "$oracle" | tee "$out/positive.log"

python3 -I - "$oracle" "$out" <<'PY'
from pathlib import Path
import sys
reference, out = map(Path, sys.argv[1:])
raw = bytearray(reference.read_bytes())
# Header is five int32 fields; pchisq uses six double columns, with
# expected raw bits in column 5. Change one finite expected result.
raw[20 + (5 * 181332 + 8808) * 8] ^= 1
(out / 'one-bit.bits').write_bytes(raw)
PY
if check "$out/one-bit.bits" > "$out/negative.log" 2>&1; then
    printf 'False green: mutated oracle passed\n' >&2
    exit 1
fi
grep -q 'PGAMMA_FAIL raw-bit mismatches: 1$' "$out/negative.log"
sha256sum --check "$out/jar.sha256" "$out/oracle.sha256"
printf 'GENERAL PCHISQ CHECK PASS (including negative control; qf not executed)\n'
