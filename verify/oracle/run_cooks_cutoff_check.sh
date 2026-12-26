#!/usr/bin/env bash
# Linux/WSL. Verify every distinct two-group Cook's cutoff on the supplied JAR.
set -euo pipefail
[[ $# == 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd "$(dirname "$0")" && pwd)
jar=$(realpath "$1")
[[ -f "$jar" ]] || { printf 'Missing JAR\n' >&2; exit 2; }
mkdir "$2"
out=$(realpath "$2")
mkdir "$out/classes"
export LC_ALL=C.UTF-8 TZ=UTC
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS LD_PRELOAD
sha256sum "$jar" > "$out/jar.sha256"
Rscript --vanilla "$here/cooks_cutoff_oracle.R" "$out/cutoffs.bits" > "$out/oracle.log" 2>&1
javac --release 11 -encoding UTF-8 -cp "$jar" -d "$out/classes" "$here/CooksCutoffCheck.java"
check() { java -cp "$out/classes:$jar" CooksCutoffCheck "$1"; }
check "$out/cutoffs.bits" | tee "$out/check.log"
python3 -I - "$out" <<'PY'
from pathlib import Path
import sys
out = Path(sys.argv[1])
data = bytearray((out / 'cutoffs.bits').read_bytes())
data[8 + 3 * 8 + 7] ^= 1  # d=4, six samples: change one low bit in a copy
(out / 'negative.bits').write_bytes(data)
PY
if check "$out/negative.bits" > "$out/negative.log" 2>&1; then
    printf 'FAIL: changed cutoff passed\n' >&2
    exit 1
fi
grep -q '^d=4 R=' "$out/negative.log"
grep -q 'Cook cutoff mismatch count=1$' "$out/negative.log"
sha256sum --check "$out/jar.sha256"
printf 'COOK CUTOFF NEGATIVE CONTROL PASS\n'
