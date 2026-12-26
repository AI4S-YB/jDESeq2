#!/usr/bin/env bash
# Linux/WSL, frozen R 4.1.2; the clock is injected into R only, never into Java.
set -euo pipefail
[[ $# == 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd "$(dirname "$0")" && pwd)
jar=$(realpath "$1")
[[ -f "$jar" ]] || { printf 'Missing JAR\n' >&2; exit 2; }
mkdir "$2"
out=$(realpath "$2")
mkdir "$out/R" "$out/classes"
export LC_ALL=C.UTF-8 TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS LD_PRELOAD
sha256sum "$jar" > "$out/jar.sha256"
gcc -O2 -fPIC -shared -DPDF_TEST_EPOCH=946684800 "$here/freeze_r_pdf_clock.c" -o "$out/clock.so"
LD_PRELOAD="$out/clock.so" Rscript --vanilla "$here/ma_plot_oracle.R" "$out/R" > "$out/oracle.log" 2>&1
javac --release 11 -encoding UTF-8 -cp "$jar" -d "$out/classes" "$here/MaPlotBytesCheck.java"
check() {
    java -Ddeseq2.pdf.epoch=946684800 -cp "$out/classes:$jar" MaPlotBytesCheck "$1" "$2"
}
check "$out/R" "$out/Java" | tee "$out/check.log"
python3 -I - "$out" <<'PY'
from pathlib import Path
import shutil, sys
out = Path(sys.argv[1])
bad = out / 'negative'
shutil.copytree(out / 'R', bad)
file = bad / 'mixed.pdf'
raw = file.read_bytes()
field = b'/CreationDate (D:20000101000000)'
if raw.count(field) != 1:
    raise ValueError('unfrozen R creation clock')
file.write_bytes(raw.replace(field, b'/CreationDate (D:20000101000001)'))
PY
if check "$out/negative" "$out/negative-java" > "$out/negative.log" 2>&1; then
    printf 'FAIL: changed R timestamp passed\n' >&2
    exit 1
fi
grep -q 'MA mismatched files: 1$' "$out/negative.log"
sha256sum --check "$out/jar.sha256"
printf 'MA TIMESTAMP NEGATIVE CONTROL PASS\n'
