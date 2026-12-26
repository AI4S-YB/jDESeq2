#!/usr/bin/env bash
# Linux/WSL: bash run_normalization_check.sh JAR NEW_OUTPUT
# Only the checker is compiled here. The normalization implementation must be in JAR.
set -euo pipefail
[[ $# == 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
jar=$(realpath -e -- "$1")
[[ -f "$jar" ]] || { printf 'Missing JAR\n' >&2; exit 2; }
mkdir -- "$2" || { printf 'Cannot create NEW_OUTPUT; refusing to reuse a directory\n' >&2; exit 2; }
out=$(realpath -e -- "$2")
mkdir "$out/classes" "$out/tmp"
cd -- "$out"
export LC_ALL=C.UTF-8 TZ=UTC TMPDIR="$out/tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS CLASSPATH LD_PRELOAD
sha256sum "$jar" > jar.sha256
java -XX:-UsePerfData -version > java-version.log 2>&1
javac -J-XX:-UsePerfData -J-Djava.io.tmpdir="$TMPDIR" --release 11 -proc:none -encoding UTF-8 \
      -cp "$jar" -d "$out/classes" "$here/NormalizationBitsCheck.java"
Rscript --vanilla "$here/normalization_oracle.R" "$out/normalization.bits" 2>&1 | tee oracle.log
printf '%s  normalization.bits\n' 8a377c7fea979d3e1ecb3f13f778bda367ab5d69f96121cb12078d05914a346a > oracle.sha256
sha256sum -c oracle.sha256
check() {
    java -XX:-UsePerfData -Djava.io.tmpdir="$TMPDIR" -cp "$out/classes:$jar" NormalizationBitsCheck "$1"
}
check normalization.bits 2>&1 | tee check.log
grep -Fxq 'NM01 cases=5 checked=88836 differences=0' check.log

# Never modify the reference. Each negative control uses a separate fresh file.
python3 -IB - <<'PY'
from pathlib import Path

raw = Path('normalization.bits').read_bytes()
def save(name, data):
    with open(name + '.bits', 'xb') as output:
        output.write(data)

def flip(name, cell):
    tag = name.encode('ascii') + b'\0'
    start = raw.index(tag) + len(tag) + cell * 8
    changed = bytearray(raw)
    changed[start + 7] ^= 1
    save(name, changed)

flip('pos.dds', 4)      # last sample, sensitive to losing the exp/log round trip
flip('bp.robust', 21)   # row 4, column 1 (zero-based): base pairs vs kb
flip('tx.robust', 21)
flip('empty', 0)        # NA payload, not just a finite-value comparison
save('truncated', raw[:-1])
save('trailing', raw + b'\0')
PY
reject() {
    local name=$1 reason=$2
    if check "$name.bits" > "$name.log" 2>&1; then
        printf 'FAIL: accepted %s\n' "$name" >&2
        exit 1
    fi
    grep -Fq "$reason" "$name.log" || { printf 'FAIL: wrong rejection, see %s/%s.log\n' "$out" "$name" >&2; exit 1; }
    printf 'NM01 rejected %s\n' "$name"
}
for name in pos.dds bp.robust tx.robust empty; do
    reject "$name" "NM01 mismatch case=1 field=$name "
done
reject truncated 'java.io.IOException: Truncated NM01 data'
reject trailing 'java.io.IOException: Trailing NM01 data'
sha256sum --check jar.sha256 oracle.sha256
printf 'NORMALIZATION PASS (88836 raw comparisons and six negative controls)\n'
