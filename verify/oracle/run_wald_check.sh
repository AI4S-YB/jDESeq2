#!/usr/bin/env bash
# Linux/WSL. The three inputs must come from the locked corpus replay.
set -euo pipefail
[[ $# == 3 ]] || { printf 'usage: %s JAR DATA_ROOT NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd "$(dirname "$0")" && pwd)
jar=$(realpath -e "$1")
corpus=$(realpath -e "$2/verify/corpus")
[[ -f "$jar" && "$jar" != *:* && -d "$corpus" ]] || exit 2
mkdir "$3"
out=$(realpath -e "$3")
cd "$out"
mkdir classes
export LC_ALL=C.UTF-8 TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS CLASSPATH LD_PRELOAD
sha256sum "$jar" > jar.sha256
sha256sum "$here/wald_hypotheses.R" "$here/WaldHypothesesCheck.java" \
    "$here/student_t_oracle.R" "$here/StudentTBitsCheck.java" > sources.sha256
python3 -IB - "$here/../config/strict-corpus-lock.json" "$corpus" > data.sha256 <<'PY'
import json, sys
from pathlib import Path
lock, corpus = map(Path, sys.argv[1:])
files = json.loads(lock.read_bytes())['files']
for case in ('tiny_rand', 'sparse_peaks', 'high_count'):
    path = corpus/case/'counts.csv'
    if not path.is_file() or path.is_symlink():
        raise ValueError('Expected regular file: ' + str(path))
    print(files['verify/corpus/'+case+'/counts.csv'], '  ', path, sep='')
PY
sha256sum -c data.sha256
Rscript --vanilla "$here/wald_hypotheses.R" "$corpus" "$out/wald.bits" | tee oracle.log
printf '%s  wald.bits\n' 445bd1552f3d3fb08e1235257527f432c315729a543727c2f22ba7f1084a3a65 > oracle.sha256
Rscript --vanilla "$here/student_t_oracle.R" "$out/student-t.bits" | tee student-t-oracle.log
printf '%s  student-t.bits\n' f47e2cf2d12e79e77dbfce11ef9a70bfe921b78e8d8a15b619b1578aba6580ff >> oracle.sha256
sha256sum -c oracle.sha256
javac --release 11 -proc:none -encoding UTF-8 -cp "$jar" -d classes \
    "$here/WaldHypothesesCheck.java" "$here/StudentTBitsCheck.java"
java -cp "$jar:$out/classes" StudentTBitsCheck student-t.bits | tee student-t.log
grep -Fxq 'PT checked=366048 differences=0' student-t.log
check() { java -cp "$jar:$out/classes" org.deseq2.analysis.WaldHypothesesCheck "$corpus" "$1"; }
check wald.bits | tee check.log
grep -Fxq 'WD01 groups=924 coefficients=1140 values=351120 differences=0' check.log
python3 -IB - <<'PY'
from pathlib import Path
raw = bytearray(Path('wald.bits').read_bytes())
raw[8] ^= 1
Path('key.bits').write_bytes(raw)
raw[8] ^= 1
raw[-1] ^= 1
Path('one-bit.bits').write_bytes(raw)
t = bytearray(Path('student-t.bits').read_bytes())
t[23] ^= 1
Path('student-t-one-bit.bits').write_bytes(t)
PY
for name in key one-bit; do
    if check "$name.bits" > "$name.log" 2>&1; then
        printf 'Incorrectly accepted %s\n' "$name" >&2
        exit 1
    fi
done
if java -cp "$jar:$out/classes" StudentTBitsCheck student-t-one-bit.bits > student-t-negative.log 2>&1; then
    printf 'Incorrectly accepted mutated Student t result\n' >&2
    exit 1
fi
grep -q 'Student t differences=1$' student-t-negative.log
grep -q 'Unexpected WD01 key/order' key.log
grep -q 'Wald bit differences=1$' one-bit.log
sha256sum -c jar.sha256 oracle.sha256 sources.sha256 data.sha256
printf 'WD01 PASS (including altered key and one-bit negative controls)\n'
