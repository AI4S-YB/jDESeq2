#!/usr/bin/env bash
# Fast vst(nsub) and the frozen rlog contracts (blind = FALSE dispFit reuse,
# user intercept, user betaPriorVar) of DESeq2 1.34.0: the compiled reference
# package writes the goldens and the port recomputes every value, raw bits.
# JUNIT_LIB may point at the directory holding junit-4.13.2.jar and
# hamcrest-core-1.3.jar when the locked lib/ is kept outside the tree.
set -euo pipefail
[[ $# == 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
jar=$(realpath -e -- "$1")
[[ -f "$jar" && "$jar" != *:* ]] || exit 2
junit="${JUNIT_LIB:-$root/lib}"
for name in junit-4.13.2.jar hamcrest-core-1.3.jar; do
    [[ -f "$junit/$name" && "$junit/$name" != *:* ]] || { printf 'Missing %s\n' "$junit/$name" >&2; exit 2; }
done
mkdir "$2"
out=$(realpath -e -- "$2")
cd "$out"
mkdir classes
export LC_ALL=C.UTF-8 TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export R_LIBS_USER="${R_LIBS_USER:-$HOME/Rlibs}"
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS CLASSPATH LD_PRELOAD
sha256sum "$jar" > jar.sha256
for mode in prep vst rlog; do
    Rscript --vanilla "$here/vst_rlog_oracle.R" "$mode" "$out" > "oracle-$mode.log" 2>&1
done
grep -q '^prep done: ' oracle-prep.log
[[ $(ls golden/*.bin | wc -l) == 16 ]] || { printf 'Incomplete golden set\n' >&2; exit 1; }
(cd golden && sha256sum -c "$here/vst_rlog_golden.sha256" > ../oracle.sha256.log)
cp "$root/src/test/java/org/deseq2/strict/VstRlogGoldenTest.java" .
javac --release 11 -proc:none -encoding UTF-8 -nowarn \
    -cp "$jar:$junit/junit-4.13.2.jar:$junit/hamcrest-core-1.3.jar" -d classes VstRlogGoldenTest.java
check() {
    java -cp "$jar:$junit/junit-4.13.2.jar:$junit/hamcrest-core-1.3.jar:$out/classes" \
        org.deseq2.strict.VstRlogGoldenTest --check "$out/$1" > "$1.log" 2>&1
}
check golden || { cat golden.log >&2; exit 1; }
grep -Fxq 'VST/RLOG GOLDEN checked=413345 failedSections=0 scenarios=15' golden.log
cp golden.log check.log
python3 -IB - <<'PY'
import struct, shutil
from pathlib import Path
src = Path('golden')
# Sections: after the magic, type 1 = int32 n + n doubles, 2 = int32 n + n
# int32, 3 = int32 len + bytes, 4 = int32 rows, cols + rows*cols doubles.
def numeric_end(path):
    raw = path.read_bytes()
    pos, last = 4, None
    while pos < len(raw):
        kind = struct.unpack_from('<i', raw, pos)[0]
        pos += 4
        if kind == 4:
            rows, cols = struct.unpack_from('<ii', raw, pos)
            n, pos = rows * cols, pos + 8
        else:
            n, pos = struct.unpack_from('<i', raw, pos)[0], pos + 4
        if kind in (1, 4):
            last = pos + 8 * (n - 1)
        pos += 8 * n if kind in (1, 4) else (4 * n if kind == 2 else n)
    assert pos == len(raw) and last is not None, path
    return last
for name in ('one-bit', 'truncated', 'extra-section'):
    shutil.copytree(src, name)
raw = bytearray(Path('one-bit/vst_b1_p_n1000.bin').read_bytes())
raw[numeric_end(Path('golden/vst_b1_p_n1000.bin'))] ^= 1
Path('one-bit/vst_b1_p_n1000.bin').write_bytes(raw)
raw = Path('truncated/inputs.bin').read_bytes()
Path('truncated/inputs.bin').write_bytes(raw[:-1])
with Path('extra-section/rlog_reuse_default.bin').open('ab') as f:
    f.write(struct.pack('<iid', 1, 1, 0.0))
PY
for name in one-bit truncated extra-section; do
    if check "$name"; then
        printf 'Incorrectly accepted %s\n' "$name" >&2
        exit 1
    fi
done
grep -q 'failedSections=1 ' one-bit.log
grep -q 'failedSections=1 ' extra-section.log
grep -Eq 'EOFException|unexpected end' truncated.log
sha256sum -c jar.sha256
(cd golden && sha256sum -c "$here/vst_rlog_golden.sha256" --quiet)
printf 'VST RLOG PASS (413345 values; three negative controls)\n'
