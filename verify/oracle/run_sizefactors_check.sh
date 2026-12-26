#!/usr/bin/env bash
# Size-factor family of DESeq2 1.34.0 (ratio, poscounts, locfunc = median or
# mean, geoMeans, controlGenes, normMatrix and type = "iterate" with its
# dispersion and optim stages): the compiled reference package versus the
# port, raw bits. Independent of the normalization, fitdisp and weights oracles.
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
Rscript --vanilla "$here/sizefactors_oracle.R" "$out/sf_oracle.bin" 2>&1 | tail -1 | tee oracle.log
grep -q '^oracle written: ' oracle.log
printf '%s  sf_oracle.bin\n' b11d87184e22cfdff4f9c36148d4c6c21261690eb929afe3407dcda2c5af13c8 > oracle.sha256
sha256sum -c oracle.sha256
javac --release 11 -proc:none -encoding UTF-8 -nowarn -cp "$jar" -d classes "$here/SizeFactorsBitsCheck.java"
check() { java -cp "$jar:$out/classes" org.deseq2.analysis.SizeFactorsBitsCheck "$out/$1"; }
check sf_oracle.bin | tee check.log
python3 -IB - <<'PY'
import struct
from pathlib import Path
raw = bytearray(Path('sf_oracle.bin').read_bytes())
pos = 0
def i32():
    global pos
    v = struct.unpack_from('<i', raw, pos)[0]
    pos += 4
    return v
def tag():
    global pos
    end = raw.index(0, pos)
    s = raw[pos:end].decode('ascii')
    pos = end + 1
    return s
def record(case, last):
    global pos
    name, kind = tag(), i32()
    if kind == 0:
        n = i32()
        start = pos
        pos += 8 * n
        if n: last.append((start + 8 * (n - 1),))
    else:
        length = i32()
        pos += length
    return name
assert i32() == 0x53464931
ncases = i32()
last = []
for c in range(ncases):
    case = tag()
    g, m = i32(), i32()
    pos += 4 * g * m
    nc = i32()
    pos += 4 * nc
    nl = i32()
    pos += 4 * nl + 8 * g + 8 * g * m
    # full cases end with err.geolen (err.iter1 comes earlier there), errorz
    # ends with err.iter1 and the all-zero matrix case (always last) with nm
    last_tag = 'err.iter1' if case == 'errorz' else ('nm' if c == ncases - 1 else 'err.geolen')
    while record(c, last) != last_tag:
        pass
assert pos == len(raw) and last, (pos, len(raw), last)
Path('truncated.bin').write_bytes(raw[:-1])
# One mantissa bit of the last value of the last numeric record.
raw[last[-1][0]] ^= 1
Path('one-bit.bin').write_bytes(raw)
PY
for name in one-bit truncated; do
    if check "$name.bin" > "$name.log" 2>&1; then
        printf 'Incorrectly accepted %s\n' "$name" >&2
        exit 1
    fi
done
grep -Eq 'AssertionError: SF01 mismatches=[1-9]' one-bit.log
grep -Eq 'EOFException|BufferUnderflowException' truncated.log
grep -Fxq 'SF01 cases=8 checked=32836 differences=0' check.log
grep -Fxq 'SF01 BITS CHECK ALL GREEN' check.log
sha256sum -c jar.sha256 oracle.sha256
printf 'SIZE FACTORS PASS (32836 values; two negative controls)\n'
