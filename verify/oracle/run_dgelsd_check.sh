#!/usr/bin/env bash
# Linux/WSL: bash run_dgelsd_check.sh JAR NEW_OUTPUT
# DG01: the mixSQP direction step for grid length > 25 (MixSqp.direction:
# solve dispatch + Cholesky-with-shift loop) against Armadillo 10.8.1 solve()
# over the reference LAPACK/BLAS 3.10.0 inside R 4.1.2 (mixsqp 0.3-54
# compute_activeset_searchdir, replicated by dgelsd_direction_oracle.cpp).
set -euo pipefail
[[ $# == 2 ]] || { printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
jar=$(realpath -e -- "$1")
[[ -f "$jar" && "$jar" != *:* ]] || exit 2
mkdir -- "$2"   # never reuse old evidence
out=$(realpath -e -- "$2")
cd -- "$out"
mkdir classes tmp
export LC_ALL=C.UTF-8 TZ=UTC TMPDIR="$out/tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export R_LIBS_USER="${R_LIBS_USER:-$HOME/Rlibs}"
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS CLASSPATH LD_PRELOAD
sha256sum "$jar" > jar.sha256
sha256sum "$here/dgelsd_direction_oracle.cpp" "$here/gen_dgelsd_oracle.R" "$here/gen_dgelsd_oracle_ext.R" \
          "$here/dgelsd_direction_standalone.cpp" "$here/DgelsdDirectionCheck.java" \
          "$here/dgelsd_corpus.py" "$here/run_dgelsd_check.sh" > sources.sha256
java -version > java-version.log 2>&1

# 1) Reference corpus, regenerated live: 140 original cases (20 sizes x 7
#    structures) + 132 extended cases (12 sizes x 11 structures, crossing the
#    DGEBRD blocking thresholds). The pinned digest binds every regenerated bit.
Rscript --vanilla "$here/gen_dgelsd_oracle.R" "$here/dgelsd_direction_oracle.cpp" "$out/gen_orig" > oracle_orig.log 2>&1
grep -q '^ORACLE_GEN_DONE' oracle_orig.log
Rscript --vanilla "$here/gen_dgelsd_oracle_ext.R" "$here/dgelsd_direction_oracle.cpp" "$out/gen_ext" \
        "$out/gen_orig/oracle_cases.bin" > oracle_ext.log 2>&1
grep -q '^EXT_ORACLE_GEN_DONE' oracle_ext.log
python3 -IB "$here/dgelsd_corpus.py" setcount "$out/gen_ext/oracle_cases.bin" 272
printf '%s  %s\n' 980e08ec156c4d2526caf2d0d628e99082ced97f32a46a5c7dbd9467fcd14072 \
    "$out/gen_ext/oracle_cases.bin" > oracle.sha256
sha256sum --check oracle.sha256

# 2) A plain g++ build over the same Armadillo headers must reproduce the
#    Rcpp oracle byte for byte (ties the reference to the compiled library).
g++ -O2 -std=c++11 -I/usr/lib/R/site-library/RcppArmadillo/include -I/usr/lib/R/site-library/Rcpp/include \
    -o direction_standalone "$here/dgelsd_direction_standalone.cpp" -llapack -lblas
./direction_standalone "$out/gen_ext/oracle_cases.bin" "$out/standalone.bin" 2> standalone.log
cmp "$out/gen_ext/oracle_cases.bin" "$out/standalone.bin"
printf 'STANDALONE_GPP_MATCHES_RCPP_ORACLE_BYTE_FOR_BYTE\n' > standalone-check.log

# 3) Verified/open split (frozen scan of 2026-12-15). The open cases are the
#    ones whose reference solution hinges on the last bit of a secular-equation
#    root (DLAED6) or whose DGELSD status the port cannot reproduce; the port
#    must refuse them, never answer.
PASS_ORIG="0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,36,37,38,40,41,43,44,45,47,48,50,51,52,54,55,57,58,59,61,62,64,65,66,68,69,71,72,73,75,76,78,79,80,82,83,85,86,87,89,90,92,93,94,96,97,100,101,103,104,106,107,108,110,111,113,114,115,117,118,120,121,122,124,125,127,128,129,131,132,135,136,138,139"
PASS_EXT="1,2,3,5,6,8,10,11,12,13,14,15,16,17,18,19,20,21,23,24,25,27,28,30,32,34,35,36,38,39,41,43,45,46,47,49,50,52,54,56,57,58,60,61,63,65,67,68,69,71,72,74,76,78,79,80,82,83,85,87,90,91,93,94,96,101,102,104,105,107,112,113,115,116,118,123,124,126,127,129"
python3 -IB "$here/dgelsd_corpus.py" split "$out/gen_ext/oracle_cases.bin" "$out/verified.bin" "$out/open.bin" \
        "$PASS_ORIG" "$PASS_EXT"
printf '%s  %s\n%s  %s\n' 48925e685f65af1668eda1b3bdff4c9b4106fb396b9e3a5ed67790e9c18f6d31 "$out/verified.bin" \
        25d5c2aa660c0ed0150ca86330b1eb1684624d66fa7a96cb635b8ded08b6d95c "$out/open.bin" > split.sha256
sha256sum --check split.sha256

# 4) Verified corpus: every matrix and solution value bit for bit.
javac --release 11 -proc:none -encoding UTF-8 -cp "$jar" -d "$out/classes" "$here/DgelsdDirectionCheck.java"
check() { java -Djava.io.tmpdir="$TMPDIR" -cp "$out/classes:$jar" org.deseq2.math.DgelsdDirectionCheck "$@"; }
status=0
check verified.bin > check.log 2>&1 || status=$?
grep -v '^case=' check.log

# 5) Open corpus: every case must raise the stable refusal.
check --refuse open.bin > refuse.log 2>&1 || status=$?
grep -v '^REFUSED case=' refuse.log || true

# 6) Negative controls (always run, against separate fresh files).
python3 -IB - <<'PY'
from pathlib import Path
import struct
raw = bytearray(Path('verified.bin').read_bytes())
n = struct.unpack_from('<i', raw, 0)[0]
off = 4
for c in range(n):
    cn = struct.unpack_from('<i', raw, off)[0]
    hdr = 4 + 4 + 8 + 4 + 4 + 4 + 4 + 8 + 8
    if c == 0:
        pstart = off + hdr + 8*cn*cn + 8*cn + 8*cn*cn
    off += hdr + 8*cn*cn + 8*cn + 8*cn*cn + 8*cn
raw[pstart + 7] ^= 1                      # lowest bit of the first reference solution value
Path('one-bit.bin').write_bytes(bytes(raw))
Path('truncated.bin').write_bytes(bytes(raw[:-1]))
PY
if check one-bit.bin > one-bit.log 2>&1; then
    printf 'FAIL: accepted a flipped solution bit\n' >&2; exit 1
fi
grep -q '^MISMATCH case=0 .*p(' one-bit.log
if check truncated.bin > truncated.log 2>&1; then
    printf 'FAIL: accepted a truncated corpus\n' >&2; exit 1
fi
grep -Eq 'BufferUnderflowException' truncated.log
# the refusal gate must not pass a corpus that the port answers bit for bit
if check --refuse verified.bin > refuse-negative.log 2>&1; then
    printf 'FAIL: refusal gate accepted the verified corpus\n' >&2; exit 1
fi
grep -Fxq 'REFUSE_FAILED' refuse-negative.log
grep -Eq '^REFUSED cases=0 accepted=188 wrong=0$' refuse-negative.log
printf 'DG01 rejected one-bit, truncated and a wrong-way refusal corpus\n'

sha256sum --check jar.sha256 sources.sha256 oracle.sha256 split.sha256
if (( status != 0 )); then
    printf 'FAIL: DG01 comparison failed, see %s/check.log and refuse.log\n' "$out" >&2
    exit "$status"
fi
grep -Fxq 'TOTAL: values compared 826474, mismatches 0' check.log
grep -Fxq 'CHECK_OK' check.log
grep -Fxq 'REFUSED cases=84 accepted=0 wrong=0' refuse.log
grep -Fxq 'REFUSE_OK' refuse.log
printf 'DG01 PASS (188 bit-exact cases, 84 refused cases, three negative controls)\n'
