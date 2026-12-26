#!/usr/bin/env bash
# WSL/Linux, R 4.1.2 / DESeq2 1.34.0. No output is written into the repository.
# Usage: bash <this-file> <absolute-repository> <new-absolute-output-directory>
set -euo pipefail
root=$(realpath "${1:?expected absolute repository path}")
out=$(realpath "${2:?expected a new absolute output directory outside the repository}")
case "$out/" in
    "$root/"*|/mnt/j/*) printf 'Output must be outside the repository and J drive\n' >&2; exit 2 ;;
esac
mkdir -p "$out/classes" "$out/tmp"
export TMPDIR="$out/tmp" TMP="$out/tmp" TEMP="$out/tmp"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset LD_PRELOAD
run() {
    local label=$1
    shift
    printf 'RUN %s\n' "$label"
    set +e
    "$@" 2>&1 | tee "$out/$label.log"
    local codes=("${PIPESTATUS[@]}")
    set -e
    printf '%s exit=%s log_exit=%s\n' "$label" "${codes[0]}" "${codes[1]}" | tee -a "$out/exit-codes.log"
    if (( codes[0] != 0 )); then return "${codes[0]}"; fi
    return "${codes[1]}"
}
run versions java -version
run oracle Rscript --vanilla "$root/verify/oracle/r_chisquare_bits_oracle.R" "$root" "$out"
run compile javac -encoding UTF-8 --release 11 -cp "$root/lib/commons-math3-3.6.1.jar" \
    -sourcepath "$root/src/main/java" -d "$out/classes" \
    "$root/src/main/java/org/deseq2/math/RChiSquare.java" \
    "$root/verify/oracle/RChiSquareBitsCheck.java"
cp "$root/src/main/java/org/deseq2/math/glibc_log_data.bin" "$out/classes/org/deseq2/math/"
run positive java -cp "$out/classes:$root/lib/commons-math3-3.6.1.jar" \
    RChiSquareBitsCheck "$out/rchisq.bits"
# Corrupt a genuine ordinary, nonzero, nonunit result by one raw bit. The
# independently launched checker must exit nonzero with a numerical assertion.
python3 -I - "$out" <<'PY'
from pathlib import Path
import struct
import sys
out = Path(sys.argv[1])
data = bytearray((out / "rchisq.bits").read_bytes())
magic, n = struct.unpack_from("<ii", data)
assert magic == 4121340
for i in range(n):
    category = struct.unpack_from("<d", data, 8 + 8 * (2 * n + i))[0]
    offset = 8 + 8 * (3 * n + i)
    p = struct.unpack_from("<d", data, offset)[0]
    if category == 4 and 0 < p < 1:
        bits, = struct.unpack_from("<Q", data, offset)
        struct.pack_into("<Q", data, offset, bits ^ 1)
        print(f"CORRUPT i={i} expected_offset={offset} xor=1")
        break
else:
    raise AssertionError("No ordinary nontrivial probability to corrupt")
(out / "rchisq-negative.bits").write_bytes(data)
PY
if run negative java -cp "$out/classes:$root/lib/commons-math3-3.6.1.jar" \
    RChiSquareBitsCheck "$out/rchisq-negative.bits"; then
    printf 'NEGATIVE CONTROL FAILED: corrupted oracle accepted\n' >&2
    exit 1
else
    rc=$?
fi
if ! grep -q 'MISMATCH .*category=ordinary' "$out/negative.log" || \
   ! grep -q 'AssertionError: RChiSquare oracle mismatches: 1$' "$out/negative.log"; then
    printf 'NEGATIVE CONTROL FAILED: missing one-bit numerical rejection\n' >&2
    exit 1
fi
printf 'NEGATIVE_CONTROL expected_nonzero=%s; confirmed one raw-bit rejection\n' "$rc" | tee -a "$out/exit-codes.log"
printf 'RCHISQ_SUITE_PASS artifacts=%s\n' "$out"
