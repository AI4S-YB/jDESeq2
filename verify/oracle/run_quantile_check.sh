#!/usr/bin/env bash
# Supplement run_r_dist_check.sh, retaining the original RDIS v1 file unchanged.
set -euo pipefail
[[ $# == 3 ]] || { printf 'usage: %s JAR RDIS_V1_BITS NEW_OUTPUT\n' "$0" >&2; exit 2; }
here=$(cd "$(dirname "$0")" && pwd)
jar=$(realpath -e "$1")
legacy=$(realpath -e "$2")
[[ -f "$jar" && -f "$legacy" && "$jar" != *:* ]] || exit 2
mkdir "$3"
out=$(realpath -e "$3")
cd "$out"
mkdir classes
export LC_ALL=C.UTF-8 TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS CLASSPATH LD_PRELOAD
sha256sum "$jar" > jar.sha256
printf '%s  %s\n' b7b8950cb9b33bb207aa1b2217e99e125cf0e29c92b3604854a0b9037997ca81 "$legacy" > input.sha256
sha256sum -c input.sha256
Rscript --vanilla "$here/qf_bits_oracle.R" "$legacy" "$out/qf02.bits" | tee oracle.log
printf '%s  qf02.bits\n' 3604472150ea61b5d88e798ba6999ee45ae4a644068a91b5c467978d43c555f8 > oracle.sha256
sha256sum -c oracle.sha256
javac --release 11 -proc:none -encoding UTF-8 -cp "$jar" -d classes "$here/QuantileBitsCheck.java"
check() { java -Ddeseq2.rdist.coverage=true -cp "$jar:$out/classes" org.deseq2.math.QuantileBitsCheck "$legacy" "$1"; }
check qf02.bits | tee check.log
python3 -IB - <<'PY'
from pathlib import Path
raw = bytearray(Path('qf02.bits').read_bytes())
Path('truncated.bits').write_bytes(raw[:-1])
# First supplemental log-probability result: mutate only its least significant bit.
raw[12 + 48*447732 + 47] ^= 1
Path('one-bit.bits').write_bytes(raw)
PY
for name in one-bit truncated; do
    if check "$name.bits" > "$name.log" 2>&1; then
        printf 'Incorrectly accepted %s\n' "$name" >&2
        exit 1
    fi
done
grep -Fxq 'QF02 grouped=447732 supplemental=77940 aux=87085 differences=0' check.log
grep -q 'Quantile raw-bit differences=1$' one-bit.log
grep -q 'Invalid QF02 header or length' truncated.log
sha256sum -c jar.sha256 input.sha256 oracle.sha256
printf 'QF02 PASS (independent grouped R calls and two negative controls; RDIS nominal flags invalid)\n'
