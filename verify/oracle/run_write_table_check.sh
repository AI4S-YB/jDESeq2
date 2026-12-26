#!/usr/bin/env bash
# Git Bash driver: frozen R/glibc oracle and JDK 11 in WSL, JDK 21 on Windows.
# Usage: bash /absolute/worktree/verify/oracle/run_write_table_check.sh \
#             /absolute/worktree /absolute/NEW-evidence-directory
# Does not run ant, clean, commit, or the strict numerical corpus.
set -euo pipefail
run() {
    local label=$1
    shift
    printf 'RUN %s' "$label" | tee -a "$out/commands.log"
    printf ' %q' "$@" | tee -a "$out/commands.log"
    printf '\n' | tee -a "$out/commands.log"
    set +e
    "$@" 2>&1 | tee "$out/$label.log"
    local codes=("${PIPESTATUS[@]}")
    set -e
    printf '%s exit=%s log_exit=%s\n' "$label" "${codes[0]}" "${codes[1]}" | tee -a "$out/exit-codes.log"
    if (( codes[0] != 0 )); then return "${codes[0]}"; fi
    return "${codes[1]}"
}
reject() {
    local label=$1 fixture=$2 pattern=$3
    shift 3
    local rc
    if run "$label" "$@" "$fixture"; then
        printf 'FAIL: invalid fixture accepted: %s\n' "$label" >&2
        exit 1
    else rc=$?; fi
    grep -q "$pattern" "$out/$label.log" || { printf 'Wrong rejection: %s\n' "$label" >&2; exit 1; }
    printf 'REJECTION_PASS %s exit=%s\n' "$label" "$rc" | tee -a "$out/exit-codes.log"
}

if [[ ${1-} == --wsl ]]; then
    root=$(realpath "${2:?worktree}")
    out=$(realpath "${3:?output}")
    mkdir "$out/linux11" "$out/linux-tmp"
    export TMPDIR="$out/linux-tmp" TMP="$out/linux-tmp" TEMP="$out/linux-tmp"
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    unset LD_PRELOAD JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS
    run linux-version java -version
    grep -q 'version "11\.' "$out/linux-version.log"
    run oracle Rscript --vanilla "$root/verify/oracle/write_table_oracle.R" "$out"
    run scaling-compile gcc -std=c11 -O2 -Wall -Wextra -o "$out/scaling" \
        "$root/verify/oracle/write_table_scaling.c" -lm
    "$out/scaling" > "$out/powl.bits" 2> "$out/table.bits"
    run scaling-audit python3 -I - "$out" "$root" <<'PY'
from pathlib import Path
from fractions import Fraction
import re, sys
out, root = map(Path, sys.argv[1:])
corrections = {-1: [], 1: []}
lines = (out / 'powl.bits').read_text().splitlines()
assert len(lines) == 647
for line in lines:
    k, sig, e = line.split()
    k, sig, e = int(k), int(sig, 16), int(e)
    value = Fraction(10 ** k) if k >= 0 else Fraction(1, 10 ** -k)
    unit = Fraction(2 ** e) if e >= 0 else Fraction(1, 2 ** -e)
    q = value / unit
    n, r = divmod(q.numerator, q.denominator)
    n += 2 * r > q.denominator or (2 * r == q.denominator and n % 2 == 1)
    if sig != n:
        assert abs(sig - n) == 1
        corrections[sig - n].append(k)
source = (root / 'src/main/java/org/deseq2/analysis/RWriteTable.java').read_text()
for delta, name in [(-1, 'down'), (1, 'up')]:
    array = re.search(r'int\[\] ' + name + r' = \{([^}]+)\}', source).group(1)
    recorded = [int(x) for x in re.findall(r'-?\d+', array)]
    assert recorded == [k for k in corrections[delta] if abs(k) > 27]
    print('POWL_ULP', delta, corrections[delta])
table_lines = (out / 'table.bits').read_text().splitlines()
assert len(table_lines) == 5
for line in table_lines:
    label, k, sig, e = line.split()
    k, sig, e = int(k), int(sig, 16), int(e)
    assert label == 'TABLE' and 23 <= k <= 27
    assert Fraction(sig) * (Fraction(2 ** e) if e >= 0 else Fraction(1, 2 ** -e)) == Fraction.from_float(float(10 ** k))
print('SCALING_AUDIT_PASS powers=647 promoted_table_literals=5 corrections=' + str(sum(map(len, corrections.values()))))
PY
    run golden-regenerate python3 -I "$root/verify/oracle/gen_write_table_tests.py" \
        "$out/write-table.bits" "$out/RWriteTableTest.java"
    run golden-reproducible cmp "$out/RWriteTableTest.java" \
        "$root/src/test/java/org/deseq2/analysis/RWriteTableTest.java"
    run negative-fixtures python3 -I - "$out" "$root" <<'PY'
from pathlib import Path
import runpy, struct, sys
out, root = map(Path, sys.argv[1:])
data = (out / 'write-table.bits').read_bytes()
module = runpy.run_path(str(root / 'verify/oracle/gen_write_table_tests.py'), run_name='oracle_reader')
records = module['read_records'](data)
first = records[0]
p = first['expected_offset']
negative = bytearray(data)
negative[p] ^= 1
(out / 'negative.bits').write_bytes(negative)
(out / 'zero.bits').write_bytes(struct.pack('<4i', 0x52575431, 1, 0, 0x31454e44))
(out / 'truncated.bits').write_bytes(data[:p + len(first['expected']) - 1])
small = bytearray(data[:p + len(first['expected'])])
struct.pack_into('<i', small, 8, 1)
(out / 'trailing.bits').write_bytes(small + struct.pack('<i', 0x31454e44) + b'x')
assert not (out / 'missing.bits').exists()
print('FLIPPED_EXPECTED_BYTE offset=' + str(p) + ' xor=1 case=' + first['id'])
PY
    run linux-compile javac -encoding UTF-8 --release 11 -d "$out/linux11" \
        "$root/src/main/java/org/deseq2/analysis/RWriteTable.java" \
        "$root/verify/oracle/WriteTableBitsCheck.java"
    run linux-positive java -Xmx768m -cp "$out/linux11" WriteTableBitsCheck "$out/write-table.bits"
    reject linux-negative "$out/negative.bits" 'MISMATCH case=mixed_special first_byte=0' \
        java -Xmx768m -cp "$out/linux11" WriteTableBitsCheck
    reject linux-zero "$out/zero.bits" 'Zero oracle cases' java -cp "$out/linux11" WriteTableBitsCheck
    reject linux-truncated "$out/truncated.bits" 'Truncated oracle' java -cp "$out/linux11" WriteTableBitsCheck
    reject linux-trailing "$out/trailing.bits" 'Trailing oracle bytes' java -cp "$out/linux11" WriteTableBitsCheck
    reject linux-missing "$out/missing.bits" 'NoSuchFileException' java -cp "$out/linux11" WriteTableBitsCheck
    run linux-golden-compile javac -encoding UTF-8 --release 11 -cp "$out/linux11:$root/lib/*" \
        -d "$out/linux11" "$root/src/test/java/org/deseq2/analysis/RWriteTableTest.java" \
        "$root/src/test/java/org/deseq2/analysis/RWriteTableApiTest.java"
    run linux-golden java -Djava.io.tmpdir="$out/linux-tmp" -cp "$out/linux11:$root/lib/*" \
        org.junit.runner.JUnitCore org.deseq2.analysis.RWriteTableTest org.deseq2.analysis.RWriteTableApiTest
    printf 'WSL_WRITE_TABLE_PASS\n'
    exit 0
fi

case $(uname -s) in MINGW*|MSYS*|CYGWIN*) ;; *) printf 'Run driver from Git Bash on Windows\n' >&2; exit 2 ;; esac
root=$(cygpath -au "${1:?expected worktree}")
out=$(cygpath -au "${2:?expected a NEW output directory}")
[[ -d "$root" && ! -e "$out" ]] || { printf 'Missing worktree or output already exists\n' >&2; exit 2; }
case "$out/" in "$root/"*|/j/*) printf 'Output must be outside the worktree and J drive\n' >&2; exit 2 ;; esac
mkdir -p "$out"
mkdir "$out/windows21" "$out/windows-tmp"
rootwin=$(cygpath -am "$root")
outwin=$(cygpath -am "$out")
rootwsl=$(MSYS_NO_PATHCONV=1 wsl.exe -e wslpath -u "$rootwin" | tr -d '\r')
outwsl=$(MSYS_NO_PATHCONV=1 wsl.exe -e wslpath -u "$outwin" | tr -d '\r')
export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=$outwin/windows-tmp"
run windows-version java -version
grep -q 'version "21\.' "$out/windows-version.log"
run wsl-suite env MSYS_NO_PATHCONV=1 wsl.exe -e bash \
    "$rootwsl/verify/oracle/run_write_table_check.sh" --wsl "$rootwsl" "$outwsl"
run windows-compile javac -encoding UTF-8 --release 11 -d "$outwin/windows21" \
    "$rootwin/src/main/java/org/deseq2/analysis/RWriteTable.java" \
    "$rootwin/verify/oracle/WriteTableBitsCheck.java"
run windows-positive java -Xmx768m -cp "$outwin/windows21" WriteTableBitsCheck "$outwin/write-table.bits"
reject windows-negative "$outwin/negative.bits" 'MISMATCH case=mixed_special first_byte=0' \
    java -Xmx768m -cp "$outwin/windows21" WriteTableBitsCheck
reject windows-zero "$outwin/zero.bits" 'Zero oracle cases' java -cp "$outwin/windows21" WriteTableBitsCheck
reject windows-truncated "$outwin/truncated.bits" 'Truncated oracle' java -cp "$outwin/windows21" WriteTableBitsCheck
reject windows-trailing "$outwin/trailing.bits" 'Trailing oracle bytes' java -cp "$outwin/windows21" WriteTableBitsCheck
reject windows-missing "$outwin/missing.bits" 'NoSuchFileException' java -cp "$outwin/windows21" WriteTableBitsCheck
printf 'WRITE_TABLE_SUITE_PASS Windows_JDK21 WSL_JDK11 artifacts=%s\n' "$outwin" | tee "$out/result.log"
