#!/usr/bin/env bash
# Observation weights in the DESeq2 core (fitBeta, fitDisp, fitDispGrid and
# fitNbinomGLMs with optim): the compiled reference package versus the port,
# raw bits. Independent of the unweighted fitbeta/fitdisp oracles.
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
Rscript --vanilla "$here/weights_core_oracle.R" "$out/weights_core.bits" 2>&1 | tail -1 | tee oracle.log
grep -q '^WEIGHTS_CORE_ORACLE_OK ' oracle.log
printf '%s  weights_core.bits
' d956e4bcc9afbea51934b8c693e36fc157cc1e9dea8acf025c5dba81e01d9187 > oracle.sha256
sha256sum -c oracle.sha256
javac --release 11 -proc:none -encoding UTF-8 -nowarn -cp "$jar" -d classes "$here/WeightsCoreBitsCheck.java"
check() { java -cp "$jar:$out/classes" org.deseq2.analysis.WeightsCoreBitsCheck "$out/$1" "${2:-20}"; }
check weights_core.bits | tee check.log
python3 -IB - <<'PY'
from pathlib import Path
raw = bytearray(Path('weights_core.bits').read_bytes())
Path('truncated.bits').write_bytes(raw[:-1])
# The last value is the log likelihood of the last intercept-only row: flip one mantissa bit.
raw[-1] ^= 1
Path('one-bit.bits').write_bytes(raw)
PY
for name in one-bit truncated; do
    if check "$name.bits" > "$name.log" 2>&1; then
        printf 'Incorrectly accepted %s\n' "$name" >&2
        exit 1
    fi
done
grep -q 'AssertionError: weights core mismatch: [1-9]' one-bit.log
grep -Eq 'BufferUnderflowException|Invalid header' truncated.log
grep -Fxq 'weights core check: designs=14 genesPerDesign=60 values=125714  A.beta=0  A.betaVar=0  A.hat=0  A.dev=0  A.iter=0  A.cNum=0  A.cDenom=0  B.initial_lp=0  B.initial_dlp=0  B.last_lp=0  B.last_dlp=0  B.log_alpha=0  B.last_change=0  B.iter=0  B.iter_accept=0  B.grid=0  B.singular=0  C.betaMatrix=0  C.betaSE=0  C.betaConv=0  C.mu=0  C.betaIter=0  C.hat=0  C.logLike=0  ALL BIT-EXACT' check.log
sha256sum -c jar.sha256 oracle.sha256
printf 'WEIGHTS CORE PASS (125714 values; two negative controls)\n'
