#!/usr/bin/env bash
# Linux/WSL, locked R reference. Does not commit, upload, run a benchmark or touch existing outputs.
set -euo pipefail
[[ $# == 3 ]] || { printf 'usage: %s PURE_JAR REPLAY_DATA_ROOT NEW_OUTPUT\n' "$0" >&2; exit 2; }
root=$(cd "$(dirname "$0")/.." && pwd -P)
jar=$(realpath -e -- "$1")
data=$(realpath -e -- "$2")
out=$(realpath -m -- "$3")
[[ -f "$jar" && -d "$data" && -f "$data/replay.json" && "$out" != *:* && "$jar" != *:* ]] || exit 2
case "$out/" in "$root/"*|"$data/"*) printf 'Output must be outside the repository and replay data\n' >&2; exit 2;; esac
mkdir -- "$out"
export LC_ALL=C.UTF-8 LANG=C.UTF-8 TZ=UTC OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export R_LIBS_USER="${R_LIBS_USER:-$HOME/Rlibs}"
unset LD_PRELOAD CLASSPATH JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS
cd "$root"
sha=$(sha256sum -- "$jar" | cut -d' ' -f1)
sha256sum -- "$jar" > "$out/jar.sha256"
python3 -IB - "$data" "$root" <<'PY'
import hashlib, json, sys
from pathlib import Path
replay, root = map(Path,sys.argv[1:])
lock = json.loads((root/'verify/config/strict-corpus-lock.json').read_bytes())['files']
report = json.loads((replay/'replay.json').read_bytes())
if len(lock)!=343 or report['sha256']!=lock or len(report['commands'])!=7 or any(c['exit_code']!=0 for c in report['commands']):
    raise ValueError('Expected a successful locked 30-case reference replay')
for name, expected in lock.items():
    p = replay/name
    if p.is_symlink() or not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:
        raise ValueError('Changed replay input: '+name)
PY
run() {
    local name=$1 rc=0
    shift
    sha256sum --quiet -c "$out/jar.sha256"
    "$@" > "$out/$name.log" 2>&1 || rc=$?
    printf '%s\t%d\n' "$name" "$rc" >> "$out/exits.tsv"
    if (( rc != 0 )); then printf 'Failed %s: see %s/%s.log\n' "$name" "$out" "$name" >&2; return "$rc"; fi
    sha256sum --quiet -c "$out/jar.sha256"
    printf 'PASS %s\n' "$name"
}
run linux-strict bash verify/run_strict_corpus.sh "$jar" "$out/linux-strict" "$data"
run stages python3 -IB verify/stages/run_stages.py --jar "$jar" --sha256 "$sha" --data-root "$data" --out "$out/stages"
run backend python3 -IB verify/tests/test_pure_java_backend.py --classpath "$jar" --work-dir "$out/backend"
run offline-Linux python3 -IB verify/check_offline_workflow.py --jar "$jar" --out "$out/offline-Linux"
run parallel-Linux python3 -IB verify/check_parallel_workflow.py --jar "$jar" --out "$out/parallel-Linux"
run vm-Linux python3 -IB verify/check_vm_replay.py --jar "$jar" --out "$out/vm-Linux"
run polygamma bash verify/oracle/run_polygamma_check.sh "$jar" "$out/polygamma"
run errors python3 -IB verify/run_error_contract.py --jar "$jar" --out "$out/errors"
for entry in r_dist:dist cooks_cutoff:cooks ma_plot:ma-plots transform_math:transform ashr:ashr normalization:normalization; do
    name=${entry#*:}
    run "$name" bash "verify/oracle/run_${entry%:*}_check.sh" "$jar" "$out/$name"
done
run quantile bash verify/oracle/run_quantile_check.sh "$jar" "$out/dist/reference/rdist.bits" "$out/quantile"
run wald bash verify/oracle/run_wald_check.sh "$jar" "$data" "$out/wald"
run weights bash verify/oracle/run_weights_check.sh "$jar" "$out/weights"
run size-factors bash verify/oracle/run_sizefactors_check.sh "$jar" "$out/size-factors"
run vst-rlog bash verify/oracle/run_vst_rlog_check.sh "$jar" "$out/vst-rlog"
run general-design bash verify/oracle/run_general_design_check.sh "$jar" "$out/general-design"
run dgelsd bash verify/oracle/run_dgelsd_check.sh "$jar" "$out/dgelsd"
for c in constant_expr high_count tiny_rand sparse_peaks; do
    run "extras-$c" python3 -IB verify/check_extended_features.py --case "$c" --data-root "$data" --jar "$jar" --out "$out/extras-$c"
done
for c in constant_expr high_count mid_scale sparse_peaks tiny_rand; do
    run "options-$c" python3 -IB verify/check_pipeline_options.py --case "$c" --data-root "$data" --jar "$jar" --out "$out/options-$c"
done
for c in mid_scale sparse_peaks; do
    run "general-cli-$c" python3 -IB verify/check_general_cli.py --case "$c" --data-root "$data" --jar "$jar" --out "$out/general-cli-$c"
done
run apple-extensions python3 -IB verify/check_apple_features.py --data-root "$data" --jar "$jar" --jar-sha256 "$sha" --out "$out/apple-extensions"
run apple-periods python3 -IB verify/check_apple_periods.py --data-root "$data" --jar "$jar" --jar-sha256 "$sha" --out "$out/apple-periods"
workflow() {
    local name=$1 file=$2 meta=$3 direction=$4
    shift 4
    run "$name" python3 -IB verify/check_original_workflow.py --jar "$jar" --counts "$file" \
        --sample-info "$meta/sample.info" --comp-info "$meta/comp.info" --ref-at-first "$direction" --out "$out/$name" "$@"
}
for direction in true false; do
    workflow "original-$direction" demodata/gene_count_matrix.csv demodata "$direction"
done
for c in constant_expr high_count; do
    workflow "workflow-$c" "$data/verify/corpus/$c/counts.csv" demodata true
done
workflow tsv-fractional verify/fixtures/three-file/counts.tsv verify/fixtures/three-file false --separator tab --pdf-epoch 946684801
for stage in 85 107 128 145; do
    a="$out/inputs-apple$stage"
    python3 -IB - "$stage" "$data/verify/corpus/apple$stage/sample_info.csv" "$a" <<'PY'
import csv,sys
from pathlib import Path
stage,source,dest = sys.argv[1:]
with Path(source).open(encoding='utf-8',newline='') as stream:
    rows = list(csv.reader(stream, strict=True))
expected = [[f'{g}{stage}r{i}',g] for g in ('BLO','KID') for i in (1,2,3)]
if rows != [['sample','group'], *expected]:
    raise ValueError('Unexpected apple sample order')
out = Path(dest)
out.mkdir()
(out/'sample.info').write_bytes(''.join(s+'\tflag\t'+g+'\n' for s,g in expected).encode('ascii'))
(out/'comp.info').write_bytes(b'BLO\tKID\n')
PY
    workflow "original-apple$stage" "$data/verify/corpus/apple$stage/counts.csv" "$a" true
done
run gui-Linux python3 -IB verify/check_gui_workflow.py --jar "$jar" --workflows "$out" --out "$out/gui-Linux"
[[ $(wc -l < "$out/exits.tsv") == 44 ]] || { printf 'Incomplete scientific run\n' >&2; exit 1; }
printf 'SCIENTIFIC CHECKS PASS %s (Linux only; not release sign-off)\n' "$sha"
