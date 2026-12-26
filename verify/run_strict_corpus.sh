#!/usr/bin/env bash
# Verify one supplied JAR against the fixed 30-case numeric corpus.
# Does not regenerate reference data, build, or reuse old Java output.
# Usage: bash verify/run_strict_corpus.sh JAR NEW_OUTPUT [DATA_ROOT]
# On Git Bash with Windows CPython, set STRICT_PYTHON=py.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
[[ $# -eq 2 || $# -eq 3 ]] || { printf 'usage: %s JAR NEW_OUTPUT [DATA_ROOT]\n' "$0" >&2; exit 2; }
JAR="$(realpath "$1")"
OUT="$2"
DATA_ROOT="$(cd "${3:-$ROOT}" && pwd)"
[[ -f "$JAR" ]] || { printf 'missing JAR\n' >&2; exit 2; }
[[ ! -e "$OUT" ]] || { printf 'output already exists: %s\n' "$OUT" >&2; exit 2; }
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
JAVA="${STRICT_JAVA:-java}"
PYTHON="${STRICT_PYTHON:-python3}"
cd "$ROOT"

"$PYTHON" -IB - "$ROOT" "$DATA_ROOT" "$JAR" "$OUT" <<'PY'
import hashlib,importlib.util,json,pathlib,sys
code,root,jar,out=map(pathlib.Path,sys.argv[1:])
spec=importlib.util.spec_from_file_location('strict',code/'verify/compare_strict.py')
mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
lock,_,_=mod.frozen_files(code)
mod.verify_hashes(root,lock['files'])
seen={p.name for p in (root/'verify/corpus').iterdir() if (p/'counts.csv').is_file()}
if seen!=set(mod.CASES): raise ValueError('Corpus manifest changed')
profiles={}
for case in mod.CASES:
    profiles[case]='quoted' if case in ('apple85','apple107','apple128','apple145') else 'main'
    directory=root/'verify/corpus'/case
    present={p.name for p in directory.iterdir()} & {'counts.csv','sample_info.csv','annotation.csv'}
    if present!=set(mod.expected_inputs(case)): raise ValueError('Corpus metadata mismatch: '+str(directory))
    refs={p.name for p in (directory/'ref').glob('*.csv')}
    if refs!=set(mod.expected_files(case)): raise ValueError('Reference file set mismatch: '+str(directory))
(out/'manifest.json').write_text(json.dumps({'scope':'30-case numeric corpus, not full release',
    'jar_sha256':hashlib.sha256(jar.read_bytes()).hexdigest(),'inputs':lock['files'],'profiles':profiles},indent=2)+'\n', encoding='utf-8', newline='\n')
(out/'cases.txt').write_bytes(('\n'.join(mod.CASES)+'\n').encode('ascii'))
PY
"$JAVA" -version > "$OUT/java-version.log" 2>&1
while IFS= read -r name; do
    profile=main
    case "$name" in apple85|apple107|apple128|apple145) profile=quoted ;; esac
    args=("$DATA_ROOT/verify/corpus/$name/counts.csv" "$OUT/$name")
    si="$DATA_ROOT/verify/corpus/$name/sample_info.csv"
    [[ ! -f "$si" ]] || args+=("$si")
    printf 'STRICT RUN %s profile=%s\n' "$name" "$profile"
    if "$JAVA" -Xmx4g -Ddeseq2.csv.profile="$profile" -Ddeseq2.factorial.reference=true \
        -Xlog:class+load=info,class+init=info -cp "$JAR" org.deseq2.DESeqAnalysis \
        "${args[@]}" > "$OUT/$name.run.log" 2>&1; then
        printf '%s\t0\n' "$name" >> "$OUT/status.tsv"
    else
        rc=$?
        printf '%s\t%s\n' "$name" "$rc" >> "$OUT/status.tsv"
        exit "$rc"
    fi
done < "$OUT/cases.txt"
"$PYTHON" -I - "$DATA_ROOT" "$JAR" "$OUT" <<'PY'
import hashlib,json,pathlib,re,sys
root,jar,out=map(pathlib.Path,sys.argv[1:])
m=json.loads((out/'manifest.json').read_text())
if hashlib.sha256(jar.read_bytes()).hexdigest()!=m['jar_sha256']: raise ValueError('JAR changed during run')
for p,digest in m['inputs'].items():
    if hashlib.sha256((root/p).read_bytes()).hexdigest()!=digest: raise ValueError('Input/reference changed: '+p)
for case in m['profiles']:
    text=(out/(case+'.run.log')).read_text(errors='replace')
    classes=re.findall(r'\[class,load\s*\]\s+(\S+)\s+source:',text)
    if not classes: raise ValueError('Missing class-load evidence: '+case)
    bad=[c for c in classes if c.startswith(('dev.ludovic.netlib.','org.netlib.','com.github.fommil.netlib.'))
         and any(t in c.rsplit('.',1)[-1] for t in ('InstanceBuilder','JNI','Native'))]
    if bad: raise ValueError('Forbidden backend path: '+case+': '+str(bad))
print('EXECUTED CORPUS BACKEND CHECK PASS')
PY
"$PYTHON" -I "$ROOT/verify/compare_strict.py" --root "$DATA_ROOT" --java-root "$OUT" \
    --report "$OUT/strict.json"
