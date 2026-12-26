#!/usr/bin/env bash
# Offline, Linux x86-64 glibc 2.35, R 4.1.2. Usage: run_polygamma_check.sh JAR NEW_OUTPUT
set -euo pipefail
set -o noclobber
if [[ $# != 2 ]]; then printf 'usage: %s JAR NEW_OUTPUT\n' "$0" >&2; exit 2; fi
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
jar=$(realpath -e -- "$1")
[[ -f "$jar" && "$jar" != *:* ]] || { printf 'invalid JAR\n' >&2; exit 2; }
# An existing directory, including an empty one, is never recycled.
mkdir -- "$2"
out=$(cd -- "$2" && pwd -P)
cd -- "$out"
mkdir classes tmp
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS CLASSPATH LD_PRELOAD
export TMPDIR="$out/tmp" TMP="$out/tmp" TEMP="$out/tmp" LANG=C.UTF-8 LC_ALL=C.UTF-8 TZ=UTC
opts=(-XX:-UsePerfData -Djava.io.tmpdir="$TMPDIR")
sha256sum -- "$jar" > jar.sha256
python3 -I "$here/polygamma_inputs.py" inputs.bin
Rscript --vanilla "$here/polygamma_reference.R" inputs.bin r.bin | tee r.log
javac -J-XX:-UsePerfData -J-Djava.io.tmpdir="$TMPDIR" --release 11 -encoding UTF-8 -proc:none \
    -cp "$jar" -d classes "$here/PolygammaProbe.java"
java "${opts[@]}" -version > java-version.log 2>&1
java "${opts[@]}" -Xmx512m -cp "classes:$jar" PolygammaProbe "$jar" inputs.bin java.bin | tee java.log
sha256sum --check jar.sha256
python3 -I "$here/polygamma_compare.py" inputs.bin r.bin java.bin "$jar" | tee summary.json
