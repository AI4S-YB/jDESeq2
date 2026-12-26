#!/usr/bin/env bash
# Usage: ./run_analysis_jar.sh counts.csv sample.info comp.info [auto|true|false] [refAtFirst]
# The current directory receives the tables and plots; inputs may be absolute paths.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
jar="$here/build/deseq2-pure-java.jar"
if [[ ! -f "$jar" ]]; then
    printf 'Missing pure JAR. Build with: ant -f build-pure-java.xml pure-java-fat-jar\n' >&2
    exit 1
fi
exec java -Xmx4g -jar "$jar" "$@"
