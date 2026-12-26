#!/usr/bin/env bash
# The pure JAR's manifest selects the three-file CLI, not the Swing main.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
jar="$here/build/deseq2-pure-java.jar"
if [[ ! -f "$jar" ]]; then
    printf 'Missing pure JAR. Build with: ant -f build-pure-java.xml pure-java-fat-jar\n' >&2
    exit 1
fi
exec java -Xmx4g -cp "$jar" org.deseq2.gui.DESeqGUI "$@"
