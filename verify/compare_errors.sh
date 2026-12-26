#!/usr/bin/env bash
# Error-path audit (M10): run Java and R on the malformed corpus_errors inputs,
# compare observed exit codes against the documented expectations in
# verify/errors_manifest.csv. The manifest IS the difference list (M2): stderr
# wording is divergent-by-design and NOT compared byte-wise.
#
# Output contract: "ERRPASS=x ERRFAIL=y ERRSKIP=z" machine line.
# Usage: verify/compare_errors.sh [--observe]   (--observe just prints behavior)
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
ROOTW="$(echo "$ROOT" | sed -e 's|^/\([A-Za-z]\)/|/mnt/\L\1/|' -e 's|^\([A-Za-z]\):|/mnt/\L\1|' -e 's|\\|/|g')"
MANIFEST="verify/errors_manifest.csv"
OBSERVE=0
[ "${1:-}" = "--observe" ] && OBSERVE=1

expect_of() { # case_name side -> fail|ok
    awk -F, -v c="$1" -v col="$2" '$1==c {print $col}' "$MANIFEST" | head -1
}

PASS=0; FAIL=0; SKIP=0
for case_dir in verify/corpus_errors/*/; do
    name="$(basename "$case_dir")"
    counts="$case_dir/counts.csv"
    [ -f "$counts" ] || counts="$case_dir/MISSING_ON_PURPOSE"

    jrc=0; java -Xmx4g -Ddev.ludovic.netlib.blas.nativeLibPath=/nonexistent \
        -cp "build/classes;lib/*" org.deseq2.DESeqAnalysis \
        "$counts" "verify/java_errors/$name" >"verify/work/err_$name.java.log" 2>&1 || jrc=$?
    rrc=0
    MSYS_NO_PATHCONV=1 wsl.exe -e bash -c \
        "Rscript '${ROOTW}/verify/gen_reference.R' '${ROOTW}/verify/corpus_errors/$name'" \
        >"verify/work/err_$name.ref.log" 2>&1 || rrc=$?

    jexp="$(expect_of "$name" 2)"; rexp="$(expect_of "$name" 3)"
    [ -z "$jexp" ] && { echo "ERRSKIP $name: not in manifest"; SKIP=$((SKIP+1)); continue; }

    # nonzero exit -> "fail"; zero -> "ok"
    jgot=$([ "$jrc" -ne 0 ] && echo fail || echo ok)
    rgot=$([ "$rrc" -ne 0 ] && echo fail || echo ok)
    if [ "$OBSERVE" = 1 ]; then
        jmsg="$(head -1 "verify/work/err_$name.java.log" | cut -c1-100)"
        rmsg="$(MSYS_NO_PATHCONV=1 wsl.exe -e bash -c "head -1 '${ROOTW}/verify/work/err_$name.ref.log' | cut -c1-100")"
        echo "OBSERVE $name java=$jgot($jrc) ref=$rgot($rrc)"
        echo "    java: $jmsg"
        echo "    ref : $rmsg"
        continue
    fi
    if [ "$jgot" = "$jexp" ] && [ "$rgot" = "$rexp" ]; then
        echo "ERRPASS $name (java=$jgot ref=$rgot)"
        PASS=$((PASS+1))
    else
        echo "ERRFAIL $name: java expected=$jexp got=$jgot($jrc) ref; expected=$rexp got=$rgot($rrc)"
        FAIL=$((FAIL+1))
    fi
done
echo "ERRTOTAL ERROPASS=$PASS ERRFAIL=$FAIL ERRSKIP=$SKIP"
[ "$FAIL" -eq 0 ]
