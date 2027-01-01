#!/bin/bash
# Standalone glibc 2.35 x86-64 FMA pow oracle, not a replacement for libm.
set -euo pipefail

usage() {
    printf '%s\n' \
        'Usage: bash build_glibc_pow.sh --source-dir DIR --build-dir NEW_DIR --output NEW_FILE' \
        'Place these files from glibc-source 2.35-0ubuntu3.20 directly in DIR (SHA-256 pinned):' \
        '  sysdeps/ieee754/dbl-64: e_pow.c e_pow_log_data.c e_exp_data.c math_config.h math_err.c' \
        '  sysdeps/x86/fpu:        math-barriers.h' \
        '  include:               math-narrow-eval.h' \
        '  sysdeps/generic:       nan-high-order-bit.h' \
        'Use a new build directory with an existing parent. The new output file' \
        'can be in that build directory or in another existing directory.' \
        'Neither path may be inside DIR. Build files are kept for inspection.' \
        'Build on x86-64 Linux with glibc headers, GCC, GNU coreutils and Python 3.' \
        'The output filesystem must support hard links.' \
        'Running the oracle requires an x86-64 CPU with FMA and AVX2.' \
        'Oracle usage: NEW_FILE [INPUT NEW_RESULT]' \
        'No arguments: stdin/stdout. With two paths: input and a new result file.' \
        'Binary format: little-endian binary64 (x, y) pairs in, one binary64 out per pair.'
}

die() {
    printf 'build_glibc_pow.sh: %s\n' "$*" >&2
    exit 1
}

source_dir= build_dir= output=
while (($#)); do
    case $1 in
        -h|--help) usage; exit 0 ;;
        --source-dir|--build-dir|--output)
            [[ $# -ge 2 && -n $2 && $2 != --* ]] || die "missing value for $1"
            case $1 in
                --source-dir) [[ -z $source_dir ]] || die "duplicate $1"; source_dir=$2 ;;
                --build-dir) [[ -z $build_dir ]] || die "duplicate $1"; build_dir=$2 ;;
                --output) [[ -z $output ]] || die "duplicate $1"; output=$2 ;;
            esac
            shift 2
            ;;
        *) die "unknown argument: $1 (see --help)" ;;
    esac
done
[[ -n $source_dir && -n $build_dir && -n $output ]] || die 'all three options are required (see --help)'
[[ $output != */ ]] || die 'output must name a file, not a directory'

# Resolve the parent, not the final component: an existing symlink (even a
# dangling one) must be rejected rather than following it to a different path.
new_path() {
    local parent name path
    name=$(basename -- "$1")
    [[ $name != / && $name != . && $name != .. ]] || die "not a new path: $1"
    parent=$(dirname -- "$1")
    if [[ -d $parent ]]; then
        parent=$(realpath -e -- "$parent") || die "cannot resolve parent: $1"
    elif [[ -n ${2-} ]]; then
        parent=$(new_path "$parent")
        [[ $parent == "$2" ]] || die "parent is neither an existing directory nor the new build directory: $1"
    else
        die "parent directory does not exist: $1"
    fi
    path=${parent%/}/$name
    [[ ! -e $path && ! -L $path ]] || die "path already exists: $path"
    [[ $path != "${source_dir%/}/"* ]] || die "path is inside the source directory: $path"
    printf '%s\n' "$path"
}

source_dir=$(realpath -e -- "$source_dir") || die 'cannot resolve source directory'
[[ -d $source_dir ]] || die "not a source directory: $source_dir"
build_dir=$(new_path "$build_dir")
output=$(new_path "$output" "$build_dir")
[[ $build_dir != "$output" ]] || die 'build directory and output must be distinct'

# These are the SHA-256 digests of the eight regular files extracted from
# /usr/src/glibc/glibc-2.35.tar.xz (glibc-source 2.35-0ubuntu3.20).  Pinning
# the exact inputs keeps a debug or locally edited source tree out of this
# C oracle; use a separate script for any diagnostic source transformation.
declare -Ar source_hashes=(
    [e_pow.c]=c261607b392a582a6a13e73017ff12f4e55a131d96124d4a1b52bb5464a15e35
    [e_pow_log_data.c]=5884142b12a6420696af4e4f148066d4b77df486a5d65b352c4e9aa770e2af19
    [e_exp_data.c]=b66a754f50e1bd6cd628561e8c7924e15ababba07ffe4a6a3e6c2459c8bd2c49
    [math_config.h]=d8976c33defa72d1c55101de6544e18e369ed568e22bbef888917df700266d81
    [math_err.c]=103443b02479ea1a34dd2b9d8763581496ae9fe366428f5f068066b938cad2b4
    [math-barriers.h]=f6ad90f9149e22246388b98599dac85b404dcbf7ce20b2aedf1a02011958ee3d
    [math-narrow-eval.h]=b4b0309fe44be0cdc4c2a0753ee733b2ba39c043e4caec813a154ab3093aa8b9
    [nan-high-order-bit.h]=a6b7e08c8e81dcdbd5c7be6ea14ffd369ffb0dac4ef7925fbc0f943df9f2bf49
)
verify_sources() {
    local name path actual
    for name in "${!source_hashes[@]}"; do
        path=$1/$name
        [[ -f $path && ! -L $path && -r $path ]] || die "need a readable regular source file: $path"
        actual=$(sha256sum < "$path") || die "cannot hash source file: $path"
        actual=${actual%% *}
        [[ $actual == "${source_hashes[$name]}" ]] || \
            die "source SHA-256 mismatch for $name (expected ${source_hashes[$name]}, got $actual)"
    done
}
command -v sha256sum >/dev/null || die 'sha256sum not found'
verify_sources "$source_dir"
command -v gcc >/dev/null || die 'gcc not found'
command -v python3 >/dev/null || die 'python3 not found'

umask 077
mkdir -- "$build_dir"
work_dir=$(mktemp -d -- "$build_dir/pow.XXXXXXXX")
cd -- "$work_dir"
mkdir sources shim
# Compile a checked snapshot rather than reopening the caller's sources or
# adding their directory to gcc's include path after preflight.
for name in "${!source_hashes[@]}"; do
    cp -P -- "$source_dir/$name" sources/
done
verify_sources sources

# Only math_config.h's hidden declarations need glibc's internal attributes
# (see include/libc-symbols.h). This is deliberately not a replacement for
# glibc's full math_private.h ABI; it supplies only the declaration attribute.
printf '%s\n' '#define attribute_hidden __attribute__ ((visibility ("hidden")))' > shim/math_private.h
# The renamed __pow skips e_pow.c's final alias/compatibility block entirely.
# These empty headers therefore provide no libc behavior; they only satisfy
# source-level includes that are irrelevant to this standalone numerical body.
for header in math-svid-compat.h libm-alias-finite.h libm-alias-double.h; do
    : > "shim/$header"
done

cat > pow.c <<'C'
/* As in sysdeps/x86_64/fpu/multiarch/e_pow-fma.c, rename __pow before
   including the original source; no public libm aliases or IFUNC dispatch. */
#include <float.h>
#include <math.h>
#if !defined(__linux__) || !defined(__x86_64__) || !defined(__FP_FAST_FMA) \
    || !defined(__AVX2__) || FLT_EVAL_METHOD != 0
# error "expected Linux x86-64 with FMA, AVX2 and binary64 evaluation"
#endif
#define __pow oracle_glibc_pow
#include "e_pow.c"
C

cat > main.c <<'C'
#include <stdio.h>

double oracle_glibc_pow(double x, double y);

int main(int argc, char **argv)
{
    FILE *in = stdin, *out = stdout;
    if (argc == 3) {
        in = fopen(argv[1], "rb");
        if (!in) { perror(argv[1]); return 1; }
        out = fopen(argv[2], "wbx");
        if (!out) { perror(argv[2]); return 1; }
    } else if (argc != 1) {
        fprintf(stderr, "Usage: %s [INPUT NEW_RESULT]\n", argv[0]);
        return 2;
    }

    /* Linux x86-64 uses little-endian IEEE-754 binary64 doubles. */
    double pair[2];
    size_t n;
    while ((n = fread(pair, 1, sizeof(pair), in)) == sizeof(pair)) {
        double result = oracle_glibc_pow(pair[0], pair[1]);
        if (fwrite(&result, sizeof(result), 1, out) != 1) {
            perror("writing pow result");
            return 1;
        }
    }
    if (ferror(in)) { perror("reading pow inputs"); return 1; }
    if (n != 0) { fputs("incomplete binary64 input pair\n", stderr); return 1; }
    if (fclose(out) == EOF) { perror("closing pow results"); return 1; }
    return 0;
}
C

# The glibc multiarch Makefile uses -mfma -mavx2 for e_pow-fma.c.
TMPDIR=$work_dir gcc -O2 -mfma -mavx2 -ffp-contract=fast -Werror=implicit-function-declaration \
    -I shim -iquote sources -idirafter sources \
    pow.c sources/e_pow_log_data.c sources/e_exp_data.c \
    sources/math_err.c main.c -o pow-oracle -lm
[[ -f pow-oracle && -s pow-oracle && -x pow-oracle ]] || die 'gcc produced no executable'

# Publish only after gcc succeeds. Complete the copy on the output filesystem
# before atomically linking it into place. Only the exclusive, private staging
# directory is cleaned up; the requested output path is never deleted.
python3 -IB - "$output" <<'PY'
import os
import shutil
import stat
import sys
import tempfile

try:
    target = sys.argv[1]
    with tempfile.TemporaryDirectory(prefix=".pow-oracle.", dir=os.path.dirname(target)) as stage:
        staged_path = os.path.join(stage, "binary")
        with open("pow-oracle", "rb") as binary, open(staged_path, "xb") as staged:
            shutil.copyfileobj(binary, staged)
            staged.flush()
            os.fchmod(staged.fileno(), stat.S_IMODE(os.fstat(binary.fileno()).st_mode))
            os.fsync(staged.fileno())
        # link(2) fails with EEXIST and never overwrites the caller's path.
        os.link(staged_path, target, follow_symlinks=False)
except OSError as exc:
    sys.exit(f"build_glibc_pow.sh: cannot publish oracle: {exc}")
PY
[[ -x $output ]] || die "output is not executable: $output"
printf 'Built pow FMA oracle: %s\n' "$output"
