#!/usr/bin/env python3
"""Bit-level compare of Java MathProbe output against the R reference grid.

grid.tsv lines: func arg(hex) [arg2 arg3] r_result(hex)
Usage: python3 verify/check_math_grid.py verify/work/math_grid.tsv verify/work/java_grid.out
"""
import sys


def fromhex(s):
    # accepts R %a ("0x1.92p+4") and Java Double.toHexString ("0x1.92p4")
    return float.fromhex(s.strip())


def main():
    grid, java_out = sys.argv[1], sys.argv[2]
    with open(java_out) as f:
        java_lines = [ln.strip() for ln in f if ln.strip()]
    total = 0
    bad = 0
    first_bad = []
    with open(grid) as f:
        glines = [ln.rstrip("\n") for ln in f if ln.strip()]
    if len(glines) != len(java_lines):
        print(f"LINE COUNT MISMATCH: grid={len(glines)} java={len(java_lines)}")
        sys.exit(1)
    for g, j in zip(glines, java_lines):
        total += 1
        parts = g.split(" ")
        r_hex = parts[-1]
        rv, jv = fromhex(r_hex), fromhex(j)
        if rv != jv:
            bad += 1
            if len(first_bad) < 15:
                first_bad.append((parts[0], " ".join(parts[1:-1]), r_hex, j))
    print(f"GRID {total} rows, {bad} mismatches")
    for fn, arg, r_hex, j in first_bad:
        print(f"  {fn}({arg}): R={r_hex} J={j}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
