#!/usr/bin/env python3
"""T11 strict: bit-level agreement of the dispersion columns (Java vs R).

For every corpus case and contrast, compares
  verify/corpus/<case>/ref/<contrast>_dispersions.csv   (R DESeq2 1.34.0)
with
  verify/java/<case>/<contrast>_dispersions.csv         (Java)
column by column. Both files are written as 17-significant-digit numbers, so
equal strings mean identical doubles (apart from the NA/NaN spelling).

Reports, per column: bit-identical rate, max relative error, and how many
values fall into each relative-error bucket.

Usage: python3 compare_disp_bits.py [--case NAME] [--top N]
"""
import argparse
import csv
import glob
import os
import sys

VERIFY = os.path.dirname(os.path.abspath(__file__))
COLS = ["dispGeneEst", "dispFit", "dispMAP"]


def norm(v):
    """ cell text without csv quoting / padding: equal strings == equal doubles """
    return v.strip().strip('"').strip()


def parse(v):
    v = norm(v)
    if v in ("NA", "NaN", "nan"):
        return None
    return float(v)


def relerr(a, b):
    d = abs(a - b)
    m = max(abs(a), abs(b))
    return d / m if m > 0 else 0.0


def compare_case(case, rows_out, verbose_top):
    ref_dir = os.path.join(VERIFY, "corpus", case, "ref")
    java_dir = os.path.join(VERIFY, "java", case)
    stats = {c: [0, 0, 0.0, 0, 0, 0, 0] for c in COLS}   # n, same, worst, >1e-12, >1e-9, >1e-6, nafail
    worst_rows = []
    for ref in sorted(glob.glob(os.path.join(ref_dir, "*_dispersions.csv"))):
        name = os.path.basename(ref)
        java = os.path.join(java_dir, name)
        if not os.path.exists(java):
            continue
        with open(ref, newline="") as f:
            r = list(csv.reader(f))
        with open(java, newline="") as f:
            j = list(csv.reader(f))
        if len(r) != len(j):
            print("ROWCOUNT MISMATCH", case, name, len(r), len(j))
            continue
        for k in range(1, len(r)):
            for ci, c in enumerate(COLS, start=1):
                a = parse(r[k][ci])
                b = parse(j[k][ci])
                st = stats[c]
                if a is None and b is None:
                    st[0] += 1
                    st[1] += 1
                    continue
                if a is None or b is None:
                    st[0] += 1
                    st[6] += 1
                    continue
                st[0] += 1
                if norm(r[k][ci]) == norm(j[k][ci]):
                    st[1] += 1
                    continue
                e = relerr(a, b)
                if e > st[2]:
                    st[2] = e
                if e > 1e-12:
                    st[3] += 1
                if e > 1e-9:
                    st[4] += 1
                if e > 1e-6:
                    st[5] += 1
                if len(worst_rows) < 400:
                    worst_rows.append((e, name, r[k][0], c, a, b))
    for c in COLS:
        st = stats[c]
        if st[0] == 0:
            continue
        rows_out.append((case, c, st[0], st[1], st[2], st[3], st[4], st[5], st[6]))
    if verbose_top:
        worst_rows.sort(reverse=True)
        for e, name, g, c, a, b in worst_rows[:verbose_top]:
            print("   worst %.3e %s %s %s R=%.17g J=%.17g" % (e, name, g, c, a, b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default=None)
    ap.add_argument("--top", type=int, default=0)
    a = ap.parse_args()
    rows = []
    cases = sorted(os.listdir(os.path.join(VERIFY, "corpus")))
    for case in cases:
        if a.case and case != a.case:
            continue
        if not os.path.isdir(os.path.join(VERIFY, "corpus", case, "ref")):
            continue
        compare_case(case, rows, a.top if (a.case or a.top) else 0)
    print("%-20s %-11s %7s %8s %10s %8s %8s %8s %6s" % (
        "case", "column", "n", "bit-ident", "max_relerr", ">1e-12", ">1e-9", ">1e-6", "nafail"))
    tot = {}
    for case, c, n, same, worst, b12, b9, b6, naf in rows:
        print("%-20s %-11s %7d %7.3f%% %10.2e %8d %8d %8d %6d" % (
            case, c, n, 100.0 * same / n, worst, b12, b9, b6, naf))
        t = tot.setdefault(c, [0, 0, 0.0, 0, 0, 0, 0])
        t[0] += n
        t[1] += same
        t[2] = max(t[2], worst)
        t[3] += b12
        t[4] += b9
        t[5] += b6
        t[6] += naf
    print("-" * 100)
    for c in COLS:
        t = tot.get(c)
        if t and t[0]:
            print("%-20s %-11s %7d %7.3f%% %10.2e %8d %8d %8d %6d" % (
                "TOTAL", c, t[0], 100.0 * t[1] / t[0], t[2], t[3], t[4], t[5], t[6]))


if __name__ == "__main__":
    main()
