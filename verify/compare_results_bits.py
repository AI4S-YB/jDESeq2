#!/usr/bin/env python3
"""Bit-level agreement of the results tables (Java vs R DESeq2 1.34.0).

For every corpus case and contrast compares
  verify/corpus/<case>/ref/<contrast>_results.csv   with
  verify/java/<case>/<contrast>_results.csv
column by column (baseMean, log2FoldChange, lfcSE, stat, pvalue, padj).
Both files carry 17-significant-digit numbers, so equal strings mean
identical doubles; NA / NaN on both sides counts as a match.

Reports, per column: bit-identical rate, max relative error (over rows where
both sides are finite and non-zero), and error buckets. The per-case lines
are printed only for cases with at least one non-identical cell.

Usage: python3 compare_results_bits.py [--case NAME] [--all]
"""
import argparse
import csv
import glob
import math
import os

VERIFY = os.path.dirname(os.path.abspath(__file__))
COLS = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]


def norm(v):
    return v.strip().strip('"').strip()


def parse(v):
    v = norm(v)
    if v in ("NA", "NaN", "nan"):
        return None
    return float(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default=None)
    ap.add_argument("--all", action="store_true")
    a = ap.parse_args()

    def new_stats():
        return {c: [0, 0, 0.0, 0, 0, 0, 0] for c in COLS}   # n, same, worst, >1e-12, >1e-9, >1e-6, nafail

    def compare(case):
        stats = new_stats()
        ref_dir = os.path.join(VERIFY, "corpus", case, "ref")
        java_dir = os.path.join(VERIFY, "java", case)
        for ref in sorted(glob.glob(os.path.join(ref_dir, "*_results.csv"))):
            java = os.path.join(java_dir, os.path.basename(ref))
            if not os.path.exists(java):
                continue
            with open(ref, newline="") as f:
                r = list(csv.reader(f))
            with open(java, newline="") as f:
                j = list(csv.reader(f))
            if len(r) != len(j):
                print("ROWCOUNT MISMATCH", case, os.path.basename(ref), len(r), len(j))
                continue
            names = [norm(h) for h in r[0][1:]]
            for ci, c in enumerate(COLS, start=1):
                st = stats[c]
                col = names.index(c) + 1
                for k in range(1, len(r)):
                    rs, js = norm(r[k][col]), norm(j[k][col])
                    if rs == js:
                        st[0] += 1
                        st[1] += 1
                        continue
                    rv, jv = parse(rs), parse(js)
                    st[0] += 1
                    if rv is None or jv is None:
                        st[6] += 1
                        continue
                    e = abs(rv - jv) / max(abs(rv), abs(jv)) if (rv != 0 or jv != 0) else 0.0
                    if e > st[2]:
                        st[2] = e
                    if e > 1e-12:
                        st[3] += 1
                    if e > 1e-9:
                        st[4] += 1
                    if e > 1e-6:
                        st[5] += 1
        return stats

    tot = {}
    cases = sorted(d for d in os.listdir(os.path.join(VERIFY, "corpus"))
                   if os.path.isdir(os.path.join(VERIFY, "corpus", d, "ref")))
    print("%-18s %-16s %8s %8s %10s %8s %8s %8s %7s" % (
        "case", "column", "n", "bit-ident", "max_relerr", ">1e-12", ">1e-9", ">1e-6", "nafail"))
    for case in cases:
        if a.case and case != a.case:
            continue
        stats = compare(case)
        show = a.all or a.case
        for c in COLS:
            st = stats[c]
            t = tot.setdefault(c, [0, 0, 0.0, 0, 0, 0, 0])
            for k in range(7):
                t[k] = (max(t[k], st[k]) if k == 2 else t[k] + st[k])
            if st[0] == 0:
                continue
            if show or st[1] != st[0]:
                print("%-18s %-16s %8d %7.3f%% %10.2e %8d %8d %8d %7d" % (
                    case, c, st[0], 100.0 * st[1] / st[0], st[2], st[3], st[4], st[5], st[6]))
    print("-" * 100)
    for c in COLS:
        t = tot.get(c)
        if t and t[0]:
            print("%-18s %-16s %8d %7.3f%% %10.2e %8d %8d %8d %7d" % (
                "TOTAL", c, t[0], 100.0 * t[1] / t[0], t[2], t[3], t[4], t[5], t[6]))


if __name__ == "__main__":
    main()
