#!/usr/bin/env python3
"""Prepare the DemoTest2 (apple yellow fruit somatic mutation) dataset.

Input : DemoTest2/All.Count.Rename.xls - TAB-delimited TEXT (not binary xls),
        CRLF line endings, 45,116 genes x 24 samples, fractional
        Salmon/RSEM-style counts.

Output (under verify/corpus/):
  apple{85,107,128,145}/  per-stage 6-sample cases:
      counts.csv       gene_id + [BLO r1-r3, KID r1-r3] (ceiling-rounded ints)
      sample_info.csv  sample,group  (ctrl=BLO first, trt=KID second)
                       -> Java/R comparison name: KID_vs_BLO
  apple_factorial/      full 24-sample case for the factorial LRT mode:
      counts.csv       gene_id + all 24 samples (ceiling-rounded ints)
      sample_info.csv  sample,group   (group = genotype+stage, 8 groups)
      annotation.csv   sample,stage,genotype (for the interaction design)

Self-checks: row count, uniqueness, integer conversion, non-negativity,
conversion statistics.
"""

import argparse
import csv
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "DemoTest2", "All.Count.Rename.xls")
STAGES = ["85", "107", "128", "145"]


def read_source(path=SRC):
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header = rows[0]
    assert header[0] == "GeneID", "unexpected ID column: %r" % header[0]
    samples = [s.strip() for s in header[1:]]
    assert len(samples) == 24, "expected 24 samples, got %d" % len(samples)
    assert len(set(samples)) == 24, "duplicate sample names"
    return samples, rows[1:]


def ceil_row(values, stats):
    out = []
    any_frac = False
    for t in values:
        v = float(t)
        if math.isnan(v):
            raise ValueError("NaN in input")
        if v < 0:
            raise ValueError("negative count: %r" % t)
        if v < 1e-4 and v > 0:
            stats["sci_zeroed"] += 1
        c = int(math.ceil(v - 1e-12))
        if abs(v - c) > 1e-9:
            any_frac = True
        out.append(c)
    if any_frac:
        stats["rows_with_fraction"] += 1
    return out


def write_counts(path, header_samples, genes, matrix):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene_id"] + header_samples)
        for gene, row in zip(genes, matrix):
            w.writerow([gene] + row)


def write_sample_info(path, samples, groups):
    with open(path, "w", newline="") as fh:
        fh.write("sample,group" + chr(10))
        for s, g in zip(samples, groups):
            fh.write(s + "," + g + chr(10))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', default=SRC, help='raw tab-delimited count matrix')
    parser.add_argument('--root', default=ROOT, help='data root for verify/corpus')
    args = parser.parse_args()
    samples, raw_rows = read_source(args.source)
    genes = [r[0] for r in raw_rows]
    assert len(genes) == len(set(genes)), "duplicate gene IDs"
    stats = {"rows": len(genes), "rows_with_fraction": 0, "sci_zeroed": 0}
    print("source: %d genes x %d samples" % (len(genes), len(samples)))

    matrix = [ceil_row(r[1:], stats) for r in raw_rows]
    col = {s: i for i, s in enumerate(samples)}
    corpus = os.path.join(args.root, "verify", "corpus")

    for stage in STAGES:
        blo = ["BLO%sr%d" % (stage, r) for r in (1, 2, 3)]
        kid = ["KID%sr%d" % (stage, r) for r in (1, 2, 3)]
        order = blo + kid
        cols = [col[s] for s in order]
        sub = [[row[c] for c in cols] for row in matrix]
        case_dir = os.path.join(corpus, "apple" + stage)
        os.makedirs(case_dir, exist_ok=True)
        write_counts(os.path.join(case_dir, "counts.csv"), order, genes, sub)
        write_sample_info(os.path.join(case_dir, "sample_info.csv"), order,
                          ["BLO"] * 3 + ["KID"] * 3)
        print("apple%-4s: %d genes x 6 samples -> KID_vs_BLO" % (stage, len(genes)))

    fact_dir = os.path.join(corpus, "apple_factorial")
    os.makedirs(fact_dir, exist_ok=True)
    write_counts(os.path.join(fact_dir, "counts.csv"), samples, genes, matrix)
    write_sample_info(os.path.join(fact_dir, "sample_info.csv"), samples,
                      [s[:-2] for s in samples])
    with open(os.path.join(fact_dir, "annotation.csv"), "w", newline="") as fh:
        fh.write("sample,stage,genotype\n")
        for s in samples:
            fh.write("%s,%s,%s\n" % (s, s[3:-2], s[:3]))
    print("apple_factorial: %d genes x 24 samples (8 groups)" % len(genes))

    print("conversion stats: %d/%d rows fractional; %d sci-notation values -> 0"
          % (stats["rows_with_fraction"], stats["rows"], stats["sci_zeroed"]))
    print("PASS")


if __name__ == "__main__":
    sys.exit(main())
