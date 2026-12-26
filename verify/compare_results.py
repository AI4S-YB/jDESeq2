#!/usr/bin/env python3
"""Differential comparator for DESeq2 Java vs R reference outputs.

Compares verify/java/<case>/ against verify/corpus/<case>/ref/ per comparison
per metric, applying the canonical tolerances in verify/config/tolerances.csv.

Output contract (machine-parseable, mirrors tracy-java run_all):
  CASE <name>: PASS=x FAIL=y SKIP=z
  ...
  TOTAL PASS=x FAIL=y SKIP=z
Exit code: 0 if FAIL==0, else 1.

Stdlib only (python3 >= 3.8, runs in WSL).
"""

import argparse
import csv
import json
import math
import os
import sys

COMPARISONS = ["J15_vs_J21", "T15_vs_T21", "J15_vs_T15", "J21_vs_T21"]
RESULTS_METRICS = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
DISPERSION_METRICS = ["dispGeneEst", "dispFit", "dispMAP"]
PFLOOR = 1e-300  # p-value clamp for log-space comparison
ALPHA = 0.05     # biological significance threshold


def parse_tolerances(path):
    tol = {}
    with open(path) as f:
        for row in csv.DictReader(r for r in f if not r.startswith("#")):
            row = {k.strip(): v.strip() for k, v in row.items()}
            tol[row["metric"]] = {
                "type": row["type"],
                "tol": float(row["tol"]),
                "floor": float(row["floor"]),
                "pass_rate": float(row["pass_rate"]),
                "applies": row["applies"],
            }
    return tol


def read_csv_rows(path):
    """Read a results-style CSV -> (headers, {key: {col: float}}). NaN for empty/NaN/NA."""
    if not os.path.exists(path):
        return None
    with open(path) as f:
        reader = csv.reader(f)
        header = next(reader, None)
        if header is None:
            return ([], {})
        rows = {}
        for parts in reader:
            if not parts:
                continue
            key = parts[0].strip()
            vals = {}
            for i, col in enumerate(header[1:], start=1):
                raw = parts[i].strip() if i < len(parts) else ""
                vals[col] = parse_float(raw)
            rows[key] = vals
        return (header[1:], rows)


def parse_float(raw):
    if raw in ("", "NaN", "NA", "nan"):
        return math.nan
    try:
        return float(raw)
    except ValueError:
        return math.nan


def read_size_factors(path):
    _, rows = read_csv_rows(path) or (None, None)
    if rows is None:
        return None
    return rows


def compare_values(jv, rv, spec):
    """Return (ok, err) for one java/ref value pair under a tolerance spec."""
    if math.isnan(jv) and math.isnan(rv):
        return True, 0.0
    if math.isnan(jv) or math.isnan(rv):
        return False, math.inf
    t = spec["type"]
    if t == "rel":
        floor = spec["floor"]
        if abs(rv) <= floor and floor > 0:
            # Reference sits AT the tolerance floor (e.g. dispGeneEst clamped to
            # minDisp): both implementations mean "no overdispersion detected".
            # R classifies anything <= 100*minDisp the same way (useForFit).
            return (abs(jv) <= 10 * floor), 0.0
        denom = abs(rv) + floor
        if denom == 0.0:
            return (jv == 0.0), (0.0 if jv == 0.0 else math.inf)
        err = abs(jv - rv) / denom
        return (err <= spec["tol"]), err
    if t == "log":
        lj = math.log10(max(jv, PFLOOR)) if jv > 0 or jv == 0 else math.nan
        lr = math.log10(max(rv, PFLOOR)) if rv > 0 or rv == 0 else math.nan
        if jv < 0 or rv < 0:
            return False, math.inf
        err = abs(lj - lr)
        return (err <= spec["tol"]), err
    raise ValueError("unknown tolerance type: %s" % t)


def check_metric(case, comp, metric, pairs, spec, fails, max_report=5):
    """pairs: list of (gene, java_value, ref_value). Returns PASS/FAIL for this check."""
    n = len(pairs)
    if n == 0:
        fails.append("  FAIL %s/%s %s: no common keys" % (case, comp, metric))
        return "FAIL"
    bad = 0
    nan_mismatch = 0
    worst = (0.0, None)
    for gene, jv, rv in pairs:
        ok, err = compare_values(jv, rv, spec)
        if ok:
            continue
        bad += 1
        if math.isnan(jv) != math.isnan(rv):
            nan_mismatch += 1
        if math.isfinite(err) and err >= worst[0]:
            worst = (err, gene)
    rate = (n - bad) / n
    verdict = "PASS" if rate >= spec["pass_rate"] else "FAIL"
    if bad and (verdict == "FAIL") and len(
            [f for f in fails if f.startswith("  FAIL %s/%s %s" % (case, comp, metric))]) < max_report:
        fails.append("  FAIL %s/%s %s: rate=%.4f (need %.4f) n=%d bad=%d nanmm=%d worst=%.3g@%s"
                     % (case, comp, metric, rate, spec["pass_rate"], n, bad,
                        nan_mismatch, worst[0], worst[1]))
    return verdict


def check_biological(case, comp, pairs, spec, fails):
    """pairs: (gene, java padj, ref padj). Concordance of padj < ALPHA."""
    n = len(pairs)
    if n == 0:
        fails.append("  FAIL %s/%s biological: no common genes" % (case, comp))
        return "FAIL"
    discordant = sum(1 for _, j, r in pairs if (j < ALPHA) != (r < ALPHA))
    rate = (n - discordant) / n
    verdict = "PASS" if rate >= spec["pass_rate"] else "FAIL"
    if discordant and verdict == "FAIL":
        fails.append("  FAIL %s/%s biological: concordance=%.5f (need %.5f) discordant=%d/%d"
                     % (case, comp, rate, spec["pass_rate"], discordant, n))
    return verdict


def check_gene_set(case, comp, jkeys, rkeys, fails):
    if jkeys == rkeys:
        return "PASS"
    only_j = [k for k in jkeys if k not in rkeys]
    only_r = [k for k in rkeys if k not in jkeys]
    fails.append("  FAIL %s/%s gene_set: java=%d ref=%d java-only=%d ref-only=%d (e.g. %s / %s)"
                 % (case, comp, len(jkeys), len(rkeys), len(only_j), len(only_r),
                    only_j[:3], only_r[:3]))
    return "FAIL"


def compare_case(case_dir, java_dir, tol, fails):
    """Returns (pass, fail, skip) counts for one case."""
    p = f = s = 0
    ref_dir = os.path.join(case_dir, "ref")
    if not os.path.isdir(ref_dir):
        fails.append("  SKIP %s: no ref/ (reference not generated)" % case_dir)
        return (0, 0, 1)
    # auto-discover comparisons from ref/*_results.csv (supersedes the
    # hardcoded litchi COMPARISONS list; also fixes rep7x7 SKIP)
    import glob as _glob
    refComps = sorted(os.path.basename(f)[:-len("_results.csv")]
                      for f in _glob.glob(os.path.join(ref_dir, "*_results.csv")))
    hasLrt = bool(_glob.glob(os.path.join(ref_dir, "lrt_*.csv")))
    # legacy fallback only when the case has neither results nor lrt refs
    comps = refComps if (refComps or hasLrt) else COMPARISONS
    for comp in comps:
        # --- results ---
        jh, jres = read_csv_rows(os.path.join(java_dir, "%s_results.csv" % comp)) or (None, None)
        rh, rres = read_csv_rows(os.path.join(ref_dir, "%s_results.csv" % comp)) or (None, None)
        if jres is None or rres is None:
            fails.append("  SKIP %s/%s: results file missing (java=%s ref=%s)"
                         % (case_dir, comp, jres is not None, rres is not None))
            s += 1
            continue
        spec = tol["gene_set"]
        verdict = check_gene_set(case_dir, comp, sorted(jres), sorted(rres), fails)
        p, f = (p + 1, f) if verdict == "PASS" else (p, f + 1)

        common = [g for g in jres if g in rres]
        for metric in RESULTS_METRICS:
            spec = tol.get(metric)
            if spec is None:
                continue
            pairs = [(g, jres[g].get(metric, math.nan), rres[g].get(metric, math.nan))
                     for g in common]
            verdict = check_metric(case_dir, comp, metric, pairs, spec, fails)
            p, f = (p + 1, f) if verdict == "PASS" else (p, f + 1)
        spec = tol["biological"]
        pairs = [(g, jres[g].get("padj", math.nan), rres[g].get("padj", math.nan))
                 for g in common]
        verdict = check_biological(case_dir, comp, pairs, spec, fails)
        p, f = (p + 1, f) if verdict == "PASS" else (p, f + 1)

        # --- dispersions (java writes per-comp, ref too) ---
        jh, jdisp = read_csv_rows(os.path.join(java_dir, "%s_dispersions.csv" % comp)) or (None, None)
        _, rdisp = read_csv_rows(os.path.join(ref_dir, "%s_dispersions.csv" % comp)) or (None, None)
        if jdisp is None or rdisp is None:
            fails.append("  SKIP %s/%s: dispersions file missing" % (case_dir, comp))
            s += 1
            continue
        common_d = [g for g in jdisp if g in rdisp]
        for metric in DISPERSION_METRICS:
            spec = tol.get(metric)
            if spec is None:
                continue
            pairs = [(g, jdisp[g].get(metric, math.nan), rdisp[g].get(metric, math.nan))
                     for g in common_d]
            verdict = check_metric(case_dir, comp, metric, pairs, spec, fails)
            p, f = (p + 1, f) if verdict == "PASS" else (p, f + 1)

        # --- size factors (join by sample name) ---
        jsf = read_size_factors(os.path.join(java_dir, "%s_size_factors.csv" % comp))
        rsf = read_size_factors(os.path.join(ref_dir, "%s_size_factors.csv" % comp))
        if jsf is None or rsf is None:
            fails.append("  SKIP %s/%s: size_factors file missing" % (case_dir, comp))
            s += 1
            continue
        spec = tol["size_factors"]
        common_s = [k for k in jsf if k in rsf]
        pairs = [(k, jsf[k].get("sizeFactors", math.nan), rsf[k].get("sizeFactors", math.nan))
                 for k in common_s]
        verdict = check_metric(case_dir, comp, "size_factors", pairs, spec, fails)
        p, f = (p + 1, f) if verdict == "PASS" else (p, f + 1)

    # --- factorial LRT tests (ref/lrt_<test>.csv vs java *_lrt_<test>.csv) ---
    # lrStat/pvalue have dedicated tolerance rows (applies=lrt): the LRT
    # statistic differences on multi-coefficient designs are dominated by
    # IRLS terminal-beta noise on flat-likelihood genes — the documented
    # solver-parity wall (SEMANTIC_DIFFS), magnified vs the 2-column corpus.
    lrtColMap = {"lrStat": "lrt_stat", "pvalue": "lrt_pvalue"}
    for ref_lrt in sorted(_glob.glob(os.path.join(ref_dir, "lrt_*.csv"))):
        base = os.path.basename(ref_lrt)          # e.g. lrt_genotype.csv
        # The strict export has exactly the reference filename; the legacy
        # debug layout prefixes it with factorial_. Never select a stale copy.
        jcands = [fn for fn in (base, 'factorial_' + base)
                  if os.path.isfile(os.path.join(java_dir, fn))]
        if not jcands:
            fails.append("  SKIP %s/%s: java lrt file missing" % (case_dir, base))
            s += 1
            continue
        if len(jcands) != 1:
            fails.append("  FAIL %s/%s: ambiguous java lrt files" % (case_dir, base))
            f += 1
            continue
        _, jrows = read_csv_rows(os.path.join(java_dir, jcands[0])) or (None, None)
        _, rrows = read_csv_rows(ref_lrt) or (None, None)
        if jrows is None or rrows is None:
            fails.append("  SKIP %s/%s: lrt file unreadable" % (case_dir, base))
            s += 1
            continue
        verdict = check_gene_set(case_dir, base, sorted(jrows), sorted(rrows), fails)
        p, f = (p + 1, f) if verdict == "PASS" else (p, f + 1)
        common = [g for g in jrows if g in rrows]
        for jcol, tolname in lrtColMap.items():
            spec = tol.get(tolname)
            if spec is None:
                continue
            pairs = [(g, jrows[g].get(jcol, math.nan), rrows[g].get(jcol, math.nan))
                     for g in common]
            verdict = check_metric(case_dir, base, jcol, pairs, spec, fails)
            p, f = (p + 1, f) if verdict == "PASS" else (p, f + 1)
    return (p, f, s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    ap.add_argument("--tol", default=None)
    ap.add_argument("--java-root", default=None, help="Isolated Java output root")
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    root = args.root
    tol_path = args.tol or os.path.join(root, "verify", "config", "tolerances.csv")
    tol = parse_tolerances(tol_path)

    corpus = os.path.join(root, "verify", "corpus")
    java_root = args.java_root or os.path.join(root, "verify", "java")
    total_p = total_f = total_s = 0
    all_fails = []
    summary = {}
    cases = sorted(d for d in os.listdir(corpus)
                   if os.path.isfile(os.path.join(corpus, d, "counts.csv")))
    for case in cases:
        fails = []
        p, f, s = compare_case(os.path.join(corpus, case),
                               os.path.join(java_root, case), tol, fails)
        total_p += p
        total_f += f
        total_s += s
        print("CASE %s: PASS=%d FAIL=%d SKIP=%d" % (case, p, f, s))
        all_fails.extend(fails)
        summary[case] = {"pass": p, "fail": f, "skip": s}
    for line in all_fails:
        print(line)
    print("TOTAL PASS=%d FAIL=%d SKIP=%d" % (total_p, total_f, total_s))
    passed = total_f == 0 and total_s == 0 and total_p > 0
    verdict = "ALL CHECKS PASSED" if passed else "REGRESSIONS OR INCOMPLETE COVERAGE"
    print(verdict)

    if args.json:
        os.makedirs(os.path.dirname(args.json), exist_ok=True)
        with open(args.json, "w") as fjson:
            json.dump({"total": {"pass": total_p, "fail": total_f, "skip": total_s},
                       "cases": summary}, fjson, indent=1)
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
