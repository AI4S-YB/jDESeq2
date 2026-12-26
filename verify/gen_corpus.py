#!/usr/bin/env python3
"""Adversarial corpus generator for the DESeq2 Java differential harness.

Deterministic (fixed seed). Generates verify/corpus/<case>/counts.csv matrices
in the 12-sample litchi layout (cols 1-3=J15, 4-6=J21, 7-9=T15, 10-12=T21),
plus verify/corpus_errors/<case>/counts.csv malformed inputs for the
error-path audit.

Stdlib only. Run: python3 verify/gen_corpus.py [repo_root]
"""

import csv
import math
import os
import random
import shutil
import sys

SEED = 20251007
SAMPLES = ["J15J90_1", "J15J90_2", "J15J90_3",
           "J21J26_1", "J21J26_2", "J21J26_3",
           "T15J90_1", "T15J90_2", "T15J90_3",
           "T21J26_1", "T21J26_2", "T21J26_3"]
HEADER = "gene_id," + ",".join(SAMPLES)


def poisson(rng, lam):
    """Poisson draw, deterministic given rng. Knuth for small lam, chunked otherwise."""
    if lam <= 0:
        return 0
    total = 0
    while lam > 20:
        total += poisson(rng, 20.0)
        lam -= 20.0
    L = math.exp(-lam)
    k, p = 0, 1.0
    while True:
        p *= rng.random()
        if p <= L:
            return total + k
        k += 1


def nb(rng, mu, alpha):
    """Negative-binomial draw via gamma-Poisson mixture."""
    if alpha <= 0:
        return poisson(rng, mu)
    shape = 1.0 / alpha
    scale = alpha
    lam = mu * rng.gammavariate(shape, scale)
    return poisson(rng, lam)


def write_case(cases_dir, name, genes):
    d = os.path.join(cases_dir, name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "counts.csv"), "w", newline="\n") as f:
        f.write(HEADER + "\n")
        for gene, row in genes:
            f.write(gene + "," + ",".join(str(c) for c in row) + "\n")
    return d


def make_cases(rng, root):
    cases = {}

    # 1. tiny_rand: small random baseline
    cases["tiny_rand"] = [
        ("G%04d" % i, [poisson(rng, rng.uniform(0, 30)) for _ in range(12)])
        for i in range(50)]

    # 2. all_zero_heavy: 20% all-zero genes (R drops them; Java keeps NaN)
    genes = []
    for i in range(100):
        if i % 5 == 0:
            row = [0] * 12
        else:
            row = [poisson(rng, rng.uniform(1, 50)) for _ in range(12)]
        genes.append(("AZ%04d" % i, row))
    cases["all_zero_heavy"] = genes

    # 3. constant_expr: every 5th gene constant across samples (zero-variance gene),
    #    rest random. NOTE: all-genes-constant makes R DESeq2 abort outright ->
    #    that scenario lives in corpus_errors/all_constant instead.
    genes = []
    for i in range(50):
        if i % 5 == 0:
            row = [rng.randint(0, 40)] * 12
        else:
            row = [poisson(rng, rng.uniform(1, 50)) for _ in range(12)]
        genes.append(("CE%04d" % i, row))
    cases["constant_expr"] = genes

    # 4. single_count: small floor (1-3) on every gene + singleton bumps on 1/4.
    #    Fully zero-heavy variants abort R ("newsplit: out of vertex space") ->
    #    the harsh version lives in corpus_errors/all_singletons.
    genes = []
    for i in range(60):
        row = [1 + poisson(rng, 2) for _ in range(12)]
        if i % 4 == 0:
            row[rng.randrange(12)] += rng.randint(1, 4)
        genes.append(("SC%04d" % i, row))
    cases["single_count"] = genes

    # 5. extreme_libsize: half normal genes, half scaled per sample group
    #    (1 : 10 : 0.5 : 2). Harsh scaling (1:100:0.02:5) collapses R's
    #    dispersion spread ("within 2 orders of magnitude") -> corpus_errors.
    genes = []
    scales = [1, 1, 1, 10, 10, 10, 0.5, 0.5, 0.5, 2, 2, 2]
    for i in range(80):
        mu = rng.uniform(2, 200)
        if i % 2 == 0:
            row = [poisson(rng, mu) for _ in range(12)]
        else:
            row = [max(0, int(poisson(rng, mu) * s)) for s in scales]
        genes.append(("EL%04d" % i, row))
    cases["extreme_libsize"] = genes

    # 6. high_disp: strong over-dispersion
    genes = []
    for i in range(80):
        mu = rng.uniform(5, 200)
        alpha = rng.uniform(0.3, 2.0)
        row = [nb(rng, mu, alpha) for _ in range(12)]
        genes.append(("HD%04d" % i, row))
    cases["high_disp"] = genes

    # 7. big_effect: strong contrast J15 low vs T15 high. Mixed dispersion
    #    regimes (Poisson-like / moderate / over-dispersed thirds) — pure
    #    strong-effect uniform-alpha collapses R's dispersion spread ("within
    #    2 orders of magnitude").
    genes = []
    for i in range(90):
        lo, hi = rng.uniform(2, 10), rng.uniform(80, 400)
        third = i % 3
        alpha = (0.0, 0.1, 0.8)[third]
        def draw(mu):
            return poisson(rng, mu) if alpha == 0.0 else nb(rng, mu, alpha)
        row = [draw(lo) for _ in range(3)] + [draw((lo + hi) / 2) for _ in range(3)] \
            + [draw(hi) for _ in range(3)] + [draw((lo + hi) / 2) for _ in range(3)]
        genes.append(("BE%04d" % i, row))
    cases["big_effect"] = genes

    # 8. sparse_peaks: half the genes mostly zeros with large spikes, half with a
    #    small floor everywhere (all-genes-with-zeros aborts R's size factors).
    genes = []
    for i in range(100):
        if i % 2 == 0:
            row = [1 + poisson(rng, 2) for _ in range(12)]
            for _ in range(rng.randint(0, 2)):
                row[rng.randrange(12)] += rng.randint(50, 500)
        else:
            row = [0] * 12
            for _ in range(rng.randint(0, 2)):
                row[rng.randrange(12)] = rng.randint(50, 500)
        genes.append(("SP%04d" % i, row))
    cases["sparse_peaks"] = genes

    # 9. borderline: small effects + moderate dispersion -> many padj near 0.05
    genes = []
    for i in range(200):
        mu = rng.uniform(8, 30)
        fc = rng.uniform(1.2, 2.2)
        alpha = rng.uniform(0.2, 0.8)
        g1 = [nb(rng, mu, alpha) for _ in range(3)]
        g2 = [nb(rng, mu * fc, alpha) for _ in range(3)]
        g3 = [nb(rng, mu * (2 - fc), alpha) for _ in range(3)]
        g4 = [nb(rng, mu, alpha) for _ in range(3)]
        genes.append(("BL%04d" % i, g1 + g2 + g3 + g4))
    cases["borderline"] = genes

    # 10. high count floor: genes with high baseline (matrix ops at scale)
    cases["high_count"] = [
        ("HC%04d" % i, [poisson(rng, rng.uniform(5000, 20000)) for _ in range(12)])
        for i in range(40)]

    # 11. poisson_pure: near-Poisson data (tiny alpha) — no-overdispersion
    #     regime; exercises the dispersion floor and shrinkage toward 0.
    genes = []
    for i in range(200):
        mu = rng.uniform(1, 100)
        row = [poisson(rng, mu) for _ in range(12)]
        genes.append(("PP%04d" % i, row))
    cases["poisson_pure"] = genes

    # 12. mid_scale: 3000 genes mixing all regimes at once — a scale point
    #     that stresses the parametric-curve fit with 3k heterogeneous points.
    genes = []
    for i in range(3000):
        mu = rng.uniform(0.5, 300)
        regime = i % 4
        if regime == 0:
            row = [poisson(rng, mu) for _ in range(12)]
        elif regime == 1:
            row = [nb(rng, mu, rng.uniform(0.05, 0.3)) for _ in range(12)]
        elif regime == 2:
            row = [poisson(rng, mu) for _ in range(3)] \
                + [poisson(rng, mu * rng.uniform(2, 6)) for _ in range(3)] \
                + [poisson(rng, mu) for _ in range(3)] \
                + [poisson(rng, mu * rng.uniform(2, 6)) for _ in range(3)]
        else:
            row = [nb(rng, mu, rng.uniform(0.3, 1.2)) for _ in range(12)]
        genes.append(("MS%05d" % i, row))
    cases["mid_scale"] = genes

    # 13. fuzz_06..10: extend the seeded mutation family from 5 to 10
    for kk in range(5, 10):
        cells = [(g, list(row)) for g, row in cases["tiny_rand"]]
        for g_row in cells:
            row = g_row[1]
            for j in range(12):
                if rng.random() < 0.10:
                    row[j] = poisson(rng, max(1.0, row[j] * 0.5 + rng.uniform(0, 10)))
        cases["fuzz_%02d" % (kk + 1)] = cells

    corpus = os.path.join(root, "verify", "corpus")

    # 14. rep7x7: 14 samples = two groups of 7 — the smallest layout where
    #     R's DESeq() triggers replaceOutliers/refitWithoutOutliers
    #     (minReplicatesForReplace=7 needs a design cell of >= 7). Runs through
    #     the runner in n>=7 mode (sampleInfo).
    rep7x7_samples = ["C%02d" % i for i in range(1, 8)] + ["T%02d" % i for i in range(1, 8)]
    rep7x7_header = "gene_id," + ",".join(rep7x7_samples)
    d = os.path.join(corpus, "rep7x7")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "counts.csv"), "w", newline="\n") as f:
        f.write(rep7x7_header + "\n")
        for i in range(150):
            mu = rng.uniform(2, 120)
            ctrl = [poisson(rng, mu) for _ in range(7)]
            trt = [poisson(rng, mu * rng.uniform(0.5, 3.0)) for _ in range(7)]
            # ~1 in 8 genes carries a planted within-group count outlier
            row = ctrl + trt
            if i % 8 == 3:
                row[rng.randrange(14)] = int(mu * rng.uniform(8, 30)) + 50
            f.write("R7%04d," % i + ",".join(str(c) for c in row) + "\n")
    with open(os.path.join(d, "sample_info.csv"), "w", newline="\n") as f:
        f.write("sample,group\n")
        for s in rep7x7_samples[:7]:
            f.write(s + ",C\n")
        for s in rep7x7_samples[7:]:
            f.write(s + ",T\n")

    return cases


def make_fuzz(rng, base):
    """5 seeded Poisson re-draws of tiny_rand (10% of cells)."""
    fuzz = {}
    for k in range(5):
        cells = [(g, list(row)) for g, row in base]
        for g_row in cells:
            row = g_row[1]
            for j in range(12):
                if rng.random() < 0.10:
                    row[j] = poisson(rng, max(1.0, row[j] * 0.5 + rng.uniform(0, 10)))
        fuzz["fuzz_%02d" % (k + 1)] = cells
    return fuzz


def make_errors(rng, err_dir):
    """Malformed inputs for the error-path audit. Expectations live in manifest.csv."""
    def case(name, content):
        d = os.path.join(err_dir, name)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "counts.csv"), "w", newline="\n") as f:
            f.write(content)

    case("empty", "")
    case("header_only", HEADER + "\n")
    case("one_column", "gene_id\nG1\nG2\n")
    case("ragged_row", HEADER + "\nG1,1,2,3,4,5,6,7,8,9,10,11,12\nG2,1,2,3\n")
    case("non_integer", HEADER + "\nG1,1.5,2,3,4,5,6,7,8,9,10,11,12.25\n")
    case("negative_counts", HEADER + "\nG1,-5,2,3,4,5,6,7,8,9,10,11,12\n")
    case("alpha_in_counts", HEADER + "\nG1,abc,2,3,4,5,6,7,8,9,10,11,12\n")
    case("duplicated_columns", HEADER + "\n" + "G1," + ",".join(["5"] * 12) + "\n"
         + "G2," + ",".join(["3"] * 6 + ["7"] * 6) + "\n")
    # every gene constant: R DESeq2 aborts ("all genes have equal values");
    # Java currently proceeds -> documented divergence in errors_manifest.csv
    case("all_constant", HEADER + "\n" + "G1," + ",".join(["5"] * 12) + "\n"
         + "G2," + ",".join(["5"] * 12) + "\n")
    # mostly zero-heavy singletons: R crashes in dispersion grid ("newsplit:
    # out of vertex space"); Java is expected to proceed (documented divergence)
    singleton_rows = []
    for i in range(40):
        row = [0] * 12
        if i % 2 == 0:
            row[rng.randrange(12)] = 1
        singleton_rows.append("GS%02d," % i + ",".join(str(c) for c in row))
    case("all_singletons", HEADER + "\n" + "\n".join(singleton_rows) + "\n")
    # harsh per-group scaling: R dispersion fit collapses ("all gene-wise
    # dispersion estimates are within 2 orders of magnitude")
    harsh = []
    sc = [1, 1, 1, 100, 100, 100, 0.02, 0.02, 0.02, 5, 5, 5]
    for i in range(60):
        mu = 2.0 + (i * 7919 % 200)
        row = [max(0, int(poisson(rng, mu) * s)) for s in sc]
        harsh.append("GH%02d," % i + ",".join(str(c) for c in row))
    case("extreme_libsize_harsh", HEADER + "\n" + "\n".join(harsh) + "\n")
    # missing file: a dir with no counts.csv
    os.makedirs(os.path.join(err_dir, "missing_file"), exist_ok=True)


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(
        os.path.dirname(os.path.abspath(__file__)))
    corpus = os.path.join(root, "verify", "corpus")
    errors = os.path.join(root, "verify", "corpus_errors")
    os.makedirs(corpus, exist_ok=True)
    os.makedirs(errors, exist_ok=True)

    rng = random.Random(SEED)
    cases = make_cases(rng, root)
    fuzz = make_fuzz(rng, cases["tiny_rand"])
    cases.update(fuzz)

    # litchi_sub: deterministic 1-in-7 subsample of the real matrix (~4.5k
    # genes) — a scale point between the small synthetic cases and litchi_real.
    # (test_data/pasilla_gene_counts.csv turned out to be a byte-identical copy
    # of the litchi matrix, so the old "pasilla12" case was a pure duplicate.)
    litchi = os.path.join(root, "demodata", "gene_count_matrix.csv")
    if os.path.exists(litchi):
        with open(litchi) as f:
            lines = f.readlines()
        d = os.path.join(corpus, "litchi_sub")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "counts.csv"), "w", newline="\n") as f:
            f.write(lines[0])
            f.writelines(lines[1::7])
    else:
        print("WARN: demodata/gene_count_matrix.csv not found, skipping litchi_sub")

    for name, genes in cases.items():
        write_case(corpus, name, genes)

    make_errors(rng, errors)

    print("CORPUS_OK cases=%d" % (len(cases) + 2))


if __name__ == "__main__":
    main()
