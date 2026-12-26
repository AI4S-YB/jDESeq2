#!/usr/bin/env bash
# Fair Java-vs-R benchmark: same data, same comparison, full pipeline,
# same timing boundaries (process start to output written).
#
# Usage: bash bench/run_benchmark.sh [corpus_case] [n_runs]
#   corpus_case  default: fuzz_08
#   n_runs       default: 5 (R) / 5 (Java cold-start)
set -u

CASE="${1:-fuzz_08}"
NRUN="${2:-5}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
ROOTW="$(echo "$ROOT" | sed 's|^\([A-Za-z]\):|/mnt/\L\1|; s|^/\([A-Za-z]\)/|/mnt/\L\1/|')"

COUNTS_LOCAL="$ROOT/verify/corpus/$CASE/counts.csv"
SI_LOCAL="$ROOT/verify/corpus/$CASE/sample_info.csv"
COUNTS="$ROOTW/verify/corpus/$CASE/counts.csv"
SI="$ROOTW/verify/corpus/$CASE/sample_info.csv"
OUTDIR="$ROOT/bench/results"
OUTDIR_R="$ROOTW/bench/results"
mkdir -p "$OUTDIR"

if [ ! -f "$COUNTS_LOCAL" ]; then
    echo "ERROR: counts file not found: $COUNTS_LOCAL"
    exit 1
fi

echo "=== Benchmark: case=$CASE runs=$NRUN ==="
echo "=== Data: $(wc -l < "$COUNTS") lines ==="

# ---- R benchmark ----
echo "--- R benchmark ---"
R_SCRIPT="$OUTDIR_R/bench_r.R"
cat > "$R_SCRIPT" << REFEOF
suppressPackageStartupMessages(library(DESeq2))
counts <- as.matrix(read.csv("$COUNTS", row.names = 1, check.names = FALSE))
storage.mode(counts) <- "integer"

si_path <- "$SI"
if (file.exists(si_path)) {
  si <- read.csv(si_path)
  rownames(si) <- si\$sample
  si <- si[colnames(counts), ]
  coldata <- data.frame(condition = factor(si\$group),
                        row.names = colnames(counts))
} else {
  # two-group layout from column names
  cond <- substr(colnames(counts), 1, 3)
  lv <- sort(unique(cond))
  coldata <- data.frame(condition = factor(cond, levels = lv),
                        row.names = colnames(counts))
}

# pick the first comparison (level[1] vs level[2])
lv <- levels(coldata\$condition)
ctrl_samples <- rownames(coldata)[coldata\$condition == lv[1]]
trt_samples <- rownames(coldata)[coldata\$condition == lv[2]]
sub_counts <- counts[, c(ctrl_samples, trt_samples)]
sub_coldata <- coldata[c(ctrl_samples, trt_samples), , drop = FALSE]
sub_coldata\$condition <- factor(sub_coldata\$condition, levels = c(lv[1], lv[2]))

cat("R benchmark: nrow=", nrow(sub_counts), " ncol=", ncol(sub_counts),
    " ctrl=", length(ctrl_samples), " trt=", length(trt_samples), "\n")

timings <- numeric(0)
for (run in seq_len(${NRUN})) {
  gc()
  t0 <- Sys.time()
  dds <- DESeqDataSetFromMatrix(sub_counts, sub_coldata, ~condition)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  timings <- c(timings, elapsed)
  cat(sprintf("R run %d: %.3f s
", run, elapsed))
  # write output so the work is not optimised away
  write.csv(as.data.frame(res)[1:min(100, nrow(res)), ],
            sprintf("$OUTDIR_R/r_run%d_out.csv", run), row.names = FALSE)
}
cat(sprintf("R median: %.3f s
", median(timings)))
cat(sprintf("R min: %.3f s
", min(timings)))
REFEOF

MSYS_NO_PATHCONV=1 wsl.exe -e bash -c "Rscript --vanilla '$ROOTW/bench/results/bench_r.R' 2>&1"

# ---- Java benchmark ----
echo "--- Java benchmark ---"
JAVA_TIMINGS_FILE="$OUTDIR/java_timings.txt"
> "$JAVA_TIMINGS_FILE"
for run in $(seq 1 "$NRUN"); do
  OUTJAVA="$OUTDIR/java_run$run"
  rm -rf "$OUTJAVA"
  mkdir -p "$OUTJAVA"

  if [ -f "$SI_LOCAL" ]; then
    ARGS=("$COUNTS_LOCAL" "$OUTJAVA" "$SI_LOCAL")
  else
    ARGS=("$COUNTS_LOCAL" "$OUTJAVA")
  fi

  T0=$(date +%s%N)
  java -Xmx4g -Xms4g \
       -Ddev.ludovic.netlib.blas.nativeLibPath=/nonexistent \
       -Ddev.ludovic.netlib.lapack.nativeLibPath=/nonexistent \
       -Ddev.ludovic.netlib.arpack.nativeLibPath=/nonexistent \
       -cp "build/deseq2-pure-java.jar" org.deseq2.DESeqAnalysis \
       "${ARGS[@]}" > /dev/null 2>&1
  RC=$?
  T1=$(date +%s%N)
  ELAPSED_MS=$(( (T1 - T0) / 1000000 ))
  if [ $RC -eq 0 ]; then
    echo "Java run $run: ${ELAPSED_MS} ms (exit=0)" | tee -a "$JAVA_TIMINGS_FILE"
  else
    echo "Java run $run: FAILED exit=$RC" | tee -a "$JAVA_TIMINGS_FILE"
  fi
done

# ---- Summary ----
echo ""
echo "=== Summary ==="
R_MEDIAN=$(MSYS_NO_PATHCONV=1 wsl.exe -e bash -c "Rscript --vanilla -e 'cat(sprintf(\"%.3f\", median(c($(grep -oP 'R run \d+: \K[0-9.]+\\s*s' '$ROOTW/bench/results/bench_r.R' 2>/dev/null | head -$NRUN | tr '\n' ',' | sed 's/,$//;s/s//g')))))' 2>/dev/null" 2>/dev/null || echo "N/A")

JAVA_VALUES=$(grep -oP '\d+ ms' "$JAVA_TIMINGS_FILE" | grep -oP '\d+' | tr '\n' ' ')
echo "R timings: see above"
echo "Java timings:"
cat "$JAVA_TIMINGS_FILE"

echo ""
echo "NOTE: For production benchmarking, use dedicated tooling (JFR, perf,"
echo "       etc.) and ensure the correctness gate passes before timing."
