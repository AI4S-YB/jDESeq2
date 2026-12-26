# Standalone R raw-bit reference, no packages or existing result files.
a <- commandArgs(trailingOnly = TRUE)
n <- 400274L
stopifnot(length(a) == 2L, getRversion() == '4.1.2', file.size(a[1L]) == 8*n,
          !file.exists(a[2L]), .Machine$double.digits == 53L)
x <- readBin(a[1L], 'double', n = n, size = 8L, endian = 'big')
stopifnot(length(x) == n)
# Column-major flattening interleaves digamma(x[i]) and trigamma(x[i]).
y <- suppressWarnings(rbind(base::digamma(x), base::trigamma(x)))
stopifnot(nrow(y) == 2L, ncol(y) == n)
writeBin(as.double(y), a[2L], size = 8L, endian = 'big')
stopifnot(file.size(a[2L]) == 16*n)
cat(R.version.string, R.version$platform, 'inputs', length(x), 'raw values', length(y), '\n')
