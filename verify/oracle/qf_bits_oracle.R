#!/usr/bin/env Rscript
# QF02 supplements, never overwrites, the original RDIS grid. The R 4.1.2
# distribution wrappers take scalar logical flags, even for vectorized x/df.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, getRversion() == '4.1.2', !file.exists(args[2]))
input <- file(args[1], 'rb')
header <- readBin(input, 'integer', 5L, size=4L, endian='little')
stopifnot(identical(header, c(0x52444953L, 1L, 181332L, 447732L, 181565L)))
n <- header[4L]
invisible(seek(input, 20 + 48 * header[3L], origin='start'))
block <- readBin(input, 'double', 7L*n, size=8L, endian='little')
close(input)
stopifnot(length(block) == 7L*n)
q <- matrix(block, nrow=n, dimnames=list(NULL, c('p','df1','df2','lower','logp','category','legacy')))
stopifnot(all(q[,4:5] %in% 0:1), all(q[,6] %in% 1:6))
words <- function(x) matrix(writeBin(as.double(x), raw(), size=8L, endian='big'), nrow=8L)
# Reproduce what the historical single call actually did. This must agree
# byte-for-byte and is NOT a semantic qf pass for the nominal flags.
legacy <- suppressWarnings(qf(q[,1], q[,2], q[,3], lower.tail=FALSE, log.p=FALSE))
stopifnot(identical(words(legacy), words(q[,'legacy'])))
# Preserve the positive log.p inputs as invalid-domain tests. Additionally
# exercise the originally intended valid log probabilities as separate rows.
valid <- q[q[,'category'] %in% c(1,2) & q[,'logp'] == 1 & q[,'p'] > 0, 1:5]
# The additional 3,888 positive log.p inputs in category 5 are intentional errors.
stopifnot(nrow(valid) == 77940L, all(valid[,1] < 1))
valid[,1] <- log(valid[,1])
cases <- rbind(q[,1:5], valid)
expected <- rep(NA_real_, nrow(cases))
for (lt in 0:1) for (lp in 0:1) {
    rows <- which(cases[,'lower'] == lt & cases[,'logp'] == lp)
    stopifnot(length(rows) > 0L)
    expected[rows] <- suppressWarnings(qf(cases[rows,1], cases[rows,2], cases[rows,3],
                                           lower.tail=as.logical(lt), log.p=as.logical(lp)))
    # Independent scalar calls guard against changing the flag grouping again.
    probe <- rows[unique(round(seq(1, length(rows), length.out=64)))]
    scalar <- vapply(probe, function(i) suppressWarnings(qf(cases[i,1], cases[i,2], cases[i,3],
                         lower.tail=cases[i,4] == 1, log.p=cases[i,5] == 1)), numeric(1))
    stopifnot(identical(words(scalar), words(expected[probe])))
}
drift <- sum(colSums(words(legacy) != words(expected[seq_len(n)])) != 0)
stopifnot(drift == 308708L)
cat('RDIS legacy qf: actual FALSE/FALSE equal =', n, '; nominal flags disagree =', drift, '\n')
cat('QF02 grouped =', n, '; supplemental log inputs =', nrow(valid), '\n')
out <- file(args[2], 'wb')
writeBin(charToRaw('QF02'), out)
writeBin(as.integer(c(n, nrow(valid))), out, size=4L, endian='big')
writeBin(as.double(t(cbind(cases, expected))), out, size=8L, endian='big')
close(out)
