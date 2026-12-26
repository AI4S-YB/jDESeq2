# Recompute both the fixed edge cases and all rowsForOptim from the fresh
# wrapper captures. No saved dispersions, historical references or Java inputs.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L,normalizePath(args[1])==getwd(),
          as.character(getRversion())=='4.1.2',as.character(packageVersion('DESeq2'))=='1.34.0',
          !file.exists('edge.bits'),!file.exists('fallback.bits'))
installed <- getFromNamespace('fitNbinomGLMsOptim','DESeq2')
stopifnot(identical(deparse(installed),readLines('fitNbinomGLMsOptim.installed.R')))
bits <- function(v) {
    b <- matrix(as.integer(writeBin(as.double(v), raw(), size=8, endian="little")), nrow=8)
    apply(b[8:1, , drop=FALSE], 2L, function(x) paste(sprintf("%02x", x), collapse=""))
}
same <- function(a,b) identical(bits(a), bits(b))
con <- file("edge.bits", "wt")
writeLines("# OPTIM_ENDPOINT_V1; raw IEEE754 hex; matrices column-major", con)
emit <- function(key, values) writeLines(paste(c(key, values), collapse=" "), con)
doubles <- function(key, values) emit(key, bits(values))

# Observe the real namespace function at exit. No replacement optimizer,
# covariance implementation, or altered return value participates in the oracle.
.optimCapture <- NULL
trace("fitNbinomGLMsOptim", where=asNamespace("DESeq2"), print=FALSE,
      exit=quote({
          .optimCapture <<- list(start=betaRow, par=o$par, value=o$value,
              convergence=o$convergence, counts=o$counts, w=diag(w),
              xtwx=xtwx, inv=xtwxRidgeInv, sigma=sigma, objective=objectiveFn)
      }))

ncase <- noptim <- nordinary <- nclamp <- nroundtrip <- nweightdiff <- 0L
run_case <- function(label, k, x, nf, alpha, lambda=rep(1e-6,ncol(x)),
                     force=FALSE, boundary=NULL, expected=NULL) {
    n <- nrow(x); p <- ncol(x)
    stopifnot(n == length(k), length(nf) == n, p <= n)
    k <- as.integer(k)
    colnames(x) <- paste0("x", seq_len(p))
    obj <- DESeqDataSetFromMatrix(matrix(k,1,n,
        dimnames=list(label,paste0("s",seq_len(n)))),
        data.frame(dummy=seq_len(n), row.names=paste0("s",seq_len(n))), ~1)
    normalizationFactors(obj) <- matrix(nf,1)
    dispersions(obj) <- alpha
    qrX <- qr(x)
    stopifnot(qrX$rank == p)
    init <- as.numeric(solve(qr.R(qrX), t(qr.Q(qrX)) %*% log(k/nf+.1)))
    lambdaNat <- lambda/log(2)^2
    irls <- DESeq2:::fitBetaWrapper(ySEXP=matrix(k,1), xSEXP=x,
        nfSEXP=matrix(nf,1), alpha_hatSEXP=alpha,
        beta_matSEXP=matrix(init,1), lambdaSEXP=lambdaNat,
        weightsSEXP=matrix(1,1,n), useWeightsSEXP=FALSE, tolSEXP=1e-8,
        maxitSEXP=100L, useQRSEXP=TRUE, minmuSEXP=.5)
    # A single-row replay is admissible only if its inputs and all seven
    # wrapper outputs are unchanged from the original batched invocation.
    if (!is.null(expected)) {
        observed <- c(init,irls$beta_mat,irls$beta_var_mat,irls$hat_diagonals,
                      irls$deviance,irls$iter,irls$contrast_num,irls$contrast_denom)
        stopifnot(same(observed,expected))
    }
    betaStart <- as.numeric(irls$beta_mat)
    irlsConv <- irls$iter < 100
    if (!is.null(boundary)) betaStart <- boundary
    .optimCapture <<- NULL
    if (is.null(boundary)) {
        fit <- DESeq2:::fitNbinomGLMs(obj, modelMatrix=x, alpha_hat=alpha,
            lambda=lambda, renameCols=FALSE, forceOptim=force)
    } else {
        # Explicit IRLS-to-optim boundary input, not a fabricated IRLS result.
        fit <- DESeq2:::fitNbinomGLMsOptim(obj, x, lambda, 1L,
            !any(is.na(betaStart)), matrix(nf,1), alpha, matrix(1,1,n), FALSE,
            matrix(log2(exp(1))*betaStart,1), matrix(0,1,p), irlsConv,
            matrix(init,1), matrix(0,1,n), 0, minmu=.5)
    }
    capture <- .optimCapture
    isOptim <- !is.null(capture)
    fullFit <- !force && is.null(boundary)
    ncase <<- ncase+1L
    noptim <<- noptim+isOptim
    nordinary <<- nordinary+!isOptim
    emit("CASE", c(label,n,p,as.integer(fullFit),as.integer(isOptim)))
    emit("COUNTS", k)
    doubles("X", x); doubles("NF", nf); doubles("ALPHA", alpha)
    doubles("LAMBDA", lambda); doubles("LAMBDA_NAT", lambdaNat)
    doubles("INIT", init); doubles("IRLS_BETA", betaStart)
    doubles("IRLS_HAT", irls$hat_diagonals)
    emit("IRLS_ITER", irls$iter); emit("IRLS_CONV", as.integer(irlsConv))
    doubles("BETA_LOG2", fit$betaMatrix); doubles("SE_LOG2", fit$betaSE)
    doubles("MU_RAW", fit$mu); doubles("MU", pmax(fit$mu,.5))
    doubles("DEVIANCE", -2*fit$logLike)
    emit("CONV", as.integer(fit$betaConv))
    if (isOptim) {
        stopifnot(same(capture$par, fit$betaMatrix),
            same(log2(exp(1))*sqrt(pmax(diag(capture$sigma),0)), fit$betaSE),
            same(solve(capture$xtwx+diag(lambdaNat,p)), capture$inv),
            same((capture$inv %*% capture$xtwx) %*% capture$inv, capture$sigma))
        if (!is.null(boundary)) stopifnot(same(capture$start,init))
        if (label == "endpoint_lower_bound") stopifnot(all(capture$par == -30))
        if (label == "endpoint_upper_bound") stopifnot(all(capture$par == 30))
        # Secondary observational replay of the SAME installed objective closure and stats::optim.
        # Never substitute this replay for the actual DESeq2 outputs. Check identity first.
        path <- list()
        observer <- function(p) {
            val <- capture$objective(p)
            path[[length(path)+1L]] <<- c(p,val)
            val
        }
        replay <- stats::optim(capture$start, observer, method="L-BFGS-B", lower=-30, upper=30)
        stopifnot(same(capture$par,replay$par),same(capture$value,replay$value),
                  identical(capture$counts,replay$counts),identical(capture$convergence,replay$convergence),
                  length(path)>0L,length(path)%%(1L+2L*p)==0L)
        emit("NEVAL",length(path)); doubles("EVAL_P_F",unlist(path,use.names=FALSE))
        doubles("START", capture$start); doubles("VALUE", capture$value)
        emit("OPTIM_CONV", capture$convergence); emit("OPTIM_COUNTS", capture$counts)
        doubles("W", capture$w); doubles("XTWX", capture$xtwx)
        doubles("INV", capture$inv); doubles("SIGMA", capture$sigma)
        nclamp <<- nclamp+any(fit$mu<.5)
        nroundtrip <<- nroundtrip+!same(capture$par, (capture$par*log(2))*log2(exp(1)))
        nweightdiff <<- nweightdiff+!same(capture$w,
            as.numeric(pmax(fit$mu,.5)/(1+alpha*pmax(fit$mu,.5))))
    }
    emit("END", label)
    cat(sprintf("ORACLE %-40s n=%d p=%d optim=%s fullFit=%s iter=%d conv=%s\n",
                label,n,p,isOptim,fullFit,irls$iter,fit$betaConv))
}

# Consume fresh actual R wrapper inputs, not archived ref CSVs. Same case selection.
selections <- list(
    sparse_peaks=list(J15_vs_J21=c("SP0000","SP0007","SP0021"),
        T15_vs_T21=c("SP0003","SP0007"), J15_vs_T15=c("SP0005","SP0007","SP0021"),
        J21_vs_T21=c("SP0003","SP0021")),
    litchi_real=list(J15_vs_J21=c("LITCHI017857","LITCHI010347"),
        T15_vs_T21=c("LITCHI006514","LITCHI014856"),
        J15_vs_T15=c("LITCHI017857"), J21_vs_T21=c("LITCHI025017","LITCHI024989")))
obs <- read.delim('observations.tsv',stringsAsFactors=FALSE)
obs <- obs[obs$step=='beta',]
stopifnot(nrow(obs)==110L)
readBatch <- function(path) {
    input <- file(path,'rb'); on.exit(close(input))
    hdr <- readBin(input,'integer',5L,endian='little')
    G <- hdr[1]; n <- hdr[2]; p <- hdr[3]
    rd <- function(n) readBin(input,'double',n,size=8,endian='little')
    x <- matrix(rd(n*p),n,p); lambdaNat <- rd(p); ctl <- rd(2L)
    stopifnot(hdr[4]==1L,hdr[5]==100L,all(lambdaNat==1e-6/log(2)^2),identical(ctl,c(1e-8,0.5)))
    width <- 3*n+3*p+5L; rows <- rd(width*G)
    stopifnot(length(rows)==width*G,length(rd(1L))==0L)
    list(x=x,rows=matrix(rows,nrow=width))
}
runRow <- function(label,batch,g) {
    n <- nrow(batch$x); row <- batch$rows[,g]
    run_case(label,row[seq_len(n)],batch$x,row[n+seq_len(n)],row[2*n+1],
             expected=row[-seq_len(2*n+1)])
}
for (dataset in names(selections)) {
    for (comparison in names(selections[[dataset]])) {
        key <- paste(dataset,comparison,sep='.')
        path <- obs$file[obs$label==key]; stopifnot(length(path)==1L)
        batch <- readBatch(path); ids <- readLines(paste0(key,'.rows'))
        for (gene in selections[[dataset]][[comparison]]) {
            g <- match(gene,ids); stopifnot(!is.na(g))
            runRow(paste(dataset,comparison,gene,sep='/'),batch,g)
        }
    }
}

# Non-binary designs distinguish left-weighted xtwx from fitBeta's right-
# weighted product. p=1,3,5,8 exercise scalar and general DGESV, not tiny inverses.
dense <- function(n,p) {
    x <- outer(seq_len(n),seq_len(p),function(i,j) ((i*13+j*7+i*j*5)%%31-15)/9)
    x[,1] <- 1
    x
}
for (p in c(1L,3L,5L,8L)) {
    n <- p+5L
    run_case(paste0("dense_p",p), as.integer((seq_len(n)*17)%%41+1),dense(n,p),
             .7+((seq_len(n)*7)%%13)/10,.13,lambda=seq_len(p)*.013+1e-6,force=TRUE)
}
x <- cbind(1,c(0,0,0,1,1,1)); k <- c(0,154,0,0,0,0)
nf <- c(.71259089210794735,.79151378293834385,.73427274471592296,
        .74583687559613299,.95318429299693663,.75560270867985546)
for (entry in list(list("start_at_upper",c(30/log2(exp(1)),0)),
                   list("start_at_lower",c(-30/log2(exp(1)),0)),
                   list("start_nan",c(NaN,0)))) {
    run_case(entry[[1]],k,x,nf,10,boundary=entry[[2]])
}
run_case("endpoint_lower_bound",c(1,2,3,4,5,6),x,rep(1e20,6),.1,
         boundary=c(-30/log2(exp(1)),0))
run_case("endpoint_upper_bound",c(1,2,3,4,5,6),x,rep(1e-20,6),.1,
         boundary=c(30/log2(exp(1)),0))
close(con)
stopifnot(ncase==26L,noptim==25L,nordinary==1L,nclamp>0L,nroundtrip>0L,nweightdiff>0L)
cat(sprintf('EDGE cases=%d optim=%d ordinary=%d clamped=%d roundtrip=%d weight=%d
',
            ncase,noptim,nordinary,nclamp,nroundtrip,nweightdiff))

con <- file('fallback.bits','wt')
writeLines('# OPTIM_ENDPOINT_V1; raw IEEE754 hex; matrices column-major',con)
ncase <- noptim <- nordinary <- nclamp <- nroundtrip <- nweightdiff <- 0L
for (path in obs$file) {
    batch <- readBatch(path)
    n <- nrow(batch$x); p <- ncol(batch$x); width <- nrow(batch$rows)
    ib <- 2*n+1+p+seq_len(p)
    eligible <- which(batch$rows[width-2,]>=100 |
                      colSums(is.na(batch$rows[ib,,drop=FALSE]))>0 |
                      colSums(batch$rows[ib+p,,drop=FALSE]<=0)>0)
    for (g in eligible) runRow(sprintf('%s#%d',basename(path),g),batch,g)
}
close(con)
untrace('fitNbinomGLMsOptim',where=asNamespace('DESeq2'))
stopifnot(ncase==297L,noptim==297L,nordinary==0L)
cat(sprintf('FALLBACK cases=%d optim=%d ordinary=%d clamped=%d roundtrip=%d weight=%d
',
            ncase,noptim,nordinary,nclamp,nroundtrip,nweightdiff))
