# Installed DESeq2 1.34.0, observation only. run_stages.py sets cwd to a fresh
# directory, never the checkout or the directory containing the read-only corpus.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, normalizePath(args[2])==getwd(), !file.exists('observations.tsv'),
          as.character(getRversion())=='4.1.2', as.character(packageVersion('DESeq2'))=='1.34.0')
corpus <- file.path(args[1], 'verify', 'corpus')
options(warn=1)
ns <- asNamespace('DESeq2')
for (name in c('fitBetaWrapper','fitDispWrapper','fitDispGridWrapper','fitNbinomGLMs',
               'fitNbinomGLMsOptim','estimateDispersionsGeneEst','estimateDispersionsMAP','optim')) {
    fn <- getFromNamespace(name, if (name=='optim') 'stats' else 'DESeq2')
    writeLines(deparse(fn), paste0(name,'.installed.R'))
}

# Same binary layouts as fitbeta_bits_oracle.R and fitdisp_bits_oracle.R.
# One file per real wrapper invocation, including dispersion-stage GLMs and refits.
wi <- function(v, con) writeBin(as.integer(v), con, size=4L, endian='little')
wd <- function(v, con) writeBin(as.double(v), con, size=8L, endian='little')
checkInputs <- function(y,x,w,uw) {
    stopifnot(nrow(y)>0, ncol(y)==nrow(x), ncol(x)>0, !uw, identical(dim(y),dim(w)),
              all(w==1), all(y>=0), all(y==as.integer(y)), all(is.finite(x)))
}
label <- NULL
idx <- 0L
writeLines('file\tlabel\tstep\tG\tn\tp\tprior\tcr\tmaxit\thitmax\titer1\tsq_or_lambda','observations.tsv')
newRecord <- function(step,y,x,prior,cr,maxit,iter,sq) {
    idx <<- idx+1L
    path <- sprintf('%s/%s.%02d.%s.bin',if (step=='beta') 'beta' else 'real',label,idx,step)
    stopifnot(!file.exists(path))
    row <- paste(path,label,step,nrow(y),ncol(y),ncol(x),as.integer(prior),as.integer(cr),
                 maxit,sum(iter==maxit),sum(iter==1L),sprintf('%.17g',sq),sep='\t')
    cat(row,'\n',sep='',file='observations.tsv',append=TRUE)
    file(path,'wb')
}
observeBeta <- function(y,x,nf,alpha,contrast,start,lambda,w,uw,tol,maxit,qr,minmu,z) {
    checkInputs(y,x,w,uw)
    G <- nrow(y); n <- ncol(y); p <- ncol(x)
    stopifnot(length(contrast)==p, all(contrast==c(1,rep(0,p-1))), qr, tol==1e-8,
              maxit==100, minmu==0.5, length(lambda)==p, all(lambda==1e-6/log(2)^2),
              identical(dim(nf),dim(y)), length(alpha)==G, all(alpha>0), all(nf>0),
              all(dim(start)==c(G,p)), all(dim(z$beta_mat)==c(G,p)),
              all(dim(z$beta_var_mat)==c(G,p)), identical(dim(z$hat_diagonals),dim(y)),
              length(z$deviance)==G, length(z$iter)==G, length(z$contrast_num)==G,
              length(z$contrast_denom)==G)
    con <- newRecord('beta',y,x,FALSE,FALSE,maxit,z$iter,lambda[1])
    on.exit(close(con))
    wi(c(G,n,p,1L,maxit),con); wd(c(x,lambda,tol,minmu),con)
    body <- cbind(y,nf,alpha,start,z$beta_mat,z$beta_var_mat,z$hat_diagonals,
                  z$deviance,z$iter,z$contrast_num,z$contrast_denom)
    stopifnot(ncol(body)==3*n+3*p+5,nrow(body)==G)
    wd(t(body),con)
    if (grepl('^(litchi_real|sparse_peaks)\\.',label)) {
        path <- paste0(label,'.rows')
        stopifnot(!file.exists(path),length(rownames(y))==G,!anyDuplicated(rownames(y)))
        writeLines(rownames(y),path)
    }
}
observeDisp <- function(y,x,mu,la,pm,sq,minLog,kappa,tol,maxit,prior,w,uw,threshold,cr,z,grid=FALSE) {
    checkInputs(y,x,w,uw)
    G <- nrow(y); n <- ncol(y); p <- ncol(x)
    stopifnot(identical(dim(mu),dim(y)),all(mu>0),length(pm)==G,length(la)==G,
              length(sq)==1L,sq>0,cr,threshold==.01)
    if (!grid) stopifnot(minLog==log(1e-8/10),kappa==1,tol==1e-6,maxit==100,
                         all(lengths(z)==G),length(z)==9)
    con <- newRecord(if (grid) 'grid' else 'disp',y,x,prior,cr,maxit,
                     if (grid) integer(0) else z$iter,sq)
    on.exit(close(con))
    wi(c(1L,n,p,G),con); wd(x,con); wd(mu,con); wd(y,con); wd(la,con); wd(pm,con)
    if (grid) {
        stopifnot(length(z)==G)
        wi(c(0L,1L,0L,as.integer(prior)),con); wd(sq,con); wd(z,con)
    } else {
        wi(c(1L,0L,as.integer(prior),as.integer(cr),maxit),con)
        wd(c(kappa,tol,minLog,sq),con); wd(la,con); wd(pm,con)
        # Keep R's last_d2lp diagnostic in the fixture; it is not a Java field.
        b <- wd(t(cbind(z$initial_lp,z$initial_dlp,z$last_lp,z$last_dlp,
                        z$log_alpha,z$last_change,z$last_d2lp)),raw())
        i <- wi(t(cbind(z$iter,z$iter_accept)),raw())
        stopifnot(length(b)==56*G,length(i)==8*G)
        writeBin(as.raw(rbind(matrix(b,nrow=56),matrix(i,nrow=8))),con)
        wi(0L,con)
    }
}
trace('fitBetaWrapper',where=ns,print=FALSE,exit=quote({
    .z <- returnValue()
    .GlobalEnv$observeBeta(ySEXP,xSEXP,nfSEXP,alpha_hatSEXP,contrastSEXP,beta_matSEXP,
        lambdaSEXP,weightsSEXP,useWeightsSEXP,tolSEXP,maxitSEXP,useQRSEXP,minmuSEXP,.z)
}))
trace('fitDispWrapper',where=ns,print=FALSE,exit=quote({
    .z <- returnValue()
    .GlobalEnv$observeDisp(ySEXP,xSEXP,mu_hatSEXP,log_alphaSEXP,log_alpha_prior_meanSEXP,
        log_alpha_prior_sigmasqSEXP,min_log_alphaSEXP,kappa_0SEXP,tolSEXP,maxitSEXP,
        usePriorSEXP,weightsSEXP,useWeightsSEXP,weightThresholdSEXP,useCRSEXP,.z)
}))
trace('fitDispGridWrapper',where=ns,print=FALSE,exit=quote({
    .z <- returnValue()
    .GlobalEnv$observeDisp(y,x,mu,rep(0,nrow(y)),logAlphaPriorMean,logAlphaPriorSigmaSq,
        0,0,0,0,usePrior,weightsSEXP,useWeightsSEXP,weightThresholdSEXP,useCRSEXP,.z,TRUE)
}))

start <- function(case,cmp) {
    label <<- paste(case,cmp,sep='.')
    idx <<- 0L
    cat('BEGIN',label,'\n')
}
finish <- function(dds) {
    force(dds)  # The wrapper traces must run before reading idx.
    stopifnot(idx>=3L)
    row <- paste(label,idx,sum(!mcols(dds)$allZero),sum(mcols(dds)$replace %in% TRUE),sep='\t')
    cat(row,'\n',file='completed.tsv',append=TRUE,sep='')
}
# Match the four core reference drivers. Never read ref/ or write results to a case.
pairs <- c('J15_vs_J21','T15_vs_T21','J15_vs_T15','J21_vs_T21')
cases <- sort(list.dirs(corpus,recursive=FALSE,full.names=FALSE))
simple <- cases[!file.exists(file.path(corpus,cases,'sample_info.csv'))]
stopifnot(length(simple)==24,length(cases)==30)
for (case in c('sparse_peaks','litchi_real',setdiff(simple,c('sparse_peaks','litchi_real')))) {
    full <- as.matrix(read.csv(file.path(corpus,case,'counts.csv'),row.names=1,check.names=FALSE))
    for (cmp in pairs) {
        start(case,cmp)
        groups <- strsplit(cmp,'_vs_',fixed=TRUE)[[1]]
        pick <- lapply(groups,function(s) which(startsWith(colnames(full),s)))
        stopifnot(all(lengths(pick)==3))
        y <- full[,unlist(pick)]; storage.mode(y) <- 'integer'
        meta <- data.frame(condition=factor(rep(groups,each=3),levels=groups),row.names=colnames(y))
        dds <- DESeqDataSetFromMatrix(y,meta,~condition)
        finish(DESeq(dds,quiet=TRUE))
    }
}
for (case in c('rep7x7','apple85','apple107','apple128','apple145')) {
    path <- file.path(corpus,case)
    si <- read.csv(file.path(path,'sample_info.csv'),colClasses='character')
    si[] <- lapply(si,trimws)
    rawY <- read.csv(file.path(path,'counts.csv'),row.names=1,check.names=FALSE)
    y <- as.matrix(as.data.frame(lapply(rawY,function(v) as.integer(trimws(as.character(v))))))
    colnames(y) <- trimws(colnames(rawY)); rownames(y) <- rownames(rawY); y <- y[,si$sample]
    lv <- unique(si$group); stopifnot(length(lv)==2)
    start(case,paste0(lv[2],'_vs_',lv[1]))
    meta <- data.frame(condition=factor(si$group,levels=lv),row.names=colnames(y))
    dds <- DESeqDataSetFromMatrix(y,meta,~condition)
    if (case!='rep7x7') dds <- estimateSizeFactors(dds)
    finish(DESeq(dds,quiet=TRUE))
}
case <- 'apple_factorial'; path <- file.path(corpus,case)
y <- as.matrix(read.csv(file.path(path,'counts.csv'),row.names=1,check.names=FALSE))
storage.mode(y) <- 'integer'
ann <- read.csv(file.path(path,'annotation.csv'),stringsAsFactors=FALSE)
ann[] <- lapply(ann,trimws); y <- y[,ann$sample]
meta <- data.frame(stage=factor(ann$stage),genotype=factor(ann$genotype),row.names=colnames(y))
for (test in c('genotype','stage','interaction')) {
    start(case,test)
    full <- if (test=='interaction') ~stage+genotype+stage:genotype else ~stage+genotype
    reduced <- switch(test,genotype=~stage,stage=~genotype,interaction=~stage+genotype)
    dds <- estimateSizeFactors(DESeqDataSetFromMatrix(y,meta,full))
    finish(DESeq(dds,test='LRT',full=full,reduced=reduced,quiet=TRUE))
}
for (f in c('fitBetaWrapper','fitDispWrapper','fitDispGridWrapper')) untrace(f,where=ns)
stopifnot(length(readLines('completed.tsv'))==104L)
