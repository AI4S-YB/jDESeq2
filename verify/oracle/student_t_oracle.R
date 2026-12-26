#!/usr/bin/env Rscript
# Per input: x, df, lower, log lower, upper, log upper; big-endian binary64.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, getRversion()=='4.1.2', !file.exists(args[1]))
set.seed(1340)
df <- c(-Inf,-1,0,.01,.125,.5,1,1.5,2,3,4,5,6,7,8,10,15,31,40,100,1000,4e5,4e5+1,1e12,Inf,NA_real_,NaN)
x <- c(-Inf,Inf,NA_real_,NaN,0,-0,c(-1,1)*.Machine$double.xmin,2^-1074,1e-140,1e-99,1e-10,.01,.1,1,
       1+2^-52,2,3,5,30,40,100,1e10,1e30,1e50,1e151,1e200,1e307)
z <- expand.grid(x=x,df=df)
xx <- c(z$x,-z$x,rnorm(50000,sd=20),runif(40000,-1,1)*10^runif(40000,-200,300))
dd <- c(z$df,z$df,sample(1:200,50000,replace=TRUE),exp(runif(40000,-6,20)))
ans <- cbind(xx,dd)
for (lower in c(TRUE,FALSE)) for (lp in c(FALSE,TRUE)) {
    ans <- cbind(ans, suppressWarnings(pt(xx, df=dd, lower.tail=lower, log.p=lp)))
}
stopifnot(nrow(ans) == 91512, ncol(ans) == 6)
writeBin(as.double(t(ans)),args[1],size=8,endian='big')
cat('Student t inputs', nrow(ans), 'results', 4*nrow(ans), '\n')
