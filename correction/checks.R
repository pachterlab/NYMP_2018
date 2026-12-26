# In simulations/RSEM/R/tcc.R, line 79, use i <- keep_tcc(table).
# The filter is applied to a cell-by-class matrix, after normalization.
keep_tcc <- function(x) {
    x <- as.matrix(x)
    stopifnot(is.numeric(x),nrow(x)>0,!anyNA(x))
    10*colSums(x==0) <= 9*nrow(x)
}

# Evaluate empirical false discovery fractions only at observed p-values.
# Retain the full positive denominator. Combine tied scores before counting.
rank_curve <- function(true_DE,pvalues) {
    stopifnot(length(true_DE)==length(pvalues),!anyNA(true_DE),all(true_DE %in% 0:1),
              sum(true_DE)>0,is.numeric(pvalues))
    i <- which(!is.na(pvalues))
    stopifnot(all(is.finite(pvalues[i]) & pvalues[i]>=0 & pvalues[i]<=1))
    i <- i[order(pvalues[i])]
    keep <- !duplicated(pvalues[i],fromLast=TRUE)
    n <- seq_along(i)[keep]
    tp <- cumsum(true_DE[i])[keep]
    data.frame(pvalues=pvalues[i][keep],n_de=n,n_found=tp,
               fdr=(n-tp)/n,sensitivity=tp/sum(true_DE))
}
# Use in place of the external calculate_fdr in plot_roc.R.
calculate_fdr <- function(true_DE,pvalues,title) {
    d <- rank_curve(true_DE,pvalues)
    c(as.list(d),list(five=sum(d$pvalues<=.05),ten=sum(d$pvalues<=.10),
                      twenty=sum(d$pvalues<=.20),title=title))
}

if(sys.nframe()==0L) {
    m <- outer(1:210,20:22,'<=')*1
    stopifnot(identical(keep_tcc(m),c(FALSE,TRUE,TRUE)))
    z <- rank_curve(c(TRUE,FALSE,FALSE,TRUE),c(.01,.02,.02,NA_real_))
    stopifnot(nrow(z)==2,tail(z$sensitivity,1)==.5,tail(z$fdr,1)==2/3)
    stopifnot(identical(unname(keep_tcc(as.data.frame(m))),keep_tcc(m)))
    stopifnot(nrow(rank_curve(c(1,0),rep(NA_real_,2)))==0)
    demo <- calculate_fdr(c(1,0,0,1),c(.01,.02,.02,NA_real_),"test")
    stopifnot(identical(demo$sensitivity,z$sensitivity),demo$five==2)
    print(z)
}
