# Replay the six original curves with the released scoring function.
source('../checks.R')
source('../../simulations/RSEM/R/roc_helpers.R')
out=list()
for (case in c('experimental','independent','correlated')) for(k in c("old","tx")){
  file=if(k=='tx') '_s3.csv.gz' else '_fits.csv.gz'
  d=read.csv(paste0('checks/s7/',case,file))
  truth=as.logical(d$truth)
  p=d[[paste0('p',k)]]
  x=calculate_fdr(truth,p,k)
  fixed=rank_curve(truth,p)
  ok=is.finite(x$pvalues)
  stopifnot(identical(ok,c(rep(TRUE,nrow(fixed)),FALSE)),all(x$pvalues[ok]==fixed$pvalues),
    all(x$fdr[ok]==fixed$fdr),all(x$sensitivity[ok]==fixed$sensitivity),tail(x$sensitivity,1)==1,
    tail(x$n_de,1)==nrow(d),abs(tail(x$fdr,1)-(1-mean(truth)))<1e-14)
  out[[length(out)+1]]=data.frame(case,method=k,finite_thresholds=sum(ok),n_missing=sum(is.na(p)),
    n_missed_true=sum(truth[is.na(p)]),last_finite_sensitivity=tail(fixed$sensitivity,1),
    endpoint_sensitivity=tail(x$sensitivity,1),endpoint_fdp=tail(x$fdr,1))
  cat(case,k,'verified',sum(ok),'finite thresholds, 1 missing threshold\n')
}
write.csv(do.call(rbind,out),'checks/s7/endpoint.csv',row.names=FALSE)
