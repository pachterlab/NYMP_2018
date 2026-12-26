suppressPackageStartupMessages(library(lmtest))
sf_fun=DESeq2::estimateSizeFactorsForMatrix
src=readLines('../../simulations/RSEM/R/transcripts.R')
eval(parse(text=src[28:(which(src=='LR_fit <- function(counts, genes)')-1)]))
s=read.delim('build/s7/map.tsv')
y=rep(0:1,each=105)
case=commandArgs(TRUE)[1]
d=file.path("build/s7",case)
meta=read.delim(file.path(d,'truth.tsv'))
family=binomial()
for (kind in c('tx','gene')){
 t=round(readRDS(file.path(d,if(kind=='tx') 'tx_tximport.rds' else 'tximport.rds'))$counts)
 genes=if(kind=='tx')s$gene else rownames(t)
 if(kind=='tx')stopifnot(all(rownames(t)==s$tx))
 keep=rowSums(t>0)>=21
 sf=sf_fun(t[rowSums(t==0)==0,,drop=FALSE])
 x=t(t[keep,,drop=FALSE])/sf
 rm(t);gc()
 ix=split(seq_len(ncol(x)),factor(genes[keep],levels=meta$gene))
 todo=which(lengths(ix)>0)
 ref=todo[round(seq(1,length(todo),length.out=50))]
 delta=0
 res=matrix(NA_real_,nrow(meta),2)
 for (i in todo){
  xx=x[,ix[[i]],drop=FALSE]
  fit=suppressWarnings(glm.fit(cbind(1,xx),y,family=family))
  pv=pchisq(abs(fit$null.deviance-fit$deviance),df=fit$rank-1,lower.tail=FALSE)
  res[i,]=c(pv,as.numeric(fit$converged))
  if(i %in% ref){
    v=suppressWarnings(LR(xx))
    stopifnot(abs(pv-v)<1e-7)
    delta=max(delta,abs(pv-v))
  }
 }
 meta[[paste0('p',kind)]]=res[,1]
 meta[[paste0('ok',kind)]]=res[,2]
 cat(case,kind,'native error',delta,'n',length(todo),'nonconvergence',sum(res[,2]==0,na.rm=T),'\n')
}
f=gzfile(paste0('checks/s7/',case,'_s3.csv.gz'),'wt')
write.csv(meta,f,row.names=FALSE);close(f)
