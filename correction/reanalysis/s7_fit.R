# Refit the two TCC rules on the same inputs, skipping fits that plot_roc.R discards.
suppressPackageStartupMessages(library(lmtest))
sf_fun=DESeq2::estimateSizeFactorsForMatrix
src=readLines('../../simulations/RSEM/R/tcc.R')
stopifnot(grepl('sum(x==0) < 189',src[79],fixed=TRUE))
eval(parse(text=src[75:97]))
lr_old=LR
eval(parse(text=sub('sum(x==0) < 189','sum(x==0) <= 189',src[75:97],fixed=TRUE)))
lr_new=LR
case=commandArgs(TRUE)[1];root=file.path('build/s7',case)
out=paste0('checks/s7/',case)
read_matrix=function(key){
 f=file.path(root,key)
 len=file.size(f)/4
 x=readBin(f,'integer',n=len,size=4,endian='little')
 stopifnot(length(x)==len,len%%210==0)
 matrix(x,nrow=210)
}
pos=read_matrix('positive.bin')
stopifnot(all(pos>0))
# Zero-containing rows are ignored by the default DESeq2 geometric-mean ratio.
sf=sf_fun(t(pos));stopifnot(all(is.finite(sf)),all(sf>0))
z=read_matrix('eligible.bin')
tab=read.delim(file.path(root,'classes.tsv'))
stopifnot(nrow(tab)==ncol(z),all(tab$n==colSums(z>0)),min(tab$n)==21)
a=read.delim(file.path(root,'truth.tsv'))
a$truth=as.logical(a$truth)
stopifnot(!anyNA(a$truth))
x=z/sf;rm(z)
ix=split(seq_len(nrow(tab)),factor(tab$gene,levels=a$gene))
a$nnew=lengths(ix);a$nold=a$nnew-tabulate(match(tab$gene[tab$n==21],a$gene),nbins=nrow(a))
y=rep(0:1,each=105)
family=binomial()
fit=function(j){
 if(!length(j)||length(j)>52)return(c(NA_real_,NA_real_,0))
 f=glm.fit(cbind(1,x[,j,drop=FALSE]),y,family=family)
 p=pchisq(abs(f$null.deviance-f$deviance),df=f$rank-1,lower.tail=FALSE)
 c(p,as.numeric(f$converged),f$rank-1)
}
a$pold=a$pnew=NA_real_
a$converged_old=a$converged_new=NA_real_
cat(case,'truth',sum(a$truth),'eligible genes',sum(a$nnew>0),'changed',sum(a$nnew!=a$nold),'\n')
ind=which(a$nnew>0 & a$nold<=52)
ref=unique(c(ind[round(seq(1,length(ind),length.out=36))],head(which(a$nold==0 & a$nnew>0),4),head(which(a$nold!=a$nnew & a$nold>0),10)))
res=matrix(NA_real_,nrow(a),4)
err=0; warnings_fit=0
withCallingHandlers({
for(i in ind){
 j=ix[[i]]
 old=fit(j[tab$n[j]>21])
 new=if(a$nold[i]==a$nnew[i]) old else fit(j)
 if(i %in% ref){
  for(pair in list(list(f=lr_old,v=old),list(f=lr_new,v=new))){
    r=pair$f(x[,j,drop=FALSE])
    if(r$n_tccs>52)next
    stopifnot(isTRUE(all.equal(as.numeric(r$p),pair$v[1],tolerance=1e-8)))
    if(!is.na(r$p))err=max(err,abs(r$p-pair$v[1]))
  }
 }
 res[i,]=c(old[1:2],new[1:2])
}
},warning=function(w){ warnings_fit<<-warnings_fit+1;invokeRestart('muffleWarning') })
a$pold=res[,1];a$pnew=res[,3];a$converged_old=res[,2];a$converged_new=res[,4]
cat('native checks',length(ref),'max absolute p error',err,'warnings',warnings_fit,'nonconverged',sum(a$converged_old==0,na.rm=T),sum(a$converged_new==0,na.rm=T),'\n')
a$old_bh=p.adjust(a$pold,'BH')
a$new_bh=p.adjust(a$pnew,'BH')
print(with(a,table(pold<.05,pnew<.05,useNA='always')))
print(with(a,table(old_bh<.05,new_bh<.05,useNA='always')))
f=gzfile(paste0(out,'_fits.csv.gz'),'wt');write.csv(a,f,row.names=FALSE);close(f)
