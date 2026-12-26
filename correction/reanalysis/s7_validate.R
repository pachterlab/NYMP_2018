# Confirm mapping and cell order of all the deposited count matrices.
t2g=read.delim("build/s7/map.tsv")
for(case in c('independent','experimental','correlated')){
  dir=file.path("build/s7",case)
  g=readRDS(file.path(dir,'tximport.rds'))$counts
  t=readRDS(file.path(dir,'tx_tximport.rds'))$counts
  stopifnot(all(dim(t)==c(173259,210)),all(dim(g)==c(38010,210)),all(rownames(t)==t2g$tx),setequal(rownames(g),t2g$gene))
  z=rowsum(t,t2g$gene)
  err=max(abs(z[rownames(g),]-g))
  m=scan(file.path(dir,'tcc_sums.txt'),quiet=TRUE)
  lab=read.table(file.path(dir,'batchfile.txt'))
  h=grepl('rsem_perturb/',lab$V2)
  cat(case,'z-g max err',err,'total reads g tcc',sum(g),sum(m),'corr same',cor(colSums(g),m),'swap',cor(colSums(g),m[c(106:210,1:105)]),'batch ordered?',all(h==rep(c(TRUE,FALSE),each=105)),'\n')
  stopifnot(err<1e-4,all(h==rep(c(TRUE,FALSE),each=105)))
  rm(t,z,g);gc()
}
