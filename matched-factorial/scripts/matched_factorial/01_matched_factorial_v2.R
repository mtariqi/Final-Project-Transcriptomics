#!/usr/bin/env Rscript
# Experimental design: 2x2 dependence x batch allocation; preserve raw inputs.
a <- commandArgs(trailingOnly=TRUE)
if(length(a)!=3 || !a[3]%in%c('pilot','production'))stop('Usage: Rscript 01_matched_factorial_v2.R counts.tsv metadata.csv pilot|production')
for(pkg in c('DESeq2','edgeR','limma'))if(!requireNamespace(pkg,quietly=TRUE))stop('Missing ',pkg,'; activate project R library')
raw <- read.delim(a[1],check.names=FALSE);M<-read.csv(a[2],check.names=FALSE)
stopifnot(all(c('sample_id','batch','condition')%in%names(M)),!anyDuplicated(raw[[1]]),!anyDuplicated(M$sample_id))
ids<-intersect(names(raw)[-1],M$sample_id);if(length(ids)<10)stop('Too few matching samples')
M<-M[match(ids,M$sample_id),,drop=FALSE]
ix<-grepl('D2|DBA',M$condition,ignore.case=TRUE)
if(sum(ix)>=10){ids<-ids[ix];M<-M[ix,,drop=FALSE]} else stop('Expected at least 10 D2/DBA samples for D2 calibration')
X<-as.matrix(raw[,ids,drop=FALSE]);storage.mode(X)<-'numeric'
if(anyNA(X)||any(X<0)||any(abs(X-round(X))>1e-8))stop('Invalid counts')
sf0<-colSums(X);if(any(sf0<=0))stop('Zero library')
sf0<-sf0/exp(mean(log(sf0)));Z<-sweep(X,2,sf0,'/')
mu<-rowMeans(Z);v<-apply(Z,1,var);good<-is.finite(mu)&is.finite(v)&mu>=2&rowSums(X)>=10
mu<-mu[good];v<-v[good];phi<-pmin(2,pmax(.02,(v-mu)/pmax(mu^2,1)))
G<-3000L;if(length(mu)<G)stop('Insufficient genes')
set.seed(714302);j<-sample.int(length(mu),G);mu<-mu[j];phi<-phi[j]
R<-if(a[3]=='pilot')2L else 30L;n<-6L
O<-file.path('results','matched_factorial_v2',a[3]);dir.create(O,recursive=TRUE,showWarnings=FALSE)
make<-function(r,rho,imb){
 set.seed(714400+r)
 group<-factor(rep(c('control','treatment'),each=n),levels=c('control','treatment'))
 truth<-rep(FALSE,G);truth[sample.int(G,round(.1*G))]<-TRUE
 effect<-numeric(G);effect[truth]<-sample(c(-.8,.8),sum(truth),replace=TRUE)
 gamma<-rnorm(G,0,.5);loading<-sample(c(-1,1),G,replace=TRUE)
 sf<-sample(sf0,2*n,replace=TRUE);z<-rnorm(2*n);eps<-matrix(rnorm(G*2*n),G,2*n)
 batch<-if(imb) c(rep('A',5),'B','A',rep('B',5)) else rep(c(rep('A',3),rep('B',3)),2)
 batch<-factor(batch,levels=c('A','B'))
 eta<-sqrt(rho)*outer(loading,z)+sqrt(1-rho)*eps
 u<-pmax(1e-12,pmin(1-1e-12,pnorm(eta)))
 logmean<-outer(log(mu),log(sf),'+')+outer(effect*log(2),as.numeric(group=='treatment'))+outer(gamma,as.numeric(batch=='B'))
 means<-exp(pmin(logmean,25))
 counts<-matrix(qnbinom(as.vector(u),mu=as.vector(means),size=rep(1/phi,2*n)),G,2*n)
 colnames(counts)<-paste0('S',seq_len(2*n));rownames(counts)<-paste0('g',seq_len(G))
 md<-data.frame(row.names=colnames(counts),group=group,batch=batch)
 stopifnot(qr(model.matrix(~batch+group,md))$rank==3)
 list(y=counts,md=md,truth=truth,r=r,rho=rho,imb=as.integer(imb),latent=eta)
}
fit<-function(s,m,adj){
 y<-s$y;md<-s$md;des<-if(adj)~batch+group else ~group
 mat<-model.matrix(des,md);keep<-rowSums(y)>=10;yy<-y[keep,,drop=FALSE]
 if(nrow(yy)<100)stop('Too few retained genes')
 if(m=='DESeq2'){
   ds<-DESeq2::DESeqDataSetFromMatrix(yy,md,design=des)
   ds<-DESeq2::DESeq(ds,quiet=TRUE)
   # Preserve default independent filtering and Cook's handling.
   q<-as.numeric(DESeq2::results(ds,contrast=c('group','treatment','control'))$padj)
 } else if(m%in%c('edgeR_LRT','edgeR_QL')){
   d<-edgeR::calcNormFactors(edgeR::DGEList(yy));d<-edgeR::estimateDisp(d,mat)
   if(m=='edgeR_LRT')test<-edgeR::glmLRT(edgeR::glmFit(d,mat),coef=ncol(mat))
   else test<-edgeR::glmQLFTest(edgeR::glmQLFit(d,mat),coef=ncol(mat))
   q<-p.adjust(test$table$PValue,'BH')
 } else {
   d<-edgeR::calcNormFactors(edgeR::DGEList(yy));v<-limma::voom(d,mat,plot=FALSE)
   f<-limma::eBayes(limma::lmFit(v,mat));q<-p.adjust(f$p.value[,ncol(mat)],'BH')
 }
 calls<-which(!is.na(q)&q<=.05)
 truth<-s$truth[keep];tp<-sum(truth[calls]);fp<-length(calls)-tp
 data.frame(replicate=s$r,rho=s$rho,imbalance=s$imb,method=m,adjusted=as.integer(adj),
  TP=tp,FP=fp,discoveries=length(calls),FDP=fp/max(1,length(calls)),power=tp/sum(s$truth),
  retained=sum(keep),rank=qr(mat)$rank)
}
rows<-list();errs<-list()
for(r in seq_len(R))for(rho in c(0,.5))for(imb in c(FALSE,TRUE)){
 s<-make(r,rho,imb)
 for(m in c('DESeq2','edgeR_LRT','edgeR_QL','limma_voom'))for(adj in c(FALSE,TRUE)){
   v<-tryCatch(fit(s,m,adj),error=function(e)e)
   if(inherits(v,'error'))errs[[length(errs)+1]]<-data.frame(replicate=r,rho=rho,imbalance=imb,method=m,adjusted=adj,error=conditionMessage(v))
   else rows[[length(rows)+1]]<-v
 }
}
if(length(rows))write.csv(do.call(rbind,rows),file.path(O,'evaluations.csv'),row.names=FALSE)
if(length(errs))write.csv(do.call(rbind,errs),file.path(O,'errors.csv'),row.names=FALSE)
writeLines(c('2x2 Gaussian-copula NB x allocation; D2 calibration; 3000 genes; 6/group; 10% DE.',capture.output(sessionInfo())),file.path(O,'session.txt'))
if(length(errs))stop(length(errs),' fits failed. Inspect errors.csv')
cat('PASS:',length(rows),' fits. Output:',O,'\n')
