#!/usr/bin/env Rscript
# Four-cell diagnostic; no DE fits. Run from repository root.
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=2L)stop('Usage: Rscript 06_production_audit.R counts.tsv metadata.csv')
if(!requireNamespace('edgeR',quietly=TRUE))stop('edgeR required')
raw<-read.delim(args[1],check.names=FALSE)
M<-read.csv(args[2],check.names=FALSE)
stopifnot(all(c('sample_id','condition')%in%names(M)),!anyDuplicated(raw[[1]]),!anyDuplicated(M$sample_id))
ids<-intersect(names(raw)[-1],M$sample_id);M<-M[match(ids,M$sample_id),,drop=FALSE]
ix<-grepl('D2|DBA',M$condition,ignore.case=TRUE)
if(sum(ix)<10)stop('Need at least 10 D2/DBA samples')
ids<-ids[ix];X<-as.matrix(raw[,ids,drop=FALSE]);storage.mode(X)<-'numeric'
stopifnot(all(is.finite(X)),all(X>=0),all(X==round(X)))
sf0<-colSums(X);stopifnot(all(sf0>0));sf0<-sf0/exp(mean(log(sf0)))
Z<-sweep(X,2,sf0,'/');mu<-rowMeans(Z);v<-apply(Z,1,var)
good<-is.finite(mu)&is.finite(v)&mu>=2&rowSums(X)>=10
mu<-mu[good];v<-v[good];phi<-pmin(2,pmax(.02,(v-mu)/pmax(mu^2,1)))
G<-3000L;if(length(mu)<G)stop('Insufficient genes')
n<-6L
set.seed(714302);j<-sample.int(length(mu),G);mu<-mu[j];phi<-phi[j]
# Load the exact generator definition from the original v2 script without running its fits.
src<-readLines('scripts/matched_factorial/01_matched_factorial_v2.R',warn=FALSE)
start<-grep('^make<-function',src);end<-grep('^fit<-function',src)
if(length(start)!=1L||length(end)!=1L||end<=start)stop('Original generator boundaries changed; audit requires review')
eval(parse(text=paste(src[start:(end-1L)],collapse='\n')),envir=environment())
O<-'results/matched_factorial_v2/production_checked';if(dir.exists(O))stop('Output folder exists');dir.create(O,recursive=TRUE,showWarnings=FALSE)
counts_rows<-list();depend_rows<-list();norm_rows<-list();design_rows<-list()
for(r in 1:30)for(rho in c(0,.5))for(imb in c(FALSE,TRUE)){
  s<-make(r,rho,imb);y<-s$y;md<-s$md
  if(rho==0 && !imb) ref<-s
  stopifnot(identical(ref$truth,s$truth),sum(s$truth)==300,nrow(y)==3000,ncol(y)==12,all(table(md$group,md$batch)==if(imb)matrix(c(5,1,1,5),2) else 3))
  stopifnot(all(is.finite(y)),all(y>=0),all(y==round(y)))
  keep<-rowSums(y)>=10
  counts_rows[[length(counts_rows)+1L]]<-data.frame(replicate=r,rho=rho,imbalance=as.integer(imb),genes=nrow(y),retained=sum(keep),truth_total=sum(s$truth),truth_retained=sum(s$truth[keep]),zero_fraction=mean(y==0),mean_count=mean(y),median_count=median(y),max_count=max(y),library_min=min(colSums(y)),library_max=max(colSums(y)))
  mat<-model.matrix(~batch+group,md)
  design_rows[[length(design_rows)+1L]]<-data.frame(replicate=r,rho=rho,imbalance=as.integer(imb),group=c('control','control','treatment','treatment'),batch=c('A','B','A','B'),n=as.vector(t(table(md$group,md$batch))),rank=qr(mat)$rank)
  # Correlations across 12 samples are descriptive, not identification of rho.
  selected<-seq_len(min(200L,nrow(y)))
  latent<-cor(t(s$latent[selected,,drop=FALSE]));lc<-latent[upper.tri(latent)]
  observed<-cor(t(log2(y[selected,,drop=FALSE]+1)));oc<-observed[upper.tri(observed)]
  depend_rows[[length(depend_rows)+1L]]<-data.frame(replicate=r,rho=rho,imbalance=as.integer(imb),latent_mean=mean(lc),latent_mean_abs=mean(abs(lc)),observed_mean=mean(oc),observed_mean_abs=mean(abs(oc)),observed_median_abs=median(abs(oc)))
  for(method in c('TMM','TMMwsp','RLE')){
    warns<-character()
    d<-tryCatch(withCallingHandlers(edgeR::calcNormFactors(edgeR::DGEList(y[keep,,drop=FALSE]),method=method),warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
    if(inherits(d,'error'))stop('Normalization failed for replicate ',r,' rho ',rho,' imbalance ',imb,' method ',method,': ',conditionMessage(d))
    nf<-d$samples$norm.factors
    delta<-NA_real_
    if(method=="TMM"){
      x<-y[keep,,drop=FALSE];lib<-colSums(x)
      q<-apply(x,2,quantile,.75)/lib
      stopifnot(median(q)>1e-20)
      j<-which.min(abs(q-mean(q)))
      z<-withCallingHandlers(sapply(seq_len(ncol(x)),function(i){
        ok<-x[,i]>0 & x[,j]>0
        edgeR:::.calcFactorTMM(x[ok,i],x[ok,j],lib[i],lib[j])
      }),warning=function(w)stop(conditionMessage(w)))
      delta<-max(abs(z/exp(mean(log(z)))-nf))
      stopifnot(delta<1e-12)
    }
    norm_rows[[length(norm_rows)+1L]]<-data.frame(replicate=r,rho=rho,imbalance=as.integer(imb),normalization=method,warnings=length(warns),warning_text=paste(unique(warns),collapse=' | '),positive_pair_difference=delta,factor_min=min(nf),factor_max=max(nf),factors_valid=all(is.finite(nf)&nf>0))
  }
}
writeout<-function(x,name)write.csv(do.call(rbind,x),file.path(O,name),row.names=FALSE)
writeout(counts_rows,'four_cell_diagnostics.csv');writeout(depend_rows,'dependence_diagnostics.csv');writeout(norm_rows,'normalization_diagnostics.csv');writeout(design_rows,'design_diagnostics.csv')
writeLines(c('Four-cell diagnostic; original v2 make() generator extracted verbatim',capture.output(sessionInfo())),file.path(O,'audit_session.txt'))
stopifnot(all(do.call(rbind,norm_rows)$factors_valid),all(do.call(rbind,design_rows)$rank==3))
cat('PASS: 120 simulated datasets, 360 normalization checks. Output:',O,'\n')
