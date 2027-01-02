#!/usr/bin/env Rscript
# Matched factorial normalization sensitivity. Run from repository root.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L || args[2]!='pilot') stop('Usage: Rscript 04_normalization_sensitivity.R counts.tsv pilot')
for(p in c('edgeR','limma','DESeq2')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package: ',p)
raw <- read.delim(args[1],check.names=FALSE)
meta <- read.csv('data/matched_factorial/bottomly_metadata.csv',check.names=FALSE)
ids <- intersect(names(raw)[-1],meta$sample_id)
meta <- meta[match(ids,meta$sample_id),,drop=FALSE]
ix <- grepl('D2|DBA',meta$condition,ignore.case=TRUE)
if(sum(ix)<10) stop('Need >=10 DBA/D2 samples')
ids <- ids[ix]
X <- as.matrix(raw[,ids,drop=FALSE]);storage.mode(X)<-'numeric'
stopifnot(all(is.finite(X)),all(X>=0),all(X==round(X)))
sf0 <- colSums(X);stopifnot(all(sf0>0));sf0<-sf0/exp(mean(log(sf0)))
Z <- sweep(X,2,sf0,'/');mu<-rowMeans(Z);v<-apply(Z,1,var)
good<-is.finite(mu)&is.finite(v)&mu>=2&rowSums(X)>=10
mu<-mu[good];v<-v[good];phi<-pmin(2,pmax(.02,(v-mu)/pmax(mu^2,1)))
G<-3000L;if(length(mu)<G)stop('Insufficient genes')
set.seed(714302);j<-sample.int(length(mu),G);mu<-mu[j];phi<-phi[j]
O <- 'results/matched_factorial_v2/sensitivity_pilot';dir.create(O,recursive=TRUE,showWarnings=FALSE)
make <- function(r,rho,imb){
  set.seed(714400+r);n<-6L
  group<-factor(rep(c('control','treatment'),each=n),levels=c('control','treatment'))
  truth<-rep(FALSE,G);truth[sample.int(G,round(.1*G))]<-TRUE
  effect<-numeric(G);effect[truth]<-sample(c(-.8,.8),sum(truth),replace=TRUE)
  gamma<-rnorm(G,0,.5);loading<-sample(c(-1,1),G,replace=TRUE)
  sf<-sample(sf0,2*n,replace=TRUE);z<-rnorm(2*n);eps<-matrix(rnorm(G*2*n),G,2*n)
  batch<-if(imb)c(rep('A',5),'B','A',rep('B',5)) else rep(c(rep('A',3),rep('B',3)),2)
  batch<-factor(batch,levels=c('A','B'))
  eta<-sqrt(rho)*outer(loading,z)+sqrt(1-rho)*eps
  u<-pmax(1e-12,pmin(1-1e-12,pnorm(eta)))
  logmean<-outer(log(mu),log(sf),'+')+outer(effect*log(2),as.numeric(group=='treatment'))+outer(gamma,as.numeric(batch=='B'))
  means<-exp(pmin(logmean,25))
  counts<-matrix(qnbinom(as.vector(u),mu=as.vector(means),size=rep(1/phi,2*n)),G,2*n)
  colnames(counts)<-paste0('S',seq_len(2*n));rownames(counts)<-paste0('g',seq_len(G))
  md<-data.frame(row.names=colnames(counts),group=group,batch=batch)
  stopifnot(qr(model.matrix(~batch+group,md))$rank==3)
  list(y=counts,md=md,truth=truth,r=r,rho=rho,imb=as.integer(imb),eta=eta)
}
rows<-list();sets<-list();warnings_log<-list();errors<-list();validation<-list()
addwarn <- function(key,msg){warnings_log[[length(warnings_log)+1L]] <<- data.frame(key=key,message=msg)}
for(r in 1:2)for(rho in c(0,.5))for(imb in c(FALSE,TRUE)){
  s<-make(r,rho,imb);y<-s$y;keep<-rowSums(y)>=10;yy<-y[keep,,drop=FALSE]
  key0<-paste(r,rho,as.integer(imb),sep=':')
  validation[[length(validation)+1L]]<-data.frame(replicate=r,rho=rho,imbalance=as.integer(imb),genes=nrow(y),retained=sum(keep),truth_total=sum(s$truth),truth_retained=sum(s$truth[keep]),zero_fraction=mean(y==0),min_library=min(colSums(y)),max_library=max(colSums(y)),latent_abs_cor=mean(abs(cor(t(s$eta[seq_len(100),]))[upper.tri(matrix(0,100,100))])))
  for(adj in c(FALSE,TRUE)){
    des<-if(adj)~batch+group else ~group;mat<-model.matrix(des,s$md)
    for(m in c('edgeR_LRT','edgeR_QL','limma_voom','DESeq2')){
      norms<-if(m=='DESeq2')'native' else c('TMM','TMMwsp','RLE')
      for(norm in norms){
        key<-paste(key0,as.integer(adj),m,norm,sep=':')
        result<-tryCatch(withCallingHandlers({
          if(m=='DESeq2'){
            ds<-DESeq2::DESeqDataSetFromMatrix(yy,s$md,design=des)
            ds<-DESeq2::DESeq(ds,quiet=TRUE)
            q<-as.numeric(DESeq2::results(ds,contrast=c('group','treatment','control'))$padj)
            nfmin<-NA_real_;nfmax<-NA_real_
          } else {
            d<-edgeR::DGEList(yy)
            d<-edgeR::calcNormFactors(d,method=norm)
            nf<-d$samples$norm.factors
            if(any(!is.finite(nf))||any(nf<=0))stop('Nonfinite or nonpositive normalization factor')
            nfmin<-min(nf);nfmax<-max(nf)
            if(m=='limma_voom'){
              vo<-limma::voom(d,mat,plot=FALSE);f<-limma::eBayes(limma::lmFit(vo,mat))
              q<-p.adjust(f$p.value[,ncol(mat)],'BH')
            }else{
              d<-edgeR::estimateDisp(d,mat)
              if(m=='edgeR_LRT')test<-edgeR::glmLRT(edgeR::glmFit(d,mat),coef=ncol(mat))
              else test<-edgeR::glmQLFTest(edgeR::glmQLFit(d,mat),coef=ncol(mat))
              q<-p.adjust(test$table$PValue,'BH')
            }
          }
          calls<-which(!is.na(q)&q<=.05)
          tp<-sum(s$truth[keep][calls]);fp<-length(calls)-tp
          list(calls=calls,row=data.frame(replicate=r,rho=rho,imbalance=as.integer(imb),adjusted=as.integer(adj),method=m,normalization=norm,discoveries=length(calls),TP=tp,FP=fp,FDP=fp/max(1,length(calls)),power=tp/sum(s$truth),power_retained=tp/max(1,sum(s$truth[keep])),retained=sum(keep),norm_min=nfmin,norm_max=nfmax))
        },warning=function(w){addwarn(key,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
        if(inherits(result,'error')) errors[[length(errors)+1L]]<-data.frame(key=key,error=conditionMessage(result))
        else {rows[[length(rows)+1L]]<-result$row;sets[[key]]<-result$calls}
      }
    }
  }
}
writeout<-function(x,name){if(length(x))write.csv(do.call(rbind,x),file.path(O,name),row.names=FALSE)}
writeout(rows,'normalization_evaluations.csv');writeout(warnings_log,'normalization_warnings.csv');writeout(errors,'errors.csv');writeout(validation,'simulation_validation.csv')
if(length(errors))stop(length(errors),' fits failed; inspect errors.csv')
eval<-do.call(rbind,rows);stopifnot(nrow(eval)==160L,all(is.finite(eval$FDP)),all(eval$FDP>=0&eval$FDP<=1),all(eval$power>=0&eval$power<=1))
agreements<-list()
for(r in 1:2)for(rho in c(0,.5))for(imb in 0:1)for(adj in 0:1)for(m in c('edgeR_LRT','edgeR_QL','limma_voom')){
  prefix<-paste(r,rho,imb,adj,m,sep=':')
  for(pair in list(c('TMM','TMMwsp'),c('TMM','RLE'),c('TMMwsp','RLE'))){
    a<-sets[[paste(prefix,pair[1],sep=':')]];b<-sets[[paste(prefix,pair[2],sep=':')]]
    un<-union(a,b);jac<-if(length(un)==0)1 else length(intersect(a,b))/length(un)
    agreements[[length(agreements)+1L]]<-data.frame(replicate=r,rho=rho,imbalance=imb,adjusted=adj,method=m,normalization_a=pair[1],normalization_b=pair[2],jaccard=jac,discordant=length(setdiff(un,intersect(a,b))))
  }
}
writeout(agreements,'normalization_agreement.csv')
contrasts<-list()
for(m in unique(eval$method))for(adj in 0:1)for(norm in unique(eval$normalization[eval$method==m]))for(metric in c('FDP','power','power_retained')){
  z<-subset(eval,method==m&adjusted==adj&normalization==norm)
  for(r in 1:2){
    v<-subset(z,replicate==r)
    get<-function(rho,imb) v[[metric]][v$rho==rho&v$imbalance==imb]
    a<-get(0,0);b<-get(.5,0);c<-get(0,1);d<-get(.5,1)
    if(any(lengths(list(a,b,c,d))!=1L))stop('Incomplete factorial cell')
    contrasts[[length(contrasts)+1L]]<-data.frame(replicate=r,method=m,adjusted=adj,normalization=norm,metric=metric,dependence=b-a,imbalance=c-a,interaction=d-b-c+a)
  }
}
writeout(contrasts,'normalization_contrasts.csv')
writeLines(c('Matched factorial normalization sensitivity; pilot 2 paired replicates',capture.output(sessionInfo())),file.path(O,'session.txt'))
cat('PASS:',nrow(eval),'fits;',nrow(do.call(rbind,agreements)),'agreement comparisons. Output:',O,'\n')
