#!/usr/bin/env Rscript
a<-commandArgs(trailingOnly=TRUE);mode<-if(length(a))a[1] else 'pilot'
p<-file.path('results','matched_factorial_v2',mode);d<-read.csv(file.path(p,'evaluations.csv'))
res<-list()
for(m in unique(d$method))for(adj in unique(d$adjusted))for(metric in c('FDP','power')){
 s<-subset(d,method==m&adjusted==adj)
 cells<-lapply(list(c(0,0),c(.5,0),c(0,1),c(.5,1)),function(v){
  z<-s[s$rho==v[1]&s$imbalance==v[2],c('replicate',metric)];names(z)[2]<-paste0('y',which(v[1]==c(0,.5)),v[2]);z})
 names(cells)<-c('a','b','c','e');for(i in 1:4)names(cells[[i]])[2]<-c('y00','y10','y01','y11')[i]
 z<-Reduce(function(x,y)merge(x,y,by='replicate'),cells)
 if(nrow(z)<2)stop('Missing paired cells')
 effects<-list(dependence=((z$y10-z$y00)+(z$y11-z$y01))/2,
 imbalance=((z$y01-z$y00)+(z$y11-z$y10))/2,
 interaction=(z$y11-z$y01)-(z$y10-z$y00))
 for(nm in names(effects)){
  v<-effects[[nm]];N<-length(v);est<-mean(v);se<-sd(v)/sqrt(N)
  res[[length(res)+1]]<-data.frame(method=m,adjusted=adj,metric=metric,contrast=nm,
   N=N,estimate=est,MCSE=se,lower=est-qt(.975,N-1)*se,upper=est+qt(.975,N-1)*se)
 }
}
out<-do.call(rbind,res);write.csv(out,file.path(p,'paired_contrasts.csv'),row.names=FALSE);print(out)
