#!/usr/bin/env Rscript
# Run from repository root. Does not alter original data.
options(stringsAsFactors=FALSE)
x <- readRDS('data/processed/bottomly_filtered.rds')
stopifnot(is.list(x), all(c('counts','pheno') %in% names(x)))
Y <- as.matrix(x$counts); P <- as.data.frame(x$pheno)
cat('Counts:', paste(dim(Y),collapse=' x '), ' phenotype:',paste(dim(P),collapse=' x '),'\n')
cat('Phenotype fields:',paste(names(P),collapse=', '),'\n')
if(is.null(colnames(Y)) || anyDuplicated(colnames(Y))) stop('Count sample IDs missing/duplicated')
if(!all(colnames(Y) %in% rownames(P))){
  idfield <- intersect(c('sample.id','sample_id','sample','SampleID'),names(P))
  if(!length(idfield))stop('Cannot align phenotype to count columns; inspect object')
  rownames(P) <- as.character(P[[idfield[1]]])
}
if(!all(colnames(Y) %in% rownames(P))) stop('Sample ID mismatch')
P <- P[colnames(Y),,drop=FALSE]
strainfield <- intersect(c('strain','condition'),names(P));batchfield <- intersect(c('experiment.number','batch'),names(P))
if(!length(strainfield) || !length(batchfield))stop('Missing strain/batch field')
if(anyNA(Y) || any(Y<0) || any(abs(Y-round(Y))>1e-8))stop('Invalid counts')
if(anyNA(P[[batchfield[1]]]) || anyNA(P[[strainfield[1]]]))stop('Missing metadata')
stopifnot(nrow(Y)>3000,ncol(Y)>=10)
O <- 'data/matched_factorial';dir.create(O,recursive=TRUE,showWarnings=FALSE)
T <- data.frame(gene_id=if(!is.null(rownames(Y)))rownames(Y) else paste0('gene_',seq_len(nrow(Y))),Y,check.names=FALSE)
write.table(T,file.path(O,'bottomly_counts.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
M <- data.frame(sample_id=colnames(Y),batch=as.character(P[[batchfield[1]]]),condition=as.character(P[[strainfield[1]]]))
write.csv(M,file.path(O,'bottomly_metadata.csv'),row.names=FALSE)
print(table(M$condition,M$batch))
cat('Wrote validated input files to',O,'\n')
