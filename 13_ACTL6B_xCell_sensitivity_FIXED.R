# Portable path adaptation; run via RUN_ACTL6B.R. Original in archive.
local({
options(timeout=1800)
for(p in c('xCell','GSEABase','data.table')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package: ',p)
root <- file.path(Sys.getenv("ACTL6B_PROJECT"), "data", "TCGA")
out <- file.path(root,'ACTL6B_xCell','sensitivity_no_ACTL6B'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
f <- file.path(root,'ACTL6B_xCell','ACTL6B_xCell_scores.csv')
if(!file.exists(f)) stop('Original 509-sample score file missing: ',f)
old <- as.matrix(read.csv(f,row.names=1,check.names=FALSE)); stopifnot(ncol(old)==509L)
ids <- substr(colnames(old),1,15); stopifnot(!anyDuplicated(ids),all(substr(ids,14,15)=='01'))
if(exists('expr_lgg',.GlobalEnv,inherits=FALSE)) X <- get('expr_lgg',.GlobalEnv) else {
 paths <- c(file.path(root,'expression.tsv.gz'),file.path(root,'expression.tsv'),file.path(path.expand('~'),'ACTL6B_TCGA_LGG_Xena','expression.tsv.gz'))
 paths <- paths[file.exists(paths)]
 if(!length(paths)) stop('Original cached expression file not found; original expression data required to ensure comparability.')
 raw <- data.table::fread(paths[1],check.names=FALSE); X <- as.matrix(raw[,-1,with=FALSE]); storage.mode(X)<-'double'; rownames(X)<-as.character(raw[[1]]); colnames(X)<-gsub('[.]','-',names(raw)[-1]); rm(raw)
}
b <- substr(colnames(X),1,15); stopifnot(!anyDuplicated(b),!anyDuplicated(rownames(X)), 'ACTL6B'%in%rownames(X)); j<-match(ids,b); stopifnot(!anyNA(j)); X<-X[,j,drop=FALSE]; colnames(X)<-ids; stopifnot(all(is.finite(X)))
y<-as.numeric(X['ACTL6B',]); data('xCell.data',package='xCell',envir=.GlobalEnv)
extract <- function(s){s<-as.matrix(s); k<-which(tolower(rownames(s))=='neurons'); j<-match(ids,substr(colnames(s),1,15)); stopifnot(length(k)==1L,!anyNA(j)); v<-as.numeric(s[k,j]); stopifnot(all(is.finite(v))); v}
vold<-extract(old)
cat('Recalculating original scores...\n'); v0<-extract(xCell::xCellAnalysis(X,rnaseq=TRUE))
cat('Original score agreement:',max(abs(v0-vold)),'\n'); if(max(abs(v0-vold))>1e-6) stop('Recomputed neuronal scores differ from archived scores; inspect original input/settings before interpreting sensitivity.')
cat('Recalculating without ACTL6B...\n'); v1<-extract(xCell::xCellAnalysis(X[rownames(X)!='ACTL6B',,drop=FALSE],rnaseq=TRUE))
res<-do.call(rbind,lapply(list(original=v0,without_ACTL6B=v1),function(v){t<-cor.test(y,v,method='spearman',exact=FALSE); data.frame(n=length(y),rho=unname(t$estimate),p=t$p.value)})); res$analysis<-rownames(res); rownames(res)<-NULL
write.csv(res,file.path(out,'sensitivity_summary.csv'),row.names=FALSE); write.csv(data.frame(sampleID=ids,ACTL6B=y,original=v0,without_ACTL6B=v1),file.path(out,'sample_scores.csv'),row.names=FALSE); print(res)
})
