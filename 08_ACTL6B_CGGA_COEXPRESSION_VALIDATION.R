# Portable path adaptation; run via RUN_ACTL6B.R. Original in archive.
local({
options(timeout=1800)
for(p in c('data.table','pheatmap','ggplot2','patchwork','gridExtra')) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
root <- file.path(Sys.getenv("ACTL6B_PROJECT"), "data", "CGGA"); dir.create(root,recursive=TRUE,showWarnings=FALSE)
out <- file.path(root,'Coexpression_validation'); dir.create(out,showWarnings=FALSE)
f <- file.path(Sys.getenv("ACTL6B_PROJECT"), "data", "TCGA", 'heatmaps_ACTL6B/ACTL6B_genomewide_Spearman_primary_TCGA_LGG.csv')
if(!file.exists(f)) stop('Original Figure 5 correlation CSV not found: ',f)
a <- read.csv(f); stopifnot(all(c('gene','rho') %in% names(a)))
a <- subset(a,gene!='ACTL6B' & is.finite(rho)); a <- a[order(-a$rho),]; a <- rbind(head(a,25),tail(a,25)[25:1,]); stopifnot(nrow(a)==50,!anyDuplicated(a$gene),all(a$rho[1:25]>0),all(a$rho[26:50]<0)); a$direction <- rep(c('Positive','Negative'),each=25); write.csv(a,file.path(out,'TCGA_fixed_50.csv'),row.names=FALSE)
fetch <- function(n,clinical=FALSE){
 type <- paste0('mRNAseq_',n,if(clinical) '_clinical' else ''); name <- paste0('CGGA.',type,if(!clinical) '.RSEM-genes' else '', '.20200506.txt.zip'); z <- file.path(root,name)
 valid <- function() file.exists(z) && isTRUE(tryCatch(nrow(unzip(z,list=TRUE))>0,error=function(e) FALSE))
 if(!valid()) for(host in c('https://www.cgga.org.cn','https://cgga.org.cn','http://www.cgga.org.cn')){try(download.file(paste0(host,'/download?file=download/20200506/',name,'&type=',type,'&time=20200506'),z,mode='wb',method='libcurl'),silent=TRUE); if(valid()) break}
 if(!valid()) stop('Invalid archive: ',name)
 entries <- unzip(z,list=TRUE)$Name; entries <- entries[grepl('\\.txt$',entries,ignore.case=TRUE)&!grepl('__MACOSX',entries)]; stopifnot(length(entries)==1)
 data.table::fread(unzip(z,files=entries,exdir=root),data.table=FALSE,check.names=FALSE)
}
norm <- function(x) gsub('[^a-z0-9]','',tolower(trimws(x)))
col <- function(d,choices){i <- match(norm(choices),norm(names(d))); i <- i[!is.na(i)]; if(!length(i)) stop('Missing column: ',paste(choices,collapse='/')); d[[i[1]]]}
load <- function(n){
 c <- fetch(n,TRUE); e <- fetch(n); ids <- trimws(as.character(col(c,c('CGGA_ID','Sample_ID','sample','ID')))); stopifnot(!anyNA(ids),!anyDuplicated(ids),!anyDuplicated(trimws(names(e)[-1])))
 grade <- gsub('WHO|GRADE|[^A-Z0-9]','',toupper(trimws(as.character(col(c,c('Grade','WHO grade')))))); grade <- ifelse(grade %in% c('II','2'),2,ifelse(grade %in% c('III','3'),3,NA))
 keep <- tolower(trimws(as.character(col(c,c('PRS_type','PRS type','Sample type')))))=='primary' & grade %in% 2:3 & ids %in% trimws(names(e)[-1]); keep[is.na(keep)] <- FALSE
 genes <- trimws(as.character(e[[1]])); wanted <- c('ACTL6B',a$gene); dup <- wanted[vapply(wanted,function(g)sum(genes==g,na.rm=TRUE)>1,logical(1))]; if(length(dup)) stop('Ambiguous gene rows: ',paste(dup,collapse=', '))
 m <- matrix(NA_real_,length(wanted),sum(keep),dimnames=list(wanted,ids[keep])); ix <- match(wanted,genes); j <- match(ids[keep],trimws(names(e)[-1]))+1L; m[!is.na(ix),] <- as.matrix(e[ix[!is.na(ix)],j,drop=FALSE]); storage.mode(m)<-'double'; m <- m[,is.finite(m['ACTL6B',]),drop=FALSE]; m[!is.finite(m)] <- NA_real_; stopifnot(ncol(m)>=30); list(m=m,allids=ids,grade=setNames(grade[keep],ids[keep])[colnames(m)])
}
x <- load(325); y <- load(693); if(anyDuplicated(c(x$allids,y$allids))) stop('Overlapping CGGA IDs')
calc <- function(m,label){v <- t(vapply(a$gene,function(g){z<-m[g,]; w<-m['ACTL6B',]; ok<-is.finite(z)&is.finite(w); n<-sum(ok); if(n<30||length(unique(z[ok]))<2||length(unique(w[ok]))<2)return(c(rho=NA,p=NA,n=n)); r<-cor(z[ok],w[ok],method='spearman'); c(rho=r,p=2*pt(-abs(r)*sqrt((n-2)/max(1e-15,1-r^2)),n-2),n=n)},numeric(3))); data.frame(gene=a$gene,direction=a$direction,TCGA_rho=a$rho,CGGA_rho=v[,1],p=v[,2],FDR=p.adjust(v[,2],method='BH',n=50),n=v[,3],cohort=label)}
# Analyze source cohorts separately to avoid pooled expression batch effects.
r <- rbind(calc(x$m,'CGGA-325'),calc(y$m,'CGGA-693')); r$concordant <- sign(r$TCGA_rho)==sign(r$CGGA_rho); write.csv(r,file.path(out,'CGGA_correlations.csv'),row.names=FALSE)
s <- do.call(rbind,lapply(split(r,r$cohort),function(d){ok<-is.finite(d$CGGA_rho); data.frame(cohort=d$cohort[1],N=if(d$cohort[1]=='CGGA-325')ncol(x$m) else ncol(y$m),testable=sum(ok),concordant=sum(d$concordant,na.rm=TRUE),concordant_FDR05=sum(d$concordant & d$FDR<.05,na.rm=TRUE),Pearson=if(sum(ok)>2)cor(d$TCGA_rho[ok],d$CGGA_rho[ok]) else NA,Spearman=if(sum(ok)>2)cor(d$TCGA_rho[ok],d$CGGA_rho[ok],method='spearman') else NA)})); print(s); write.csv(s,file.path(out,'Validation_summary.csv'),row.names=FALSE)
heat <- function(obj,label){m<-obj$m; m<-m[,order(m['ACTL6B',]),drop=FALSE]; z<-t(scale(t(m[a$gene,,drop=FALSE]))); z[!is.finite(z)]<-NA; ann<-data.frame(Grade=factor(obj$grade[colnames(m)]),row.names=colnames(m)); pheatmap::pheatmap(z,cluster_rows=FALSE,cluster_cols=FALSE,show_colnames=FALSE,fontsize_row=7,annotation_col=ann,gaps_row=25,main=paste0(label,' (n = ',ncol(m),')'),color=colorRampPalette(c('#2166AC','white','#B2182B'))(100),breaks=seq(-3,3,length.out=101),na_col='grey85',silent=TRUE)$gtable}
h1<-heat(x,'A  CGGA-325'); h2<-heat(y,'B  CGGA-693'); png(file.path(out,'CGGA_heatmaps.png'),width=14,height=9,units='in',res=600); gridExtra::grid.arrange(h1,h2,ncol=2); dev.off()
p<-ggplot2::ggplot(r,ggplot2::aes(TCGA_rho,CGGA_rho,color=direction))+ggplot2::geom_hline(yintercept=0,color='grey70')+ggplot2::geom_vline(xintercept=0,color='grey70')+ggplot2::geom_abline(slope=1,intercept=0,linetype=2,color='grey50')+ggplot2::geom_point(size=2.5,na.rm=TRUE)+ggplot2::facet_wrap(~cohort)+ggplot2::coord_fixed(xlim=c(-1,1),ylim=c(-1,1))+ggplot2::scale_color_manual(values=c(Negative='#2166AC',Positive='#B2182B'))+ggplot2::labs(x='TCGA Spearman rho',y='CGGA Spearman rho',color='TCGA association')+ggplot2::theme_classic(base_size=12)
ggplot2::ggsave(file.path(out,'CGGA_concordance.png'),p,width=10,height=5,dpi=600,bg='white'); print(p); writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt')); message('Outputs: ',out)
})
