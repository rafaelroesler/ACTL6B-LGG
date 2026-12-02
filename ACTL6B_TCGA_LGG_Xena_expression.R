# ACTL6B | TCGA-LGG | UCSC Xena expression comparisons
# Uses the established TCGA LGG Xena hub; no GDC downloads.
# Output: molecular subtype and grade plots; mutation panels are created only
# when a verified patient-level mutation table is supplied (see below).
# This is intentionally conservative: missing mutation calls are NOT wild-type.

options(timeout=1800)
pkgs <- c('UCSCXenaTools','data.table','ggplot2','patchwork','dplyr')
for (p in pkgs) if (!requireNamespace(p, quietly=TRUE)) install.packages(p)
suppressPackageStartupMessages({
  library(UCSCXenaTools); library(data.table); library(ggplot2)
  library(patchwork); library(dplyr)
})

# Stable output directory regardless of where the script is sourced.
root <- file.path(path.expand('~'), 'ACTL6B_TCGA_LGG_Xena')
dir.create(root, recursive=TRUE, showWarnings=FALSE)
message('Project directory: ', root)

# Previously used Xena TCGA-LGG gene-symbol RNA-seq matrix.
# Download the selected files only once, and reuse on subsequent runs.
base <- 'https://tcga.xenahubs.net/download/'
files <- c(expression='TCGA.LGG.sampleMap/HiSeqV2.gz',
           clinical='TCGA.LGG.sampleMap/LGG_clinicalMatrix.gz')
getfile <- function(key) {
  dest <- file.path(root, paste0(key,'.tsv.gz'))
  if (!file.exists(dest) || file.size(dest)<1000) {
    url <- paste0(base, files[[key]])
    message('Downloading ', key, ': ', url)
    tryCatch(download.file(url, dest, mode='wb', method='libcurl', quiet=FALSE),
      error=function(e) stop('Could not retrieve ',key,' from Xena: ',conditionMessage(e)))
  }
  dest
}
exprfile <- getfile('expression')
clinfile <- getfile('clinical')
ex <- data.table::fread(exprfile, check.names=FALSE)
cl <- data.table::fread(clinfile, check.names=FALSE)
message('Expression dimensions: ',paste(dim(ex),collapse=' x '))
message('Clinical dimensions: ',paste(dim(cl),collapse=' x '))

# The first expression column is the gene identifier (typically sample/gene).
gene_col <- names(ex)[1]
act <- ex[as.character(ex[[gene_col]])=='ACTL6B', ]
if (nrow(act)!=1) stop('ACTL6B not found uniquely; inspect expression identifiers: ',gene_col)
expr <- data.frame(sample=names(act)[-1], value=as.numeric(unlist(act[1,-1,with=FALSE])), stringsAsFactors=FALSE)
expr$patient <- substr(gsub('\\.','-',expr$sample),1,12)
expr <- expr[grepl('^TCGA-',expr$patient) & is.finite(expr$value),]
expr <- expr[!duplicated(expr$patient),]

# Inspect clinical column names before making assumptions about grade/subtype.
writeLines(names(cl), file.path(root,'clinical_column_names.txt'))
find_col <- function(patterns, nm) {
  for (p in patterns) { v <- grep(p,nm,ignore.case=TRUE,value=TRUE); if(length(v)) return(v[1]) }
  NA_character_
}
idcol <- find_col(c('^sample$','^sampleID$','^_PATIENT$','^patient$'),names(cl))
if (is.na(idcol)) stop('No patient identifier column found. See clinical_column_names.txt')
cl$patient <- substr(gsub('\\.','-',as.character(cl[[idcol]])),1,12)
cl <- cl[!duplicated(cl$patient),]
dat <- merge(expr, as.data.frame(cl), by='patient')
write.csv(dat, file.path(root,'ACTL6B_patient_expression_clinical.csv'),row.names=FALSE)

# Statistical tests and plot construction. No zero-rounded p values.
fmt_p <- function(p) ifelse(is.na(p),'NA',ifelse(p<1e-4,'< 0.0001',formatC(p,format='f',digits=4)))
makeplot <- function(d, groupcol, title, panel) {
  x <- d[,c('value',groupcol)]; names(x) <- c('expression','group')
  x <- x[is.finite(x$expression)&!is.na(x$group)&nzchar(as.character(x$group)),]
  x$group <- factor(x$group)
  if(nlevels(x$group)<2) return(NULL)
  p <- if(nlevels(x$group)==2) wilcox.test(expression~group,data=x,exact=FALSE)$p.value else kruskal.test(expression~group,data=x)$p.value
  res <- data.frame(panel=panel,comparison=title,n=nrow(x),p_value=p)
  write.csv(res,file.path(root,paste0('test_',panel,'.csv')),row.names=FALSE)
  ggplot(x,aes(x=group,y=expression,fill=group))+
    geom_boxplot(width=.55,outlier.shape=NA,alpha=.35)+
    geom_jitter(width=.14,height=0,size=.8,alpha=.45)+
    scale_fill_brewer(palette='Set2')+
    labs(title=paste0(panel,'. ',title),subtitle=paste0('Global p ',fmt_p(p)),
         x=NULL,y='ACTL6B expression (Xena HiSeqV2)')+
    theme_classic(base_family='Arial',base_size=11)+
    theme(legend.position='none',axis.text.x=element_text(angle=25,hjust=1))
}

# Identify subtype and grade columns from Xena clinical matrix.
subcol <- find_col(c('IDH.codel.subtype','IDH.*codel','molecular.*subtype'),names(dat))
gradecol <- find_col(c('^histological_grade$','^grade$','neoplasm_histologic_grade','tumor_grade'),names(dat))
plots <- list()
if(!is.na(subcol)) plots[['A']] <- makeplot(dat,subcol,'Molecular subtype','A') else message('Subtype column not identified; column list saved.')
if(!is.na(gradecol)) plots[['B']] <- makeplot(dat,gradecol,'Histological grade','B') else message('Grade column not identified; column list saved.')

# Mutation panels require VERIFIED coverage; do not infer WT from missing records.
# Expected optional file: ACTL6B_verified_mutation_status.csv
# Columns: patient, gene, status (Mutant / Wild-type). Each patient must have
# explicit assessed status for each gene. The file is not generated here.
mutfile <- file.path(root,'ACTL6B_verified_mutation_status.csv')
if(file.exists(mutfile)) {
  mut <- read.csv(mutfile,stringsAsFactors=FALSE)
  stopifnot(all(c('patient','gene','status') %in% names(mut)))
  genes <- c('IDH1','IDH2','TP53','NOTCH1','PTEN','EGFR')
  for(i in seq_along(genes)) {
    g <- genes[i]; letter <- LETTERS[i+2]
    mm <- mut[mut$gene==g & mut$status %in% c('Mutant','Wild-type'),]
    mm <- mm[!duplicated(mm$patient),]
    dd <- merge(dat[,c('patient','value')],mm[,c('patient','status')],by='patient')
    if(nrow(dd)>0) plots[[letter]] <- makeplot(dd,'status',paste0(g,' mutation'),letter)
  }
}
plots <- Filter(Negate(is.null),plots)
if(length(plots)) {
  fig <- wrap_plots(plots,ncol=2)
  ggsave(file.path(root,'ACTL6B_TCGA_LGG_expression_panels.png'),fig,
         width=13,height=max(6,ceiling(length(plots)/2)*4.3),dpi=400,limitsize=FALSE)
  ggsave(file.path(root,'ACTL6B_TCGA_LGG_expression_panels.pdf'),fig,
         width=13,height=max(6,ceiling(length(plots)/2)*4.3),limitsize=FALSE)
}
message('Finished. Output: ',root)
if(!file.exists(mutfile)) message('Mutation panels not generated: verified mutation status data not yet supplied.')
