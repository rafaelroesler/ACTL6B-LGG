# Portable path adaptation; run via RUN_ACTL6B.R. Original in archive.
local({
options(timeout=1800)
root <- file.path(Sys.getenv("ACTL6B_PROJECT"), "data", "CGGA"); dir.create(root,recursive=TRUE,showWarnings=FALSE)
for(p in c('data.table','survival','survminer','ggplot2','patchwork')) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
fetch <- function(n,clinical=FALSE){
 type <- paste0('mRNAseq_',n,if(clinical) '_clinical' else '')
 name <- paste0('CGGA.',type,if(!clinical) '.RSEM-genes' else '', '.20200506.txt.zip')
 z <- file.path(root,name)
 valid <- function() file.exists(z) && !inherits(try(suppressWarnings(unzip(z,list=TRUE)),silent=TRUE),'try-error') && nrow(suppressWarnings(unzip(z,list=TRUE)))>0
 if(!valid()) for(host in c('https://www.cgga.org.cn','https://cgga.org.cn','http://www.cgga.org.cn')){
  u <- paste0(host,'/download?file=download/20200506/',name,'&type=',type,'&time=20200506')
  message('Downloading ',u); try(download.file(u,z,mode='wb',method='libcurl'),silent=TRUE); if(valid()) break
 }
 if(!valid()) stop('Unable to retrieve valid archive: ',name)
 entries <- unzip(z,list=TRUE)$Name; entries <- entries[grepl('\\.txt$',entries,ignore.case=TRUE) & !grepl('__MACOSX',entries)]
 if(length(entries)!=1) stop('Unexpected archive contents: ',paste(entries,collapse=', '))
 f <- unzip(z,files=entries,exdir=root); data.table::fread(f,data.table=FALSE,check.names=FALSE)
}
norm <- function(x) gsub('[^a-z0-9]','',tolower(x))
col <- function(d, choices){ i <- match(norm(choices),norm(names(d))); i <- i[!is.na(i)]; if(!length(i)) stop('Missing column: ',paste(choices,collapse='/'),' Available: ',paste(names(d),collapse=', ')); names(d)[i[1]] }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
loadcohort <- function(n){
 c <- fetch(n,TRUE); e <- fetch(n); print(names(c))
 id <- trimws(as.character(c[[col(c,c('CGGA_ID','Sample_ID','sample','ID'))]])); if(anyDuplicated(id)) stop('Duplicate clinical IDs in ',n)
 g <- which(toupper(trimws(as.character(e[[1]])))=='ACTL6B'); if(length(g)!=1) stop('Expected one ACTL6B row in ',n,'; found ',length(g))
 v <- num(unlist(e[g,-1],use.names=FALSE)); names(v) <- trimws(names(e)[-1]); if(anyDuplicated(names(v))) stop('Duplicate expression IDs')
 grade <- toupper(trimws(as.character(c[[col(c,c('Grade','WHO grade'))]]))); grade <- gsub('WHO|GRADE|[^A-Z0-9]','',grade); grade <- ifelse(grade %in% c('II','2'),2,ifelse(grade %in% c('III','3'),3,ifelse(grade %in% c('IV','4'),4,NA)))
 status <- tolower(trimws(as.character(c[[col(c,c('PRS_type','PRS type','Sample type'))]])))
 event <- num(c[[col(c,c('Censor (alive=0; dead=1)','Censor','OS status','OS_status'))]])
 days <- num(c[[col(c,c('OS','OS (days)','OS_days'))]])
 d <- data.frame(id=id,cohort=n,grade=grade,status=status,event=event,days=days,ACTL6B=unname(v[id]))
 print(table(d$status,d$grade,useNA='ifany')); print(table(d$event,useNA='ifany'))
 write.csv(c,file.path(root,paste0('clinical_',n,'.csv')),row.names=FALSE)
 if(!any(status=='primary')) stop('Primary status not recognized')
 if(!any(event %in% c(0,1))) stop('Survival status not recognized')
 d
}
d <- rbind(loadcohort(693),loadcohort(325)); if(anyDuplicated(d$id)) stop('Overlapping IDs across cohorts; inspect before pooling')
write.csv(d,file.path(root,'all_samples_audit.csv'),row.names=FALSE)
p <- subset(d,status=='primary' & grade %in% 2:4 & is.finite(ACTL6B) & ACTL6B>=0 & is.finite(days) & days>0 & event %in% c(0,1))
message('Primary grade 2-4 eligible: ',nrow(p),' (original GlioVis: 633)'); print(table(p$cohort,p$grade))

# TCGA: exact patient-level input used in the existing adjusted Cox analysis.
backup <- file.path(Sys.getenv("ACTL6B_PROJECT"), "data", "TCGA", 'ACTL6B_Figures1_2_verified_workspace.rds')
if (!file.exists(backup)) stop('Original TCGA snapshot not found: ',backup)
x <- readRDS(backup); t <- as.data.frame(x$analysis_data)
req <- c('_PATIENT','ACTL6B','vital_status','days_to_death','days_to_last_followup')
if(!all(req %in% names(t))) stop('Missing TCGA columns: ',paste(setdiff(req,names(t)),collapse=', '))
vital <- toupper(trimws(as.character(t$vital_status)))
event <- ifelse(vital=='DECEASED',1L,ifelse(vital=='LIVING',0L,NA_integer_))
tc <- data.frame(id=substr(as.character(t$`_PATIENT`),1,12),ACTL6B=num(t$ACTL6B),event=event,days=ifelse(event==1,num(t$days_to_death),num(t$days_to_last_followup)))
if(anyNA(tc$id)||anyDuplicated(tc$id)) stop('Invalid TCGA patient IDs')
tc <- subset(tc,is.finite(ACTL6B)&is.finite(days)&days>0&event %in% c(0,1))
out <- file.path(root,'KM_final'); dir.create(out,showWarnings=FALSE)
km <- function(a,name,label){
 a$months <- a$days/30.4375; cutoff <- median(a$ACTL6B)
 a$group <- factor(ifelse(a$ACTL6B>cutoff,'High','Low'),levels=c('Low','High'))
 if(length(unique(a$group))!=2) stop('Median split failed: ',name)
 fit <- survival::survfit(survival::Surv(months,event)~group,data=a)
 cx <- survival::coxph(survival::Surv(months,event)~group,data=a)
 lr <- survival::survdiff(survival::Surv(months,event)~group,data=a)
 pv <- pchisq(lr$chisq,1,lower.tail=FALSE); ci <- exp(confint(cx)); hr <- unname(exp(coef(cx)))
 res <- data.frame(cohort=name,N=nrow(a),events=sum(a$event),low=sum(a$group=='Low'),high=sum(a$group=='High'),cutoff=cutoff,HR_high_vs_low=hr,CI_low=ci[1],CI_high=ci[2],logrank_p=pv)
 print(res); write.csv(a,file.path(out,paste0(name,'_data.csv')),row.names=FALSE)
 # Same risk-table interval and axis limits for both main panels.
 xmax <- ceiling(max(a$months)/60)*60
 if(name %in% c('TCGA_LGG','CGGA_LGG')) xmax <- ceiling(max(c(tc$days,p$days[p$grade %in% 2:3]))/30.4375/60)*60
 g <- survminer::ggsurvplot(fit,data=a,risk.table=TRUE,risk.table.height=.25,risk.table.fontsize=3.2, risk.table.y.text=TRUE,conf.int=FALSE,pval=FALSE,legend.title='ACTL6B',legend.labs=c('Low','High'),palette=c('#D55E00','#0072B2'),xlab='Overall survival (months)',ylab='Overall survival probability',break.time.by=60,xlim=c(0,xmax),ggtheme=ggplot2::theme_classic(base_size=12),tables.theme=survminer::theme_cleantable())
 g$plot <- g$plot + ggplot2::labs(title=label,subtitle=sprintf('HR = %.3f (95%% CI %.3f–%.3f)\nLog-rank P = %s',hr,ci[1],ci[2],format.pval(pv,digits=3,eps=0))) + ggplot2::theme(plot.title=ggplot2::element_text(face='bold'),legend.position='top')
 g$table <- g$table + ggplot2::theme(plot.title=ggplot2::element_text(size=10))
 panel <- patchwork::wrap_plots(g$plot,g$table,ncol=1,heights=c(3,1))
 ggplot2::ggsave(file.path(out,paste0(name,'.png')),panel,width=7,height=6,dpi=600,bg='white')
 list(panel=panel,stats=res)
}
A <- km(tc,'TCGA_LGG','A  TCGA-LGG')
B <- km(subset(p,grade %in% 2:3),'CGGA_LGG','B  CGGA-LGG')
S <- km(p,'CGGA_all_grades','CGGA grades 2–4')
main <- patchwork::wrap_plots(A$panel,B$panel,ncol=2)
ggplot2::ggsave(file.path(out,'Figure_1_revised.png'),main,width=14,height=6,dpi=600,bg='white')
write.csv(rbind(A$stats,B$stats,S$stats),file.path(out,'KM_statistics_all.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt')); print(main); message('Outputs: ',out)
})
