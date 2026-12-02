# Portable path adaptation; run via RUN_ACTL6B.R. Original in archive.
local({
options(stringsAsFactors=FALSE)
root <- file.path(Sys.getenv("ACTL6B_PROJECT"), "data", "CGGA")
km <- file.path(root,'KM_final'); out <- file.path(root,'Sensitivity_and_table'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
for(p in c('survival','ggplot2','patchwork')) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
read <- function(f) {if(!file.exists(f)) stop('Missing input: ',f); read.csv(f,check.names=FALSE)}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
norm <- function(x) gsub('[^a-z0-9]','',tolower(trimws(as.character(x))))
col <- function(d,choices){i <- match(norm(choices),norm(names(d))); i <- i[!is.na(i)]; if(!length(i)) stop('Missing column: ',paste(choices,collapse='/'),' Available: ',paste(names(d),collapse=', ')); d[[i[1]]]}
levels_m <- c('IDHwt','IDHmut-non-codel','IDHmut-codel')
uniqueid <- function(x) {if(anyNA(x)||any(x=='')||anyDuplicated(x)) stop('Missing or duplicate IDs'); x}
# TCGA: reuse the verified molecular annotations exported by the original Cox script.
t <- read(file.path(km,'TCGA_LGG_data.csv'))
base <- file.path(Sys.getenv("ACTL6B_PROJECT"), "data", "TCGA")
ann <- file.path(base,'cox_TCGA_LGG','ACTL6B_molecular_Cox_analysis_dataset.csv')
if(file.exists(ann)) {
 m <- read(ann); j <- match(t$id,uniqueid(as.character(m$patient)))
 t$age <- num(m$age[j]); t$grade <- num(sub('G','',m$grade[j])); t$molecular <- as.character(m$molecular[j])
} else {
 x <- readRDS(file.path(base,'ACTL6B_Figures1_2_verified_workspace.rds'))$analysis_data
 j <- match(t$id,uniqueid(substr(as.character(x$`_PATIENT`),1,12)))
 t$age <- num(x$age_at_initial_pathologic_diagnosis[j]); t$grade <- num(sub('G','',x$neoplasm_histologic_grade[j]))
 if(!exists('lgg_subtypes',envir=.GlobalEnv)) stop('Original molecular annotation CSV and lgg_subtypes object unavailable.')
 m <- get('lgg_subtypes',envir=.GlobalEnv); ids <- substr(as.character(m$patient),1,12)
 if(anyDuplicated(ids)) {for(v in unique(ids[duplicated(ids)])) if(length(unique(na.omit(as.character(m$IDH.codel.subtype[ids==v]))))>1) stop('Conflicting TCGA molecular annotations'); keep <- !duplicated(ids); m <- m[keep,]; ids <- ids[keep]}
 t$molecular <- as.character(m$IDH.codel.subtype[match(t$id,ids)])
}
# CGGA: clinical CSVs exported by the successful KM script.
g <- read(file.path(km,'CGGA_all_grades_data.csv')); g$age <- NA_real_; g$molecular <- NA_character_
for(n in c(325,693)) {
 c <- read(file.path(root,paste0('clinical_',n,'.csv'))); print(names(c))
 ids <- uniqueid(trimws(as.character(col(c,c('CGGA_ID','Sample_ID','sample','ID')))))
 k <- which(g$cohort==n); j <- match(g$id[k],ids); if(anyNA(j)) stop('Unmatched CGGA clinical IDs in ',n)
 age <- num(col(c,c('Age','Age at diagnosis','Age_at_diagnosis')))
 idh <- norm(col(c,c('IDH_mutation_status','IDH status','IDH','IDH mutation')))
 code <- norm(col(c,c('1p19q_codeletion_status','1p/19q codeletion status','1p19q status','1p19q','1p/19q')))
 print(table(idh,code,useNA='ifany'))
 wt <- idh %in% c('wildtype','wild','wt','idhwt','idhwildtype'); mut <- idh %in% c('mutation','mutant','mut','idhmut','idhmutant','mutated')
 yes <- code %in% c('codel','codeletion','codeleted','deleted','yes'); no <- code %in% c('noncodel','noncodeletion','noncodeleted','intact','nocodeletion','no')
 mol <- ifelse(wt & !yes,'IDHwt',ifelse(mut & no,'IDHmut-non-codel',ifelse(mut & yes,'IDHmut-codel',NA_character_)))
 g$age[k] <- age[j]; g$molecular[k] <- mol[j]
}
# Reuse exact saved complete-case datasets, not a newly selected cohort.
strata <- survival::strata
coxdir <- file.path(root,'Cox_final')
results <- list()
for(n in c('TCGA_LGG','CGGA_LGG','CGGA_all_grades')) {
 d <- read(file.path(coxdir,paste0(n,'_data.csv')))
 expected <- switch(n,TCGA_LGG=c(503,123),CGGA_LGG=c(351,151),CGGA_all_grades=c(556,326))
 stopifnot(nrow(d)==expected[1],sum(d$event)==expected[2],!anyDuplicated(d$id))
 d$joint <- if(n=='TCGA_LGG') interaction(d$grade,d$molecular,drop=TRUE) else interaction(d$grade,d$molecular,d$cohort,drop=TRUE)
 fit <- survival::coxph(survival::Surv(days,event)~ACTL6B_z+age+strata(joint),data=d,ties='efron',x=TRUE,model=TRUE)
 z <- summary(fit); ph <- survival::cox.zph(fit)
 tab <- data.frame(term=rownames(z$coefficients),HR=z$conf.int[,'exp(coef)'],low=z$conf.int[,'lower .95'],high=z$conf.int[,'upper .95'],p=z$coefficients[,'Pr(>|z|)'],row.names=NULL)
 print(n); print(tab); print(ph)
 write.csv(tab,file.path(out,paste0(n,'_sensitivity_HR.csv')),row.names=FALSE)
 write.csv(data.frame(term=rownames(ph$table),ph$table,row.names=NULL),file.path(out,paste0(n,'_sensitivity_PH.csv')),row.names=FALSE)
 audit <- aggregate(cbind(N=rep(1,nrow(d)),events=d$event),list(stratum=d$joint),sum)
 write.csv(audit,file.path(out,paste0(n,'_strata.csv')),row.names=FALSE)
 saveRDS(fit,file.path(out,paste0(n,'_sensitivity_model.rds')))
 results[[n]] <- data.frame(cohort=n,N=nrow(d),events=sum(d$event),tab[tab$term=='ACTL6B_z',],gene_PH_p=ph$table['ACTL6B_z','p'],global_PH_p=ph$table['GLOBAL','p'])
}
r <- do.call(rbind,results); write.csv(r,file.path(out,'Sensitivity_summary.csv'),row.names=FALSE)
r$cohort <- factor(r$cohort,levels=rev(c('TCGA_LGG','CGGA_LGG','CGGA_all_grades')),labels=rev(c('TCGA-LGG','CGGA-LGG','CGGA grades 2–4')))
p <- ggplot2::ggplot(r,ggplot2::aes(HR,cohort))+ggplot2::geom_vline(xintercept=1,linetype=2)+ggplot2::geom_segment(ggplot2::aes(x=low,xend=high,yend=cohort))+ggplot2::geom_point(size=3,colour='#0072B2')+ggplot2::scale_x_log10()+ggplot2::theme_classic(base_size=12)+ggplot2::labs(x='Stratified hazard ratio per SD (95% CI)',y=NULL)
ggplot2::ggsave(file.path(out,'Sensitivity_forest.png'),p,width=7,height=3.5,dpi=600,bg='white')
# Clinical characteristics: preserve KM groups, including patients excluded from Cox.
# Sex is optional if absent in the original source; missing values are explicit.
sexnorm <- function(x) {v <- norm(x); ifelse(v %in% c('male','m'),'Male',ifelse(v %in% c('female','f'),'Female',NA_character_))}
getsex <- function(d) {i <- match(c('gender','sex'),norm(names(d))); i <- i[!is.na(i)]; if(length(i)) sexnorm(d[[i[1]]]) else rep(NA_character_,nrow(d))}
t$sex <- NA_character_
backup <- file.path(base,'ACTL6B_Figures1_2_verified_workspace.rds')
if(file.exists(backup)) {
 w <- readRDS(backup)
 for(a in list(w$analysis_data,w$clinical)) if(is.data.frame(a)) {
  ix <- match(c('patient','patientid','bcrpatientbarcode','sampleid','sample'),norm(names(a))); ix <- ix[!is.na(ix)]
  if(length(ix)) {ids <- substr(as.character(a[[ix[1]]]),1,12); sx <- getsex(a); j <- match(t$id,ids); k <- is.na(t$sex); t$sex[k] <- sx[j[k]]}
 }
}
g$sex <- NA_character_
for(n in c(325,693)) {c <- read(file.path(root,paste0('clinical_',n,'.csv'))); ids <- trimws(as.character(col(c,c('CGGA_ID','Sample_ID','sample','ID')))); k <- which(g$cohort==n); g$sex[k] <- getsex(c)[match(g$id[k],ids)]}
# Recover available TCGA covariates from full snapshot even for the one non-Cox case.
if(exists('w') && is.data.frame(w$analysis_data)) {
 a <- w$analysis_data; if('_PATIENT' %in% names(a)) {j <- match(t$id,substr(as.character(a$`_PATIENT`),1,12)); if('age_at_initial_pathologic_diagnosis' %in% names(a)) {k <- is.na(t$age); t$age[k] <- num(a$age_at_initial_pathologic_diagnosis[j[k]])}; if('neoplasm_histologic_grade' %in% names(a)) {k <- is.na(t$grade); t$grade[k] <- num(sub('G','',a$neoplasm_histologic_grade[j[k]]))}}
}
make_table <- function(d,name) {
 stopifnot(all(d$group %in% c('Low','High')))
 groups <- list(Overall=d,Low=d[d$group=='Low',],High=d[d$group=='High',]); rows <- list()
 add <- function(label,fun,p=NA_real_) {rows[[length(rows)+1]] <<- data.frame(cohort=name,characteristic=label,Overall=fun(groups$Overall),Low=fun(groups$Low),High=fun(groups$High),p=p)}
 add('Patients',function(x) as.character(nrow(x)))
 d$age[!is.finite(d$age)|d$age<=0] <- NA_real_; groups <- list(Overall=d,Low=d[d$group=='Low',],High=d[d$group=='High',])
 agep <- tryCatch(wilcox.test(age~group,data=d,exact=FALSE)$p.value,error=function(e) NA_real_)
 add('Age, median (Q1–Q3)',function(x) {v <- x$age[!is.na(x$age)]; if(!length(v)) return('NA'); q <- quantile(v,c(.25,.5,.75)); sprintf('%.1f (%.1f–%.1f)',q[2],q[1],q[3])},agep)
 add('Age missing',function(x) as.character(sum(is.na(x$age))))
 for(v in c('sex','grade','molecular',if(name=='CGGA-LGG') 'cohort')) {
  lev <- sort(unique(na.omit(as.character(d[[v]])))); tt <- table(d[[v]],d$group); pp <- NA_real_
  if(nrow(tt)>1 && ncol(tt)==2) {ch <- suppressWarnings(chisq.test(tt,correct=FALSE)); pp <- if(any(ch$expected<5)) fisher.test(tt,workspace=2e7)$p.value else ch$p.value}
  add(v,function(x) '',pp)
  for(l in lev) add(paste0('  ',l),function(x) {den <- sum(!is.na(x[[v]])); n <- sum(as.character(x[[v]])==l,na.rm=TRUE); if(den) sprintf('%d (%.1f%%)',n,100*n/den) else 'NA'})
  add(paste(v,'missing'),function(x) as.character(sum(is.na(x[[v]]))))
 }
 do.call(rbind,rows)
}
gl <- read(file.path(km,'CGGA_LGG_data.csv')); j <- match(paste(gl$cohort,gl$id),paste(g$cohort,g$id)); stopifnot(!anyNA(j)); for(v in c('age','molecular','sex')) gl[[v]] <- g[[v]][j]
stopifnot(nrow(t)==504,nrow(gl)==408)
write.csv(rbind(make_table(t,'TCGA-LGG'),make_table(gl,'CGGA-LGG')),file.path(out,'Supplementary_clinical_table.csv'),row.names=FALSE,na='')
write.csv(t,file.path(out,'TCGA_KM_annotated.csv'),row.names=FALSE); write.csv(gl,file.path(out,'CGGA_LGG_KM_annotated.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt')); print(r); print(p); message('Outputs: ',out)
})
