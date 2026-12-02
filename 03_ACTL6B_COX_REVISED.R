# Portable path adaptation; run via RUN_ACTL6B.R. Original in archive.
local({
options(stringsAsFactors=FALSE)
root <- file.path(Sys.getenv("ACTL6B_PROJECT"), "data", "CGGA")
km <- file.path(root,'KM_final'); out <- file.path(root,'Cox_final'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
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
fitone <- function(d,name,label,cgga=FALSE){
 d$grade <- factor(d$grade,levels=if(name=='CGGA_all_grades') 2:4 else 2:3)
 d$molecular <- factor(d$molecular,levels=levels_m)
 if(cgga) d$cohort <- factor(d$cohort)
 vars <- c('ACTL6B','age','grade','molecular','days','event',if(cgga) 'cohort')
 audit <- data.frame(variable=vars,missing=sapply(d[vars],function(x) sum(is.na(x))))
 write.csv(audit,file.path(out,paste0(name,'_missing.csv')),row.names=FALSE)
 print(audit); initial <- nrow(d)
 d <- d[complete.cases(d[vars]) & is.finite(d$ACTL6B) & is.finite(d$age) & d$age>0 & is.finite(d$days) & d$days>0 & d$event %in% 0:1,]
 if(nrow(d)<100 || sum(d$event)<30 || any(table(d$molecular)<10) || any(table(d$grade)<10)) stop('Insufficient complete cases or category representation: ',name)
 d$ACTL6B_z <- as.numeric(scale(d$ACTL6B))
 # Source-cohort stratification controls differing baseline hazards, not expression batch effects.
 form <- if(cgga) survival::Surv(days,event)~ACTL6B_z+age+grade+molecular+strata(cohort) else survival::Surv(days,event)~ACTL6B_z+age+grade+molecular
 fit <- survival::coxph(form,data=d,ties='efron',x=TRUE,model=TRUE)
 s <- summary(fit); ph <- survival::cox.zph(fit)
 tab <- data.frame(term=rownames(s$coefficients),HR=s$conf.int[,'exp(coef)'],low=s$conf.int[,'lower .95'],high=s$conf.int[,'upper .95'],p=s$coefficients[,'Pr(>|z|)'],row.names=NULL)
 print(tab); print(ph); message(name,': ',nrow(d),'/',initial,' cases; ',sum(d$event),' deaths')
 write.csv(d,file.path(out,paste0(name,'_data.csv')),row.names=FALSE); write.csv(tab,file.path(out,paste0(name,'_HR.csv')),row.names=FALSE)
 write.csv(data.frame(term=rownames(ph$table),ph$table,row.names=NULL),file.path(out,paste0(name,'_PH.csv')),row.names=FALSE)
 saveRDS(fit,file.path(out,paste0(name,'_model.rds')))
 labels <- c(ACTL6B_z='ACTL6B (per SD)',age='Age (per year)',grade3='Grade 3 vs. 2',grade4='Grade 4 vs. 2',`molecularIDHmut-non-codel`='IDHmut non-codel vs. IDHwt',`molecularIDHmut-codel`='IDHmut codel vs. IDHwt')
 tab$label <- factor(unname(labels[tab$term]),levels=rev(unname(labels[tab$term])))
 tab$text <- sprintf('%.3f (%.3f–%.3f)',tab$HR,tab$low,tab$high)
 p <- ggplot2::ggplot(tab,ggplot2::aes(HR,label))+ggplot2::geom_vline(xintercept=1,linetype=2,colour='grey50')+ggplot2::geom_segment(ggplot2::aes(x=low,xend=high,yend=label),linewidth=.65)+ggplot2::geom_point(size=2.7,colour='#0072B2')+ggplot2::scale_x_log10()+ggplot2::labs(title=label,subtitle=sprintf('N = %d; deaths = %d',nrow(d),sum(d$event)),x='Adjusted hazard ratio (95% CI)',y=NULL)+ggplot2::theme_classic(base_size=12)+ggplot2::theme(plot.title=ggplot2::element_text(face='bold'))
 ggplot2::ggsave(file.path(out,paste0(name,'_forest.png')),p,width=7,height=4.5,dpi=600,bg='white')
 list(plot=p,stats=data.frame(cohort=name,initial=initial,N=nrow(d),events=sum(d$event),tab[tab$term=='ACTL6B_z',],global_PH_p=ph$table['GLOBAL','p']))
}
# Make strata available in the formula environment without attaching packages.
strata <- survival::strata
A <- fitone(t,'TCGA_LGG','A  TCGA-LGG')
B <- fitone(g[g$grade %in% 2:3,],'CGGA_LGG','B  CGGA-LGG',TRUE)
C <- fitone(g,'CGGA_all_grades','CGGA grades 2–4',TRUE)
main <- patchwork::wrap_plots(A$plot,B$plot,ncol=2)
ggplot2::ggsave(file.path(out,'Figure_2_revised.png'),main,width=14,height=4.5,dpi=600,bg='white')
write.csv(rbind(A$stats,B$stats,C$stats),file.path(out,'Cox_summary.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt')); print(main); message('Outputs: ',out)
})
