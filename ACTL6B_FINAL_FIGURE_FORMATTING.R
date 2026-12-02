local({
for(p in c('survival','survminer','ggplot2','patchwork')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing installed package: ',p)
roots <- unique(c(file.path(path.expand('~'),'ACTL6B_CGGA_revision'),file.path(getwd(),'ACTL6B_CGGA_revision'),getwd()))
valid <- function(r) file.exists(file.path(r,'KM_final','KM_statistics_all.csv')) && file.exists(file.path(r,'Cox_final','Cox_summary.csv'))
roots <- roots[vapply(roots,valid,logical(1))]
if(!length(roots)) { candidates <- list.dirs(path.expand('~'),recursive=TRUE,full.names=TRUE); roots <- candidates[basename(candidates)=='ACTL6B_CGGA_revision']; roots <- roots[vapply(roots,valid,logical(1))] }
if(!length(roots)) stop('Cannot locate ACTL6B_CGGA_revision containing KM_final and Cox_final.')
root <- roots[1]; message('Using: ',root)
km <- file.path(root,'KM_final'); cx <- file.path(root,'Cox_final'); out <- file.path(root,'Figures_italicized'); dir.create(out,showWarnings=FALSE)
read <- function(dir,name) read.csv(file.path(dir,name),check.names=FALSE)
ids <- c('TCGA_LGG','CGGA_LGG','CGGA_all_grades'); titles <- c('A  TCGA-LGG','B  CGGA-LGG','CGGA grades 2–4')
ks <- read(km,'KM_statistics_all.csv'); cs <- read(cx,'Cox_summary.csv')
dat <- lapply(ids,function(n) read(km,paste0(n,'_data.csv')))
hrs <- lapply(ids,function(n) read(cx,paste0(n,'_HR.csv')))
stopifnot(all(ids %in% ks$cohort),all(ids %in% cs$cohort))
mainmax <- ceiling(max(c(dat[[1]]$months,dat[[2]]$months))/60)*60
superscript <- function(x) chartr('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹',as.character(x))
ptext <- function(p) { e <- floor(log10(p)); paste0(formatC(p/10^e,digits=2,format='f'),' × 10',superscript(e)) }
save <- function(name,p,w,h) ggplot2::ggsave(file.path(out,name),p,width=w,height=h,dpi=600,bg='white')
K <- lapply(seq_along(ids),function(i){
 a <- dat[[i]]; s <- ks[match(ids[i],ks$cohort),]; a$group <- factor(a$group,levels=c('Low','High'))
 stopifnot(nrow(a)==s$N,sum(a$event)==s$events,sum(a$group=='Low')==s$low,sum(a$group=='High')==s$high)
 fit <- survival::survfit(survival::Surv(months,event)~group,data=a)
 xmax <- if(i<3) mainmax else ceiling(max(a$months)/60)*60
 g <- survminer::ggsurvplot(fit,data=a,risk.table=TRUE,risk.table.height=.25,risk.table.fontsize=3.2,risk.table.y.text=TRUE,conf.int=FALSE,pval=FALSE,legend.title='ACTL6B',legend.labs=c('Low','High'),palette=c('#D55E00','#0072B2'),xlab='Overall survival (months)',ylab='Overall survival probability',break.time.by=60,xlim=c(0,xmax),ggtheme=ggplot2::theme_classic(base_size=12),tables.theme=survminer::theme_cleantable())
 sub <- sprintf('HR = %.3f (95%% CI %.3f–%.3f)\nLog-rank p = %s',s$HR_high_vs_low,s$CI_low,s$CI_high,ptext(s$logrank_p))
 g$plot <- g$plot + ggplot2::labs(title=titles[i],subtitle=sub) + ggplot2::theme(plot.title=ggplot2::element_text(face='bold'),legend.position='top',legend.title=ggplot2::element_text(face='italic'))
 g$table <- g$table + ggplot2::theme(plot.title=ggplot2::element_text(size=10))
 p <- patchwork::wrap_plots(g$plot,g$table,ncol=1,heights=c(3,1)); save(paste0(ids[i],'.png'),p,7,6); p
})
labels <- c(ACTL6B_z='ACTL6B (per SD)',age='Age (per year)',grade3='Grade 3 vs. 2',grade4='Grade 4 vs. 2',`molecularIDHmut-non-codel`='IDHmut non-codel vs. IDHwt',`molecularIDHmut-codel`='IDHmut codel vs. IDHwt')
axislabels <- function(x) parse(text=ifelse(x=='ACTL6B (per SD)',"italic(ACTL6B)~'(per SD)'",paste0("'",x,"'")))
lim <- range(unlist(lapply(hrs[1:2],function(t)c(t$low,t$high))))
F <- lapply(seq_along(ids),function(i){
 t <- hrs[[i]]; s <- cs[match(ids[i],cs$cohort),]; stopifnot(all(t$term %in% names(labels)))
 t$label <- factor(unname(labels[t$term]),levels=rev(unname(labels[t$term])))
 p <- ggplot2::ggplot(t,ggplot2::aes(HR,label))+ggplot2::geom_vline(xintercept=1,linetype=2,colour='grey50')+ggplot2::geom_segment(ggplot2::aes(x=low,xend=high,yend=label),linewidth=.65)+ggplot2::geom_point(size=2.7,colour='#0072B2')+ggplot2::scale_y_discrete(labels=axislabels)+ggplot2::scale_x_log10(limits=if(i<3) lim else NULL,breaks=c(.1,.3,1,3,10))+ggplot2::labs(title=titles[i],subtitle=sprintf('N = %d; deaths = %d',s$N,s$events),x='Adjusted hazard ratio (95% CI)',y=NULL)+ggplot2::theme_classic(base_size=12)+ggplot2::theme(plot.title=ggplot2::element_text(face='bold'))
 save(paste0(ids[i],'_forest.png'),p,7,4.5); p
})
save('Figure_1_revised.png',patchwork::wrap_plots(K[[1]],K[[2]],ncol=2),14,6)
save('Figure_2_revised.png',patchwork::wrap_plots(F[[1]],F[[2]],ncol=2),14,4.5)
message('Corrected figures: ',out)
})
