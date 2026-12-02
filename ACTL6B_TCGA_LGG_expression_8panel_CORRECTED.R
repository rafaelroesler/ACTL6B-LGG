# ACTL6B | TCGA-LGG | expression by molecular subtype, grade, and mutations
# Fresh session. No pre-existing files or objects required.
# Data: GDC TCGA-LGG STAR Counts (TPM), GDC clinical, GDC MAF, and
# TCGAbiolinks TCGAquery_subtype('LGG') for IDH/1p19q subtype.
# NOTE: This script requires internet access to GDC and sufficient disk space.

options(timeout = max(1800, getOption('timeout')))
cran <- c('ggplot2','dplyr','tidyr','patchwork','ggpubr','readr','tibble')
bioc <- c('TCGAbiolinks','SummarizedExperiment')
if (!requireNamespace('BiocManager', quietly=TRUE)) install.packages('BiocManager')
for (p in cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p)
for (p in bioc) if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, ask=FALSE, update=FALSE)
suppressPackageStartupMessages({
  library(TCGAbiolinks); library(SummarizedExperiment); library(ggplot2)
  library(dplyr); library(tidyr); library(patchwork); library(ggpubr)
})

out <- file.path(getwd(), 'ACTL6B_TCGA_LGG_expression')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
setwd(out)  # Keep downloaded GDC files and results together for reproducibility
message('Output directory: ', normalizePath(out))

# 1. Primary-tumor expression. STAR-Counts is the current GDC harmonized workflow.
q <- GDCquery(project='TCGA-LGG', data.category='Transcriptome Profiling',
              data.type='Gene Expression Quantification', workflow.type='STAR - Counts',
              sample.type='Primary Tumor')
GDCdownload(q, method='api', files.per.chunk=20)
se <- GDCprepare(q)
assay_name <- intersect(c('tpm_unstrand','tpm_unstranded'), assayNames(se))[1]
if (is.na(assay_name)) stop('No TPM assay found. Available: ', paste(assayNames(se), collapse=', '))
mat <- assay(se, assay_name)
rd <- as.data.frame(rowData(se))
symbol_col <- intersect(c('gene_name','external_gene_name','gene_symbol'), names(rd))[1]
if (is.na(symbol_col)) stop('Gene symbol column missing: ', paste(names(rd), collapse=', '))
gene_rows <- which(as.character(rd[[symbol_col]]) == 'ACTL6B')
if (length(gene_rows)!=1) stop('Expected one ACTL6B row, found ',length(gene_rows))
# TCGA sample barcodes first 12 characters = patient; first 16 = sample.
expr <- data.frame(patient=substr(colnames(mat),1,12),
                   sample=colnames(mat),
                   ACTL6B_log2TPM=log2(as.numeric(mat[gene_rows,])+1)) %>%
  arrange(patient,sample) %>% distinct(patient,.keep_all=TRUE)

# 2. Histological grade from GDC clinical. Do not infer missing grades.
# GDCquery_clinic directly retrieves a clinical table; GDCprepare_clinic()
# must NOT be called on the expression query (q).
clin <- GDCquery_clinic(project='TCGA-LGG', type='clinical')
write.csv(clin, 'GDC_clinical_raw.csv', row.names=FALSE)
if (!'bcr_patient_barcode' %in% names(clin)) {
  key <- intersect(c('submitter_id','case_submitter_id'),names(clin))[1]
  if(is.na(key)) stop('Cannot identify patient barcode in GDC clinical data')
  clin$bcr_patient_barcode <- clin[[key]]
}
grade_cols <- grep('grade|tumor_grade|histologic', names(clin), ignore.case=TRUE, value=TRUE)
message('Clinical grade candidate columns: ',paste(grade_cols,collapse=', '))
# Prefer tumor_grade, then neoplasm_histologic_grade; adjust only after inspection.
grade_col <- intersect(c('tumor_grade','neoplasm_histologic_grade','paper_tumor_grade','diagnoses.tumor_grade'), names(clin))[1]
if(is.na(grade_col)) {
  write.csv(data.frame(candidate_columns=grade_cols), 'CHECK_grade_columns.csv',row.names=FALSE)
  stop('Grade field not identified. Inspect GDC_clinical_raw.csv and set grade_col explicitly.')
}
clinical <- clin %>% transmute(patient=substr(bcr_patient_barcode,1,12), grade_raw=as.character(.data[[grade_col]])) %>%
  distinct(patient,.keep_all=TRUE)
normalize_grade <- function(x){
  x <- toupper(trimws(as.character(x)))
  case_when(grepl('(^|[^A-Z])III($|[^A-Z])|GRADE[ _-]*3|^G3$',x) ~ 'III',
            grepl('(^|[^A-Z])II($|[^A-Z])|GRADE[ _-]*2|^G2$',x) ~ 'II',
            TRUE ~ NA_character_)
}
clinical$grade <- normalize_grade(clinical$grade_raw)

# 3. TCGA molecular subtype annotations (IDH status + 1p/19q status).
sub <- tryCatch(TCGAquery_subtype(tumor='LGG'),error=function(e){
  message('TCGAquery_subtype failed: ',conditionMessage(e)); NULL
})
if(is.null(sub)) stop('Cannot retrieve TCGA LGG molecular annotations; no inferred subtype values will be used.')
write.csv(sub,'TCGA_LGG_subtype_raw.csv',row.names=FALSE)
message('Subtype columns: ',paste(names(sub),collapse=', '))
# Typical TCGAbiolinks LGG subtype table includes patient and molecular subtype.
sub_key <- intersect(c('patient','Patient','bcr_patient_barcode','patient_id','submitter_id','patientID','patient_id'),names(sub))[1]
if(is.na(sub_key)) stop('Subtype patient ID column not recognized; inspect TCGA_LGG_subtype_raw.csv')
# Search an explicitly labelled subtype column; stop instead of guessing if absent.
sub_candidates <- grep('subtype|molecular|idh.*1p|1p.*19q',names(sub),ignore.case=TRUE,value=TRUE)
if(!length(sub_candidates)) stop('No subtype column identified. Inspect TCGA_LGG_subtype_raw.csv')
# Prefer an annotated molecular subtype with IDH and 1p19q in values.
sub_col <- sub_candidates[which.max(vapply(sub[sub_candidates],function(v) sum(grepl('IDH|codel|codelet',as.character(v),ignore.case=TRUE),na.rm=TRUE),numeric(1)))]
message('Using subtype field: ',sub_col)
raw_sub <- as.character(sub[[sub_col]])
normalize_subtype <- function(z){
  z <- tolower(trimws(as.character(z)))
  case_when(
    grepl('idh.*(wt|wild)|wild.*idh',z) ~ 'IDH-wild-type',
    grepl('idh.*mut|idhmut',z) & grepl('non.?codel|non.?codelet|non.?co.?del',z) ~ 'IDH-mutant / non-codeleted',
    grepl('idh.*mut|idhmut',z) & grepl('codel|codelet|co.?del',z) ~ 'IDH-mutant / codeleted',
    TRUE ~ NA_character_)
}
subtype <- data.frame(patient=substr(as.character(sub[[sub_key]]),1,12),
                      subtype_raw=raw_sub, subtype=normalize_subtype(raw_sub)) %>%
  distinct(patient,.keep_all=TRUE)
write.csv(subtype,'subtype_mapping_audit.csv',row.names=FALSE)
if(sum(!is.na(subtype$subtype))<100)
  stop('Subtype mapping failed or too few classified patients. Inspect subtype_mapping_audit.csv; do not guess.')

# 4. Somatic mutation calls: use a single GDC masked somatic MAF pipeline.
maf <- GDCquery_Maf(tumor='LGG', pipelines='mutect2')
write.csv(maf,'GDC_mutect2_MAF_raw.csv',row.names=FALSE)
if(!all(c('Tumor_Sample_Barcode','Hugo_Symbol','Variant_Classification') %in% names(maf)))
  stop('MAF lacks required columns')
# Non-silent, protein-altering mutations; synonymous variants do not count as mutant.
non_silent <- c('Missense_Mutation','Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins',
                'In_Frame_Del','In_Frame_Ins','Splice_Site','Translation_Start_Site',
                'Nonstop_Mutation','Start_Codon_Del','Start_Codon_Ins','Start_Codon_SNP',
                'Stop_Codon_Del','Stop_Codon_Ins','Stop_Codon_SNP')
genes <- c('IDH1','IDH2','TP53','NOTCH1','PTEN','EGFR')
maf <- maf %>% mutate(patient=substr(Tumor_Sample_Barcode,1,12))
mut <- maf %>% filter(Hugo_Symbol %in% genes,Variant_Classification %in% non_silent) %>%
  distinct(patient,Hugo_Symbol) %>% mutate(mutated=TRUE) %>%
  tidyr::pivot_wider(names_from=Hugo_Symbol,values_from=mutated,values_fill=FALSE)
# Mutation WT labels only for patients present in mutation assay sample list.
assayed <- unique(maf$patient)
# WARNING: MAF contains only samples with at least one reported mutation. This may
# omit genuinely assayed samples with no called mutations. We therefore restrict
# WT assignments to patients represented in the MAF, which is a limitation.
mut_all <- data.frame(patient=assayed) %>% left_join(mut,by='patient')
for(g in genes){if(!g %in% names(mut_all)) mut_all[[g]] <- FALSE;mut_all[[g]][is.na(mut_all[[g]])] <- FALSE}

all <- expr %>% left_join(clinical,by='patient') %>% left_join(subtype,by='patient') %>% left_join(mut_all,by='patient')
write.csv(all,'ACTL6B_patient_level_data.csv',row.names=FALSE)
message('Expression patients: ',nrow(expr),'; with grade: ',sum(!is.na(all$grade)),
        '; with subtype: ',sum(!is.na(all$subtype)),
        '; with MAF sample: ',sum(!is.na(all$IDH1)))

# 5. Nonparametric tests: Kruskal-Wallis + BH-adjusted pairwise Wilcoxon for subtype;
# Wilcoxon rank-sum for grade and six mutation comparisons, BH across 7 tests.
mk <- function(dat,var,title,levels=NULL){
  d <- dat %>% transmute(group=as.character(.data[[var]]),y=ACTL6B_log2TPM) %>%
    filter(!is.na(group),!is.na(y),is.finite(y))
  if(!is.null(levels)) d$group <- factor(d$group,levels=levels)
  d <- d %>% filter(!is.na(group))
  if(length(unique(d$group))<2) stop('Not enough groups for ',title)
  d$group <- factor(d$group,levels=unique(if(is.null(levels)) sort(unique(as.character(d$group))) else levels))
  d
}
plot_panel <- function(d,letter,title,subtitle='',p_label=NULL){
  ymax <- max(d$y,na.rm=TRUE); ymin <- min(d$y,na.rm=TRUE)
  counts <- table(d$group)
  labs <- setNames(paste0(names(counts),'\n(n=',as.integer(counts),')'),names(counts))
  ggplot(d,aes(x=group,y=y,fill=group))+
    geom_boxplot(width=.58,outlier.shape=NA,alpha=.55,color='#333333',linewidth=.45)+
    geom_jitter(width=.17,height=0,size=.75,alpha=.40,color='#333333')+
    scale_fill_manual(values=rep(c('#70B4C9','#D9A19C','#A8B8A2'),length.out=length(counts)))+
    scale_x_discrete(labels=labs)+
    labs(title=paste0(letter,'. ',title),subtitle=subtitle,
         x=NULL,y='ACTL6B expression (log2 TPM + 1)')+
    annotate('text',x=(length(counts)+1)/2,y=ymax+0.075*(ymax-ymin),label=p_label %||% '',size=3.2,fontface='bold')+
    coord_cartesian(ylim=c(ymin,ymax+0.17*(ymax-ymin)),clip='off')+
    theme_classic(base_size=10,base_family='Arial')+
    theme(legend.position='none',plot.title=element_text(face='bold',size=12),
          plot.subtitle=element_text(size=9),axis.text.x=element_text(size=8),
          plot.margin=margin(7,7,7,7))
}
`%||%` <- function(a,b) if(is.null(a)) b else a
fmt <- function(p) if(is.na(p)) 'p = NA' else if(p<1e-4) 'p < 0.0001' else sprintf('p = %.4f',p)

A <- mk(all,'subtype','Molecular subtype',levels=c('IDH-mutant / codeleted','IDH-mutant / non-codeleted','IDH-wild-type'))
pA <- kruskal.test(y~group,data=A)$p.value
pw <- pairwise.wilcox.test(A$y,A$group,p.adjust.method='BH',exact=FALSE)
write.csv(as.data.frame(as.table(pw$p.value)),'subtype_pairwise_BH.csv',row.names=FALSE)

B <- mk(all,'grade','WHO grade',levels=c('II','III'))
comparisons <- list(list(letter='B',title='WHO grade',data=B))
for(i in seq_along(genes)){
  g <- genes[i]
  d <- all %>% mutate(group=ifelse(is.na(.data[[g]]),NA_character_,ifelse(.data[[g]],'Mutant','Wild-type')))
  d <- mk(d,'group',g,levels=c('Wild-type','Mutant'))
  comparisons[[length(comparisons)+1]] <- list(letter=LETTERS[i+2],title=g,data=d)
}
rawp <- vapply(comparisons,function(z) wilcox.test(y~group,data=z$data,exact=FALSE)$p.value,numeric(1))
adjp <- p.adjust(rawp,method='BH')
stats <- data.frame(panel=vapply(comparisons,`[[`,character(1),'letter'),
                    comparison=vapply(comparisons,`[[`,character(1),'title'),
                    n=vapply(comparisons,function(z)nrow(z$data),integer(1)),
                    raw_p=rawp,BH_FDR=adjp)
write.csv(stats,'binary_comparison_statistics.csv',row.names=FALSE)
write.csv(data.frame(test='Kruskal-Wallis molecular subtype',n=nrow(A),raw_p=pA),
          'molecular_subtype_global_test.csv',row.names=FALSE)

panels <- list(plot_panel(A,'A','Molecular subtype',p_label=paste0('Kruskal-Wallis ',fmt(pA))))
for(i in seq_along(comparisons)){
  z <- comparisons[[i]]
  panels[[i+1]] <- plot_panel(z$data,z$letter,z$title,
                              p_label=paste0('BH-adjusted ',fmt(adjp[i])))
}
fig <- wrap_plots(panels,ncol=2)+plot_annotation(
  title='ACTL6B expression across molecular and clinicopathological features in TCGA-LGG',
  theme=theme(plot.title=element_text(family='Arial',face='bold',size=15)))
# If Arial is unavailable on your machine, Windows typically has it installed.
ggsave('ACTL6B_TCGA_LGG_8panel_400dpi.png',fig,width=13,height=18,dpi=400,bg='white',limitsize=FALSE)
ggsave('ACTL6B_TCGA_LGG_8panel.pdf',fig,width=13,height=18,bg='white',limitsize=FALSE)
message('Finished. Figures and CSV outputs in ',out)
print(stats)
