#!/usr/bin/env Rscript
# SVG-only export: Supplementary Figure 8.svg.
# Figure 4A/C historical-inclusion baseline and matched descriptive sensitivity analysis. No CCT3 high/low stratification.
# Primary endpoint: change in rho and direction, not statistical significance.
# Run from the directory containing the HCC Seurat RDS object.
INPUT <- '.'
OUT <- 'Supplementary_Figure_8_output'
HCC_FILE <- 'HCC_CCT3_immune_validation_with_cell_type_broad.rds'
SAMPLE_COL <- c(HCC='sample_id', Healthy='sample_id')
TYPE_COL <- c(HCC='cell_type_broad', Healthy='cell_type_broad')
# Set named donor columns if several samples originate from one patient.
# Default assumes independent samples, as in Figure 4.
DONOR_COL <- c(HCC='sample_id', Healthy='sample_id')
# Set these if the objects contain mixed tissue classes.
TISSUE_COL <- list(HCC=NULL, Healthy=NULL)
TISSUE_KEEP <- list(HCC=NULL, Healthy=NULL)
# Match the original Figure 4 expression calculation if different.
ASSAY <- 'RNA'; LAYER <- 'data'; GENE <- 'CCT3'
# Default: arithmetic mean of normalized log-expression in source cells.
# Alternative: 'mean_linear' averages expm1(log-normalized expression).
EXPRESSION_METHOD <- 'mean_log'
MIN_TOTAL <- 1L; MIN_NM <- 1L; MIN_SOURCE <- 1L
MIN_N <- 4L; MIN_N_PARTIAL <- 6L; ALPHA <- .05
# Original compartment code uses cor.test(..., exact=FALSE).
# Strict QC remains an additional analysis, not a replacement baseline.
# Primary eligibility follows the recovered historical compartment code: finite source mean; no arbitrary cell-count cutoff.
# A positive nonmalignant denominator is required for matched sensitivity.
# Optional original sample IDs: character vector; NULL uses the QC rule above.
ORIGINAL_SAMPLE_IDS <- NULL
# A practical descriptive flag, not a significance threshold or equivalence margin.
NEAR_ZERO <- 0.10
B <- 4999L; set.seed(1234) # legacy parameter only; no permutation inference in this version
REPORT_INFERENCE <- TRUE
# Optional original numeric Figure 4 correlations: CSV with cohort,level,cell_type,rho.
REFERENCE_CSV <- NULL
pkgs <- c('SeuratObject','Matrix','dplyr','tidyr','ggplot2','patchwork','svglite')
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({library(SeuratObject);library(dplyr);library(tidyr);library(ggplot2);library(patchwork)})
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
# Keep analysis objects in memory; do not export tables or QC files.
normalize <- function(x) gsub('[^a-z0-9]','',tolower(trimws(as.character(x))))
# Exact Figure 4 subtype names are mutually exclusive annotation categories.
# T_NK at subtype level is the residual annotated T_NK population;
# at compartment level it includes CD4_T, CD8_T, Exhausted_T and Treg.
dict <- list(
 Hepatocyte_Tumor=c('Hepatocyte_Tumor','Tumor hepatocytes','Malignant hepatocytes','Malignant cells','HCC cells'),
 Hepatocyte=c('Hepatocyte','Hepatocytes','Normal hepatocytes'),
 B_Plasma=c('B_Plasma','B plasma','B cells','Plasma cells','B lineage cells','B/Plasma cells'),
 CD4_T=c('CD4_T','CD4 T cells'), CD8_T=c('CD8_T','CD8 T cells'),
 Exhausted_T=c('Exhausted_T','Exhausted T cells'), Treg=c('Treg','Tregs','Regulatory T cells'),
 T_NK=c('T_NK','T/NK cells','T and NK cells','T cells','NK cells','NKT cells'),
 Macrophage_Mono=c('Macrophage_Mono','Macrophage monocyte','Macrophages','Monocytes','Kupffer cells'),
 Myeloid=c('Myeloid','Myeloid cells'), Dendritic=c('Dendritic','Dendritic cells','DC','DCs'),
 Fibroblast=c('Fibroblast','Fibroblasts','CAF','CAFs','Hepatic stellate cells'),
 Endothelial=c('Endothelial','Endothelial cells','LSEC','LSECs'))
map <- bind_rows(lapply(names(dict),function(k) data.frame(key=normalize(dict[[k]]),subtype=k))) %>% distinct()
stopifnot(!anyDuplicated(map$key))
compmap <- c(Hepatocyte_Tumor='Hepatocyte_Tumor',Hepatocyte='Hepatocyte',B_Plasma='B_Plasma',CD4_T='T_NK',CD8_T='T_NK',Exhausted_T='T_NK',Treg='T_NK',T_NK='T_NK',Macrophage_Mono='Myeloid_DC',Myeloid='Myeloid_DC',Dendritic='Myeloid_DC',Fibroblast='Stromal',Endothelial='Stromal')
sub_ref <- list(HCC=c('Hepatocyte_Tumor','Macrophage_Mono','Myeloid','B_Plasma','Exhausted_T','Treg','CD8_T','Dendritic','Fibroblast','Endothelial','T_NK','CD4_T'),Healthy=c('Endothelial','Dendritic','T_NK','Myeloid','Macrophage_Mono','CD4_T','CD8_T','Fibroblast','Treg','Exhausted_T','B_Plasma','Hepatocyte'))
comp_ref <- list(HCC=c('Hepatocyte_Tumor','Myeloid_DC','B_Plasma','Stromal','T_NK'),Healthy=c('Stromal','T_NK','Myeloid_DC','B_Plasma','Hepatocyte'))
read_cohort <- function(file,g){
 obj <- readRDS(file.path(INPUT,file)); stopifnot(inherits(obj,'Seurat'))
 m <- obj[[]]
 cols <- c(SAMPLE_COL[[g]],TYPE_COL[[g]],DONOR_COL[[g]],TISSUE_COL[[g]])
 if(!all(cols %in% names(m))) stop(g,': missing metadata columns: ',paste(setdiff(cols,names(m)),collapse=', '))
 if(!is.null(TISSUE_COL[[g]])) m <- m[as.character(m[[TISSUE_COL[[g]]]]) %in% TISSUE_KEEP[[g]],,drop=FALSE]
 if(!nrow(m)) stop(g,': no cells after filtering')
 d <- data.frame(cell=rownames(m),sample=as.character(m[[SAMPLE_COL[[g]]]]),donor=as.character(m[[DONOR_COL[[g]]]]),original=as.character(m[[TYPE_COL[[g]]]]),cohort=g)
 if(anyNA(d)||any(!nzchar(trimws(d$sample)))||any(!nzchar(trimws(d$donor)))) stop(g,': missing annotations or identifiers')
 d$key <- normalize(d$original)
 d <- left_join(d,map,by='key')
 if(anyNA(d$subtype)) stop(g,': unresolved labels: ',paste(unique(d$original[is.na(d$subtype)]),collapse=', '),'. Extend dict explicitly; do not silently drop cells.')
 if(g=='Healthy' && any(d$subtype=='Hepatocyte_Tumor')) stop('Malignant annotations in healthy cohort')
 if(g=='HCC' && !any(d$subtype=='Hepatocyte_Tumor')) stop('No validated malignant annotation in HCC')
 if(g=='HCC' && any(d$subtype=='Hepatocyte')) stop('Normal hepatocytes present in HCC: verify original Figure 4 grouping before proceeding; do not relabel as malignant.')
 ids <- distinct(d,sample,donor)
 if(anyDuplicated(ids$sample)||anyDuplicated(ids$donor)) stop(g,': sample/donor IDs are not one-to-one. For repeated samples set SAMPLE_COL to patient ID to aggregate cells by donor, or implement a clustered analysis.')
 d$compartment <- unname(compmap[d$subtype]); d$malignant <- d$subtype=='Hepatocyte_Tumor'
 # Preserve the original stored compartment labels when present, and audit agreement.
 if('cell_compartment' %in% names(m)){
  stored <- as.character(m$cell_compartment[match(d$cell,rownames(m))])
  audit <- tibble(original=stored,reconstructed=d$compartment) %>% count(original,reconstructed)
  if(anyNA(stored)||any(stored!=d$compartment)) stop('Stored compartment labels differ from the historical mapping; inspect HCC_compartment_agreement.csv before proceeding.')
  d$compartment <- stored
 }
 source <- if(g=='HCC') 'Hepatocyte_Tumor' else 'Hepatocyte'
 d$source <- d$subtype==source
 if(!ASSAY %in% names(obj@assays)) stop(g,': missing RNA assay')
 a <- obj[[ASSAY]]
 if(inherits(a,'Assay5')){
  available <- SeuratObject::Layers(a)
  if(!LAYER %in% available){
   candidates <- available[startsWith(available,paste0(LAYER,'.'))]
   if(length(candidates)) {obj <- SeuratObject::JoinLayers(obj,assay=ASSAY,layers=LAYER,new=LAYER); a <- obj[[ASSAY]]}
  }
  if(!LAYER %in% SeuratObject::Layers(a)) stop(g,': normalized RNA data layer missing; reproduce original normalization first')
  mat <- SeuratObject::LayerData(a,layer=LAYER)
 } else mat <- SeuratObject::GetAssayData(obj,assay=ASSAY,slot=LAYER)
 if(!GENE %in% rownames(mat)) stop(g,': CCT3 not found in chosen assay')
 src <- d$cell[d$source]
 if(!length(src)||!all(src %in% colnames(mat))) stop(g,': source cells missing from expression matrix')
 expr <- as.numeric(mat[GENE,src,drop=TRUE]); if(any(!is.finite(expr))) stop('Nonfinite expression')
 if(EXPRESSION_METHOD=='mean_linear') expr <- expm1(expr) else if(EXPRESSION_METHOD!='mean_log') stop('Invalid expression method')
 d$expression <- NA_real_; d$expression[match(src,d$cell)] <- expr
 d
}
cells <- read_cohort(HCC_FILE,'HCC')
qc <- cells %>% group_by(cohort,sample) %>% summarise(donor=first(donor),N_total=n(),N_malignant=sum(malignant),N_nm=sum(!malignant),N_source=sum(source),CCT3=if(any(source))mean(expression[source]) else NA_real_,.groups='drop') %>% mutate(malignant_fraction=N_malignant/N_total,pass=N_total>=MIN_TOTAL & N_nm>=MIN_NM & N_source>=MIN_SOURCE & is.finite(CCT3))
# Never manufacture zero values for a category absent throughout a cohort.
# Missing categories are retained in the output as not evaluable.
make_fractions <- function(q){
 out <- list()
 for(g in 'HCC') for(l in c('Compartment','Subtype')){
  qq <- filter(q,cohort==g); if(!nrow(qq)) next
  cc <- semi_join(filter(cells,cohort==g),qq,by=c('cohort','sample'))
  col <- if(l=='Compartment') 'compartment' else 'subtype'
  types <- if(l=='Compartment') comp_ref[[g]] else sub_ref[[g]]
  observed <- unique(cells[[col]][cells$cohort==g])
  ct <- cc %>% transmute(sample,cell_type=.data[[col]]) %>% count(sample,cell_type,name='N_cells')
  z <- expand_grid(sample=qq$sample,cell_type=types) %>% left_join(qq,by='sample') %>% left_join(ct,by=c('sample','cell_type')) %>% mutate(N_cells=coalesce(N_cells,0L),level=l,available=cell_type %in% observed,frac_all=if_else(available,N_cells/N_total,NA_real_),frac_nm=if_else(available & cell_type!='Hepatocyte_Tumor' & N_nm>0,N_cells/N_nm,NA_real_))
  out[[paste(g,l)]] <- z
 }
 bind_rows(out)
}
# Spearman inference: asymptotic cor.test, exact=FALSE, as in historical compartment code.
# Partial Spearman: Pearson correlation of rank residuals controlling for
# ranked malignant fraction; approximate t test, df=n-3. Exploratory.
stat <- function(x,y,z=NULL){
 keep <- is.finite(x)&is.finite(y); if(!is.null(z))keep <- keep&is.finite(z)
 x<-x[keep]; y<-y[keep]; if(!is.null(z))z<-z[keep]; nn<-length(x)
 fail <- function(reason) tibble(n=nn,rho=NA_real_,p=NA_real_,status=reason)
 if(nn < (if(is.null(z)) MIN_N else MIN_N_PARTIAL)) return(fail('Insufficient samples'))
 if(length(unique(x))<2||length(unique(y))<2) return(fail('Constant variable'))
 rx<-rank(x); ry<-rank(y)
 if(is.null(z)){
  rho<-cor(rx,ry); p<-NA_real_
  if(REPORT_INFERENCE) p<-suppressWarnings(cor.test(x,y,method='spearman',exact=FALSE)$p.value)
 } else {
  if(length(unique(z))<2)return(fail('Constant malignant fraction'))
  rz<-rank(z); a<-resid(lm(rx~rz)); b<-resid(lm(ry~rz))
  if(sd(a)<1e-10||sd(b)<1e-10)return(fail('Rank residual variance zero'))
  rho<-max(-1,min(1,cor(a,b))); p<-if(abs(rho)>=1-1e-12) 0 else 2*pt(-abs(rho)*sqrt((nn-3)/(1-rho^2)),df=nn-3)
 }
 tibble(n=nn,rho=rho,p=if(REPORT_INFERENCE)p else NA_real_,status='OK')
}
run <- function(q){
 f<-make_fractions(q)
 if(!nrow(f))stop('No eligible samples')
 s<-f %>% group_by(cohort,level,cell_type) %>% group_modify(function(d,k){
  a<-stat(d$CCT3,d$frac_all) %>% mutate(method='All cells')
  b<-if(k$cell_type=='Hepatocyte_Tumor') tibble(n=0L,rho=NA_real_,p=NA_real_,status='Malignant outcome excluded') else stat(d$CCT3,d$frac_nm)
  b<-mutate(b,method='Nonmalignant cells')
  c<-if(k$cohort=='HCC' && k$cell_type!='Hepatocyte_Tumor') stat(d$CCT3,d$frac_all,d$malignant_fraction) else tibble(n=0L,rho=NA_real_,p=NA_real_,status='Not applicable')
  bind_rows(a,b,mutate(c,method='Partial Spearman'))
 }) %>% ungroup() %>% group_by(cohort,level,method) %>% mutate(FDR=p.adjust(p,'BH')) %>% ungroup()
 # Matched testing universe for baseline and sensitivity: exclude malignant
 # outcome in both when calculating sensitivity-comparison FDR.
 s<-s %>% group_by(cohort,level,method) %>% mutate(FDR_matched={v<-p;v[cell_type=='Hepatocyte_Tumor']<-NA_real_;p.adjust(v,'BH')}) %>% ungroup()
 w<-s %>% mutate(method=recode(method,'All cells'='all','Nonmalignant cells'='nm','Partial Spearman'='partial')) %>% pivot_wider(names_from=method,values_from=c(n,rho,p,FDR,FDR_matched,status)) %>% mutate(
 delta_rho=rho_nm-rho_all,delta_partial=rho_partial-rho_all,
 direction_retained=if_else(is.finite(rho_all)&is.finite(rho_nm),sign(rho_all)==sign(rho_nm),NA),
 partial_direction_retained=if_else(is.finite(rho_all)&is.finite(rho_partial),sign(rho_all)==sign(rho_partial),NA),
 interpretation=case_when(!is.finite(rho_all)|!is.finite(rho_nm)~'Not evaluable',rho_all*rho_nm<0~'Direction reversed',abs(rho_all)<NEAR_ZERO|abs(rho_nm)<NEAR_ZERO~'Near-zero estimate (interpret cautiously)',direction_retained~'Direction retained',TRUE~'Direction changed to/from zero'),
 both_retained=direction_retained & partial_direction_retained)

 list(fractions=f,stats=s,robustness=w)
}
# Original baseline eligibility and matched sensitivity eligibility are distinguished.
q_original <- filter(qc,N_source>=1,is.finite(CCT3))
if(!is.null(ORIGINAL_SAMPLE_IDS)){
 if(anyDuplicated(ORIGINAL_SAMPLE_IDS)||!all(ORIGINAL_SAMPLE_IDS %in% q_original$sample)) stop('Original sample IDs absent or undefined CCT3')
 q_original <- filter(q_original,sample %in% ORIGINAL_SAMPLE_IDS)
}
q<-filter(q_original,N_nm>=1)
# An all-malignant sample can contribute to the original all-cell baseline,
# but cannot contribute to matched nonmalignant correlations.
if(nrow(q)!=nrow(q_original)) warning('Original and matched sample sets differ: nonmalignant denominator is zero in at least one original sample.')

qc$included_original <- qc$sample %in% q_original$sample
qc$included_primary <- qc$sample %in% q$sample
if(nrow(q)<MIN_N)stop('Insufficient eligible HCC samples; inspect QC')
r<-run(q)
original_stats <- if(identical(sort(q$sample),sort(q_original$sample))) filter(r$stats,method=='All cells') else {
 make_fractions(q_original) %>% group_by(cohort,level,cell_type) %>% group_modify(~stat(.x$CCT3,.x$frac_all)) %>% ungroup() %>% group_by(cohort,level) %>% mutate(FDR=p.adjust(p,'BH'),method='All cells') %>% ungroup()
}
# Verification requires original numeric results, not rounded PDF coordinates.
# If supplied, CSV must contain every HCC compartment/subtype in Figure 4A/C,
# with columns cohort,level,cell_type,rho; optional n and sample_ids.
verification <- 'UNVERIFIED: original numeric Figure 4 table not supplied'
if(!is.null(REFERENCE_CSV)){
 ref<-read.csv(REFERENCE_CSV,stringsAsFactors=FALSE); stopifnot(all(c('cohort','level','cell_type','rho') %in% names(ref)))
 ref<-filter(ref,cohort=='HCC')
 if(anyDuplicated(ref[c('cohort','level','cell_type')])) stop('Duplicate reference rows')
 ref<-rename(ref,rho_original=rho)
 check<-full_join(ref,original_stats %>% select(cohort,level,cell_type,rho_recomputed=rho,n_recomputed=n),by=c('cohort','level','cell_type')) %>% mutate(delta=rho_recomputed-rho_original,match=is.finite(delta)&abs(delta)<=1e-8)
 if('n' %in% names(check)) check$match <- check$match & !is.na(check$n) & check$n==check$n_recomputed
 if('sample_ids' %in% names(check)) check$match <- check$match & vapply(check$sample_ids,function(x) !is.na(x)&&setequal(trimws(strsplit(x,';',fixed=TRUE)[[1]]),q_original$sample),logical(1))
 verification<-if(nrow(check)==17L && all(check$match)) 'Numeric HCC baseline matches supplied reference at tolerance 1e-8; verify sample IDs independently if absent' else 'MISMATCH: inspect printed reference comparison; do not claim exact reproduction'
 if(any(!check$match))warning(verification)
 print(check)
}
message(verification)
# 8. HCC-only plots in the original Figure 4 category order.
colors<-c('All cells'='#777777','Nonmalignant cells'='#009E73','Partial Spearman'='#B35806')
th<-theme_classic(base_size=12)+theme(axis.text=element_text(colour='black'),legend.title=element_blank(),plot.title=element_text(face='bold'),legend.position='bottom')
plot_panel<-function(l,methods=c('All cells','Nonmalignant cells')){
 ord<-if(l=='Compartment')comp_ref$HCC else sub_ref$HCC
 ord<-setdiff(ord,'Hepatocyte_Tumor')
 d<-r$stats %>% filter(level==l,cell_type %in% ord,method %in% methods,is.finite(rho)) %>% mutate(cell_type=factor(cell_type,levels=rev(ord)),method=factor(method,levels=methods))
 pairs<-r$robustness %>% filter(level==l,cell_type %in% ord,is.finite(rho_all),is.finite(rho_nm)) %>% mutate(cell_type=factor(cell_type,levels=rev(ord)))
 ggplot(d,aes(rho,cell_type,colour=method,shape=method))+geom_vline(xintercept=0,linetype=2,colour='grey55')+geom_segment(data=pairs,aes(x=rho_all,xend=rho_nm,y=cell_type,yend=cell_type),inherit.aes=FALSE,colour='grey75',linewidth=.7)+geom_point(position=position_dodge(width=.55),size=3)+scale_y_discrete(limits=rev(ord),drop=FALSE)+scale_x_continuous(limits=c(-1,1),breaks=seq(-1,1,.5))+scale_colour_manual(values=colors)+scale_shape_manual(values=c('All cells'=16,'Nonmalignant cells'=17,'Partial Spearman'=15))+labs(title=paste('HCC',l),subtitle=paste('Matched samples: n =',nrow(q)),x='Correlation coefficient (rho)',y=NULL)+th
}
# Export ONLY the combined partial sensitivity figure, preserving its original layout.
combined <- plot_panel('Compartment', names(colors)) /
  plot_panel('Subtype', names(colors)) +
  plot_layout(heights=c(1,1.8), guides='collect') +
  plot_annotation(tag_levels='A') & theme(legend.position='bottom')
output_file <- file.path(OUT, 'Supplementary Figure 8.svg')
ggsave(filename=output_file, plot=combined, width=8, height=10,
       units='in', device=svglite::svglite, bg='white')
message('Completed: ', normalizePath(output_file))
