#!/usr/bin/env Rscript
# Supplementary Figure S11 only. Reuses saved DEG and processed expression objects.
# Usage: Rscript SupplementaryFigure_S11_reference_style.R
# Set paths and verified annotation mappings here or through environment variables.
args <- if(sys.nframe()==0L) commandArgs(TRUE) else character()
out_pdf <- if(length(args)) args[1] else 'Supplementary Figure S11.pdf'
needed <- c('Seurat','SeuratObject','Matrix','dplyr','ggplot2','patchwork','ggrepel','ggpubr')
miss <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(miss)) stop('Install packages: ',paste(miss,collapse=', '))
suppressPackageStartupMessages({library(Seurat);library(dplyr);library(ggplot2);library(patchwork)})
set.seed(123)
read_input <- function(env,default) {p <- Sys.getenv(env,default); if(!file.exists(p)) { alt <- list.files(dirname(p),full.names=TRUE); alt <- alt[tolower(basename(alt))==tolower(basename(p))]; if(length(alt)==1L) p <- alt }; if(!file.exists(p)) stop('Missing input: ',p); readRDS(p)}
res <- read_input('DEG_RDS','CCT3_high_vs_low_DEG_pathway_TF_activity_results.rds')
hcc <- read_input('HCC_RDS','HCC_CCT3_immune_validation_final_object.rds')
healthy <- read_input('HEALTHY_RDS','Healthy_liver_CCT3_immune_validation_final_object.rds')
sp <- read_input('PROCESSED_SPATIAL_RDS','Spatial_ST_processed_Figure8_exact_LR_validation_no_CytoSignal.RDS')
# Do not silently equate all myeloid cells with dendritic cells.
# If original DC labels represent a combined myeloid/DC compartment, explicitly set DC_LABELS.
dc_labels <- strsplit(Sys.getenv('DC_LABELS','DC,Dendritic,Dendritic cells,Dendritic cell'),'[,]',fixed=FALSE)[[1]]
groups <- c('T_NK','DC','B_Plasma')
get_values <- function(obj,gene,assay='RNA') {
 if(!assay %in% names(obj@assays)) stop('Missing assay ',assay)
 mat <- if(packageVersion('SeuratObject') >= '5.0.0') SeuratObject::GetAssayData(obj,assay=assay,layer='data') else SeuratObject::GetAssayData(obj,assay=assay,slot='data')
 if(!gene %in% rownames(mat)||!ncol(mat)) stop('Missing normalized expression for ',gene)
 setNames(as.numeric(mat[gene,]),colnames(mat))
}
map_groups <- function(x) {
 x <- tolower(trimws(as.character(x))); y <- rep(NA_character_,length(x))
 y[grepl('^t_nk$|t[ _/-]?cell|^nk$|nk[ _-]?cell|cd4|cd8|natural killer',x)] <- 'T_NK'
 y[grepl('^b_plasma$|b[ _/-]?cell|plasma',x)] <- 'B_Plasma'
 y[x %in% tolower(trimws(dc_labels))] <- 'DC'
 y[grepl('hepatocyte|tumor|malignant',x)] <- 'Hepatocyte / tumor'
 y
}
annotation <- function(obj,env) {
 md <- obj@meta.data; col <- Sys.getenv(env,'')
 if(!nzchar(col)) {candidates <- intersect(c('cell_type_broad','broad_cell_type','broad_celltype','cell_type','celltype','CellType','annotation','Receiver_compartment'),names(md)); if(!length(candidates)) stop('Set ',env,' to verified annotation column'); col <- candidates[1]}
 if(!col %in% names(md)) stop('Missing annotation column ',col)
 message(env,': ',col,'; labels: ',paste(unique(md[[col]]),collapse=', '))
 setNames(map_groups(md[[col]]),rownames(md))
}
cell_summary <- function(obj,gene,group,levels) {
 v <- get_values(obj,gene); z <- data.frame(group=unname(group[names(v)]),value=unname(v)) %>% filter(group %in% levels,is.finite(value)) %>% group_by(group) %>% summarise(mean_expr=mean(value),pct=100*mean(value>0),.groups='drop')
 if(!all(levels %in% z$group)) stop('Missing groups: ',paste(setdiff(levels,z$group),collapse=', '),'. Check annotation and DC_LABELS.')
 z$group <- factor(z$group,levels=levels); z
}
hg <- annotation(hcc,'HCC_ANNOTATION'); ng <- annotation(healthy,'HEALTHY_ANNOTATION')
# A: original DEG table; keep the correct contrast direction.
deg <- res$de_cct3_high_vs_low %>% mutate(direction=case_when(p_val_adj<.05 & logFC>.25~'Up in CCT3-high',p_val_adj<.05 & logFC< -.25~'Down in CCT3-high',TRUE~'Not significant'),y=-log10(pmax(p_val_adj,1e-300)))
pA <- ggplot(deg,aes(logFC,y,colour=direction))+geom_point(size=.6,alpha=.6)+geom_vline(xintercept=c(-.25,.25),linetype=3)+geom_hline(yintercept=-log10(.05),linetype=3)+ggrepel::geom_label_repel(data=subset(deg,gene %in% c('CCT3','PLA2G2A','ITGB1')),aes(label=gene,fill=direction),colour='white',fontface='italic',size=3,show.legend=FALSE)+scale_fill_manual(values=c('Up in CCT3-high'='#B40426','Down in CCT3-high'='#2166AC','Not significant'='grey45'))+scale_colour_manual(values=c('Up in CCT3-high'='#B40426','Down in CCT3-high'='#2166AC','Not significant'='grey75'))+coord_cartesian(xlim=c(-10,10))+theme_classic(base_size=10)+theme(legend.position='inside',legend.position.inside=c(.02,.98),legend.justification=c(0,1),legend.direction='vertical',legend.title=element_blank(),legend.text=element_text(size=7))+labs(title='scRNA-seq: Differential expression in\nCCT3-high vs CCT3-low HCC tumor cells',subtitle='Positive logFC indicates higher expression\nin CCT3-high cells',x='Log2 fold-change,\nCCT3-high vs CCT3-low',y='-log10 adjusted p-value')
# B: selected cellular populations and original CCT3 states (saved hcc_de).
b1 <- cell_summary(hcc,'PLA2G2A',hg,c('Hepatocyte / tumor',groups)); b1$panel <- 'Selected HCC cell types'
state <- res$hcc_de; sg <- setNames(as.character(state$CCT3_group),colnames(state)); b2 <- cell_summary(state,'PLA2G2A',sg,c('CCT3_low','CCT3_high')); b2$group <- gsub('_','-',as.character(b2$group)); b2$panel <- 'CCT3 states'
b <- bind_rows(mutate(b1,group=as.character(group)),b2); b$group <- factor(b$group,levels=rev(c('Hepatocyte / tumor',groups,'CCT3-low','CCT3-high'))); b$panel <- factor(b$panel,levels=c('Selected HCC cell types','CCT3 states'))
pB <- ggplot(b,aes(x=1,y=group))+geom_hline(yintercept=seq_along(levels(b$group)),colour='grey80')+geom_point(aes(size=pct,colour=mean_expr))+facet_grid(panel~.,scales='free_y',space='free_y',switch='y')+scale_size_area(max_size=10,limits=c(0,100),breaks=c(10,25,50,75,100),name='Expression in cells (%)')+scale_colour_gradient2(low='#2166AC',mid='white',high='#B40426',midpoint=max(b$mean_expr)/2,limits=c(0,max(b$mean_expr)),name='Mean processed\nexpression')+theme_classic(base_size=10)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),axis.title=element_blank(),strip.placement='outside')+labs(title='Cellular source of PLA2G2A in HCC')
# C,D: same combined myeloid/DC population for HCC and healthy liver.
# C/D use pooled myeloid, macrophage/monocyte and dendritic cells.
# DC is a display abbreviation, not a pure dendritic-cell population.
combined_annotation <- function(obj, env) {
  g <- annotation(obj, env)
  md <- obj@meta.data
  col <- Sys.getenv(env, '')
  if (!nzchar(col)) col <- intersect(c('cell_type_broad','broad_cell_type','broad_celltype','cell_type','celltype','CellType','annotation','Receiver_compartment'), names(md))[1]
  raw <- tolower(trimws(as.character(md[[col]])))
  g[rownames(md)[raw %in% c('myeloid','myeloid_dc','macrophage_mono','macrophage','monocyte','dendritic','dc','dendritic cells','dendritic cell')]] <- 'DC'
  print(table(original=md[[col]], mapped=g[rownames(md)], useNA='ifany'))
  g
}
h <- cell_summary(hcc,'ITGB1',combined_annotation(hcc,'HCC_ANNOTATION'),groups)
n <- cell_summary(healthy,'ITGB1',combined_annotation(healthy,'HEALTHY_ANNOTATION'),groups)
print(h); print(n)
message('Panels C/D: DC denotes pooled myeloid, macrophage/monocyte and dendritic annotations.')
dot <- function(d,title,xlab,size_label) ggplot(d,aes(group,'ITGB1'))+geom_point(aes(size=pct,colour=mean_expr))+scale_size_area(max_size=10,limits=c(0,100),breaks=c(0,10,25,50,75,100),name=size_label)+scale_colour_gradientn(colours=c('#27235E','#8A2991','#D64878','#F9D72E'),name='Mean normalized\nexpression')+theme_classic(base_size=10)+labs(title=title,x=xlab,y='Receptor')
pC <- dot(h,'HCC: scRNA-seq ITGB1 expression\nacross receiver populations','TME receiver population','% expressed')
bar <- function(d,title) ggplot(d,aes(group,pct,fill=group))+geom_col(colour='black',width=.75)+geom_text(aes(label=sprintf('%.1f%%',pct)),vjust=-.25,size=2.7)+scale_fill_manual(values=c(T_NK='#7462AF',DC='#B51F42',B_Plasma='#3CAD47'),name='TME receiver\ncompartment')+scale_y_continuous(limits=c(0,110),breaks=seq(0,100,25),expand=expansion(mult=c(0,0)))+theme_classic(base_size=9)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())+labs(title=title,x=NULL,y='ITGB1-positive cells (%)')
pD <- (bar(h,'ITGB1 detection across HCC\nTME populations') | bar(n,'ITGB1 detection across healthy-liver\nTME populations'))+plot_layout(guides='collect')
# E,F: normalized spatial expression, sample-level detection and BH adjustment.
md <- sp@meta.data; stopifnot(all(c('sample_id','Tissue','Receiver_compartment') %in% names(md)))
v <- get_values(sp,'ITGB1'); md <- md[names(v),,drop=FALSE]
sp_labels <- tolower(trimws(as.character(md$Receiver_compartment)))
sp_group <- map_groups(md$Receiver_compartment)
sp_group[sp_labels == 'myeloid_dc' & !is.na(sp_labels)] <- 'Myeloid_DC'
sp_groups <- groups
if (!any(sp_group == 'DC', na.rm=TRUE) && any(sp_group == 'Myeloid_DC', na.rm=TRUE)) {
  sp_groups <- c('T_NK','Myeloid_DC','B_Plasma')
  message('Spatial panels E/F: using original Myeloid_DC data; Panel F displays DC as an abbreviation.')
}
message('Spatial receiver labels: ',paste(unique(md$Receiver_compartment),collapse=', '))
sd <- data.frame(sample_id=md$sample_id,Tissue=md$Tissue,group=sp_group,value=unname(v)) %>% filter(Tissue %in% c('Adjacent','Tumor'),group %in% sp_groups,is.finite(value))
se <- sd %>% filter(Tissue=='Tumor') %>% group_by(group) %>% summarise(mean_expr=mean(value),pct=100*mean(value>0),.groups='drop'); stopifnot(all(sp_groups %in% se$group)); se$group <- factor(se$group,sp_groups)
pE <- dot(se,'HCC: ITGB1 availability across\nspatial receiver compartments','Spatial receiver compartment','% spots')+scale_x_discrete(labels=function(x) ifelse(x=='Myeloid_DC','DC',x))
# Panel F: retain original compartments; DC is a display abbreviation only.
f_groups <- sp_groups
allg <- sp_group
allg[grepl('stromal|fibro|endothelial|stellate|pericyte',md$Receiver_compartment,ignore.case=TRUE)] <- 'Stromal'
allss <- data.frame(sample_id=md$sample_id,Tissue=md$Tissue,group=allg,value=unname(v)) %>% filter(Tissue %in% c('Adjacent','Tumor'),group %in% c(f_groups,'Stromal'),is.finite(value)) %>% group_by(sample_id,Tissue,group) %>% summarise(n=n(),pct=100*mean(value>0),.groups='drop') %>% filter(n>=20)
ss <- allss %>% filter(group %in% f_groups)
coverage <- table(factor(ss$group,levels=f_groups),factor(ss$Tissue,levels=c('Adjacent','Tumor')))
print(coverage)
if (any(coverage < 3)) stop('Panel F requires at least three eligible samples per tissue and receiver group (20 spots per sample/group). See coverage above.')
ss$group <- factor(ss$group,f_groups); ss$Tissue <- factor(ss$Tissue,c('Adjacent','Tumor'))
# BH across original receiver family, including Stromal if present.
pt <- allss %>% group_by(group) %>% summarise(p=if(sum(Tissue=='Adjacent')>=3 && sum(Tissue=='Tumor')>=3) wilcox.test(pct~Tissue,exact=FALSE)$p.value else NA_real_,.groups='drop') %>% mutate(padj=p.adjust(p,'BH')) %>% filter(group %in% f_groups) %>% mutate(group=factor(group,f_groups),group1='Adjacent',group2='Tumor',y.position=108,label=paste0('p.adj = ',format.pval(padj,digits=3)))
# Validate observed percentages before plotting; annotation space is not data.
validate_pct <- function(d, label) {
  if (!nrow(d) || any(!is.finite(d$pct)) || any(d$pct < 0 | d$pct > 100))
    stop('Invalid or empty percentage data: ', label)
  invisible(TRUE)
}
for (nm in c('b','h','n','se','ss','allss')) validate_pct(get(nm), nm)
pF <- ggplot(ss,aes(Tissue,pct,fill=Tissue))+geom_boxplot(width=.58,outlier.shape=NA)+geom_jitter(width=.09,size=1.5)+facet_wrap(~group,ncol=2,labeller=as_labeller(function(x) ifelse(x=='Myeloid_DC','DC',x)))+geom_text(data=pt,aes(x=1.5,y=108,label=label),inherit.aes=FALSE,size=3)+scale_fill_manual(values=c(Adjacent='#F18C80',Tumor='#55BFC5'))+scale_y_continuous(limits=c(0,118),breaks=seq(0,100,20),expand=expansion(mult=c(0,0)))+theme_classic(base_size=10)+theme(legend.position='none',strip.background=element_blank())+labs(title='Spatial ITGB1 detection in HCC versus adjacent liver',x=NULL,y='ITGB1-positive spatial spots (%)',caption='DC denotes combined myeloid/DC; C/D pool myeloid, macrophage/monocyte and dendritic cells.')+theme(plot.caption=element_text(size=7,hjust=0))

# Optional partial export when original spatial coordinates are unavailable.
# Clearly named A-F output; never presented as the complete S11 figure.
partial_layout <- c(area(1,1,1,1),area(1,2,1,3),area(2,1,2,1),area(2,2,2,3),area(3,1,3,1),area(3,2,3,3))
partial_fig <- wrap_plots(list(pA,pB,pC,wrap_elements(full=pD),pE,pF),design=partial_layout)+plot_annotation(tag_levels='A')
# G: original coordinate matching and raw-count log normalization.
write_tab <- function(...) invisible(NULL)
genes <- c('CCT3','PLA2G2A','ITGB1')
blue <- '#2166AC'; red <- '#B40426'
# 6. Spatial maps: same 11 sections, per-spot LogNormalize with scale 10,000.
# No positional matching or silent fallback to normalized data as raw counts.
ids <- c('P1N','P2N','P5N','P10T','P11T','P1T','P3T','P5T','P7T','P8T','P9T')
# Search explicit directory first, then common project-relative locations.
resolve_spatial <- function() {
  explicit <- Sys.getenv('SPATIAL_DIR','')
  roots <- if(nzchar(explicit)) explicit else unique(c(getwd(),
    file.path(getwd(),'STDataofHCC'),
    file.path(getwd(),'Rawdata/data/STDataofHCC'),
    file.path(getwd(),'../../STRevision/Rawdata/data/STDataofHCC'),
    file.path(getwd(),'../STRevision/Rawdata/data/STDataofHCC'),
    file.path(getwd(),'STRevision/Rawdata/data/STDataofHCC')))
  for(root in roots[dir.exists(roots)]) {
    files <- list.files(root,pattern='_Spatial\\.rds$',ignore.case=TRUE,full.names=TRUE)
    wanted <- tolower(paste0(ids,'_Spatial.rds'))
    keys <- tolower(basename(files))
    if(all(wanted %in% keys) && !anyDuplicated(keys)) return(files[match(wanted,keys)])
  }
  # Search below the working directory only; do not silently select duplicates.
  root <- if(nzchar(explicit)) explicit else getwd()
  files <- list.files(root,pattern='_Spatial\\.rds$',ignore.case=TRUE,full.names=TRUE,recursive=TRUE)
  for(folder in unique(dirname(files))) {
    f <- files[dirname(files)==folder]; keys <- tolower(basename(f))
    wanted <- tolower(paste0(ids,'_Spatial.rds'))
    if(all(wanted %in% keys) && !anyDuplicated(keys)) return(f[match(wanted,keys)])
  }
  NULL
}
paths <- resolve_spatial()
if(is.null(paths)) {
  partial_pdf <- file.path(dirname(out_pdf),'Supplementary Figure S11_A-F_only.pdf')
  dir.create(dirname(partial_pdf),recursive=TRUE,showWarnings=FALSE)
  ggsave(partial_pdf,partial_fig,width=11.7,height=12,device=if(capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf,limitsize=FALSE)
  stop('Saved A-F only to ',partial_pdf,'. Panel G requires the original 11 spatial RDS files for exact reproduction. Set SPATIAL_DIR to their directory. Working directory: ',getwd())
}
message('Panel G spatial inputs: ',dirname(paths[1]))
# Inspect every available coordinate source, including legacy Visium slots.
coord_audit <- list()
get_coords <- function(obj,bar,sid) {
 candidates <- list()
 add <- function(label,fun) {
  val <- tryCatch(fun(),error=function(e) e)
  candidates[[label]] <<- if(inherits(val,'error') || is.null(val)) list(error=if(inherits(val,'error')) conditionMessage(val) else 'NULL') else list(data=val)
 }
 ims <- tryCatch(names(obj@images),error=function(e) character())
 for(im in ims) {
  image <- obj@images[[im]]
  add(paste0(im,':object_API'),function() Seurat::GetTissueCoordinates(obj,image=im))
  add(paste0(im,':image_API'),function() Seurat::GetTissueCoordinates(image))
  if('coordinates' %in% methods::slotNames(image)) add(paste0(im,':legacy_slot'),function() methods::slot(image,'coordinates'))
  if('boundaries' %in% methods::slotNames(image)) {
   boundaries <- methods::slot(image,'boundaries')
   for(b in names(boundaries)) add(paste0(im,':boundary:',b),function() Seurat::GetTissueCoordinates(boundaries[[b]]))
  }
 }
 add('metadata',function() obj@meta.data)
 pairs <- list(c('imagecol','imagerow'),c('pxl_col_in_fullres','pxl_row_in_fullres'),c('pxl_col','pxl_row'),c('pixel_col','pixel_row'),c('x','y'),c('col','row'),c('array_col','array_row'),c('spatial_x','spatial_y'),c('coord_x','coord_y'),c('x_coord','y_coord'),c('xpos','ypos'),c('x_position','y_position'),c('pxlcol','pxlrow'))
 best <- NULL; best_n <- 0L; best_source <- NA_character_
 audit <- list()
 for(label in names(candidates)) {
  item <- candidates[[label]]; columns <- ''; reason <- ''; nmatch <- 0L
  if(!is.null(item$error)) reason <- item$error else {
   cd <- tryCatch(as.data.frame(item$data),error=function(e) NULL)
   if(is.null(cd)||!nrow(cd)) reason <- 'Empty/non-tabular coordinate source' else {
    columns <- paste(names(cd),collapse=';')
    nm <- tolower(names(cd)); names(cd) <- nm
    idcol <- intersect(c('cell','barcode','spot_id','cell_id','spot','barcodes'),nm)
    spotid <- if(length(idcol)) as.character(cd[[idcol[1]]]) else rownames(cd)
    for(pair in pairs) {
     if(!all(pair %in% nm)) next
     xy <- data.frame(id=spotid,x=suppressWarnings(as.numeric(as.character(cd[[pair[1]]]))),y=suppressWarnings(as.numeric(as.character(cd[[pair[2]]]))))
     # Reject ambiguous mappings, including polygon vertices with duplicate IDs.
     xy <- unique(xy[is.finite(xy$x)&is.finite(xy$y)&!is.na(xy$id)&nzchar(xy$id),,drop=FALSE])
     xy <- xy[!duplicated(xy$id)&!duplicated(xy$id,fromLast=TRUE),,drop=FALSE]
     matched <- tryCatch(match_coords(bar,xy,sid),error=function(e) NULL)
     if(is.null(matched)) next
     n <- sum(is.finite(matched$x)&is.finite(matched$y)); nmatch <- max(nmatch,n)
     if(n>best_n) {best <- matched; best_n <- n; best_source <- paste(label,paste(pair,collapse=','),sep=':')}
    }
    reason <- if(nmatch>0) 'Matched' else 'No unambiguous barcode-coordinate matches'
   }
  }
  audit[[label]] <- data.frame(sample_id=sid,source=label,columns=columns,matched=nmatch,reason=reason)
 }
 coord_audit[[sid]] <<- bind_rows(audit)
 write_tab(bind_rows(coord_audit),'Spatial_coordinate_sources')
 message(sid,': ',best_n,' / ',length(bar),' spots matched; source: ',best_source)
 if(is.null(best)) best <- data.frame(x=base::rep(NA_real_,length(bar)),y=base::rep(NA_real_,length(bar)))
 best$coordinate_source <- best_source
 best
}
match_coords <- function(bar,cd,sid) {
 # Exact matching first; then uniquely matched canonical IDs only.
 cd <- cd[is.finite(cd$x)&is.finite(cd$y)&!is.na(cd$id)&nzchar(cd$id),,drop=FALSE]
 if(anyDuplicated(cd$id)||anyDuplicated(bar)) stop('Duplicate spot IDs: ',sid)
 idx <- match(bar,cd$id)
 canon <- function(x) sub('[-.]1$','',sub(paste0('^',sid,'_'),'',x))
 kb <- canon(bar); kc <- canon(cd$id)
 safe <- !duplicated(kb)&!duplicated(kb,fromLast=TRUE)
 safe_c <- !duplicated(kc)&!duplicated(kc,fromLast=TRUE)
 alt <- match(kb,kc); ok <- is.na(idx)&safe&!is.na(alt)&safe_c[alt]&!alt %in% idx[!is.na(idx)]
 idx[which(ok)] <- alt[which(ok)]
 if(anyDuplicated(idx[!is.na(idx)])) stop('Ambiguous coordinate mapping: ',sid)
 data.frame(x=cd$x[idx],y=cd$y[idx])
}
spot_list <- lapply(seq_along(ids),function(i) {
 sid <- ids[i]; obj <- readRDS(paths[i]); assays <- names(obj@assays)
 assay <- intersect(c('Spatial','RNA'),assays)[1]
 if(is.na(assay)) stop('Missing Spatial/RNA assay: ',sid)
 m <- if(utils::packageVersion('SeuratObject') >= '5.0.0') SeuratObject::GetAssayData(obj,assay=assay,layer='counts') else SeuratObject::GetAssayData(obj,assay=assay,slot='counts')
 if(!nrow(m)||!ncol(m)||!all(genes %in% rownames(m))) stop('Missing raw counts or axis genes: ',sid)
 lib <- Matrix::colSums(m); ok <- is.finite(lib)&lib>0
 if(!any(ok)) stop('No valid spatial spots: ',sid)
 m <- m[,ok,drop=FALSE]; lib <- lib[ok]
 val <- log1p(sweep(as.matrix(m[genes,,drop=FALSE]),2,lib,'/')*10000)
 if(any(!is.finite(val))||any(val<0)) stop('Invalid normalized values: ',sid)
 xy <- get_coords(obj,colnames(m),sid)
 data.frame(sample_id=sid,patient_id=sub('[NT]$','',sid),Tissue=ifelse(grepl('N$',sid),'Adjacent','Tumor'),spot_id=colnames(m),xy,as.data.frame(t(val)),check.names=FALSE)
})
spots <- bind_rows(spot_list)
spots$matched <- is.finite(spots$x) & is.finite(spots$y)
# Detection is defined by nonzero raw counts (equivalently positive log-normalized expression).
# No smoothing, imputation, expression-selected tissues or inferred cell boundaries.
spots$n_detected <- rowSums(as.matrix(spots[,genes]) > 0)
spots$triple_detected <- spots$n_detected == 3L
qcsp <- spots %>% group_by(sample_id,patient_id,Tissue) %>% summarise(n_spots=n(),matched_spots=sum(matched),coordinate_source=first(coordinate_source),.groups='drop')
write_tab(qcsp,'Spatial_coordinate_QC')
write_tab(spots,'Spatial_spot_expression')
# Preserve the exact tissue sections displayed in the supplied PDF.
# Set SPATIAL_ALL_SECTIONS=true to show the full cohort in the same single figure.
all_sections <- FALSE
selected <- if(all_sections) qcsp %>% arrange(Tissue,sample_id) %>% pull(sample_id) else c('P5N','P10T')
if(any(!selected %in% qcsp$sample_id)) stop('Requested section missing.')
if(any(qcsp$matched_spots[match(selected,qcsp$sample_id)]==0)) stop('No matched coordinates for a requested section; inspect Spatial_coordinate_QC.tsv.')
write_tab(qcsp[match(selected,qcsp$sample_id),],'Spatial_displayed_sections')
d <- spots %>% filter(matched,sample_id %in% selected)
# Report observed counts from the exact spots displayed in Panel G.
observed <- d %>% group_by(sample_id) %>%
  summarise(positive=sum(triple_detected), total=n(), .groups='drop') %>%
  mutate(percent=100*positive/total)
stopifnot(all(observed$total > 0), all(observed$positive >= 0),
          all(observed$positive <= observed$total))
print(observed)

# Same coordinate system and extent for every feature within a section.
# One common continuous scale across all three genes and all cohort spots.
features <- genes
global_max <- max(as.matrix(spots[,features]),na.rm=TRUE)
if(!is.finite(global_max) || global_max<=0) stop('No positive finite expression for common scale.')
# Round upwards to a whole unit; no clipping or percentile saturation.
global_max <- ceiling(global_max)
shared_breaks <- pretty(c(0,global_max),n=4)
shared_breaks <- shared_breaks[shared_breaks>=0 & shared_breaks<=global_max]
write_tab(data.frame(feature=features,min=0,max=global_max),'Spatial_color_limits')
map_theme <- theme_void(base_size=11)+theme(plot.title=element_text(face='bold',hjust=.5,size=11),plot.subtitle=element_text(hjust=.5,size=9),legend.position='bottom',legend.title=element_text(size=8),legend.text=element_text(size=8),legend.key.width=grid::unit(.7,'cm'),plot.margin=margin(3,3,3,3))
make_map <- function(sid,g,top_row) {
 dd <- d[d$sample_id==sid,,drop=FALSE]
 title <- if(top_row) switch(g,triple_detected='Triple-positive spots',g) else NULL
 sub <- if(g=='CCT3') paste(sid,unique(dd$Tissue)) else if(g=='triple_detected') sprintf('%d/%d spots (%.2f%%)',sum(dd$triple_detected),nrow(dd),100*mean(dd$triple_detected)) else NULL
 p <- ggplot(dd,aes(x,y))+scale_y_reverse()+coord_fixed()+map_theme+labs(title=title,subtitle=sub)
 if(g=='triple_detected') {
  dd$detected <- factor(ifelse(dd$triple_detected,'All three detected','Other spots'),levels=c('Other spots','All three detected'))
  # Draw background first, then triple-positive spots; preserve all tissue locations.
  dd <- dd[order(dd$triple_detected),,drop=FALSE]
  p <- p+geom_point(data=dd,aes(colour=detected),size=.70,shape=16)+scale_colour_manual(values=c('Other spots'='#D8D8D8','All three detected'=red),drop=FALSE,name=NULL)
 } else {
  p <- p+geom_point(aes(colour=.data[[g]]),size=.65,shape=16)+scale_colour_gradientn(colours=c(blue,'#F7F7F7',red),limits=c(0,global_max),breaks=shared_breaks,name='Log-normalized expression',guide=guide_colourbar(title.position='top',barwidth=grid::unit(4,'cm'),barheight=grid::unit(.35,'cm')))
 }
 p
}
# One combined publication figure, with four aligned maps per tissue section.
plot_features <- c(genes,'triple_detected')
plots <- unlist(lapply(seq_along(selected),function(i) lapply(plot_features,function(g) make_map(selected[i],g,i==1L))),recursive=FALSE)
fig <- wrap_plots(plots,ncol=4,byrow=TRUE,guides='collect')+plot_annotation(title='Spatial localization and co-detection of CCT3, PLA2G2A and ITGB1',subtitle=if(all_sections) 'Full spatial cohort; same-spot detection' else 'Original illustrative sections (P5N and P10T; different patients)',caption='Triple-positive: all three transcripts detected in the same spot. Spot-level co-detection does not establish same-cell expression or signaling.',theme=theme(plot.title=element_text(face='bold',size=15),plot.subtitle=element_text(size=11),plot.caption=element_text(hjust=0,size=9)))
fig <- fig & theme(legend.position='bottom')
# Explicit PDF export.

pG <- fig + plot_annotation(title='Spatial transcriptomics validation of the CCT3-PLA2G2A-ITGB1 axis',subtitle=NULL,caption=NULL)
# Nested panels D and G each receive a single outer tag.
layout <- c(area(1,1,1,1),area(1,2,1,3),area(2,1,2,1),area(2,2,2,3),area(3,1,3,1),area(3,2,3,3),area(4,1,4,3))
final <- wrap_plots(list(pA,pB,pC,wrap_elements(full=pD),pE,pF,wrap_elements(full=pG)),design=layout,heights=c(1,0.82,0.92,1.35),widths=c(1.12,1,1))+plot_annotation(tag_levels='A')
dir.create(dirname(out_pdf),recursive=TRUE,showWarnings=FALSE)
ggsave(out_pdf,final,width=11.7,height=16.54,device=if(capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf,limitsize=FALSE)
