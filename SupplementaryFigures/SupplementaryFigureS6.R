#!/usr/bin/env Rscript
# Supplementary Figure S6 only: saved UMAPs and sample-level CCT3 summaries.
# Run from the original scRNA-seq directory; no clustering or NicheNet rerun.
# Reference PDF does not define the pseudobulk calculation or statistical test.
# Default: arithmetic mean of existing log-normalized RNA values within each
# hepatocyte-lineage sample, and two-sided Wilcoxon rank-sum tests (exact=FALSE).
# This is an expression summary, not raw-count pseudobulk differential expression.
needed <- c('Seurat','SeuratObject','ggplot2','patchwork')
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
set.seed(123)
hcc_file <- Sys.getenv('HCC_RDS','HCC_CCT3_NicheNet_empirical_significance_final_object.rds')
healthy_file <- Sys.getenv('HEALTHY_RDS','Healthy_liver_CCT3_NicheNet_control_final_object.rds')
out_dir <- Sys.getenv('OUTPUT_DIR','.')
# Use the original sample identifier, or an explicitly verified patient column.
unit_col <- Sys.getenv('ANALYSIS_UNIT_COLUMN','sample_id')
# Exact RGB fills extracted from the supplied vector PDF.
pal <- c(Hepatocyte_Tumor='#E07A50',CD4_T='#545861',Myeloid='#54777A',Treg='#87253C',T_NK='#543A48',Endothelial='#C73142',Macrophage_Mono='#EDD077',B_Plasma='#D04441',Dendritic='#AD2740',CD8_T='#5E2337',Fibroblast='#D85541',Exhausted_T='#E7A563',Hepatocyte='#6B326E')
labels <- c(Hepatocyte_Tumor='Hepatocyte/Tumor',CD4_T='CD4 T',Myeloid='Myeloid',Treg='Treg',T_NK='T/NK',Endothelial='Endothelial',Macrophage_Mono='Macrophage/Mono',B_Plasma='B/Plasma',Dendritic='Dendritic',CD8_T='CD8 T',Fibroblast='Fibroblast',Exhausted_T='Exhausted T',Hepatocyte='Hepatocyte')
cohort_pal <- c(Healthy='#BFDD9D',HCC='#F05253')
load_cohort <- function(path, cohort, sender) {
 if(!file.exists(path)) stop('Missing input: ',path,'; set HCC_RDS or HEALTHY_RDS.')
 obj <- readRDS(path)
 if(!inherits(obj,'Seurat')) stop('Not a Seurat object: ',path)
 md <- obj@meta.data[colnames(obj),,drop=FALSE]
 req <- c(unit_col,'cell_type_broad')
 if(!all(req %in% names(md))) stop('Missing metadata: ',paste(setdiff(req,names(md)),collapse=', '))
 if(anyNA(md[,req]) || any(!nzchar(as.character(md[[unit_col]])))) stop('Missing sample or annotation labels: ',path)
 if(!all(md$cell_type_broad %in% names(pal))) stop('Unexpected annotations: ',paste(setdiff(unique(md$cell_type_broad),names(pal)),collapse=', '))
 if(!'umap' %in% names(obj@reductions)) stop('Missing saved UMAP: ',path)
 xy <- SeuratObject::Embeddings(obj[['umap']])
 if(ncol(xy)<2 || !all(rownames(md) %in% rownames(xy))) stop('UMAP mismatch: ',path)
 xy <- xy[rownames(md),1:2,drop=FALSE]
 if(any(!is.finite(xy))) stop('Invalid UMAP coordinates: ',path)
 umap <- data.frame(x=xy[,1],y=xy[,2],group=as.character(md$cell_type_broad))
 mat <- if(utils::packageVersion('SeuratObject') >= '5.0.0') SeuratObject::GetAssayData(obj,assay='RNA',layer='data') else SeuratObject::GetAssayData(obj,assay='RNA',slot='data')
 cells <- rownames(md)[md$cell_type_broad==sender]
 if(!length(cells) || !'CCT3' %in% rownames(mat) || !all(cells %in% colnames(mat))) stop('Missing hepatocyte-lineage cells or CCT3 RNA expression: ',path)
 x <- as.numeric(mat['CCT3',cells]); if(any(!is.finite(x)) || any(x<0)) stop('Invalid normalized CCT3 expression: ',path)
 units <- as.character(md[cells,unit_col]); by_unit <- split(x,units)
 summary <- data.frame(unit=names(by_unit),cohort=cohort,n_cells=lengths(by_unit),pct=vapply(by_unit,function(v) 100*mean(v>0),numeric(1)),expr=vapply(by_unit,mean,numeric(1)),row.names=NULL)
 if(nrow(summary)<2) stop('Too few independent units: ',path)
 message(cohort,': ',nrow(summary),' ',unit_col,' units with hepatocyte-lineage cells; ',length(cells),' lineage cells')
 list(umap=umap,summary=summary)
}
h <- load_cohort(hcc_file,'HCC','Hepatocyte_Tumor')
n <- load_cohort(healthy_file,'Healthy','Hepatocyte')
umap_plot <- function(d,title,order,tag) {
 d$group <- factor(d$group,levels=order)
 if(anyNA(d$group)) stop('Unexpected UMAP group')
 xr <- range(d$x); yr <- range(d$y); dx <- diff(xr); dy <- diff(yr)
 if(dx<=0 || dy<=0) stop('Degenerate UMAP coordinates')
 x0 <- xr[1]; y0 <- yr[1]; xl <- .20*dx; yl <- .20*dy
 ggplot(d,aes(x,y,colour=group))+geom_point(size=.42,stroke=0)+
 scale_colour_manual(values=pal,breaks=order,labels=unname(labels[order]),name=NULL)+
 annotate('segment',x=x0,xend=x0+xl,y=y0,yend=y0,colour='black',linewidth=.4,arrow=grid::arrow(length=grid::unit(1.3,'mm')))+
 annotate('segment',x=x0,xend=x0,y=y0,yend=y0+yl,colour='black',linewidth=.4,arrow=grid::arrow(length=grid::unit(1.3,'mm')))+
 annotate('text',x=x0+xl/2,y=y0-.055*dy,label='UMAP 1',size=3)+
 annotate('text',x=x0-.055*dx,y=y0+yl/2,label='UMAP 2',angle=90,size=3)+
 coord_equal(clip='off')+scale_x_continuous(expand=expansion(mult=.10))+scale_y_continuous(expand=expansion(mult=.10))+
 guides(colour=guide_legend(override.aes=list(size=3.5,alpha=1)))+
 theme_void(base_size=10)+theme(plot.title=element_text(hjust=.5,size=11,colour='black'),legend.text=element_text(size=9),legend.key.height=grid::unit(3.4,'mm'),legend.spacing.y=grid::unit(0,'mm'),plot.tag=element_text(face='bold',size=13),plot.margin=margin(8,5,8,8))+labs(title=title,tag=tag)
}
order_h <- setdiff(names(pal),'Hepatocyte'); order_n <- setdiff(names(pal),'Hepatocyte_Tumor')
pA <- umap_plot(h$umap,'Broad cell-state annotation- HCC scRNA-seq',order_h,'A')
pB <- umap_plot(n$umap,'Broad cell-state annotation- Healthy scRNA-seq',order_n,'B')
d <- rbind(n$summary,h$summary); d$cohort <- factor(d$cohort,levels=c('Healthy','HCC'))
print(d,row.names=FALSE)
box_panel <- function(metric,title,ylab,tag) {
 z <- d; z$value <- z[[metric]]
 p <- suppressWarnings(wilcox.test(value~cohort,data=z,exact=FALSE)$p.value)
 message(tag,': Wilcoxon P = ',format.pval(p,digits=6))
 yy <- range(z$value); span <- max(diff(yy),.05)
 bottom <- if(metric=='pct') 0 else yy[1]-.05*span
 top <- if(metric=='pct') 100 else yy[2]
 bar_y <- top+.04*span
 ggplot(z,aes(cohort,value,fill=cohort))+geom_boxplot(width=.45,colour='#555555',linewidth=.4,outlier.shape=NA)+
 geom_point(position=position_jitter(width=.075,height=0,seed=123),size=1.8,colour='#080606')+
 annotate('segment',x=1.1,xend=1.9,y=bar_y,yend=bar_y,linewidth=.35,colour='#555555')+
 annotate('text',x=1.5,y=bar_y+.055*span,label=paste0('P = ',format.pval(p,digits=3)),size=3.7)+
 scale_fill_manual(values=cohort_pal,guide='none')+
 scale_y_continuous(breaks=if(metric=='pct') seq(0,100,20) else waiver(),expand=expansion(mult=c(0,.02)))+
 coord_cartesian(ylim=c(bottom,bar_y+.13*span),clip='off')+
 theme_classic(base_size=11)+theme(axis.text=element_text(colour='black'),axis.title=element_text(colour='black'),plot.title=element_text(hjust=.5,size=11),plot.tag=element_text(face='bold',size=13),plot.margin=margin(8,12,8,12))+labs(title=title,x=NULL,y=ylab,tag=tag)
}
pC <- box_panel('pct','CCT3-positive hepatocyte-lineage cells','CCT3-positive cells (%)','C')
# The PDF says patient-level; use that wording only with a verified patient unit.
pD <- box_panel('expr',if(unit_col=='sample_id') 'CCT3 sample-level pseudobulk expression' else 'CCT3 patient-level pseudobulk expression','Log-normalized\npseudobulk expression','D')
fig <- (pA|pB)/(pC|pD)+plot_layout(heights=c(1.15,1))
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
ggsave(file.path(out_dir,'SupplementaryFigureS6.pdf'),fig,width=12,height=8,units='in',device=if(capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf,bg='white')
message('Saved SupplementaryFigureS6.pdf; analysis unit: ',unit_col)
