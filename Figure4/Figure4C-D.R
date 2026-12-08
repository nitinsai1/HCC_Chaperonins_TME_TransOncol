#!/usr/bin/env Rscript
# Reproduce sample-level CCT3/cell-fraction associations from saved annotated objects.
# Run from the original scRNA-seq analysis directory. No NicheNet rerun.
# Override HCC_RDS, HEALTHY_RDS and OUTPUT_DIR as needed.
needed <- c("Seurat", "SeuratObject", "ggplot2", "patchwork")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop("Install packages: ", paste(missing, collapse=", "))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
hcc_file <- Sys.getenv("HCC_RDS", "HCC_CCT3_NicheNet_empirical_significance_final_object.rds")
healthy_file <- Sys.getenv("HEALTHY_RDS", "Healthy_liver_CCT3_NicheNet_control_final_object.rds")
out_dir <- Sys.getenv("OUTPUT_DIR", ".")
# Preserve original sample identifiers and annotations; no new filtering or normalization.
load_cohort <- function(path, sender) {
  if(!file.exists(path)) stop("Missing input: ", path, ". Set HCC_RDS or HEALTHY_RDS.")
  obj <- readRDS(path)
  if(!inherits(obj,"Seurat")) stop("Expected a Seurat object: ",path)
  md <- obj@meta.data[colnames(obj),,drop=FALSE]
  req <- c("sample_id","cell_type_broad","cell_compartment")
  if(!all(req %in% names(md))) stop("Missing metadata: ",paste(setdiff(req,names(md)),collapse=", "))
  if(anyNA(md[,req]) || any(!nzchar(as.character(md$sample_id)))) stop("Missing sample or cell annotations in ",path)
  mat <- if(utils::packageVersion("SeuratObject") >= "5.0.0") SeuratObject::GetAssayData(obj,assay="RNA",layer="data") else SeuratObject::GetAssayData(obj,assay="RNA",slot="data")
  if(!"CCT3" %in% rownames(mat) || !all(rownames(md) %in% colnames(mat))) stop("Missing CCT3 or normalized RNA cells: ",path)
  md$CCT3 <- as.numeric(mat["CCT3",rownames(md)])
  if(any(!is.finite(md$CCT3))) stop("Nonfinite CCT3 values: ",path)
  hep <- md[md$cell_type_broad == sender,,drop=FALSE]
  if(nrow(hep)<20) stop("Fewer than 20 sender cells: ",path)
  means <- tapply(hep$CCT3,as.character(hep$sample_id),mean)
  message(sender,": ",nrow(md)," cells; ",length(means)," samples with sender cells")
  list(md=md,means=means,sender=sender)
}
correlations <- function(cohort, column) {
  md <- cohort$md
  # Denominator = all retained cells per sample, including any Other cells.
  counts <- table(as.character(md$sample_id),as.character(md[[column]]))
  fractions <- prop.table(counts,1)
  samples <- names(cohort$means)
  fractions <- fractions[samples,,drop=FALSE]
  ans <- do.call(rbind,lapply(colnames(fractions),function(g) {
    x <- as.numeric(cohort$means); y <- as.numeric(fractions[,g]); ok <- is.finite(x)&is.finite(y)
    x <- x[ok]; y <- y[ok]
    ct <- if(length(x)>=4 && length(unique(x))>=2 && length(unique(y))>=2) suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)) else NULL
    data.frame(group=g,n_samples=length(x),rho=if(is.null(ct)) NA_real_ else unname(ct$estimate),p_value=if(is.null(ct)) NA_real_ else ct$p.value)
  }))
  ans$FDR <- p.adjust(ans$p_value,method="BH")
  print(ans)
  ans
}
hcc <- load_cohort(hcc_file,"Hepatocyte_Tumor")
healthy <- load_cohort(healthy_file,"Hepatocyte")
base_theme <- theme_classic(base_size=11)+theme(text=element_text(colour="black"),axis.text=element_text(colour="black"),plot.title=element_text(hjust=.5,size=11),plot.subtitle=element_text(hjust=.5,size=10),legend.title=element_text(size=8),legend.text=element_text(size=8),plot.tag=element_text(face="bold",size=13))
prepare <- function(d, groups) {
  if(!all(groups %in% d$group)) stop("Missing reference categories: ",paste(setdiff(groups,d$group),collapse=", "))
  d <- d[match(groups,d$group),,drop=FALSE]
  if(any(!is.finite(d$rho))) stop("Undefined correlation for: ",paste(d$group[!is.finite(d$rho)],collapse=", "))
  d$group <- factor(d$group,levels=d$group[order(d$rho)])
  d
}
export <- function(a,b,filename,height) {
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  ggsave(file.path(out_dir,filename),a|b,width=12,height=height,units="in",device=if(capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf,bg="white")
}
# Panels C/D: extend the same sample-level fraction calculation to cell_type_broad.
# The subtype plotting block is reconstructed from the supplied reference PDF.
subtype_plot <- function(cohort,tag,subtitle,palette) {
  states <- c(cohort$sender,"T_NK","CD8_T","CD4_T","Treg","Exhausted_T","B_Plasma","Myeloid","Macrophage_Mono","Dendritic","Endothelial","Fibroblast")
  d <- prepare(correlations(cohort,"cell_type_broad"),states)
  map <- unique(cohort$md[,c("cell_type_broad","cell_compartment")])
  if(anyDuplicated(map$cell_type_broad)) stop("Nonunique subtype-to-compartment mapping")
  d$compartment <- map$cell_compartment[match(as.character(d$group),map$cell_type_broad)]
  if(anyNA(d$compartment)||!all(d$compartment %in% names(palette))) stop("Unexpected compartment mapping")
  ggplot(d,aes(group,rho,fill=compartment))+geom_col(colour="black",linewidth=.3,width=.75)+geom_hline(yintercept=0,linewidth=.35)+coord_flip()+scale_fill_manual(values=palette,name="Compartment")+base_theme+labs(title="Subtype-level validation:\nhepatocyte CCT3 vs TME cell-state fractions",subtitle=subtitle,x="Single-cell subtype/state",y="Spearman rho",tag=tag)
}
pC <- subtype_plot(hcc,"C","Spearman correlation across HCC samples",c(B_Plasma="#EFA6A6",Hepatocyte_Tumor="#E41A1C",Myeloid_DC="#D88B3D",Stromal="#42B5D9",T_NK="#91CFC1"))
pD <- subtype_plot(healthy,"D","Spearman correlation across healthy liver samples",c(B_Plasma="#EFA6A6",Hepatocyte="#F4E83E",Myeloid_DC="#00866C",Stromal="#F5BC61",T_NK="#9FA83B"))
export(pC,pD,"Figure4C-D.pdf",4.4)
