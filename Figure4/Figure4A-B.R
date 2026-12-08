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
# Panels A/B: section 11 of the original scripts. Reference PDF omits P labels.
comp_plot <- function(cohort,tag,title,palette) {
  d <- prepare(correlations(cohort,"cell_compartment"),c(cohort$sender,"T_NK","Myeloid_DC","B_Plasma","Stromal"))
  ggplot(d,aes(group,rho,fill=rho))+geom_col(colour="black",linewidth=.3,width=.65)+geom_hline(yintercept=0,linewidth=.35)+coord_flip()+scale_fill_gradientn(colours=palette,name="Spearman rho")+base_theme+labs(title=title,x="Cell compartment",y="Spearman rho",tag=tag)
}
pA <- comp_plot(hcc,"A","HCC sample-level correlation:\nhepatocyte/tumor CCT3 vs TME fractions",c("#3F007D","#6A51A3","#9E9AC8","#F7F7F7","#FDD0A2","#F16913","#7F2704"))
pB <- comp_plot(healthy,"B","Healthy sample-level correlation:\nhepatocyte CCT3 vs liver compartment fractions",c("#2166AC","#67A9CF","#D1E5F0","#F7F7F7","#FDDBC7","#EF8A62","#B2182B"))
export(pA,pB,"Figure4A-B.pdf",3.6)
