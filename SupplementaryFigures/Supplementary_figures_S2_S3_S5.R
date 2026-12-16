#!/usr/bin/env Rscript
# Final supplementary figures and tables for Figure 3 reviewer sensitivity analysis.
# Export only three editable SVG figures (F3_1, F3_2, F3_4) and two TSV tables (F3_3, F3_4).
# Panel A heatmap remains embedded as vector graphics in F3_1.
# QC and software versions are printed to the console; redirect stdout/stderr to retain a log.
# Usage from repository root:
# Rscript scripts/06_Figure3_All_Chaperonins_Adjusted.R Data Results/Figure3_Minimal_Supplement
# Input: VSTTransformeddata_HCC_vs_adjacent.txt (genes x samples),
# modules.txt (Gene, Module), KME.txt (Gene, Module, kME).
# Install xCell from its original repository; install other packages from CRAN.
# Use the original xCell version and input matrix for numerical reproduction.
# Optional: tumor_covariates.tsv with Sample, Purity, PatientID, Age, Sex, Stage, Grade, Etiology, Cirrhosis, Batch.

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1L) args[1] else "Data"
out_dir <- if (length(args) >= 2L) args[2] else "Supplement"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out_dir))) warning("Output directory is not empty; existing files are not deleted. Use a fresh directory for final submission.")

suppressPackageStartupMessages({
  library(xCell)
  library(Hmisc)
  library(ggplot2)
  library(pheatmap)
  library(svglite)
  library(patchwork)
})

read_input <- function(file, ...) {
  path <- file.path(data_dir, file)
  if (!file.exists(path)) stop("Missing required input: ", path)
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, ...)
}
expr_mat <- as.matrix(read_input("VSTTransformeddata_HCC_vs_adjacent.txt", row.names = 1))
modules_df <- read_input("modules.txt")
KME_df <- read_input("KME.txt")
stopifnot(is.numeric(expr_mat), all(is.finite(expr_mat)),
          !anyDuplicated(rownames(expr_mat)), !anyDuplicated(colnames(expr_mat)),
          all(c("Gene", "Module") %in% names(modules_df)),
          all(c("Gene", "Module", "kME") %in% names(KME_df)))
genes <- c("CCT3", "CCT4", "CCT5", "CCT6A", "CCT7")
if (!all(genes %in% intersect(modules_df$Gene, rownames(expr_mat))))
  stop("One or more Figure 3 chaperonin genes are absent.")
# Retain the five exact gene symbols displayed in the reference figure.
cell_types <- c("aDC", "CD4+ Tcm", "CD8+ Tcm", "CD8+ Tem", "cDC",
                "Chondrocytes", "CMP", "DC", "Endothelial cells", "Eosinophils",
                "Epithelial cells", "Fibroblasts", "GMP", "Adipocytes", "HSC",
                "iDC", "ly Endothelial cells", "Macrophages", "Macrophages M1",
                "Macrophages M2", "Memory B-cells", "MEP", "Monocytes", "MSC",
                "Myocytes", "naive B-cells", "Neutrophils", "Pericytes",
                "Plasma cells", "Th2 cells", "Tregs")
# Score the pooled cohort first to preserve the original xCell scoring context.
xcell_scores <- t(xCellAnalysis(expr_mat))
stopifnot(setequal(rownames(xcell_scores), colnames(expr_mat)))
xcell_scores <- xcell_scores[colnames(expr_mat), , drop = FALSE]
all_expr <- expr_mat
all_xcell <- xcell_scores
tumor_samples <- colnames(expr_mat)[grepl("HCC", colnames(expr_mat), fixed = TRUE)]
if (length(tumor_samples) < 10L) stop("Fewer than 10 HCC columns; verify headers.")
expr_mat <- expr_mat[, tumor_samples, drop=FALSE]
xcell_scores <- xcell_scores[tumor_samples, , drop=FALSE]
message("Tumor samples: ", length(tumor_samples), "; excluded: ", ncol(all_expr)-length(tumor_samples))
# Audit exact duplicate expression profiles. Do not silently drop samples.
profile_group <- match(seq_len(ncol(expr_mat)), seq_len(ncol(expr_mat)))
for (i in seq_len(ncol(expr_mat))) {
  if (i > 1L) for (j in seq_len(i-1L)) {
    if (identical(unname(expr_mat[,i]), unname(expr_mat[,j]))) {profile_group[i] <- profile_group[j]; break}
  }
}
duplicate_profile <- duplicated(profile_group) | duplicated(profile_group, fromLast=TRUE)
if(any(duplicate_profile)) warning("Exact duplicate tumor expression profiles detected; verify provenance before inference.")


missing_cells <- setdiff(cell_types, colnames(xcell_scores))
if (length(missing_cells)) stop("Missing required xCell categories: ", paste(missing_cells, collapse=", "))
cell_types <- intersect(cell_types, colnames(xcell_scores))
if (length(cell_types) < 2L) stop("Insufficient xCell categories.")

# Original script: Spearman correlations and global BH-FDR over gene-cell pairs.
rc <- Hmisc::rcorr(t(expr_mat[genes, , drop = FALSE]),
                  xcell_scores[, cell_types, drop = FALSE], type = "spearman")
rho_mat <- rc$r[genes, cell_types, drop = FALSE]
p_mat <- rc$P[genes, cell_types, drop = FALSE]
p_adj_mat <- matrix(p.adjust(as.vector(p_mat), method = "BH"),
                    nrow = length(genes), dimnames = dimnames(rho_mat))
stars <- function(p) {
  z <- rep("", length(p))
  z[which(p < 0.05)] <- "*"
  z[which(p < 0.01)] <- "**"
  z[which(p < 0.001)] <- "***"
  z
}
star_mat <- matrix(stars(p_adj_mat), nrow = length(genes), dimnames = dimnames(rho_mat))

font_family <- "Arial" # change only if Arial is unavailable on your system
pal <- c(Adaptive = "#D73027", Innate = "#4575B4", Stromal = "#66A61E")
theme_pub <- theme_bw(base_family = font_family, base_size = 10) +
  theme(panel.border = element_blank(), panel.grid = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.6),
        axis.text = element_text(colour = "black", size = 10),
        axis.title = element_text(colour = "black", size = 10),
        plot.title = element_text(size = 11), plot.subtitle = element_text(size = 9))

# A. Heatmap: unmasked correlations, FDR stars, module and kME annotations.
# Reference PDF displays genes in the fixed order above, with column dendrogram only.
idx <- match(genes, KME_df$Gene)
if (anyNA(idx) || anyDuplicated(KME_df$Gene[KME_df$Gene %in% genes]))
  stop("KME.txt must contain one annotation per Figure 3 gene.")
annotation <- KME_df[idx, c("Module", "kME"), drop = FALSE]
rownames(annotation) <- genes
annotation$Module <- as.character(annotation$Module)
annotation$kME <- as.numeric(annotation$kME)
stopifnot(all(is.finite(annotation$kME)), !anyNA(annotation$Module))
module_colors <- c(M19 = "#51C2BB", M3 = "#B52B25")
if (!all(annotation$Module %in% names(module_colors))) stop("Unexpected Figure 3 module label.")
rho_cluster <- rho_mat
rho_cluster[is.na(rho_cluster)] <- 0
col_dist <- as.dist(1 - cor(rho_cluster, use = "pairwise.complete.obs"))
col_clust <- if (all(is.finite(col_dist))) hclust(col_dist, method = "complete") else FALSE
# As in the supplied figure, use an asymmetric observed range with white at zero.
lo <- min(rho_mat, na.rm = TRUE); hi <- max(rho_mat, na.rm = TRUE)
lo <- min(lo, -0.001); hi <- max(hi, 0.001)
heat_breaks <- c(seq(lo, 0, length.out = 51), seq(0, hi, length.out = 51)[-1])
heat_colors <- c(colorRampPalette(c("#333B99", "white"))(50),
                 colorRampPalette(c("white", "#E31A1C"))(50))
pA <- pheatmap(rho_mat, cluster_rows = FALSE, cluster_cols = col_clust,
               color = heat_colors, breaks = heat_breaks,
               annotation_row = annotation,
               annotation_colors = list(Module = module_colors,
                 kME = colorRampPalette(c("lightyellow", "orange", "red"))(100)),
               display_numbers = star_mat, number_color = "black", na_col = "grey90",
               border_color = "grey75", fontsize_row = 10, fontsize_col = 9,
               fontsize_number = 7, angle_col = "90", treeheight_col = 28,
               main = "Chaperonin-immune correlations (Spearman, FDR < 0.05)", silent = TRUE)

# B. Reconstructed from the reference PDF: count negative global-BH-significant pairs.
rank_df <- data.frame(Gene = genes, Count = rowSums(rho_mat < 0 & p_adj_mat < 0.05, na.rm = TRUE))
# Verify that the heatmap significance symbols and ranking use identical tests.
heatmap_negative_counts <- rowSums(rho_mat < 0 & star_mat != "", na.rm = TRUE)
stopifnot(all(rank_df$Count == heatmap_negative_counts[rank_df$Gene]))
print(rank_df, row.names = FALSE)
cct3_sig <- which(rho_mat["CCT3", ] < 0 & p_adj_mat["CCT3", ] < 0.05)
message("CCT3 significant negative signatures (global BH): ",
        paste(colnames(rho_mat)[cct3_sig], collapse = ", "))
rank_df$Gene <- factor(rank_df$Gene, levels = rank_df$Gene[order(rank_df$Count)])
pB <- ggplot(rank_df, aes(Count, Gene)) +
  geom_segment(aes(x = 0, xend = Count, yend = Gene), linewidth = 0.45, colour = "grey35") +
  geom_point(aes(colour = Gene == "CCT3"), size = 2.5) +
  scale_colour_manual(values = c(`TRUE` = "#E9B525", `FALSE` = "#5C7B93"), guide = "none") +
  geom_text(aes(label = Count), nudge_x = 0.15, hjust = 0, size = 3,
            show.legend = FALSE) +
  scale_x_continuous(breaks = seq(0, max(rank_df$Count), by = 1),
                     expand = expansion(add = c(0, 0.65))) +
  labs(title = "Chaperonins ranked by significant negative\nTME correlations",
       subtitle = "Spearman correlation with global BH-FDR < 0.05",
       x = "Number of significant negative correlations", y = NULL) +
  theme_pub + theme(axis.text.y = element_text(face = "italic"))

# C-E. Compartment scores: arithmetic mean of the original xCell category scores.
# Innate progenitors CMP/GMP/MEP are excluded here, as in the original scatter block.
adaptive_cells <- c("CD4+ Tcm", "CD8+ Tcm", "CD8+ Tem", "Memory B-cells",
                    "naive B-cells", "Plasma cells", "Th2 cells", "Tregs")
innate_cells <- c("aDC", "cDC", "DC", "iDC", "Macrophages", "Macrophages M1",
                  "Macrophages M2", "Monocytes", "Neutrophils", "Eosinophils")
stromal_cells <- c("Fibroblasts", "Endothelial cells", "ly Endothelial cells",
                   "Pericytes", "MSC", "HSC", "Adipocytes", "Epithelial cells")
compartment_score <- function(cells) {
  present <- intersect(cells, colnames(xcell_scores))
  if (!length(present)) stop("No matching cells for compartment score.")
  if (length(present) != length(cells)) warning("Compartment categories missing: ", paste(setdiff(cells, present), collapse = ", "))
  rowMeans(xcell_scores[, present, drop = FALSE], na.rm = TRUE)
}
scatter_panel <- function(cells, title, ylab, color) {
  score <- compartment_score(cells)
  df <- data.frame(CCT3 = as.numeric(expr_mat["CCT3", names(score)]), Score = as.numeric(score))
  df <- df[is.finite(df$CCT3) & is.finite(df$Score), , drop = FALSE]
  ct <- cor.test(df$CCT3, df$Score, method = "spearman", exact = FALSE)
  # Retain exact computed P in memory; do not artificially set it to zero.
  label <- paste0("Spearman \u03c1 = ", round(unname(ct$estimate), 3),
                  "\nP = ", formatC(ct$p.value, format = "e", digits = 2))
  ggplot(df, aes(CCT3, Score)) +
    geom_point(alpha = 0.6, size = 1.5, colour = "black") +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                colour = color, fill = "grey75", linewidth = 0.8) +
    annotate("text", x = Inf, y = Inf, label = label, hjust = 1.05, vjust = 1.15, size = 3.4, family = font_family) +
    labs(title = title, x = "CCT3 expression", y = ylab) + theme_pub
}
pC <- scatter_panel(innate_cells, "CCT3 vs Innate immune score", "Innate immune score", pal["Innate"])
pD <- scatter_panel(adaptive_cells, "CCT3 vs Adaptive immune score", "Adaptive immune score", pal["Adaptive"])
pE <- scatter_panel(stromal_cells, "CCT3 vs Stromal Score", "Stromal score", pal["Stromal"])

# F. Use the same global BH adjustment as panels A/B.
# Retain within-CCT3 BH values separately for diagnostics. The original classification
# assigns CMP/GMP/MEP to innate here, but not for the innate score in C.
# For reviewer transparency, show both positive and negative significant associations.
fdr_cct3 <- p.adjust(p_mat["CCT3", ], method = "BH")
df_F <- data.frame(Cell = cell_types, rho = as.numeric(rho_mat["CCT3", ]), FDR = as.numeric(p_adj_mat["CCT3", ]))
df_F$Category <- NA_character_
df_F$Category[df_F$Cell %in% adaptive_cells] <- "Adaptive"
df_F$Category[df_F$Cell %in% c(innate_cells, "CMP", "GMP", "MEP")] <- "Innate"
df_F$Category[df_F$Cell %in% stromal_cells] <- "Stromal"
df_F <- subset(df_F, is.finite(rho) & is.finite(FDR) & FDR < 0.05)
stopifnot(sum(df_F$rho < 0) == rank_df$Count[rank_df$Gene == "CCT3"])

df_F$Category[is.na(df_F$Category)] <- "Other"
df_F$Category <- factor(df_F$Category, levels = c(names(pal), "Other"))
df_F$Significance <- stars(df_F$FDR)
pF <- if (!nrow(df_F)) ggplot() + annotate("text", x=0, y=0, label="No significant associations") + theme_void() else ggplot(df_F, aes(reorder(Cell, rho), rho, fill = Category)) +
  geom_col(width = 0.7, colour = "grey25", linewidth = 0.3) +
  geom_hline(yintercept = 0, linewidth = 0.35) +
  geom_text(aes(label = Significance), hjust = ifelse(df_F$rho < 0, 1.15, -0.15), size = 2.7) +
  coord_flip(clip = "off") + scale_fill_manual(values = c(pal, Other = "grey70")) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  labs(title = "CCT3–TME compartment coupling", subtitle = "Spearman correlation (global BH-FDR < 0.05)",
       x = "Cell type", y = "Spearman \u03c1", fill = "Compartment") + theme_pub +
  theme(legend.position = "right",
        legend.background = element_blank(), legend.key.size = grid::unit(0.3, "cm"),
        legend.text = element_text(size = 8), legend.title = element_text(size = 9))

# Assemble the six panels in the reference layout; F occupies the left column.
combined <- (wrap_elements(full = pA$gtable) / (pB | pC) / (pD | pE) / (pF | plot_spacer())) +
  plot_layout(heights = c(1.15, 1, 1, 1.35)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(out_dir, "Supplementary_Figure_F3_1_Tumor_only.svg"), combined, width=13, height=17, device=svglite::svglite)
message("Figure 3A-F generated in: ", out_dir)
# Print software versions without generating unrelated output files.


# ---- Covariate-adjusted sensitivity analyses ----
# Purity must be supplied independently if possible; no fabricated purity values.
# Proliferation: ssGSEA of Hallmark E2F and G2M, excluding the five CCT genes.
# Tumor-only xCell rerun is required for the final robustness table.
write_tsv <- function(x, name) write.table(x, file.path(out_dir,name), sep="\t", row.names=FALSE, quote=FALSE, na="NA")
raw_pairs <- expand.grid(Gene=genes, Cell=cell_types, stringsAsFactors=FALSE)
raw_pairs$rho <- as.vector(rho_mat)
raw_pairs$P <- as.vector(p_mat)
raw_pairs$FDR_global <- as.vector(p_adj_mat)
raw_pairs$FDR_within_CCT3 <- NA_real_
raw_pairs$FDR_within_CCT3[raw_pairs$Gene=="CCT3"] <- fdr_cct3

if (!requireNamespace("GSVA", quietly=TRUE) || !requireNamespace("msigdbr", quietly=TRUE)) stop("Install GSVA and msigdbr to run proliferation sensitivity analyses.")
# Optional frozen gene-set file for reproducibility: Pathway, Gene (tab separated).
sigfile <- file.path(data_dir,"Proliferation_gene_sets.tsv")
pathways <- c("HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT")
if (file.exists(sigfile)) {
  sig <- read.delim(sigfile, stringsAsFactors=FALSE)
  stopifnot(all(c("Pathway","Gene") %in% names(sig)))
} else {
  ms <- if ("collection" %in% names(formals(msigdbr::msigdbr))) msigdbr::msigdbr(species="Homo sapiens", collection="H") else msigdbr::msigdbr(species="Homo sapiens", category="H")
  sig <- data.frame(Pathway=ms$gs_name, Gene=ms$gene_symbol)
  msigdb_version <- if ("db_version" %in% names(ms)) paste(unique(ms$db_version),collapse=";") else "Unknown"
}
sig <- unique(subset(sig, Pathway %in% pathways & Gene %in% rownames(expr_mat) & !Gene %in% genes))
sets <- split(sig$Gene,sig$Pathway)
stopifnot(all(pathways %in% names(sets)), all(lengths(sets)>=10))
ss <- if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
  GSVA::gsva(GSVA::ssgseaParam(expr_mat, sets, normalize=TRUE))
} else GSVA::gsva(expr_mat, sets, method="ssgsea", ssgsea.norm=TRUE)
ss <- ss[pathways,tumor_samples,drop=FALSE]
stopifnot(all(is.finite(ss)), all(apply(ss,1,sd)>0))
prolif <- rowMeans(scale(t(ss)))
meta <- data.frame(Sample=tumor_samples, CCT3=as.numeric(expr_mat["CCT3",]), Proliferation=as.numeric(prolif[tumor_samples]), stringsAsFactors=FALSE)
# ESTIMATE uses the RNA-seq relative score, not Affymetrix absolute purity calibration.
if (!requireNamespace("tidyestimate", quietly=TRUE)) stop("Install tidyestimate from CRAN.")
filtered <- tidyestimate::filter_common_genes(as.data.frame(expr_mat, check.names=FALSE),
  id="hgnc_symbol", tidy=FALSE, tell_missing=TRUE, find_alias=TRUE)
est <- tidyestimate::estimate_score(filtered, is_affymetrix=FALSE)
stopifnot(all(c("sample","stromal","immune","estimate") %in% names(est)),
          !anyDuplicated(est$sample), setequal(as.character(est$sample), tumor_samples))
est <- est[match(tumor_samples, est$sample),,drop=FALSE]
stopifnot(all(is.finite(est$estimate)), sd(est$estimate)>0)
meta$ESTIMATE_Immune <- est$immune
meta$ESTIMATE_Stromal <- est$stromal
meta$ESTIMATEScore <- est$estimate
meta$PurityProxy <- -est$estimate
meta$PurityProxy_Z <- as.numeric(scale(meta$PurityProxy))
meta$E2F <- as.numeric(ss[1,]); meta$G2M <- as.numeric(ss[2,])
covfile <- file.path(data_dir,"tumor_covariates.tsv")
clinical <- character()
if (file.exists(covfile)) {
  cov <- read.delim(covfile, check.names=FALSE, stringsAsFactors=FALSE, na.strings=c("NA","","Unknown","unknown","Not reported"))
  stopifnot("Sample" %in% names(cov), !anyNA(cov$Sample), !anyDuplicated(cov$Sample))
  if (!any(meta$Sample %in% cov$Sample)) stop("Metadata supplied but no sample IDs match.")
  if ("PatientID" %in% names(cov)) cov$PatientID <- as.character(cov$PatientID)
  allowed <- intersect(c("Purity","PatientID","Age","Sex","Stage","Grade","Etiology","Cirrhosis","Batch"),names(cov))
  for (v in allowed) meta[[v]] <- cov[[v]][match(meta$Sample,cov$Sample)]
  if ("Purity" %in% names(meta)) {
    stopifnot(is.numeric(meta$Purity), all(is.na(meta$Purity) | (meta$Purity>=0 & meta$Purity<=1)))
  }
  if ("Age" %in% names(meta)) stopifnot(is.numeric(meta$Age))
  clinical <- intersect(c("Age","Sex","Stage","Grade","Etiology","Cirrhosis","Batch"),names(meta))
  for (v in setdiff(clinical,"Age")) meta[[v]] <- factor(meta[[v]])
  clinical <- clinical[vapply(meta[clinical],function(x) length(unique(na.omit(x)))>1,logical(1))]
  message("Clinical covariates modeled: ",paste(clinical,collapse=", "))
} else message("No tumor_covariates.tsv: independent purity and clinical models unavailable; ESTIMATE and proliferation models will run.")
if (!"Purity" %in% names(meta)) meta$Purity <- NA_real_
if (!"PatientID" %in% names(meta)) meta$PatientID <- NA_character_
# No assumption that one specimen equals one unique patient.

outcomes <- cbind(Innate=compartment_score(innate_cells), Adaptive=compartment_score(adaptive_cells), Stromal=compartment_score(stromal_cells), xcell_scores[,cell_types,drop=FALSE])
pooled_outcomes <- cbind(Innate=rowMeans(all_xcell[,intersect(innate_cells,colnames(all_xcell)),drop=FALSE]),
  Adaptive=rowMeans(all_xcell[,intersect(adaptive_cells,colnames(all_xcell)),drop=FALSE]),
  Stromal=rowMeans(all_xcell[,intersect(stromal_cells,colnames(all_xcell)),drop=FALSE]))
compare <- data.frame(Outcome=colnames(pooled_outcomes), Pooled_N=ncol(all_expr), Tumor_N=ncol(expr_mat),
 Pooled_rho=apply(pooled_outcomes,2,function(y) cor(all_expr["CCT3",],y,method="spearman")),
 Tumor_rho=apply(outcomes[,1:3,drop=FALSE],2,function(y) cor(meta$CCT3,y,method="spearman")))
# Rank residual correlation (partial Spearman-style coefficient); continuous covariates ranked,
# categorical covariates dummy-coded. HC3 robust regression inference or patient-clustered inference.
if (!requireNamespace("sandwich", quietly=TRUE)) stop("Install sandwich for robust inference.")
models <- list(Unadjusted=character(), Proliferation="Proliferation",
  ESTIMATE_proxy="PurityProxy", ESTIMATE_Proliferation=c("PurityProxy","Proliferation"),
  Independent_purity="Purity", Independent_purity_Proliferation=c("Purity","Proliferation"))
if (length(clinical)) {
  models$Clinical <- clinical
  models$Clinical_Proliferation <- c("Proliferation",clinical)
  models$ESTIMATE_Proliferation_Clinical <- c("PurityProxy","Proliferation",clinical)
  models$Independent_purity_Proliferation_Clinical <- c("Purity","Proliferation",clinical)
}
rank_z <- function(x) as.numeric(scale(rank(x,ties.method="average")))
fit_one <- function(y, covars, outcome, model, gene="CCT3") {
  d <- meta[,c("PatientID",covars),drop=FALSE]; d$CCT3 <- as.numeric(expr_mat[gene, meta$Sample]); d$Y <- y
  keep <- complete.cases(d[,c("CCT3","Y",covars),drop=FALSE]); d <- droplevels(d[keep,,drop=FALSE])
  n <- nrow(d); ids <- d$PatientID; known <- all(!is.na(ids) & nzchar(ids))
  ans <- data.frame(Gene=gene, Outcome=outcome, Model=model, Covariates=paste(covars,collapse=";"), N=n, Patients=if(known) length(unique(ids)) else NA_integer_, Partial_rho=NA_real_, Same_sample_rho=NA_real_, Beta=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_, Inference=NA_character_, Status="Not estimable")
  if(n<10 || length(unique(d$CCT3))<2 || length(unique(d$Y))<2) return(ans)
  ans$Same_sample_rho <- cor(d$CCT3,d$Y,method="spearman")
  if(any(vapply(d[covars],function(x) length(unique(x))<2,logical(1)))) {ans$Status <- "Constant covariate"; return(ans)}
  d$X <- rank_z(d$CCT3); d$Y <- rank_z(d$Y)
  for(v in covars) if(is.numeric(d[[v]])) d[[v]] <- rank_z(d[[v]])
  f <- reformulate(c("X",covars),response="Y"); fit <- lm(f,d)
  mm <- model.matrix(fit)
  if(fit$rank<ncol(mm) || n<5*ncol(mm)) {ans$Status <- "Rank deficient or fewer than five observations per coefficient"; return(ans)}
  if(length(covars)) {
    rx <- residuals(lm(reformulate(covars,response="X"),d)); ry <- residuals(lm(reformulate(covars,response="Y"),d))
    ans$Partial_rho <- cor(rx,ry)
  } else ans$Partial_rho <- ans$Same_sample_rho
  clustered <- known && anyDuplicated(ids)>0
  if(clustered && length(unique(ids))<10) {ans$Status <- "Too few patient clusters"; return(ans)}
  V <- if(clustered) sandwich::vcovCL(fit,cluster=ids,type="HC1") else sandwich::vcovHC(fit,type="HC3")
  df <- if(clustered) length(unique(ids))-1 else df.residual(fit)
  b <- coef(fit)["X"]; se <- sqrt(V["X","X"])
  if(!is.finite(se)||se<=0) return(ans)
  ans$Beta <- b; ans$CI_low <- b-qt(.975,df)*se; ans$CI_high <- b+qt(.975,df)*se
  ans$P <- 2*pt(-abs(b/se),df); ans$Inference <- if(clustered) "Patient-clustered" else if(known) "HC3" else "HC3; patient dependence unknown"
  ans$Status <- "OK"; ans
}
results <- do.call(rbind,lapply(names(models),function(m) do.call(rbind,lapply(colnames(outcomes),function(o) fit_one(outcomes[,o],models[[m]],o,m)))))
results$Family <- ifelse(results$Outcome %in% c("Innate","Adaptive","Stromal"),"Compartment","Cell type")
results$FDR <- ave(results$P,interaction(results$Model,results$Family),FUN=function(x) p.adjust(x,"BH"))
forest <- subset(results, Family=="Compartment" & Status=="OK" & Model %in% c("Unadjusted","Proliferation","ESTIMATE_proxy","ESTIMATE_Proliferation"))
if(nrow(forest)) {
  forest$Model <- factor(forest$Model,levels=rev(names(models)))
  pf <- ggplot(forest,aes(Beta,Model,colour=Outcome)) + geom_vline(xintercept=0,linetype=2) + geom_segment(aes(x=CI_low,xend=CI_high,yend=Model)) + geom_point(size=2) + facet_wrap(~Outcome,ncol=1) + scale_colour_manual(values=pal) + labs(x="Standardized rank regression coefficient (95% CI)",y=NULL,title="Tumor-only CCT3 sensitivity analysis") + theme_pub + theme(legend.position="none")
  ggsave(file.path(out_dir,"Supplementary_Figure_F3_4_CCT3_forest.svg"),pf,width=10,height=max(9,1.1*length(unique(forest$Model))),device=svglite::svglite)
}
# Quantify shared information between ESTIMATE and xCell scores; descriptive only.
proxy_qc <- data.frame(Outcome=colnames(outcomes), rho=vapply(seq_len(ncol(outcomes)),function(i)
  cor(meta$PurityProxy,outcomes[,i],method="spearman",use="pairwise.complete.obs"),numeric(1)))

# All five chaperonins, same regression method and FDR family in every model.
# Global BH: all 155 cell pairs (and separately 15 compartment pairs).
all_gene_models <- function(oo, model_list=models) {
  z <- do.call(rbind,lapply(names(model_list),function(m)
    do.call(rbind,lapply(genes,function(g)
      do.call(rbind,lapply(colnames(oo),function(o)
        fit_one(oo[,o],model_list[[m]],o,m,g)))))))
  z$Family <- ifelse(z$Outcome %in% c("Innate","Adaptive","Stromal"),"Compartment","Cell type")
  z$FDR_global <- ave(z$P,interaction(z$Model,z$Family),FUN=function(x) p.adjust(x,"BH",n=length(x)))
  z$FDR_within_gene <- ave(z$P,interaction(z$Gene,z$Model,z$Family),FUN=function(x) p.adjust(x,"BH",n=length(x)))
  z
}
primary_models <- c("Unadjusted","Proliferation","ESTIMATE_proxy","ESTIMATE_Proliferation")
# Rank counts are NA when no tests are estimable, rather than misleading zero.
rank_all <- function(z) {
  zz <- subset(z,Family=="Cell type")
  do.call(rbind,lapply(split(zz,list(zz$Model,zz$Gene),drop=TRUE),function(d){
    ok <- d$Status=="OK" & is.finite(d$FDR_global)
    data.frame(Model=d$Model[1],Gene=d$Gene[1],Planned=nrow(d),Tested=sum(ok),
      Negative=if(any(ok)) sum(ok & d$Beta<0 & d$FDR_global<.05,na.rm=TRUE) else NA_integer_,
      Positive=if(any(ok)) sum(ok & d$Beta>0 & d$FDR_global<.05,na.rm=TRUE) else NA_integer_,
      N_min=if(any(ok)) min(d$N[ok]) else NA_integer_,N_max=if(any(ok)) max(d$N[ok]) else NA_integer_)
  }))
}
export_primary_figures <- function(z) {
  r <- rank_all(z)
  r <- subset(r,Model %in% primary_models)
  r$Model <- factor(r$Model,levels=primary_models)
  r$Gene <- factor(r$Gene,levels=rev(genes))
  # Keep common gene order so ranks can be compared visually; ties are retained.
  pp <- ggplot(r,aes(Negative,Gene,colour=Gene=="CCT3")) +
    geom_segment(aes(x=0,xend=Negative,yend=Gene),colour="grey45") + geom_point(size=2.5) +
    geom_text(aes(label=Negative),nudge_x=.4,show.legend=FALSE) +
    facet_wrap(~Model,ncol=2) + scale_colour_manual(values=c(`TRUE`="#E9B525",`FALSE`="#5C7B93"),guide="none") +
    scale_x_continuous(limits=c(0,max(c(1,r$Negative),na.rm=TRUE)+1)) +
    labs(x="Significant negative associations (global BH-FDR < 0.05)",y=NULL,title="All five chaperonins: covariate sensitivity", subtitle="Standardized rank-regression; robust inference") + theme_pub
  ggsave(file.path(out_dir,"Supplementary_Figure_F3_2_Adjusted_ranking.svg"),pp,width=10,height=6,device=svglite::svglite)
  invisible(z)
}
all_results <- all_gene_models(outcomes)
export_primary_figures(all_results)
analysis_results <- list(Pooled_xCell_tumors = all_results)
msigdb_version <- if (exists("msigdb_version")) msigdb_version else "Frozen input gene-set file; release not encoded"
# Optional clinical models use their complete cases. Refit the unadjusted and
# proliferation/purity models on a shared clinical subset for fair comparisons.
if(length(clinical)) {
  old_meta <- meta
  cc <- complete.cases(meta[,c(clinical,"PurityProxy","Proliferation"),drop=FALSE])
  if(sum(cc)>=10) {
    meta <- meta[cc,,drop=FALSE]
    common_models <- models[c(primary_models,"Clinical","Clinical_Proliferation","ESTIMATE_Proliferation_Clinical")]
    analysis_results$Clinical_common_cases <- all_gene_models(outcomes[cc,,drop=FALSE],common_models)
    meta <- old_meta
  }
}
# Exact duplicate profile sensitivity: one representative per identical profile.
# This is a technical check, not an assertion that duplicate profiles are the same patient.
if(any(duplicate_profile)) {
  keep <- !duplicated(profile_group)
  old_meta <- meta; meta <- meta[keep,,drop=FALSE]
  dup_results <- all_gene_models(outcomes[keep,,drop=FALSE],models[primary_models])
   analysis_results$Unique_expression_profiles <- dup_results
  meta <- old_meta
}

if (TRUE) { # Required internal robustness analysis; same cohort, new xCell scoring context.
  rerun <- t(xCellAnalysis(expr_mat)); rerun <- rerun[tumor_samples,cell_types,drop=FALSE]
  alt_outcomes <- cbind(Innate=rowMeans(rerun[,intersect(innate_cells,colnames(rerun)),drop=FALSE]),
    Adaptive=rowMeans(rerun[,intersect(adaptive_cells,colnames(rerun)),drop=FALSE]),
    Stromal=rowMeans(rerun[,intersect(stromal_cells,colnames(rerun)),drop=FALSE]),rerun)
   analysis_results$Tumor_only_xCell <- all_gene_models(alt_outcomes)
}

# ---- Final supplementary tables (no intermediate plots or redundant exports) ----
# Stable supplementary identifiers; retain numbering in the manuscript.
# Full tables include both directions, non-significant and non-estimable tests.
with_analysis <- function(x, label) data.frame(Analysis=rep(label,nrow(x)), x, check.names=FALSE, stringsAsFactors=FALSE)
combined_results <- do.call(rbind, lapply(names(analysis_results), function(a)
  with_analysis(analysis_results[[a]], a)))
combined_ranks <- do.call(rbind, lapply(names(analysis_results), function(a) {
  r <- rank_all(analysis_results[[a]])
  r$Rank <- ave(r$Negative,r$Model,FUN=function(x) rank(-x,ties.method="min",na.last="keep"))
  with_analysis(r,a)
}))
write_tsv(combined_results,"Supplementary_Table_F3_3_All_models.tsv")
write_tsv(combined_ranks,"Supplementary_Table_F3_4_Rankings.tsv")
qc <- function(section, item, value) data.frame(Section=section, Item=item, Value=as.character(value),stringsAsFactors=FALSE)
quality <- rbind(
  qc("Cohort",c("Total samples","Tumor samples","Adjacent samples","Known unique patients (among linked IDs)","Missing patient IDs","Independent purity available","Relative purity available","Exact duplicate profiles (samples in groups)","Distinct tumor expression profiles"),
     c(ncol(all_expr),nrow(meta),ncol(all_expr)-nrow(meta),length(unique(na.omit(meta$PatientID))),sum(is.na(meta$PatientID)),sum(is.finite(meta$Purity)),sum(is.finite(meta$PurityProxy)),sum(duplicate_profile),length(unique(profile_group)))),
  qc("Availability",names(meta),vapply(meta,function(x)sum(!is.na(x)),integer(1))),
  qc("Clinical fields", "Modeled variables", if(length(clinical)) paste(clinical,collapse=";") else "None"),
  qc("ESTIMATE reference coverage",c("Input genes","Retained reference genes"),c(nrow(expr_mat),nrow(filtered))),
  qc("MSigDB",c("Release",pathways),c(msigdb_version,as.character(lengths(sets)[pathways]))),
  qc("Purity proxy vs xCell (Spearman rho)",proxy_qc$Outcome,proxy_qc$rho),
  qc("Purity proxy vs covariate (Spearman rho)",c("CCT3","Proliferation"),c(cor(meta$CCT3,meta$PurityProxy,method="spearman"),cor(meta$Proliferation,meta$PurityProxy,method="spearman"))))
# Retain the QC diagnostics in the run log, without extra submission files.
print(quality, row.names=FALSE)
print(data.frame(Sample=tumor_samples[duplicate_profile], ProfileGroup=profile_group[duplicate_profile]), row.names=FALSE)
print(sessionInfo())
message("Final supplementary files written to: ", normalizePath(out_dir))
