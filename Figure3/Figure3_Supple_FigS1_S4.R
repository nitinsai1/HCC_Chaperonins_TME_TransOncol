#!/usr/bin/env Rscript
# Figure 3A-F: chaperonin associations with the HCC microenvironment.
# Usage from repository root:
# Rscript scripts/03_Figure3_xCell.R Data Results/Figure3
# Input: VSTTransformeddata_HCC_vs_adjacent.txt (genes x samples),
# modules.txt (Gene, Module), KME.txt (Gene, Module, kME).
# Install xCell from its original repository; install other packages from CRAN.
# Use the original xCell version and input matrix for numerical reproduction.
# The original script uses ALL columns of the VST matrix, not an HCC-only subset.

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1L) args[1] else "Data"
out_dir <- if (length(args) >= 2L) args[2] else "Results/Figure3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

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
# No sample filtering or additional normalization: preserve original analysis.
xcell_scores <- t(xCellAnalysis(expr_mat))
stopifnot(setequal(rownames(xcell_scores), colnames(expr_mat)))
xcell_scores <- xcell_scores[colnames(expr_mat), , drop = FALSE]
missing_cells <- setdiff(cell_types, colnames(xcell_scores))
if (length(missing_cells)) message("Unavailable xCell categories: ", paste(missing_cells, collapse = ", "))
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
save_svg <- function(p, name, width, height) {
  ggsave(file.path(out_dir, name), p, width = width, height = height, device = svglite::svglite)
}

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
if (any(!is.finite(col_dist))) stop("Undefined heatmap column correlation distance.")
col_clust <- hclust(col_dist, method = "complete")
# As in the supplied figure, use an asymmetric observed range with white at zero.
lo <- min(rho_mat, na.rm = TRUE); hi <- max(rho_mat, na.rm = TRUE)
stopifnot(lo < 0, hi > 0)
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
save_svg(pA$gtable, "Figure3A.svg", 13, 4.5)

# B. Reconstructed from the reference PDF: count negative global-BH-significant pairs.
rank_df <- data.frame(Gene = genes, Count = rowSums(rho_mat < 0 & p_adj_mat < 0.05, na.rm = TRUE))
rank_df$Gene <- factor(rank_df$Gene, levels = rank_df$Gene[order(rank_df$Count)])
pB <- ggplot(rank_df, aes(Count, Gene)) +
  geom_segment(aes(x = 0, xend = Count, yend = Gene), linewidth = 0.45, colour = "grey35") +
  geom_point(aes(colour = Gene == "CCT3"), size = 2.5) +
  scale_colour_manual(values = c(`TRUE` = "#E9B525", `FALSE` = "#5C7B93"), guide = "none") +
  scale_x_continuous(breaks = seq(0, max(rank_df$Count) + 1, by = 2), expand = expansion(mult = c(0, 0.06))) +
  labs(title = "CCT3 has the most significant negative\nimmune correlations",
       subtitle = "Spearman correlation with global BH-FDR < 0.05",
       x = "Number of significant negative correlations", y = NULL) +
  theme_pub + theme(axis.text.y = element_text(face = "italic"))
save_svg(pB, "Figure3B.svg", 5, 3.4)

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
  ct <- cor.test(df$CCT3, df$Score, method = "spearman")
  # Retain exact computed P in memory; do not artificially set it to zero.
  label <- paste0("Spearman \u03c1 = ", round(unname(ct$estimate), 3),
                  "\nP = ", format.pval(ct$p.value, digits = 3, eps = 1e-300))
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
save_svg(pC, "Figure3C.svg", 5, 4)
save_svg(pD, "Figure3D.svg", 5, 4)
save_svg(pE, "Figure3E.svg", 5, 4)

# F. Original grouped-bar block uses BH within CCT3 across selected cell types,
# distinct from the global BH adjustment in A/B. The original classification
# assigns CMP/GMP/MEP to innate here, but not for the innate score in C.
# The reference PDF shows only negative, significant, categorized associations.
fdr_cct3 <- p.adjust(p_mat["CCT3", ], method = "BH")
df_F <- data.frame(Cell = cell_types, rho = as.numeric(rho_mat["CCT3", ]), FDR = as.numeric(fdr_cct3))
df_F$Category <- NA_character_
df_F$Category[df_F$Cell %in% adaptive_cells] <- "Adaptive"
df_F$Category[df_F$Cell %in% c(innate_cells, "CMP", "GMP", "MEP")] <- "Innate"
df_F$Category[df_F$Cell %in% stromal_cells] <- "Stromal"
df_F <- subset(df_F, is.finite(rho) & FDR < 0.05 & rho < 0 & !is.na(Category))
if (!nrow(df_F)) stop("No significant negative CCT3 associations for panel F.")
df_F$Category <- factor(df_F$Category, levels = names(pal))
df_F$Significance <- stars(df_F$FDR)
pF <- ggplot(df_F, aes(reorder(Cell, rho), rho, fill = Category)) +
  geom_col(width = 0.7, colour = "grey25", linewidth = 0.3) +
  geom_hline(yintercept = 0, linewidth = 0.35) +
  geom_text(aes(label = Significance), hjust = 1.15, size = 2.7) +
  coord_flip(clip = "off") + scale_fill_manual(values = pal) +
  scale_y_continuous(expand = expansion(mult = c(0.13, 0.015))) +
  labs(title = "CCT3–TME compartment coupling", subtitle = "Spearman correlation (FDR < 0.05)",
       x = "Cell type", y = "Spearman \u03c1", fill = "Compartment") + theme_pub +
  theme(legend.position = "inside", legend.position.inside = c(0.22, 0.85),
        legend.background = element_blank(), legend.key.size = grid::unit(0.3, "cm"),
        legend.text = element_text(size = 8), legend.title = element_text(size = 9))
save_svg(pF, "Figure3F.svg", 5.5, 5.5)

# Assemble the six panels in the reference layout; F occupies the left column.
combined <- (wrap_elements(full = pA$gtable) / (pB | pC) / (pD | pE) / (pF | plot_spacer())) +
  plot_layout(heights = c(1.15, 1, 1, 1.35)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
save_svg(combined, "Figure3_A-F.svg", 13, 17)
ggsave(file.path(out_dir, "Figure3_A-F.pdf"), combined, width = 13, height = 17, device = grDevices::cairo_pdf)
message("Figure 3A-F generated in: ", out_dir)
# Print software versions without generating unrelated output files.
print(sessionInfo())

# Supplementary Figure S1: adjacent liver versus HCC xCell enrichment scores.
# Optional third argument: tab-delimited sample metadata with Sample and Condition
# columns (Condition must be HCC or Adjacent). Otherwise recognize explicit
# condition labels in sample names or standard TCGA sample-type barcodes.
# No samples are removed from the original xCell calculation or Figure 3.
s1_samples <- rownames(xcell_scores)
if (length(args) >= 3L) {
  s1_meta <- read.delim(args[3], check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("Sample", "Condition") %in% names(s1_meta)) ||
      anyDuplicated(s1_meta$Sample))
    stop("S1 metadata must contain unique Sample and Condition columns.")
  s1_condition <- as.character(s1_meta$Condition[match(s1_samples, s1_meta$Sample)])
} else {
  s1_condition <- rep(NA_character_, length(s1_samples))
  s1_adj <- grepl("(^|[_. -])(adjacent|normal|non[-_. ]?tumou?r)([_. -]|[0-9]|$)", s1_samples, ignore.case = TRUE)
  s1_hcc <- grepl("(^|[_. -])(hcc|tumou?r)([_. -]|[0-9]|$)", s1_samples, ignore.case = TRUE)
  s1_condition[s1_adj & !s1_hcc] <- "Adjacent"
  s1_condition[s1_hcc & !s1_adj] <- "HCC"
  s1_tcga <- grepl("^TCGA[-.][A-Z0-9]{2}[-.][A-Z0-9]{4}[-.][0-9]{2}", s1_samples, ignore.case = TRUE)
  s1_type <- substr(s1_samples, 14, 15)
  s1_condition[s1_tcga & s1_type == "01"] <- "HCC"
  s1_condition[s1_tcga & s1_type == "11"] <- "Adjacent"
}
if (anyNA(s1_condition) || !all(s1_condition %in% c("Adjacent", "HCC")) ||
    length(unique(s1_condition)) != 2L)
  stop("Cannot unambiguously assign S1 conditions. Supply a third argument: a TSV with Sample and Condition (Adjacent/HCC) for every expression column.")

s1_cells <- c("aDC", "Adipocytes", "CD4+ Tcm", "CD8+ Tcm", "CD8+ Tem", "cDC",
              "Chondrocytes", "CMP", "DC", "Endothelial cells", "Eosinophils", "Epithelial cells",
              "Fibroblasts", "GMP", "HSC", "iDC", "ly Endothelial cells", "Macrophages",
              "Macrophages M1", "Macrophages M2", "Memory B-cells", "MEP", "Monocytes", "MSC",
              "Tregs", "naive B-cells", "Neutrophils", "Pericytes", "Plasma cells", "Th2 cells")
if (!all(s1_cells %in% colnames(xcell_scores)))
  stop("Missing S1 xCell categories: ", paste(setdiff(s1_cells, colnames(xcell_scores)), collapse = ", "))
s1_df <- data.frame(
  Cell = factor(rep(s1_cells, each = length(s1_samples)), levels = s1_cells),
  Condition = factor(rep(s1_condition, times = length(s1_cells)), levels = c("Adjacent", "HCC")),
  Score = as.vector(xcell_scores[, s1_cells, drop = FALSE]))
s1_df <- s1_df[is.finite(s1_df$Score), , drop = FALSE]
# Two-sided, unpaired Wilcoxon rank-sum tests; nominal P values as in the
# reference display. The reference PDF does not identify its original test.
s1_stats <- do.call(rbind, lapply(s1_cells, function(cell) {
  d <- s1_df[s1_df$Cell == cell, , drop = FALSE]
  a <- d$Score[d$Condition == "Adjacent"]
  b <- d$Score[d$Condition == "HCC"]
  p <- if (length(a) && length(b)) suppressWarnings(wilcox.test(a, b, exact = FALSE)$p.value) else NA_real_
  data.frame(Cell = cell, Condition = factor("Adjacent", levels = c("Adjacent", "HCC")),
             Score = Inf, Label = if (!is.finite(p)) "p = NA" else if (p < 2e-16) "p = <2e-16" else paste0("p = ", format.pval(p, digits = 2)))
}))
s1_stats$Cell <- factor(s1_stats$Cell, levels = s1_cells)
pS1 <- ggplot(s1_df, aes(Condition, Score, fill = Condition)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.35, colour = "#353535") +
  geom_text(data = s1_stats, aes(x = 1.5, y = Score, label = Label),
            inherit.aes = FALSE, vjust = 1.25, size = 2.7, family = font_family) +
  facet_wrap(~ Cell, ncol = 6, scales = "free_y") +
  scale_fill_manual(values = c(Adjacent = "#718CC5", HCC = "#E79725")) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = "Condition", y = "Enrichment Score") +
  theme_bw(base_family = font_family, base_size = 10) +
  theme(legend.position = "none", panel.grid = element_blank(),
        panel.border = element_blank(), axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(colour = "black"),
        strip.background = element_rect(fill = "#DADADA", colour = "#777777", linewidth = 0.4),
        strip.text = element_text(size = 10, margin = margin(1, 1, 1, 1)),
        panel.spacing = grid::unit(0.28, "lines"))
ggsave(file.path(out_dir, "SupplementaryFigureS1.pdf"), pS1,
       width = 12, height = 6, device = grDevices::cairo_pdf)
message("SupplementaryFigureS1.pdf generated in: ", out_dir)

# Supplementary Figure S4: CCT3–Hallmark pathway–TME compartment coupling.
# The reference PDF does not specify the pathway scoring method or MSigDB
# release. This reconstruction uses ssGSEA (GSVA), on the same pooled VST
# matrix as Figure 3, and reuses the exact Figure 3C-E compartment scores.
# Required additional packages: GSVA (Bioconductor), msigdbr (CRAN),
# ggrepel (CRAN). For release-specific reproduction, optionally place a
# human Hallmark gene-set GMT file named hallmark.gmt in data_dir.
s4_packages <- c("GSVA", "ggrepel")
s4_gmt <- file.path(data_dir, "hallmark.gmt")
if (!file.exists(s4_gmt)) s4_packages <- c(s4_packages, "msigdbr")
s4_missing <- s4_packages[!vapply(s4_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(s4_missing)) stop("Install S4 packages: ", paste(s4_missing, collapse = ", "))

s4_pathways <- list(
  Innate = c("HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
             "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE"),
  Adaptive = c("HALLMARK_IL2_STAT5_SIGNALING", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
               "HALLMARK_COMPLEMENT"),
  Stromal = c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_ANGIOGENESIS",
              "HALLMARK_TGF_BETA_SIGNALING"))
s4_targets <- unlist(s4_pathways, use.names = FALSE)
if (file.exists(s4_gmt)) {
  s4_fields <- strsplit(readLines(s4_gmt, warn = FALSE), "\t", fixed = TRUE)
  s4_fields <- Filter(function(x) length(x) >= 3L, s4_fields)
  s4_sets <- setNames(lapply(s4_fields, function(x) unique(x[-c(1L, 2L)])),
                      vapply(s4_fields, function(x) x[1L], character(1)))
} else {
  s4_ms <- if ("collection" %in% names(formals(msigdbr::msigdbr))) {
    msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
  } else {
    msigdbr::msigdbr(species = "Homo sapiens", category = "H")
  }
  s4_sets <- split(s4_ms$gene_symbol, s4_ms$gs_name)
  if ("db_version" %in% names(s4_ms)) message("S4 MSigDB release: ", paste(unique(s4_ms$db_version), collapse = ", "))
}
if (!all(s4_targets %in% names(s4_sets))) stop("Missing required S4 Hallmark pathways.")
s4_sets <- lapply(s4_sets[s4_targets], function(g) intersect(unique(g), rownames(expr_mat)))
if (any(lengths(s4_sets) < 10L)) stop("S4: fewer than ten matched genes in: ", paste(names(s4_sets)[lengths(s4_sets) < 10L], collapse = ", "))
# Support both parameter-object and legacy GSVA APIs.
if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
  s4_param <- GSVA::ssgseaParam(expr_mat, s4_sets, minSize = 10,
                               alpha = 0.25, normalize = TRUE)
  s4_scores <- GSVA::gsva(s4_param, verbose = FALSE)
} else {
  s4_scores <- GSVA::gsva(expr_mat, s4_sets, method = "ssgsea",
                          min.sz = 10, tau = 0.25, ssgsea.norm = TRUE,
                          verbose = FALSE)
}
stopifnot(all(s4_targets %in% rownames(s4_scores)),
          setequal(colnames(s4_scores), colnames(expr_mat)))
s4_samples <- colnames(expr_mat)
s4_scores <- s4_scores[s4_targets, s4_samples, drop = FALSE]
s4_cct3 <- as.numeric(expr_mat["CCT3", s4_samples])
s4_compartments <- list(Innate = compartment_score(innate_cells),
                         Adaptive = compartment_score(adaptive_cells),
                         Stromal = compartment_score(stromal_cells))
s4_rho <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || length(unique(x[ok])) < 2L || length(unique(y[ok])) < 2L)
    stop("S4: undefined Spearman correlation for a selected pathway.")
  cor(x[ok], y[ok], method = "spearman")
}
s4_df <- do.call(rbind, lapply(names(s4_pathways), function(comp) {
  stopifnot(all(s4_samples %in% names(s4_compartments[[comp]])))
  comp_score <- as.numeric(s4_compartments[[comp]][s4_samples])
  do.call(rbind, lapply(s4_pathways[[comp]], function(pathway) {
    score <- as.numeric(s4_scores[pathway, ])
    data.frame(Compartment = comp, Pathway = pathway,
               CCT3_rho = s4_rho(s4_cct3, score),
               Compartment_rho = s4_rho(comp_score, score))
  }))
}))
# Plot all ten prespecified pathways without filtering or hard-coding rho.
s4_df$Label <- sub("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                   "HALLMARK_EPITHELIAL_\nMESENCHYMAL_TRANSITION", s4_df$Pathway, fixed = TRUE)
s4_panel <- function(comp) {
  d <- s4_df[s4_df$Compartment == comp, , drop = FALSE]
  ggplot(d, aes(CCT3_rho, Compartment_rho)) +
    geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.35) +
    geom_point(colour = "#B52B38", size = 2.4) +
    ggrepel::geom_text_repel(aes(label = Label), family = font_family,
                             size = 3.2, seed = 42, max.overlaps = Inf,
                             box.padding = 0.25, point.padding = 0.15,
                             min.segment.length = Inf) +
    expand_limits(x = 0, y = 0) +
    scale_x_continuous(expand = expansion(mult = c(0.06, 0.06))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    labs(title = bquote(italic(CCT3)*"–"*.(comp)*" pathway coupling"),
         x = expression("Correlation with "*italic(CCT3)*" (Spearman "*rho*")"),
         y = expression("Correlation with compartment score (Spearman "*rho*")")) +
    theme_pub + theme(plot.title = element_text(size = 12),
                      plot.margin = margin(6, 12, 6, 16))
}
pS4A <- s4_panel("Innate")
pS4B <- s4_panel("Adaptive")
pS4C <- s4_panel("Stromal")
pS4 <- (pS4A / pS4B / pS4C) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(out_dir, "SupplementaryFigureS4.pdf"), pS4,
       width = 8.27, height = 11.69, device = grDevices::cairo_pdf)
message("SupplementaryFigureS4.pdf generated in: ", out_dir)
