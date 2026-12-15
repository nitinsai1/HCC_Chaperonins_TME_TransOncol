#!/usr/bin/env Rscript
# Figure 6B only: original healthy-control analysis and full 19C colour training.
############################################################
# Healthy liver single-cell CCT3 validation
# NicheNet-based healthy control analysis with publication gradients
#
# Biological control question:
#   In healthy liver, do CCT3-high hepatocytes show the same
#   ligand-driven immune/TME remodeling pattern observed in HCC?
#
# Direction tested:
#   Sender   = CCT3-high healthy hepatocytes
#   Receiver = immune/stromal cell states or compartments
#
# Important interpretation:
#   CCT3 is not treated as a ligand. CCT3 defines a hepatocyte
#   sender state. In healthy liver, the analysis tests for weaker
#   or nonspecific ligand-receptor remodeling compared with HCC.
#
# Input:
#   ./HumanLiver_healthy_Singlecell/Rawdata_and_paper/GSE115469_Data.csv
#
# Outputs:
#   - Figure 6B SVG only (plus input checksums and session information)
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(Matrix)
  library(svglite)
})

if (!requireNamespace("nichenetr", quietly = TRUE)) {
  stop(
    "Package 'nichenetr' is not installed. Install it using:\n",
    "install.packages('devtools')\n",
    "devtools::install_github('saeyslab/nichenetr')"
  )
}

set.seed(123)

############################################################
# 0. User settings
############################################################

expr_file <- Sys.getenv("HEALTHY_EXPR", "../HealthyControl/HumanLiver_healthy_Singlecell/Rawdata_and_paper/GSE115469_Data.csv")

out_dir <- Sys.getenv("FIG6B_OUT", "Figure6B")

# The original embedded HCC-reference LR list is the sole reference universe.
# No external figure is required.

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# NicheNet prior model paths.
nichenet_prior_dir <- Sys.getenv("NICHENET_PRIOR", "NicheNet_prior_model")
ligand_target_matrix_file <- file.path(nichenet_prior_dir, "ligand_target_matrix_human.rds")
lr_network_file <- file.path(nichenet_prior_dir, "lr_network_human.rds")
weighted_networks_file <- file.path(nichenet_prior_dir, "weighted_networks_human.rds")

# Publication provenance: require the original input and prior files explicitly.
required_inputs <- c(expr_file, ligand_target_matrix_file, lr_network_file)
if (any(!file.exists(required_inputs))) {
  stop("Missing required input(s): ", paste(required_inputs[!file.exists(required_inputs)], collapse = ", "))
}
provenance_files <- c(required_inputs, weighted_networks_file)
provenance_files <- provenance_files[file.exists(provenance_files)]
write.table(data.frame(file = provenance_files, md5 = unname(tools::md5sum(provenance_files))),
            file.path(out_dir, "input_checksums.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_start.txt"))

receiver_states_for_nichenet <- c(
  "T_NK", "CD8_T", "CD4_T", "Treg", "Exhausted_T",
  "Myeloid", "Macrophage_Mono", "Dendritic", "B_Plasma",
  "Endothelial", "Fibroblast"
)
receiver_compartments_for_summary <- c("T_NK", "Myeloid_DC", "B_Plasma", "Stromal")

# HCC reference ligand panel used for the healthy-control NicheNet comparison.
# This makes the healthy analysis directly comparable with the HCC NicheNet SVG outputs
# by testing the same sender-ligand universe wherever these genes are present in healthy liver.
hcc_reference_ligands <- c(
  "ADAM23",
  "ANGPTL3",
  "APOA1",
  "APOC3",
  "B2M",
  "BMP2",
  "C5",
  "CCL2",
  "CCL21",
  "CCL5",
  "CD14",
  "CD274",
  "CLDN11",
  "COL27A1",
  "COL4A5",
  "COL7A1",
  "CSF1",
  "CXCL10",
  "CXCL11",
  "CXCL16",
  "CXCL9",
  "DKK1",
  "FASLG",
  "FGF2",
  "GDF5",
  "GIP",
  "HEBP1",
  "HLA-A",
  "HLA-B",
  "HLA-C",
  "ICAM1",
  "IFITM1",
  "IFNG",
  "IL10",
  "IL15",
  "IL1RN",
  "KIAA0319L",
  "LGALS9",
  "LRP1B",
  "LUM",
  "MANSC1",
  "MELTF",
  "MIF",
  "NAALADL1",
  "NAMPT",
  "NECTIN2",
  "NEO1",
  "NPB",
  "NRXN3",
  "NT5E",
  "PCSK9",
  "PDCD1LG2",
  "PLA2G2A",
  "PRSS3",
  "PVR",
  "ROBO1",
  "RSPO2",
  "SELPLG",
  "SEMA3A",
  "SEMA4G",
  "SERPINE1",
  "SIGLEC9",
  "SOSTDC1",
  "SST",
  "TGFB1",
  "TGFB3",
  "TNF",
  "TNFSF10",
  "TNFSF14",
  "TNFSF8",
  "VEGFA",
  "WNT5A"
)

# HCC SVG reference ligand-receptor axes used for direct healthy-control comparison.
# These pairs were extracted from the HCC NicheNet SVG outputs 18B, 18C and 19C.
# The healthy control keeps the same color palettes already defined below.
hcc_reference_lr_pairs <- c(
  "ICAM1-CDH5",
  "ICAM1-IL2RA",
  "ICAM1-ITGAM",
  "ICAM1-ITGAL",
  "ICAM1-SPN",
  "ICAM1-MSN",
  "ICAM1-IL2RG",
  "ICAM1-ITGAX",
  "ICAM1-EZR",
  "ICAM1-ITGB2",
  "HEBP1-FPR2",
  "HEBP1-FPR3",
  "IL10-IL10RB",
  "IL10-IL10RA",
  "CSF1-SIRPA",
  "CSF1-CSF3R",
  "CSF1-CSF1R",
  "CSF1-CSF2RA",
  "PLA2G2A-ITGA4",
  "PLA2G2A-ITGB1",
  "TNF-TRAF2",
  "TNF-TNFRSF21",
  "TNF-TNFRSF1A",
  "TNF-LTBR",
  "TNF-TNFRSF1B",
  "PLA2G2A-ITGAV",
  "PLA2G2A-ERBB3",
  "CXCL9-DPP4",
  "CXCL9-CXCR3",
  "TNFSF8-TNFRSF8",
  "CXCL9-ACKR1",
  "C5-C5AR1",
  "ICAM1-EGFR",
  "SELPLG-SELL",
  "FGF2-SDC1",
  "FGF2-FGFRL1",
  "FGF2-SDC3",
  "FGF2-SDC2",
  "FGF2-NRP1",
  "FGF2-FGFR4",
  "FGF2-FGFR2",
  "FGF2-FGFR1",
  "FGF2-SDC4",
  "FGF2-CD44",
  "CD274-EPHA3",
  "CD274-CD80",
  "CD274-PDCD1",
  "CD274-NCR3",
  "IL1RN-IL1R1",
  "IL1RN-IL1R2",
  "IFNG-IFNGR2",
  "IFNG-IFNGR1",
  "PLA2G2A-ITGA5",
  "CCL21-CXCR3",
  "CCL21-ACKR2",
  "CCL21-CCR7",
  "ADAM23-ITGA5",
  "DKK1-LRP5",
  "DKK1-LRP6",
  "DKK1-KREMEN1",
  "BMP2-ACVR1",
  "BMP2-ENG",
  "BMP2-BMPR1B",
  "BMP2-ACVR2B",
  "BMP2-BMPR2",
  "BMP2-BMPR1A",
  "BMP2-ACVR2A",
  "COL4A5-ITGB1",
  "COL4A5-CD47",
  "SST-SSTR2",
  "SOSTDC1-LRP6",
  "GDF5-ACVR1",
  "GDF5-ACVR2B",
  "GDF5-BMPR1A",
  "GDF5-ACVR2A",
  "GDF5-BMPR2"
)

make_lr_pair_table <- function(pair_vector) {
  tibble(pair = unique(pair_vector)) %>%
    tidyr::separate(
      pair,
      into = c("ligand", "receptor"),
      sep = "-",
      remove = FALSE,
      extra = "merge",
      fill = "right"
    ) %>%
    filter(!is.na(ligand), !is.na(receptor), ligand != "", receptor != "")
}


hcc_reference_lr_pairs_tbl <- make_lr_pair_table(hcc_reference_lr_pairs)

min_cells_per_receiver_group <- 20
min_pct_expressed <- 0.05
min_logfc_receiver <- 0.10
receiver_fdr_cutoff <- 0.20
max_receiver_geneset_size <- 250
n_top_ligands <- 20
n_top_targets_per_ligand <- 20

top_ligands_per_receiver_plot <- 8
top_lr_pairs_per_receiver_state <- 18
top_lr_pairs_per_compartment <- 18
top_cct3_lr_pairs_for_plot <- 45

# Empirical significance testing for NicheNet ligand activity.
# This tests whether observed ligand activity is higher than expected
# from random receiver gene sets of the same size.
# Use 200 for routine analysis; increase to 500-1000 for final publication.
n_nichenet_permutations <- 500
nichenet_empirical_seed <- 1234

############################################################
# 0.1 Publication colors and themes
############################################################

pal_ligand_activity_purple <- c(
  "#FCFBFD", "#EFEDF5", "#DADAEB", "#BCBDDC",
  "#9E9AC8", "#756BB1", "#54278F"
)

pal_lr_activity_amber_red <- c(
  "#FFF7EC", "#FEE8C8", "#FDD49E", "#FDBB84",
  "#FC8D59", "#E34A33", "#B30000"
)

pal_lr_activity_teal <- c(
  "#F7FCFD", "#E5F5F9", "#CCECE6", "#99D8C9",
  "#66C2A4", "#2CA25F", "#006D2C"
)

pal_diverging_blue_red <- c(
  "#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7",
  "#FDDBC7", "#EF8A62", "#B2182B"
)

# Healthy-control-specific diverging palette, deliberately distinct from the HCC script.
pal_diverging_blue_yellow <- c(
  "#313695", "#4575B4", "#74ADD1", "#ABD9E9",
  "#E0F3F8", "#FFFFBF", "#FEE090", "#FDAE61", "#F46D43"
)

pal_cct3_class <- c(
  "Strong_positive_CCT3_associated_ligand" = "#005A32",
  "Moderate_positive_CCT3_associated_ligand" = "#238B45",
  "Weak_positive_CCT3_associated_ligand" = "#A1D99B",
  "Not_positive_CCT3_associated" = "#BDBDBD"
)

# Distinct NicheNet visualization palettes.
# Use these for significance-aware NicheNet plots, separated from the
# CCT3-ligand effect colors above.
pal_nichenet_activity_ocean <- c(
  "#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1",
  "#6BAED6", "#4292C6", "#2171B5", "#084594"
)

pal_nichenet_significance_magma <- c(
  "#F7FCF0", "#E0F3DB", "#CCEBC5", "#A8DDB5",
  "#7BCCC4", "#4EB3D3", "#2B8CBE", "#08589E"
)

pal_nichenet_lr_fire <- c(
  "#FFFFE5", "#F7FCB9", "#D9F0A3", "#ADDD8E",
  "#78C679", "#41AB5D", "#238443", "#005A32"
)

pal_nichenet_lr_viridian <- c(
  "#F7FCFD", "#E5F5F9", "#CCECE6", "#99D8C9",
  "#66C2A4", "#41AE76", "#238B45", "#005824"
)

safe_neglog10_fdr <- function(fdr, cap = 10) {
  x <- as.numeric(fdr)
  out <- -log10(pmax(x, 1e-300))
  out[!is.finite(out)] <- NA_real_
  pmin(out, cap)
}

format_fdr_label <- function(fdr, stars = NULL) {
  lab <- ifelse(
    is.finite(fdr),
    paste0("FDR=", format.pval(fdr, digits = 2, eps = 1e-99)),
    "FDR=NA"
  )
  if (!is.null(stars)) lab <- paste0(stars, "\n", lab)
  lab
}

format_fdr_label_short <- function(fdr, stars = NULL) {
  lab <- ifelse(
    is.finite(fdr),
    paste0("FDR=", format.pval(fdr, digits = 1, eps = 1e-99)),
    "FDR=NA"
  )
  if (!is.null(stars)) lab <- paste0(stars, "\n", lab)
  lab
}

keep_hcc_reference_order <- function(x) {
  x <- unique(as.character(x))
  ordered <- hcc_reference_ligands[hcc_reference_ligands %in% x]
  c(ordered, setdiff(x, ordered))
}

theme_publication <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.35),
      axis.ticks = element_line(color = "black", linewidth = 0.35),
      plot.title = element_text(face = "bold", color = "black", size = base_size + 2),
      plot.subtitle = element_text(color = "black", size = base_size),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = "black"),
      legend.title = element_text(color = "black", size = base_size),
      legend.text = element_text(color = "black", size = base_size - 1)
    )
}

############################################################
# 1. Helper functions
############################################################


available_genes <- function(object, genes) unique(genes[genes %in% rownames(object)])

get_assay_data_safe <- function(object, slot_use = "data") {
  if ("layer" %in% names(formals(GetAssayData))) {
    GetAssayData(object, assay = DefaultAssay(object), layer = slot_use)
  } else {
    GetAssayData(object, assay = DefaultAssay(object), slot = slot_use)
  }
}

safe_add_score <- function(object, gene_list, score_name) {
  genes_use <- available_genes(object, gene_list)
  if (length(genes_use) == 0) {
    object[[paste0(score_name, "1")]] <- NA_real_
    warning("No genes found for ", score_name)
    return(object)
  }
  AddModuleScore(object = object, features = list(genes_use), name = score_name, assay = DefaultAssay(object))
}

extract_sample_id <- function(cell_names) {
  x <- cell_names
  x <- sub("[._-]?AAAC.*$", "", x)
  x <- sub("[._-]?TTTG.*$", "", x)
  x <- sub("[._-]?[ACGT]{10,}.*$", "", x)
  x <- sub("^([^._-]+)[._-].*$", "\\1", x)
  x[x == "" | is.na(x)] <- "Sample_1"
  x
}

p_to_stars <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "NA",
    p < 0.0001 ~ "****",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

p_to_label <- function(p, prefix = "P") {
  ifelse(is.na(p), paste0(prefix, " = NA"), paste0(prefix, " = ", format.pval(p, digits = 3, eps = 1e-300)))
}

safe_wilcox_vec <- function(x, y) {
  x <- as.numeric(x); y <- as.numeric(y)
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 3 || length(y) < 3) return(NA_real_)
  if (length(unique(c(x, y))) < 2) return(NA_real_)
  suppressWarnings(tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_))
}

safe_kruskal_p <- function(value, group) {
  df <- data.frame(value = as.numeric(value), group = factor(as.character(group)))
  df <- df[is.finite(df$value) & !is.na(df$group), , drop = FALSE]
  if (nrow(df) < 6 || length(unique(df$group)) < 2) return(NA_real_)
  suppressWarnings(tryCatch(kruskal.test(value ~ group, data = df)$p.value, error = function(e) NA_real_))
}

safe_cor_test <- function(x, y) {
  df <- data.frame(x = as.numeric(x), y = as.numeric(y))
  df <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  if (nrow(df) < 4) return(list(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  if (length(unique(df$x)) < 2 || length(unique(df$y)) < 2) return(list(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  ct <- suppressWarnings(tryCatch(cor.test(df$x, df$y, method = "spearman", exact = FALSE), error = function(e) NULL))
  if (is.null(ct)) return(list(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  list(n = nrow(df), rho = unname(ct$estimate), p_value = ct$p.value)
}

make_cct3_groups <- function(x) {
  x <- as.numeric(x)
  group <- rep("CCT3_mid", length(x))
  valid <- which(is.finite(x))
  if (length(valid) < 10) {
    warning("Too few valid CCT3 values to create robust CCT3 groups.")
    return(factor(group, levels = c("CCT3_low_Q1", "CCT3_mid", "CCT3_high_Q4")))
  }
  q25 <- quantile(x[valid], 0.25, na.rm = TRUE)
  q75 <- quantile(x[valid], 0.75, na.rm = TRUE)
  if (is.finite(q25) && is.finite(q75) && q25 < q75) {
    group[valid[x[valid] <= q25]] <- "CCT3_low_Q1"
    group[valid[x[valid] >= q75]] <- "CCT3_high_Q4"
  } else {
    message("CCT3 quantiles are tied. Using rank-based quartile grouping.")
    r <- rank(x[valid], ties.method = "random", na.last = "keep")
    low_cut <- quantile(r, 0.25, na.rm = TRUE)
    high_cut <- quantile(r, 0.75, na.rm = TRUE)
    group[valid[r <= low_cut]] <- "CCT3_low_Q1"
    group[valid[r >= high_cut]] <- "CCT3_high_Q4"
  }
  factor(group, levels = c("CCT3_low_Q1", "CCT3_mid", "CCT3_high_Q4"))
}

pct_expressed <- function(mat, cells, genes) {
  genes <- intersect(genes, rownames(mat)); cells <- intersect(cells, colnames(mat))
  if (length(genes) == 0 || length(cells) == 0) return(tibble(gene = genes, pct = numeric(length(genes))))
  vals <- mat[genes, cells, drop = FALSE]
  tibble(gene = genes, pct = Matrix::rowMeans(vals > 0))
}

mean_expression <- function(mat, cells, genes) {
  genes <- intersect(genes, rownames(mat)); cells <- intersect(cells, colnames(mat))
  if (length(genes) == 0 || length(cells) == 0) return(tibble(gene = genes, mean_expr = numeric(length(genes))))
  vals <- mat[genes, cells, drop = FALSE]
  tibble(gene = genes, mean_expr = Matrix::rowMeans(vals))
}

get_expressed_genes <- function(object, cells, pct_cutoff = 0.05) {
  mat <- get_assay_data_safe(object, slot_use = "data")
  cells <- intersect(cells, colnames(mat))
  if (length(cells) == 0) return(character())
  pct <- Matrix::rowMeans(mat[, cells, drop = FALSE] > 0)
  names(pct)[pct >= pct_cutoff]
}

load_nichenet_prior <- function() {
  env <- new.env()
  ligand_target_matrix <- NULL; lr_network <- NULL; weighted_networks <- NULL

  if (file.exists(ligand_target_matrix_file)) ligand_target_matrix <- readRDS(ligand_target_matrix_file)
  if (file.exists(lr_network_file)) lr_network <- readRDS(lr_network_file)
  if (file.exists(weighted_networks_file)) weighted_networks <- readRDS(weighted_networks_file)

  if (is.null(ligand_target_matrix)) {
    try(suppressWarnings(data("ligand_target_matrix", package = "nichenetr", envir = env)), silent = TRUE)
    if (exists("ligand_target_matrix", envir = env)) ligand_target_matrix <- get("ligand_target_matrix", envir = env)
  }
  if (is.null(lr_network)) {
    try(suppressWarnings(data("lr_network", package = "nichenetr", envir = env)), silent = TRUE)
    if (exists("lr_network", envir = env)) lr_network <- get("lr_network", envir = env)
  }
  if (is.null(weighted_networks)) {
    try(suppressWarnings(data("weighted_networks", package = "nichenetr", envir = env)), silent = TRUE)
    if (exists("weighted_networks", envir = env)) weighted_networks <- get("weighted_networks", envir = env)
  }

  if (is.null(ligand_target_matrix) || is.null(lr_network)) {
    stop("Could not load NicheNet prior model. Place human RDS files in: ", nichenet_prior_dir)
  }

  lr_network <- as.data.frame(lr_network)
  if (all(c("from", "to") %in% colnames(lr_network))) {
    lr_network <- lr_network %>% transmute(ligand = from, receptor = to) %>% distinct()
  } else if (all(c("ligand", "receptor") %in% colnames(lr_network))) {
    lr_network <- lr_network %>% select(ligand, receptor) %>% distinct()
  } else {
    stop("lr_network should contain either columns 'from'/'to' or 'ligand'/'receptor'.")
  }

  list(ligand_target_matrix = ligand_target_matrix, lr_network = lr_network, weighted_networks = weighted_networks)
}

safe_find_markers <- function(object, ident_1, ident_2, assay_use = "RNA") {
  DefaultAssay(object) <- assay_use
  out <- tryCatch({
    FindMarkers(object, ident.1 = ident_1, ident.2 = ident_2, test.use = "MAST", logfc.threshold = 0, min.pct = 0.05) %>%
      rownames_to_column("gene")
  }, error = function(e) {
    warning("MAST failed; using Wilcoxon. Error: ", e$message)
    FindMarkers(object, ident.1 = ident_1, ident.2 = ident_2, test.use = "wilcox", logfc.threshold = 0, min.pct = 0.05) %>%
      rownames_to_column("gene")
  })
  if (!("avg_log2FC" %in% colnames(out)) && "avg_logFC" %in% colnames(out)) out$avg_log2FC <- out$avg_logFC
  if (!("p_val_adj" %in% colnames(out))) out$p_val_adj <- p.adjust(out$p_val, method = "BH")
  out
}

safe_lm_ligand <- function(df, ligand_col) {
  df_use <- df %>% dplyr::select(ligand_expr = all_of(ligand_col), CCT3, nCount_RNA, nFeature_RNA, percent.MT, sample_id) %>%
    dplyr::filter(is.finite(ligand_expr), is.finite(CCT3))
  if (nrow(df_use) < 20) return(tibble(beta_CCT3 = NA_real_, se_CCT3 = NA_real_, t_CCT3 = NA_real_, p_value_CCT3 = NA_real_, n_cells = nrow(df_use), model_used = "not_tested_too_few_cells"))
  if (length(unique(df_use$ligand_expr)) < 2 || length(unique(df_use$CCT3)) < 2) return(tibble(beta_CCT3 = NA_real_, se_CCT3 = NA_real_, t_CCT3 = NA_real_, p_value_CCT3 = NA_real_, n_cells = nrow(df_use), model_used = "not_tested_no_variation"))
  n_samples <- length(unique(df_use$sample_id))
  fit <- tryCatch({
    if (n_samples >= 3) lm(ligand_expr ~ CCT3 + nCount_RNA + nFeature_RNA + percent.MT + factor(sample_id), data = df_use)
    else lm(ligand_expr ~ CCT3 + nCount_RNA + nFeature_RNA + percent.MT, data = df_use)
  }, error = function(e) NULL)
  if (is.null(fit)) fit <- tryCatch(lm(ligand_expr ~ CCT3, data = df_use), error = function(e) NULL)
  if (is.null(fit)) return(tibble(beta_CCT3 = NA_real_, se_CCT3 = NA_real_, t_CCT3 = NA_real_, p_value_CCT3 = NA_real_, n_cells = nrow(df_use), model_used = "model_failed"))
  coef_tab <- summary(fit)$coefficients
  if (!("CCT3" %in% rownames(coef_tab))) return(tibble(beta_CCT3 = NA_real_, se_CCT3 = NA_real_, t_CCT3 = NA_real_, p_value_CCT3 = NA_real_, n_cells = nrow(df_use), model_used = "CCT3_coefficient_missing"))
  tibble(beta_CCT3 = coef_tab["CCT3", "Estimate"], se_CCT3 = coef_tab["CCT3", "Std. Error"], t_CCT3 = coef_tab["CCT3", "t value"], p_value_CCT3 = coef_tab["CCT3", "Pr(>|t|)"], n_cells = nrow(df_use), model_used = ifelse(n_samples >= 3, "linear_model_with_sample_fixed_effect", "linear_model_no_sample_fixed_effect"))
}

safe_spearman_ligand <- function(x, y) {
  df <- data.frame(x = as.numeric(x), y = as.numeric(y)) %>% dplyr::filter(is.finite(x), is.finite(y))
  if (nrow(df) < 10) return(tibble(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  if (length(unique(df$x)) < 2 || length(unique(df$y)) < 2) return(tibble(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  ct <- suppressWarnings(tryCatch(cor.test(df$x, df$y, method = "spearman", exact = FALSE), error = function(e) NULL))
  if (is.null(ct)) return(tibble(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  tibble(n = nrow(df), rho = unname(ct$estimate), p_value = ct$p.value)
}

safe_sample_ligand_cor <- function(df_sample, ligand_col) {
  df_use <- df_sample %>% dplyr::select(mean_hepatocyte_CCT3, ligand_mean = all_of(ligand_col)) %>% dplyr::filter(is.finite(mean_hepatocyte_CCT3), is.finite(ligand_mean))
  if (nrow(df_use) < 4) return(tibble(n_samples = nrow(df_use), sample_rho = NA_real_, sample_p_value = NA_real_))
  if (length(unique(df_use$mean_hepatocyte_CCT3)) < 2 || length(unique(df_use$ligand_mean)) < 2) return(tibble(n_samples = nrow(df_use), sample_rho = NA_real_, sample_p_value = NA_real_))
  ct <- suppressWarnings(tryCatch(cor.test(df_use$mean_hepatocyte_CCT3, df_use$ligand_mean, method = "spearman", exact = FALSE), error = function(e) NULL))
  if (is.null(ct)) return(tibble(n_samples = nrow(df_use), sample_rho = NA_real_, sample_p_value = NA_real_))
  tibble(n_samples = nrow(df_use), sample_rho = unname(ct$estimate), sample_p_value = ct$p.value)
}

safe_pct_positive <- function(x) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x > 0) * 100
}

standardize_ligand_activity_output <- function(ligand_activities_raw) {
  ligand_activities_raw <- as_tibble(ligand_activities_raw)
  if ("test_ligand" %in% colnames(ligand_activities_raw) && !("ligand" %in% colnames(ligand_activities_raw))) {
    ligand_activities_raw <- ligand_activities_raw %>% rename(ligand = test_ligand)
  }
  if (!("ligand" %in% colnames(ligand_activities_raw))) stop("NicheNet ligand activity table lacks ligand/test_ligand column.")
  ligand_activities_raw
}

standardize_ligand_target_links <- function(x) {
  x <- as_tibble(x)
  if (all(c("from", "to") %in% colnames(x))) x <- x %>% rename(ligand = from, target = to)
  if (!("ligand" %in% colnames(x)) && "test_ligand" %in% colnames(x)) x <- x %>% rename(ligand = test_ligand)
  if (!("target" %in% colnames(x)) && "gene" %in% colnames(x)) x <- x %>% rename(target = gene)
  if (!("weight" %in% colnames(x))) {
    weight_cols <- intersect(c("regulatory_potential", "score"), colnames(x))
    x$weight <- if (length(weight_cols) > 0) x[[weight_cols[1]]] else NA_real_
  }
  x
}

compute_nichenet_empirical_significance <- function(
  ligand_activities,
  geneset_oi,
  background_expressed_genes,
  ligand_target_matrix,
  potential_ligands,
  receiver_state,
  n_permutations = 200,
  seed = 1234
) {
  ligand_activities <- standardize_ligand_activity_output(ligand_activities)

  if (!all(c("ligand", "pearson") %in% colnames(ligand_activities))) {
    stop("ligand_activities must contain columns: ligand and pearson")
  }

  ligand_activities <- ligand_activities %>%
    mutate(
      empirical_p_value = NA_real_,
      empirical_FDR = NA_real_,
      null_mean_pearson = NA_real_,
      null_sd_pearson = NA_real_,
      z_pearson = NA_real_,
      n_empirical_permutations = 0L,
      NicheNet_significance = "not_tested"
    )

  if (is.null(n_permutations) || n_permutations <= 0) {
    return(list(
      ligand_activities = ligand_activities,
      null_distribution = tibble()
    ))
  }

  potential_ligands <- intersect(unique(potential_ligands), colnames(ligand_target_matrix))
  potential_ligands <- intersect(potential_ligands, ligand_activities$ligand)

  background_use <- intersect(unique(background_expressed_genes), rownames(ligand_target_matrix))
  geneset_use <- intersect(unique(geneset_oi), rownames(ligand_target_matrix))
  geneset_size <- length(geneset_use)

  if (length(potential_ligands) < 3 || length(background_use) < geneset_size || geneset_size < 5) {
    warning(
      "Skipping empirical NicheNet significance for ", receiver_state,
      ": potential_ligands=", length(potential_ligands),
      ", background=", length(background_use),
      ", geneset_size=", geneset_size
    )
    return(list(
      ligand_activities = ligand_activities,
      null_distribution = tibble()
    ))
  }

  set.seed(seed)

  null_list <- vector("list", n_permutations)

  for (perm_i in seq_len(n_permutations)) {
    random_geneset <- sample(background_use, size = geneset_size, replace = FALSE)

    null_i <- tryCatch({
      nichenetr::predict_ligand_activities(
        geneset = random_geneset,
        background_expressed_genes = background_use,
        ligand_target_matrix = ligand_target_matrix,
        potential_ligands = potential_ligands
      ) %>%
        standardize_ligand_activity_output() %>%
        select(ligand, pearson) %>%
        mutate(
          permutation = perm_i,
          receiver_state = receiver_state
        )
    }, error = function(e) {
      warning(
        "NicheNet permutation failed for receiver_state=", receiver_state,
        ", permutation=", perm_i, ": ", e$message
      )
      tibble()
    })

    null_list[[perm_i]] <- null_i
  }

  null_distribution <- bind_rows(null_list)

  if (nrow(null_distribution) == 0) {
    warning("No valid null NicheNet permutations for ", receiver_state)
    return(list(
      ligand_activities = ligand_activities,
      null_distribution = tibble()
    ))
  }

  null_summary <- null_distribution %>%
    group_by(ligand) %>%
    summarise(
      null_mean_pearson = mean(pearson, na.rm = TRUE),
      null_sd_pearson = sd(pearson, na.rm = TRUE),
      n_empirical_permutations = sum(is.finite(pearson)),
      .groups = "drop"
    )

  empirical_p <- ligand_activities %>%
    select(ligand, observed_pearson = pearson) %>%
    left_join(null_distribution, by = "ligand") %>%
    group_by(ligand, observed_pearson) %>%
    summarise(
      empirical_p_value = {
        null_vals <- pearson[is.finite(pearson)]
        obs <- first(observed_pearson)
        if (length(null_vals) == 0 || !is.finite(obs)) {
          NA_real_
        } else {
          (1 + sum(null_vals >= obs)) / (1 + length(null_vals))
        }
      },
      .groups = "drop"
    ) %>%
    mutate(empirical_FDR = p.adjust(empirical_p_value, method = "BH"))

  ligand_activities_sig <- ligand_activities %>%
    select(-empirical_p_value, -empirical_FDR, -null_mean_pearson,
           -null_sd_pearson, -z_pearson, -n_empirical_permutations,
           -NicheNet_significance) %>%
    left_join(empirical_p, by = c("ligand", "pearson" = "observed_pearson")) %>%
    left_join(null_summary, by = "ligand") %>%
    mutate(
      z_pearson = ifelse(
        is.finite(null_sd_pearson) & null_sd_pearson > 0,
        (pearson - null_mean_pearson) / null_sd_pearson,
        NA_real_
      ),
      NicheNet_significance = p_to_stars(empirical_FDR)
    )

  list(
    ligand_activities = ligand_activities_sig,
    null_distribution = null_distribution
  )
}

############################################################
# 2. Load healthy liver expression matrix
############################################################

counts <- read.csv(file = expr_file, header = TRUE, row.names = 1, check.names = FALSE)
counts <- as.matrix(counts)
storage.mode(counts) <- "numeric"
counts[is.na(counts)] <- 0
counts <- Matrix(counts, sparse = TRUE)

HCC1 <- CreateSeuratObject(counts = counts, project = "Healthy_liver", min.cells = 3, min.features = 200)
HCC <- HCC1
HCC$sample_id <- extract_sample_id(colnames(HCC))

############################################################
# 3. QC
############################################################

HCC[["percent.MT"]] <- PercentageFeatureSet(HCC, pattern = "^MT-")

HCC <- subset(HCC, subset = nFeature_RNA > 1000 & nFeature_RNA < 7500 & percent.MT < 3)

############################################################
# 4. Normalize, variable features, PCA, clustering, UMAP
############################################################

DefaultAssay(HCC) <- "RNA"
HCC <- NormalizeData(HCC, normalization.method = "LogNormalize", scale.factor = 10000)
HCC <- FindVariableFeatures(HCC, selection.method = "vst", nfeatures = 12000)
HCC <- ScaleData(HCC, features = rownames(HCC))
HCC <- RunPCA(HCC, features = VariableFeatures(HCC))


HCC <- FindNeighbors(HCC, reduction = "pca", dims = 1:15)
HCC <- FindClusters(HCC, resolution = 0.3)
HCC <- RunUMAP(HCC, dims = 1:15)


############################################################
# 5. Marker sets and broad healthy liver annotation
############################################################

marker_sets <- list(
  Hepatocyte = c("ALB", "APOA1", "APOA2", "APOB", "TTR", "TF", "HP", "FGB", "FGG", "KRT8", "KRT18", "EPCAM", "KRT19", "AFP"),
  T_NK = c("CD3D", "CD3E", "CD2", "TRAC", "NKG7", "GNLY", "PRF1", "GZMB", "KLRD1", "NCAM1"),
  CD8_T = c("CD8A", "CD8B", "GZMK", "GZMB", "PRF1", "NKG7"),
  CD4_T = c("CD4", "IL7R", "CCR7", "LTB"),
  Treg = c("FOXP3", "IL2RA", "CTLA4", "IKZF2", "TIGIT"),
  Exhausted_T = c("PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX", "CTLA4"),
  B_Plasma = c("MS4A1", "CD79A", "CD79B", "BANK1", "MZB1", "JCHAIN", "SDC1"),
  Myeloid = c("LYZ", "LST1", "S100A8", "S100A9", "FCGR3A", "CTSS", "CST3", "TYROBP"),
  Macrophage_Mono = c("CD68", "CD14", "FCGR3A", "MSR1", "MRC1", "MARCO", "C1QA", "C1QB", "APOE"),
  Dendritic = c("FCER1A", "CLEC10A", "CD1C", "LILRA4", "CLEC9A", "IRF8", "ITGAX"),
  Endothelial = c("PECAM1", "VWF", "KDR", "FLT1", "CLDN5", "ENG"),
  Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "ACTA2", "TAGLN", "PDGFRA")
)

for (nm in names(marker_sets)) HCC <- safe_add_score(HCC, marker_sets[[nm]], paste0(nm, "_Score"))

score_cols <- paste0(names(marker_sets), "_Score1")
score_cols <- score_cols[score_cols %in% colnames(HCC@meta.data)]
score_mat <- HCC@meta.data[, score_cols, drop = FALSE]
colnames(score_mat) <- sub("_Score1$", "", colnames(score_mat))

HCC$cell_type_broad <- apply(score_mat, 1, function(x) {
  if (all(is.na(x))) return("Unassigned")
  names(which.max(x))
})

HCC$cell_compartment <- dplyr::case_when(
  HCC$cell_type_broad == "Hepatocyte" ~ "Hepatocyte",
  HCC$cell_type_broad %in% c("T_NK", "CD8_T", "CD4_T", "Treg", "Exhausted_T") ~ "T_NK",
  HCC$cell_type_broad %in% c("Myeloid", "Macrophage_Mono", "Dendritic") ~ "Myeloid_DC",
  HCC$cell_type_broad == "B_Plasma" ~ "B_Plasma",
  HCC$cell_type_broad %in% c("Endothelial", "Fibroblast") ~ "Stromal",
  TRUE ~ "Other"
)


############################################################
# 6. Add CCT3 and pathway scores
############################################################

CCT_module <- c("TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT6B", "CCT7", "CCT8")
HSP_module <- c("HSP90AA1", "HSP90AB1", "HSPA1A", "HSPA1B", "HSPA8", "HSPB1", "HSPD1", "HSPE1", "DNAJA1", "DNAJB1", "DNAJC7")
IFNG_response <- c("STAT1", "IRF1", "CXCL9", "CXCL10", "CXCL11", "GBP1", "GBP2", "GBP5", "IFIT1", "IFIT2", "IFIT3", "ISG15")
MHC_I <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP", "NLRC5", "PSMB8", "PSMB9")
MHC_II <- c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA")
Chemokine_recruitment <- c("CXCL9", "CXCL10", "CXCL11", "CCL2", "CCL5", "CCL20", "CXCL16")
Inflammatory_NFKB <- c("NFKB1", "RELA", "TNFAIP3", "NFKBIA", "CXCL8", "IL6", "CCL2", "ICAM1")
Immune_suppression <- c("TGFB1", "VEGFA", "LGALS9", "CD274", "PDCD1LG2", "NT5E", "ENTPD1", "MIF", "SERPINE1")
EMT_Angiogenesis <- c("VIM", "FN1", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "VEGFA", "KDR", "FLT1", "ANGPT2")

pathway_sets <- list(
  CCT_module = CCT_module, HSP_module = HSP_module, IFNG_response = IFNG_response,
  MHC_I = MHC_I, MHC_II = MHC_II, Chemokine_recruitment = Chemokine_recruitment,
  Inflammatory_NFKB = Inflammatory_NFKB, Immune_suppression = Immune_suppression,
  EMT_Angiogenesis = EMT_Angiogenesis
)

for (nm in names(pathway_sets)) HCC <- safe_add_score(HCC, pathway_sets[[nm]], paste0(nm, "_Score"))

score_rename <- paste0(names(pathway_sets), "_Score1")
names(score_rename) <- paste0(names(pathway_sets), "_Score")
for (clean_nm in names(score_rename)) {
  old_nm <- score_rename[[clean_nm]]
  if (old_nm %in% colnames(HCC@meta.data)) HCC[[clean_nm]] <- HCC[[old_nm]][, 1]
}

if (!("CCT3" %in% rownames(HCC))) stop("CCT3 is not present in the expression matrix. Check gene symbols.")


############################################################
# 7. CCT3 expression across healthy liver cell states
############################################################

cct3_df <- FetchData(HCC, vars = c("CCT3", "cell_type_broad", "cell_compartment", "sample_id"))
cct3_df$cell_type_broad <- factor(cct3_df$cell_type_broad)
cct3_global_p <- safe_kruskal_p(cct3_df$CCT3, cct3_df$cell_type_broad)
reference_group <- "Hepatocyte"
celltype_levels <- levels(cct3_df$cell_type_broad)

cct3_pairwise_vs_hep <- lapply(celltype_levels, function(ct) {
  x <- cct3_df$CCT3[cct3_df$cell_type_broad == reference_group]
  y <- cct3_df$CCT3[cct3_df$cell_type_broad == ct]
  data.frame(comparison = paste(reference_group, "vs", ct), cell_type_broad = ct, p_value = if (ct == reference_group) NA_real_ else safe_wilcox_vec(x, y))
}) %>% bind_rows() %>% mutate(
  FDR = p.adjust(p_value, method = "BH"),
  significance = ifelse(cell_type_broad == reference_group, "Ref", p_to_stars(FDR)),
  p_label = ifelse(cell_type_broad == reference_group, "Ref", paste0(significance, "\nFDR=", format.pval(FDR, digits = 2, eps = 1e-99)))
)


ymax_cct3 <- max(cct3_df$CCT3, na.rm = TRUE)
y_label_cct3 <- ifelse(is.finite(ymax_cct3), ymax_cct3 * 1.08, 1)
cct3_pairwise_vs_hep$y_pos <- y_label_cct3


cct3_by_celltype <- cct3_df %>%
  group_by(cell_type_broad, cell_compartment) %>%
  summarise(n_cells = n(), mean_CCT3 = mean(CCT3, na.rm = TRUE), median_CCT3 = median(CCT3, na.rm = TRUE), q25_CCT3 = quantile(CCT3, 0.25, na.rm = TRUE), q75_CCT3 = quantile(CCT3, 0.75, na.rm = TRUE), percent_CCT3_positive = mean(CCT3 > 0, na.rm = TRUE) * 100, .groups = "drop") %>%
  arrange(desc(mean_CCT3))

############################################################
# 8. Healthy hepatocyte CCT3 grouping
############################################################

hepatocyte_cells <- WhichCells(HCC, expression = cell_type_broad == "Hepatocyte")
if (length(hepatocyte_cells) < 20) stop("Fewer than 20 hepatocyte cells were assigned. Check marker-based annotation.")
hep <- subset(HCC, cells = hepatocyte_cells)

hep_cct3 <- FetchData(hep, vars = c("CCT3", "CCT_module_Score", "HSP_module_Score", "sample_id", "seurat_clusters")) %>% rownames_to_column("cell_barcode")
hep_cct3_summary <- hep_cct3 %>% summarise(n_hepatocyte_cells = n(), mean_CCT3 = mean(CCT3, na.rm = TRUE), median_CCT3 = median(CCT3, na.rm = TRUE), q25_CCT3 = quantile(CCT3, 0.25, na.rm = TRUE), q75_CCT3 = quantile(CCT3, 0.75, na.rm = TRUE), percent_CCT3_positive = mean(CCT3 > 0, na.rm = TRUE) * 100, mean_CCT_module = mean(CCT_module_Score, na.rm = TRUE), mean_HSP_module = mean(HSP_module_Score, na.rm = TRUE))
hep_cct3_by_sample <- hep_cct3 %>% group_by(sample_id) %>% summarise(n_hepatocyte_cells = n(), mean_CCT3 = mean(CCT3, na.rm = TRUE), median_CCT3 = median(CCT3, na.rm = TRUE), percent_CCT3_positive = mean(CCT3 > 0, na.rm = TRUE) * 100, mean_CCT_module = mean(CCT_module_Score, na.rm = TRUE), mean_HSP_module = mean(HSP_module_Score, na.rm = TRUE), .groups = "drop")

if (nrow(hep_cct3_by_sample) >= 2 && length(unique(hep_cct3_by_sample$mean_CCT3)) >= 2) {
  hep_cct3_by_sample <- hep_cct3_by_sample %>% mutate(hepatocyte_CCT3_sample_group = ifelse(mean_CCT3 >= median(mean_CCT3, na.rm = TRUE), "High_hepatocyte_CCT3_sample", "Low_hepatocyte_CCT3_sample"))
} else {
  warning("Fewer than two healthy liver samples or insufficient between-sample CCT3 variation. NicheNet receiver DE may be skipped.")
  hep_cct3_by_sample$hepatocyte_CCT3_sample_group <- "Single_or_unresolved_hepatocyte_CCT3_sample"
}

sample_group_map <- hep_cct3_by_sample %>% select(sample_id, hepatocyte_CCT3_sample_group)
HCC@meta.data <- HCC@meta.data %>% rownames_to_column("cell_barcode") %>% left_join(sample_group_map, by = "sample_id") %>% column_to_rownames("cell_barcode")


hep$CCT3_group <- make_cct3_groups(FetchData(hep, vars = "CCT3")$CCT3)
message("CCT3_group distribution in healthy hepatocytes:")
print(table(hep$CCT3_group, useNA = "ifany"))

HCC$CCT3_hepatocyte_group <- NA_character_
HCC$CCT3_hepatocyte_group[colnames(hep)] <- as.character(hep$CCT3_group)


############################################################
# 9. Pathway scores in CCT3-high versus CCT3-low healthy hepatocytes
############################################################

pathway_score_cols <- paste0(names(pathway_sets), "_Score")
pathway_score_cols <- pathway_score_cols[pathway_score_cols %in% colnames(hep@meta.data)]

hep_pathway_df <- FetchData(hep, vars = c("CCT3", "CCT3_group", pathway_score_cols)) %>%
  rownames_to_column("cell_barcode") %>%
  filter(as.character(CCT3_group) %in% c("CCT3_high_Q4", "CCT3_low_Q1")) %>%
  mutate(CCT3_group = droplevels(factor(as.character(CCT3_group), levels = c("CCT3_low_Q1", "CCT3_high_Q4"))))

pathway_tests <- lapply(pathway_score_cols, function(score) {
  x <- hep_pathway_df[[score]][hep_pathway_df$CCT3_group == "CCT3_high_Q4"]
  y <- hep_pathway_df[[score]][hep_pathway_df$CCT3_group == "CCT3_low_Q1"]
  p <- safe_wilcox_vec(x, y)
  data.frame(pathway = score, n_high = sum(is.finite(x)), n_low = sum(is.finite(y)), mean_high = mean(x, na.rm = TRUE), mean_low = mean(y, na.rm = TRUE), median_high = median(x, na.rm = TRUE), median_low = median(y, na.rm = TRUE), delta_high_minus_low = mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE), p_value = p)
}) %>% bind_rows() %>% mutate(FDR = p.adjust(p_value, method = "BH"), significance = p_to_stars(FDR), p_label = paste0(significance, "\nFDR=", format.pval(FDR, digits = 2, eps = 1e-99))) %>% arrange(FDR)

############################################################
# 10. Differential expression: CCT3-high vs CCT3-low healthy hepatocytes
############################################################

Idents(hep) <- hep$CCT3_group
hep_de <- safe_find_markers(hep, ident_1 = "CCT3_high_Q4", ident_2 = "CCT3_low_Q1") %>% arrange(p_val_adj)

############################################################
# 11. Sample-level CCT3 versus healthy liver compartment fractions
############################################################

cell_counts_sample <- HCC@meta.data %>% rownames_to_column("cell_barcode") %>% count(sample_id, cell_compartment, name = "n_cells") %>% group_by(sample_id) %>% mutate(total_cells = sum(n_cells), fraction = n_cells / total_cells) %>% ungroup()
cell_fraction_wide <- cell_counts_sample %>% select(sample_id, cell_compartment, fraction) %>% pivot_wider(names_from = cell_compartment, values_from = fraction, values_fill = 0)

hep_sample_metrics <- FetchData(hep, vars = c("CCT3", "CCT_module_Score", "HSP_module_Score", "sample_id", pathway_score_cols)) %>% group_by(sample_id) %>% summarise(mean_hepatocyte_CCT3 = mean(CCT3, na.rm = TRUE), median_hepatocyte_CCT3 = median(CCT3, na.rm = TRUE), percent_CCT3_positive_hepatocyte = mean(CCT3 > 0, na.rm = TRUE) * 100, mean_CCT_module_hepatocyte = mean(CCT_module_Score, na.rm = TRUE), mean_HSP_module_hepatocyte = mean(HSP_module_Score, na.rm = TRUE), across(all_of(pathway_score_cols), ~ mean(.x, na.rm = TRUE), .names = "mean_hepatocyte_{.col}"), n_hepatocyte_cells = n(), .groups = "drop")

sample_validation <- left_join(hep_sample_metrics, cell_fraction_wide, by = "sample_id")

fraction_cols <- setdiff(colnames(cell_fraction_wide), "sample_id")
if (length(fraction_cols) > 0) {
  cor_fraction <- lapply(fraction_cols, function(fr) {
    res <- safe_cor_test(sample_validation$mean_hepatocyte_CCT3, sample_validation[[fr]])
    data.frame(cell_compartment = fr, n_samples = res$n, spearman_rho = res$rho, p_value = res$p_value)
  }) %>% bind_rows() %>% mutate(FDR = p.adjust(p_value, method = "BH"), significance = p_to_stars(FDR), p_label = paste0(significance, "\nFDR=", format.pval(FDR, digits = 2, eps = 1e-99))) %>% arrange(spearman_rho)
} else {
  cor_fraction <- tibble(cell_compartment = character(), n_samples = integer(), spearman_rho = numeric(), p_value = numeric(), FDR = numeric(), significance = character(), p_label = character())
}

############################################################
# 12. NicheNet: healthy CCT3-high hepatocyte ligands -> immune/stromal receivers
############################################################

message("\nLoading NicheNet prior model...")
nn <- load_nichenet_prior()
ligand_target_matrix <- nn$ligand_target_matrix
lr_network <- nn$lr_network
weighted_networks <- nn$weighted_networks
expr_mat <- get_assay_data_safe(HCC, slot_use = "data")

all_ligands <- intersect(unique(lr_network$ligand), rownames(HCC))
all_ligands <- intersect(all_ligands, hcc_reference_ligands)
all_ligands <- keep_hcc_reference_order(all_ligands)

if (length(all_ligands) < 5) {
  stop("Too few HCC-reference ligands are present in the healthy liver object. Check gene symbols or hcc_reference_ligands.")
}

hcc_reference_ligand_coverage <- tibble(
  ligand = hcc_reference_ligands,
  present_in_healthy_object = ligand %in% rownames(HCC),
  present_in_NicheNet_lr_network = ligand %in% unique(lr_network$ligand),
  used_in_healthy_NicheNet = ligand %in% all_ligands
)


all_receptors <- intersect(unique(lr_network$receptor), rownames(HCC))
all_receiver_states <- intersect(receiver_states_for_nichenet, unique(HCC$cell_type_broad))

hcc_reference_lr_available_tbl <- hcc_reference_lr_pairs_tbl %>%
  mutate(
    ligand_present_in_healthy_object = ligand %in% rownames(HCC),
    receptor_present_in_healthy_object = receptor %in% rownames(HCC)
  ) %>%
  left_join(
    lr_network %>% mutate(present_in_NicheNet_lr_network = TRUE),
    by = c("ligand", "receptor")
  ) %>%
  mutate(
    present_in_NicheNet_lr_network = ifelse(is.na(present_in_NicheNet_lr_network), FALSE, present_in_NicheNet_lr_network),
    usable_in_healthy_lr_plots = ligand_present_in_healthy_object & receptor_present_in_healthy_object & present_in_NicheNet_lr_network
  )


hep_high_cells <- colnames(hep)[hep$CCT3_group == "CCT3_high_Q4"]
hep_low_cells <- colnames(hep)[hep$CCT3_group == "CCT3_low_Q1"]

sender_ligand_expr_high <- mean_expression(expr_mat, hep_high_cells, all_ligands) %>% rename(ligand = gene, ligand_mean_CCT3_high_hep = mean_expr)
sender_ligand_expr_low <- mean_expression(expr_mat, hep_low_cells, all_ligands) %>% rename(ligand = gene, ligand_mean_CCT3_low_hep = mean_expr)
sender_ligand_pct_high <- pct_expressed(expr_mat, hep_high_cells, all_ligands) %>% rename(ligand = gene, ligand_pct_CCT3_high_hep = pct)
sender_ligand_pct_low <- pct_expressed(expr_mat, hep_low_cells, all_ligands) %>% rename(ligand = gene, ligand_pct_CCT3_low_hep = pct)

sender_ligand_stats <- lapply(all_ligands, function(lig) {
  high_vals <- as.numeric(expr_mat[lig, hep_high_cells, drop = TRUE])
  low_vals <- as.numeric(expr_mat[lig, hep_low_cells, drop = TRUE])
  data.frame(ligand = lig, ligand_p_value_high_vs_low = safe_wilcox_vec(high_vals, low_vals))
}) %>% bind_rows() %>% mutate(ligand_FDR_high_vs_low = p.adjust(ligand_p_value_high_vs_low, method = "BH"))

sender_ligand_program <- sender_ligand_expr_high %>% left_join(sender_ligand_expr_low, by = "ligand") %>% left_join(sender_ligand_pct_high, by = "ligand") %>% left_join(sender_ligand_pct_low, by = "ligand") %>% left_join(sender_ligand_stats, by = "ligand") %>% mutate(ligand_delta_high_minus_low = ligand_mean_CCT3_high_hep - ligand_mean_CCT3_low_hep, ligand_log2FC_high_vs_low = log2((ligand_mean_CCT3_high_hep + 1e-6) / (ligand_mean_CCT3_low_hep + 1e-6)), ligand_significance = p_to_stars(ligand_FDR_high_vs_low)) %>% arrange(desc(ligand_delta_high_minus_low))

nichenet_results_all <- list(); receiver_de_all <- list(); ligand_receptor_state_all <- list(); ligand_target_links_all <- list(); nichenet_null_all <- list()

if (!("hepatocyte_CCT3_sample_group" %in% colnames(HCC@meta.data)) || length(unique(na.omit(HCC$hepatocyte_CCT3_sample_group))) < 2) {
  warning("Healthy liver has insufficient sample-level high/low hepatocyte-CCT3 groups. NicheNet receiver differential-expression ligand activity will be skipped.")
} else {
  for (receiver_state in all_receiver_states) {
    message("Running healthy-control NicheNet for receiver state: ", receiver_state)
    receiver_cells <- colnames(HCC)[HCC$cell_type_broad == receiver_state]
    receiver_meta <- HCC@meta.data[receiver_cells, , drop = FALSE]
    receiver_cells_high_sender <- rownames(receiver_meta)[receiver_meta$hepatocyte_CCT3_sample_group == "High_hepatocyte_CCT3_sample"]
    receiver_cells_low_sender <- rownames(receiver_meta)[receiver_meta$hepatocyte_CCT3_sample_group == "Low_hepatocyte_CCT3_sample"]
    if (length(receiver_cells_high_sender) < min_cells_per_receiver_group || length(receiver_cells_low_sender) < min_cells_per_receiver_group) {
      warning("Skipping ", receiver_state, ": insufficient receiver cells in high/low healthy hepatocyte-CCT3 sample groups. High=", length(receiver_cells_high_sender), ", Low=", length(receiver_cells_low_sender))
      next
    }
    receiver_obj <- subset(HCC, cells = c(receiver_cells_high_sender, receiver_cells_low_sender))
    receiver_obj$nichenet_condition <- factor(receiver_obj$hepatocyte_CCT3_sample_group, levels = c("Low_hepatocyte_CCT3_sample", "High_hepatocyte_CCT3_sample"))
    Idents(receiver_obj) <- receiver_obj$nichenet_condition
    receiver_de <- safe_find_markers(receiver_obj, ident_1 = "High_hepatocyte_CCT3_sample", ident_2 = "Low_hepatocyte_CCT3_sample") %>% mutate(receiver_state = receiver_state) %>% arrange(p_val_adj)
    receiver_de_all[[receiver_state]] <- receiver_de
    geneset_oi <- receiver_de %>% filter(is.finite(avg_log2FC), avg_log2FC > min_logfc_receiver, p_val_adj <= receiver_fdr_cutoff) %>% arrange(p_val_adj, desc(avg_log2FC)) %>% pull(gene) %>% unique()
    if (length(geneset_oi) < 10) geneset_oi <- receiver_de %>% filter(is.finite(avg_log2FC), avg_log2FC > 0) %>% arrange(p_val_adj, desc(avg_log2FC)) %>% slice_head(n = max_receiver_geneset_size) %>% pull(gene) %>% unique() else geneset_oi <- head(geneset_oi, max_receiver_geneset_size)
    background_expressed_genes <- get_expressed_genes(HCC, cells = receiver_cells, pct_cutoff = min_pct_expressed)
    expressed_receptors_receiver <- get_expressed_genes(HCC, cells = receiver_cells, pct_cutoff = min_pct_expressed) %>% intersect(all_receptors)
    expressed_ligands_sender <- sender_ligand_program %>% filter(ligand_pct_CCT3_high_hep >= min_pct_expressed) %>% pull(ligand) %>% unique()
    receptor_supported_ligands <- lr_network %>% filter(receptor %in% expressed_receptors_receiver) %>% pull(ligand) %>% unique()
    potential_ligands <- intersect(expressed_ligands_sender, receptor_supported_ligands)
    potential_ligands <- intersect(potential_ligands, colnames(ligand_target_matrix))
    if (length(geneset_oi) < 5 || length(background_expressed_genes) < 20 || length(potential_ligands) < 3) {
      warning("Skipping healthy NicheNet ligand activity for ", receiver_state, ". geneset=", length(geneset_oi), ", background=", length(background_expressed_genes), ", potential_ligands=", length(potential_ligands))
      next
    }
    ligand_activities_raw <- nichenetr::predict_ligand_activities(
      geneset = geneset_oi,
      background_expressed_genes = background_expressed_genes,
      ligand_target_matrix = ligand_target_matrix,
      potential_ligands = potential_ligands
    )

    ligand_activities_pre_sig <- standardize_ligand_activity_output(ligand_activities_raw) %>%
      arrange(desc(pearson)) %>%
      mutate(
        rank = row_number(),
        receiver_state = receiver_state,
        n_receiver_target_genes = length(geneset_oi),
        n_background_expressed_genes = length(background_expressed_genes),
        n_potential_ligands = length(potential_ligands)
      )

    sig_out <- compute_nichenet_empirical_significance(
      ligand_activities = ligand_activities_pre_sig,
      geneset_oi = geneset_oi,
      background_expressed_genes = background_expressed_genes,
      ligand_target_matrix = ligand_target_matrix,
      potential_ligands = potential_ligands,
      receiver_state = receiver_state,
      n_permutations = n_nichenet_permutations,
      seed = nichenet_empirical_seed + match(receiver_state, all_receiver_states)
    )

    ligand_activities <- sig_out$ligand_activities %>%
      arrange(desc(pearson)) %>%
      mutate(rank = row_number()) %>%
      left_join(sender_ligand_program, by = "ligand")

    nichenet_results_all[[receiver_state]] <- ligand_activities
    nichenet_null_all[[receiver_state]] <- sig_out$null_distribution
    top_ligands <- ligand_activities %>% slice_head(n = n_top_ligands) %>% pull(ligand) %>% unique()

    # Direct-comparison LR table:
    # use the complete fixed HCC-reference LR pair universe for every healthy receiver state.
    # Do NOT drop pairs simply because the receptor is low/undetected in healthy liver;
    # missing or non-expressed receptors are retained with receptor_pct_receiver = 0.
    # This makes 18B/18C directly comparable to the HCC NicheNet SVGs.
    lr_state <- hcc_reference_lr_pairs_tbl %>%
      semi_join(lr_network, by = c("ligand", "receptor"))

    if (nrow(lr_state) > 0) {
      receptor_expr <- mean_expression(
        expr_mat,
        receiver_cells,
        unique(lr_state$receptor)
      ) %>%
        rename(receptor = gene, receptor_mean_receiver = mean_expr)

      receptor_pct <- pct_expressed(
        expr_mat,
        receiver_cells,
        unique(lr_state$receptor)
      ) %>%
        rename(receptor = gene, receptor_pct_receiver = pct)

      lr_state <- lr_state %>%
        left_join(
          ligand_activities %>%
            select(ligand, pearson, aupr, auroc, rank,
                   empirical_p_value, empirical_FDR, NicheNet_significance),
          by = "ligand"
        ) %>%
        left_join(sender_ligand_program, by = "ligand") %>%
        left_join(receptor_expr, by = "receptor") %>%
        left_join(receptor_pct, by = "receptor") %>%
        mutate(
          receiver_state = .env$receiver_state,
          receptor_mean_receiver = dplyr::coalesce(receptor_mean_receiver, 0),
          receptor_pct_receiver = dplyr::coalesce(receptor_pct_receiver, 0),
          ligand_mean_CCT3_high_hep = dplyr::coalesce(ligand_mean_CCT3_high_hep, 0),
          ligand_mean_CCT3_low_hep = dplyr::coalesce(ligand_mean_CCT3_low_hep, 0),
          LR_score_high_sender = ligand_mean_CCT3_high_hep * receptor_mean_receiver,
          LR_score_low_sender = ligand_mean_CCT3_low_hep * receptor_mean_receiver,
          LR_delta_high_minus_low = LR_score_high_sender - LR_score_low_sender,
          pair = paste0(ligand, "-", receptor),
          pair_with_rank = ifelse(
            is.finite(rank),
            paste0(ligand, "-", receptor, " (L", rank, ")"),
            paste0(ligand, "-", receptor, " (not prioritized)")
          )
        ) %>%
        mutate(
          pair = factor(pair, levels = hcc_reference_lr_pairs)
        ) %>%
        arrange(pair)

      ligand_receptor_state_all[[receiver_state]] <- lr_state
    }
    target_genes_use <- intersect(geneset_oi, rownames(ligand_target_matrix))
    if (length(target_genes_use) > 0 && length(top_ligands) > 0) {
      ligand_target_df <- tryCatch({ nichenetr::get_weighted_ligand_target_links(ligands = top_ligands, geneset = target_genes_use, ligand_target_matrix = ligand_target_matrix, n = n_top_targets_per_ligand) %>% standardize_ligand_target_links() %>% mutate(receiver_state = receiver_state) }, error = function(e) { warning("Could not retrieve healthy ligand-target links for ", receiver_state, ": ", e$message); tibble() })
      ligand_target_links_all[[receiver_state]] <- ligand_target_df
    }
  }
}

nichenet_ligand_activities <- bind_rows(nichenet_results_all)
receiver_de_table <- bind_rows(receiver_de_all)
lr_state_table <- bind_rows(ligand_receptor_state_all)
ligand_target_links_table <- bind_rows(ligand_target_links_all)
nichenet_null_distribution <- bind_rows(nichenet_null_all)

if (nrow(nichenet_ligand_activities) == 0) nichenet_ligand_activities <- tibble(ligand = character(), pearson = numeric(), auroc = numeric(), aupr = numeric(), rank = integer(), receiver_state = character(), n_receiver_target_genes = integer(), n_background_expressed_genes = integer(), n_potential_ligands = integer(), empirical_p_value = numeric(), empirical_FDR = numeric(), null_mean_pearson = numeric(), null_sd_pearson = numeric(), z_pearson = numeric(), n_empirical_permutations = integer(), NicheNet_significance = character())
if (nrow(receiver_de_table) == 0) receiver_de_table <- tibble(gene = character(), avg_log2FC = numeric(), p_val = numeric(), p_val_adj = numeric(), receiver_state = character())
if (nrow(lr_state_table) == 0) lr_state_table <- tibble(receiver_state = character(), ligand = character(), receptor = character(), pearson = numeric(), aupr = numeric(), auroc = numeric(), rank = integer(), empirical_p_value = numeric(), empirical_FDR = numeric(), NicheNet_significance = character(), receptor_mean_receiver = numeric(), receptor_pct_receiver = numeric(), LR_score_high_sender = numeric(), LR_score_low_sender = numeric(), LR_delta_high_minus_low = numeric(), pair = character(), pair_with_rank = character())
if (nrow(ligand_target_links_table) == 0) ligand_target_links_table <- tibble(ligand = character(), target = character(), weight = numeric(), receiver_state = character())


if (nrow(lr_state_table) > 0) {
  receiver_state_to_compartment <- HCC@meta.data %>% distinct(cell_type_broad, cell_compartment) %>% filter(cell_type_broad %in% unique(lr_state_table$receiver_state))
  lr_compartment_summary <- lr_state_table %>% left_join(receiver_state_to_compartment, by = c("receiver_state" = "cell_type_broad")) %>% group_by(cell_compartment, ligand, receptor, pair) %>% summarise(mean_ligand_activity_pearson = mean(pearson, na.rm = TRUE), best_ligand_rank = min(rank, na.rm = TRUE), best_empirical_FDR = min(empirical_FDR, na.rm = TRUE), mean_LR_delta_high_minus_low = mean(LR_delta_high_minus_low, na.rm = TRUE), mean_LR_score_high_sender = mean(LR_score_high_sender, na.rm = TRUE), mean_receptor_pct_receiver = mean(receptor_pct_receiver, na.rm = TRUE), receiver_states = paste(unique(receiver_state), collapse = ";"), .groups = "drop") %>% mutate(best_empirical_FDR = ifelse(is.infinite(best_empirical_FDR), NA_real_, best_empirical_FDR), NicheNet_significance = p_to_stars(best_empirical_FDR)) %>% arrange(best_ligand_rank, desc(mean_ligand_activity_pearson), desc(abs(mean_LR_delta_high_minus_low)))
} else {
  lr_compartment_summary <- tibble(cell_compartment = character(), ligand = character(), receptor = character(), pair = character(), mean_ligand_activity_pearson = numeric(), best_ligand_rank = integer(), best_empirical_FDR = numeric(), NicheNet_significance = character(), mean_LR_delta_high_minus_low = numeric(), mean_LR_score_high_sender = numeric(), mean_receptor_pct_receiver = numeric(), receiver_states = character())
}

############################################################
# 14. CCT3 effect on healthy hepatocyte-derived ligands
############################################################

message("\nRunning healthy CCT3 effect-on-hepatocyte-ligand analysis...")
all_nichenet_ligands <- intersect(unique(lr_network$ligand), hcc_reference_ligands)
immune_cold_ligands <- c("CD274", "PDCD1LG2", "LGALS9", "TGFB1", "VEGFA", "MIF", "CCL2", "CCL5", "CXCL9", "CXCL10", "CXCL11", "CXCL16", "ICAM1", "SERPINE1", "TNFSF10", "TNFSF14", "NECTIN2", "PVR", "HLA-A", "HLA-B", "HLA-C", "B2M", "NT5E", "DKK1", "CCL21", "SOSTDC1", "BMP2", "GDF5")
candidate_ligands <- intersect(all_nichenet_ligands, rownames(hep))
if (length(candidate_ligands) < 5) stop("Too few NicheNet ligands detected in healthy hepatocyte object.")
message("Healthy hepatocyte candidate ligands detected: ", length(candidate_ligands))

hep_vars <- unique(c("CCT3", candidate_ligands, "sample_id", "CCT3_group", "nCount_RNA", "nFeature_RNA", "percent.MT"))
hep_vars <- hep_vars[hep_vars %in% c(rownames(hep), colnames(hep@meta.data))]
hep_ligand_df <- FetchData(hep, vars = hep_vars) %>% rownames_to_column("cell_barcode")
if (!("percent.MT" %in% colnames(hep_ligand_df))) hep_ligand_df$percent.MT <- 0
if (!("nCount_RNA" %in% colnames(hep_ligand_df))) hep_ligand_df$nCount_RNA <- NA_real_
if (!("nFeature_RNA" %in% colnames(hep_ligand_df))) hep_ligand_df$nFeature_RNA <- NA_real_
candidate_ligands <- candidate_ligands[candidate_ligands %in% colnames(hep_ligand_df)]

hep_high_low_lig_df <- hep_ligand_df %>% filter(as.character(CCT3_group) %in% c("CCT3_low_Q1", "CCT3_high_Q4")) %>% mutate(CCT3_group = factor(as.character(CCT3_group), levels = c("CCT3_low_Q1", "CCT3_high_Q4")))

ligand_high_low_tests <- lapply(candidate_ligands, function(lig) {
  high_vals <- hep_high_low_lig_df %>% filter(CCT3_group == "CCT3_high_Q4") %>% pull(all_of(lig))
  low_vals <- hep_high_low_lig_df %>% filter(CCT3_group == "CCT3_low_Q1") %>% pull(all_of(lig))
  p_val <- safe_wilcox_vec(high_vals, low_vals)
  tibble(ligand = lig, mean_CCT3_high = mean(high_vals, na.rm = TRUE), mean_CCT3_low = mean(low_vals, na.rm = TRUE), median_CCT3_high = median(high_vals, na.rm = TRUE), median_CCT3_low = median(low_vals, na.rm = TRUE), pct_positive_CCT3_high = safe_pct_positive(high_vals), pct_positive_CCT3_low = safe_pct_positive(low_vals), delta_high_minus_low = mean(high_vals, na.rm = TRUE) - mean(low_vals, na.rm = TRUE), log2FC_high_vs_low = log2((mean(high_vals, na.rm = TRUE) + 1e-6) / (mean(low_vals, na.rm = TRUE) + 1e-6)), wilcox_p_value = p_val)
}) %>% bind_rows() %>% mutate(wilcox_FDR = p.adjust(wilcox_p_value, method = "BH"), high_vs_low_significance = p_to_stars(wilcox_FDR))

ligand_cct3_lm_tests <- lapply(candidate_ligands, function(lig) safe_lm_ligand(hep_ligand_df, lig) %>% mutate(ligand = lig)) %>% bind_rows() %>% mutate(lm_FDR = p.adjust(p_value_CCT3, method = "BH"), lm_significance = p_to_stars(lm_FDR))
ligand_cct3_cor_tests <- lapply(candidate_ligands, function(lig) safe_spearman_ligand(hep_ligand_df$CCT3, hep_ligand_df[[lig]]) %>% mutate(ligand = lig)) %>% bind_rows() %>% mutate(spearman_FDR = p.adjust(p_value, method = "BH"), spearman_significance = p_to_stars(spearman_FDR)) %>% rename(spearman_n_cells = n, spearman_rho = rho, spearman_p_value = p_value)

sample_ligand_means <- hep_ligand_df %>% group_by(sample_id) %>% summarise(n_hepatocyte_cells = n(), mean_hepatocyte_CCT3 = mean(CCT3, na.rm = TRUE), across(all_of(candidate_ligands), ~ mean(.x, na.rm = TRUE), .names = "mean_ligand_{.col}"), .groups = "drop")
sample_ligand_cols <- paste0("mean_ligand_", candidate_ligands)
sample_ligand_cols <- sample_ligand_cols[sample_ligand_cols %in% colnames(sample_ligand_means)]
sample_ligand_cor_tests <- lapply(sample_ligand_cols, function(lig_col) {
  lig <- sub("^mean_ligand_", "", lig_col)
  safe_sample_ligand_cor(sample_ligand_means, lig_col) %>% mutate(ligand = lig)
}) %>% bind_rows() %>% mutate(sample_FDR = p.adjust(sample_p_value, method = "BH"), sample_significance = p_to_stars(sample_FDR))

cct3_effect_on_ligands <- ligand_high_low_tests %>% left_join(ligand_cct3_lm_tests, by = "ligand") %>% left_join(ligand_cct3_cor_tests, by = "ligand") %>% left_join(sample_ligand_cor_tests, by = "ligand") %>% mutate(immune_cold_candidate = ligand %in% immune_cold_ligands, direction_high_vs_low = case_when(is.finite(delta_high_minus_low) & delta_high_minus_low > 0 ~ "Higher_in_CCT3_high_hepatocytes", is.finite(delta_high_minus_low) & delta_high_minus_low < 0 ~ "Lower_in_CCT3_high_hepatocytes", TRUE ~ "No_direction"), direction_lm = case_when(is.finite(beta_CCT3) & beta_CCT3 > 0 ~ "Positive_CCT3_effect", is.finite(beta_CCT3) & beta_CCT3 < 0 ~ "Negative_CCT3_effect", TRUE ~ "No_direction"), direction_spearman = case_when(is.finite(spearman_rho) & spearman_rho > 0 ~ "Positive_CCT3_correlation", is.finite(spearman_rho) & spearman_rho < 0 ~ "Negative_CCT3_correlation", TRUE ~ "No_direction"), evidence_score = ifelse(is.finite(wilcox_FDR) & wilcox_FDR < 0.10 & delta_high_minus_low > 0, 1, 0) + ifelse(is.finite(lm_FDR) & lm_FDR < 0.10 & beta_CCT3 > 0, 1, 0) + ifelse(is.finite(spearman_FDR) & spearman_FDR < 0.10 & spearman_rho > 0, 1, 0) + ifelse(is.finite(sample_FDR) & sample_FDR < 0.10 & sample_rho > 0, 1, 0) + ifelse(immune_cold_candidate, 0.5, 0), CCT3_ligand_effect_class = case_when(evidence_score >= 3 ~ "Strong_positive_CCT3_associated_ligand", evidence_score >= 2 ~ "Moderate_positive_CCT3_associated_ligand", evidence_score >= 1 ~ "Weak_positive_CCT3_associated_ligand", TRUE ~ "Not_positive_CCT3_associated")) %>% arrange(desc(evidence_score), desc(beta_CCT3), desc(spearman_rho), wilcox_FDR)

if (nrow(nichenet_ligand_activities) > 0) {
  nn_support <- nichenet_ligand_activities %>%
    dplyr::select(receiver_state, ligand, pearson, aupr, auroc, rank, n_receiver_target_genes, n_potential_ligands, empirical_p_value, empirical_FDR, NicheNet_significance) %>%
    group_by(ligand) %>%
    summarise(
      best_nichenet_rank = min(rank, na.rm = TRUE),
      max_nichenet_pearson = max(pearson, na.rm = TRUE),
      mean_nichenet_pearson = mean(pearson, na.rm = TRUE),
      best_nichenet_empirical_FDR = min(empirical_FDR, na.rm = TRUE),
      n_receiver_states_supported = n_distinct(receiver_state),
      supported_receiver_states = paste(unique(receiver_state), collapse = ";"),
      significant_receiver_states = paste(unique(receiver_state[is.finite(empirical_FDR) & empirical_FDR < 0.05]), collapse = ";"),
      .groups = "drop"
    ) %>%
    mutate(
      best_nichenet_empirical_FDR = ifelse(is.infinite(best_nichenet_empirical_FDR), NA_real_, best_nichenet_empirical_FDR),
      nichenet_empirical_significance = p_to_stars(best_nichenet_empirical_FDR)
    )
  cct3_effect_on_ligands <- cct3_effect_on_ligands %>% left_join(nn_support, by = "ligand") %>% mutate(has_nichenet_support = !is.na(best_nichenet_rank), integrated_CCT3_ligand_NicheNet_score = evidence_score + ifelse(has_nichenet_support & best_nichenet_rank <= 10, 1, 0) + ifelse(has_nichenet_support & is.finite(max_nichenet_pearson), max_nichenet_pearson, 0)) %>% arrange(desc(integrated_CCT3_ligand_NicheNet_score), desc(evidence_score))
} else {
  cct3_effect_on_ligands <- cct3_effect_on_ligands %>%
    mutate(
      best_nichenet_rank = NA_real_,
      max_nichenet_pearson = NA_real_,
      mean_nichenet_pearson = NA_real_,
      best_nichenet_empirical_FDR = NA_real_,
      nichenet_empirical_significance = "NA",
      n_receiver_states_supported = NA_integer_,
      supported_receiver_states = NA_character_,
      significant_receiver_states = NA_character_,
      has_nichenet_support = FALSE,
      integrated_CCT3_ligand_NicheNet_score = evidence_score
    )
}

top_cct3_ligands <- cct3_effect_on_ligands %>% filter(CCT3_ligand_effect_class %in% c("Strong_positive_CCT3_associated_ligand", "Moderate_positive_CCT3_associated_ligand", "Weak_positive_CCT3_associated_ligand")) %>% arrange(desc(integrated_CCT3_ligand_NicheNet_score)) %>% slice_head(n = 30) %>% pull(ligand)
if (length(top_cct3_ligands) == 0) top_cct3_ligands <- cct3_effect_on_ligands %>% arrange(desc(integrated_CCT3_ligand_NicheNet_score)) %>% slice_head(n = 20) %>% pull(ligand)

receiver_cells_for_lr <- colnames(HCC)[HCC$cell_compartment %in% c("T_NK", "Myeloid_DC", "B_Plasma", "Stromal")]
receiver_expr_receptors <- unique(lr_network$receptor) %>% intersect(rownames(HCC))
expressed_receptors_receiver <- get_expressed_genes(HCC, cells = receiver_cells_for_lr, pct_cutoff = min_pct_expressed) %>% intersect(receiver_expr_receptors)

# For 19C, use the complete fixed HCC-reference LR pair universe.
# Do not filter by healthy receptor expression or by healthy CCT3-associated ligand status.
# This makes the healthy 19C plot structurally identical to the HCC 19C plot;
# absent/weak healthy evidence is represented as grey/zero-size/NA rather than dropped.
cct3_ligand_receptor_links <- hcc_reference_lr_pairs_tbl %>%
  semi_join(lr_network, by = c("ligand", "receptor"))

if (nrow(cct3_ligand_receptor_links) > 0) {
  receptor_state_expr <- lapply(unique(HCC$cell_type_broad), function(receiver_state) {
    cells_use <- colnames(HCC)[HCC$cell_type_broad == receiver_state]
    if (length(cells_use) < 5) return(NULL)
    receptors_use <- unique(cct3_ligand_receptor_links$receptor) %>% intersect(rownames(HCC))
    if (length(receptors_use) == 0) return(NULL)
    mean_expression(expr_mat, cells_use, receptors_use) %>%
      rename(receptor = gene, receptor_mean_receiver = mean_expr) %>%
      mutate(receiver_state = receiver_state)
  }) %>% bind_rows()

  receptor_state_pct <- lapply(unique(HCC$cell_type_broad), function(receiver_state) {
    cells_use <- colnames(HCC)[HCC$cell_type_broad == receiver_state]
    if (length(cells_use) < 5) return(NULL)
    receptors_use <- unique(cct3_ligand_receptor_links$receptor) %>% intersect(rownames(HCC))
    if (length(receptors_use) == 0) return(NULL)
    pct_expressed(expr_mat, cells_use, receptors_use) %>%
      rename(receptor = gene, receptor_pct_receiver = pct) %>%
      mutate(receiver_state = receiver_state)
  }) %>% bind_rows()

  receiver_state_compartment <- HCC@meta.data %>% distinct(cell_type_broad, cell_compartment)

  cct3_ligand_receptor_links <- cct3_ligand_receptor_links %>%
    left_join(
      cct3_effect_on_ligands %>%
        dplyr::select(
          ligand,
          beta_CCT3,
          lm_FDR,
          spearman_rho,
          spearman_FDR,
          delta_high_minus_low,
          wilcox_FDR,
          evidence_score,
          integrated_CCT3_ligand_NicheNet_score,
          CCT3_ligand_effect_class,
          immune_cold_candidate,
          best_nichenet_rank,
          max_nichenet_pearson,
          best_nichenet_empirical_FDR,
          nichenet_empirical_significance,
          supported_receiver_states,
          significant_receiver_states
        ),
      by = "ligand"
    ) %>%
    tidyr::crossing(receiver_state = unique(HCC$cell_type_broad)) %>%
    left_join(receiver_state_compartment, by = c("receiver_state" = "cell_type_broad")) %>%
    filter(cell_compartment %in% c("T_NK", "Myeloid_DC", "B_Plasma", "Stromal")) %>%
    left_join(receptor_state_expr, by = c("receiver_state", "receptor")) %>%
    left_join(receptor_state_pct, by = c("receiver_state", "receptor")) %>%
    mutate(
      receptor_mean_receiver = dplyr::coalesce(receptor_mean_receiver, 0),
      receptor_pct_receiver = dplyr::coalesce(receptor_pct_receiver, 0),
      beta_CCT3 = dplyr::coalesce(beta_CCT3, 0),
      integrated_CCT3_ligand_NicheNet_score = dplyr::coalesce(integrated_CCT3_ligand_NicheNet_score, 0),
      CCT3_ligand_effect_class = dplyr::coalesce(CCT3_ligand_effect_class, "Not_positive_CCT3_associated"),
      pair = paste0(ligand, "-", receptor),
      predicted_CCT3_effect_on_LR = beta_CCT3 * receptor_mean_receiver,
      predicted_CCT3_effect_on_LR_abs = abs(predicted_CCT3_effect_on_LR)
    ) %>%
    mutate(pair = factor(pair, levels = hcc_reference_lr_pairs)) %>%
    arrange(pair, cell_compartment)
} else {
  cct3_ligand_receptor_links <- tibble()
}
############################################################
# 19C. Healthy control:
# Exact HCC 19C ligand-receptor axes with CCT3 effect on ligand/LR
#
# Goal:
#   Generate a healthy-liver 19C figure that is structurally identical
#   to the HCC 19C SVG: the same ligand-receptor pairs, same order,
#   same receiver compartments, same dot-size logic, and fill showing
#   predicted CCT3 effect on the LR axis.
#
# Biological interpretation:
#   CCT3 is not treated as a ligand. CCT3 defines a hepatocyte sender
#   state. The plotted value is the predicted effect of hepatocyte CCT3
#   on a ligand-receptor axis:
#       beta_CCT3_for_ligand_expression × receptor_mean_in_receiver
#   In healthy liver this is evaluated for differences compared
#   with the HCC 19C plot.
############################################################

if (nrow(cct3_ligand_receptor_links) > 0) {

  complete_19c_grid <- tidyr::expand_grid(
    cell_compartment = factor(receiver_compartments_for_summary, levels = receiver_compartments_for_summary),
    pair = factor(hcc_reference_lr_pairs, levels = hcc_reference_lr_pairs)
  ) %>%
    mutate(pair_chr = as.character(pair)) %>%
    tidyr::separate(
      pair_chr,
      into = c("ligand", "receptor"),
      sep = "-",
      remove = FALSE,
      extra = "merge",
      fill = "right"
    ) %>%
    select(cell_compartment, ligand, receptor, pair)

  plot_lr_cct3 <- cct3_ligand_receptor_links %>%
    filter(pair %in% hcc_reference_lr_pairs) %>%
    group_by(cell_compartment, ligand, receptor, pair) %>%
    summarise(
      mean_predicted_CCT3_effect_on_LR = mean(predicted_CCT3_effect_on_LR, na.rm = TRUE),
      mean_receptor_pct_receiver = mean(receptor_pct_receiver, na.rm = TRUE),
      max_integrated_score = max(integrated_CCT3_ligand_NicheNet_score, na.rm = TRUE),
      best_nichenet_rank = suppressWarnings(min(best_nichenet_rank, na.rm = TRUE)),
      best_nichenet_empirical_FDR = suppressWarnings(min(best_nichenet_empirical_FDR, na.rm = TRUE)),
      CCT3_ligand_effect_class = first(CCT3_ligand_effect_class),
      supported_receiver_states = first(supported_receiver_states),
      significant_receiver_states = first(significant_receiver_states),
      .groups = "drop"
    ) %>%
    right_join(
      complete_19c_grid,
      by = c("cell_compartment", "ligand", "receptor", "pair")
    ) %>%
    mutate(
      mean_predicted_CCT3_effect_on_LR = dplyr::coalesce(mean_predicted_CCT3_effect_on_LR, 0),
      mean_receptor_pct_receiver = dplyr::coalesce(mean_receptor_pct_receiver, 0),
      max_integrated_score = dplyr::coalesce(max_integrated_score, 0),
      best_nichenet_rank = ifelse(is.infinite(best_nichenet_rank), NA_real_, best_nichenet_rank),
      best_nichenet_empirical_FDR = ifelse(is.infinite(best_nichenet_empirical_FDR), NA_real_, best_nichenet_empirical_FDR),
      CCT3_ligand_effect_class = dplyr::coalesce(CCT3_ligand_effect_class, "Not_positive_CCT3_associated"),
      nichenet_empirical_significance = p_to_stars(best_nichenet_empirical_FDR),
      star_label = ifelse(nichenet_empirical_significance %in% c("ns", "NA"), "", nichenet_empirical_significance),
      neglog10_best_empirical_FDR = safe_neglog10_fdr(best_nichenet_empirical_FDR, cap = 10),
      receptor_pct_percent = dplyr::coalesce(mean_receptor_pct_receiver, 0) * 100,
      FDR_label = format_fdr_label_short(best_nichenet_empirical_FDR, nichenet_empirical_significance),
      pair = factor(as.character(pair), levels = rev(hcc_reference_lr_pairs)),
      cell_compartment = factor(as.character(cell_compartment), levels = receiver_compartments_for_summary)
    ) %>%
    arrange(cell_compartment, pair)

  if (nrow(plot_lr_cct3) > 0) {

    p_lr_cct3 <- ggplot(plot_lr_cct3, aes(x = cell_compartment, y = pair)) +
      geom_point(
        aes(size = receptor_pct_percent, fill = mean_predicted_CCT3_effect_on_LR),
        shape = 21,
        color = "black",
        stroke = 0.25,
        alpha = 0.92
      ) +
      geom_text(
        aes(label = star_label),
        nudge_x = 0.28,
        size = 2.2,
        color = "black",
        lineheight = 0.75,
        na.rm = TRUE
      ) +
      scale_y_discrete(drop = FALSE) +
      scale_fill_gradientn(
        colors = pal_diverging_blue_yellow,
        name = "Predicted CCT3\neffect on LR",
        na.value = "grey85"
      ) +
      scale_size_continuous(
        name = "Receiver receptor %\nexpressed",
        range = c(1.2, 6.5),
        limits = c(0, 100),
        breaks = c(0, 10, 25, 50, 75, 100)
      ) +
      theme_publication(base_size = 10) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 5.8),
        plot.margin = margin(5.5, 105, 5.5, 5.5),
        legend.position = "right"
      ) +
      labs(
        title = "Healthy control: exact shared HCC-reference CCT3-associated LR axes",
        subtitle = paste0(
          "Dot fill = predicted CCT3 effect on LR; stars = empirical NicheNet FDR; size = receptor-positive fraction; permutations = ",
          n_nichenet_permutations
        ),
        x = "Receiver compartment",
        y = "Shared healthy/HCC ligand-receptor pair"
      )

  }
}

# Figure 6B has NINE visible LR rows, confirmed from the supplied PDF.
# DKK1-KREMEN1 is present between IFNG-IFNGR1 and COL4A5-ITGB1.
# Do not alter the analysis universe.
if (!exists("p_lr_cct3", inherits = FALSE)) stop("Original 19C plot data unavailable.")
figure_pairs <- c("HEBP1-FPR3", "PLA2G2A-ITGA4", "PLA2G2A-ITGB1", "C5-C5AR1",
                  "IFNG-IFNGR2", "IFNG-IFNGR1", "DKK1-KREMEN1",
                  "COL4A5-ITGB1", "COL4A5-CD47")
figure_compartments <- c("T_NK", "Myeloid_DC", "B_Plasma")
# Train the original ggplot2 scale on ALL pairs and ALL four compartments.
full_build <- ggplot_build(p_lr_cct3)
original_fill <- full_build$plot$scales$get_scales("fill")
original_limits <- original_fill$get_limits()
stopifnot(length(original_limits) == 2L, all(is.finite(original_limits)))
message("Original full 19C fill limits: ", paste(format(original_limits, digits = 12), collapse = ", "))
figure_data <- plot_lr_cct3 %>%
  filter(as.character(pair) %in% figure_pairs,
         as.character(cell_compartment) %in% figure_compartments) %>%
  mutate(pair = factor(as.character(pair), levels = rev(figure_pairs)),
         cell_compartment = factor(as.character(cell_compartment), levels = figure_compartments))
stopifnot(nrow(figure_data) == 27L,
          !anyDuplicated(figure_data[c("pair", "cell_compartment")]))
if (any(figure_data$star_label != "", na.rm = TRUE)) warning("Computed significance differs from the reference panel; computed stars retained.")
dc_label <- Sys.getenv("FIG6_DC_LABEL", "DC")
if (dc_label == "DC") warning("DC is a display alias for Myeloid_DC (myeloid, macrophage/monocyte and dendritic states), not DC-only.")

# Same layers, point stroke, transparency and size scale as original 19C.
# Only display selection and publication layout are changed.
panel <- ggplot(figure_data, aes(x = cell_compartment, y = pair)) +
  geom_point(aes(size = receptor_pct_percent, fill = mean_predicted_CCT3_effect_on_LR),
             shape = 21, color = "black", stroke = 0.25, alpha = 0.92) +
  geom_text(aes(label = star_label), nudge_x = 0.28, size = 2.2,
            color = "black", lineheight = 0.75, na.rm = TRUE) +
  scale_size_continuous(name = "Receiver receptor %\nexpressed",
                        range = c(1.2, 6.5), limits = c(0, 100),
                        breaks = c(0, 10, 25, 50, 75, 100)) +
  theme_publication(base_size = 10) +
  scale_fill_gradientn(colors = pal_diverging_blue_yellow,
    limits = original_limits, breaks = seq(-0.01, 0.04, by = 0.01),
    labels = scales::label_number(accuracy = 0.01),
    name = "Predicted CCT3\neffect on LR", na.value = "grey85") +
  scale_x_discrete(labels = c(T_NK = "T_NK", Myeloid_DC = dc_label, B_Plasma = "B_Plasma"),
                   drop = FALSE, expand = expansion(add = 0.65)) +
  scale_y_discrete(drop = FALSE, expand = expansion(add = 0.6)) +
  labs(title = expression(paste("Healthy control: scRNA-seq ", italic(CCT3), "-associated LR axes")),
       subtitle = NULL, x = "Receiver compartment", y = "Healthy ligand-receptor pair") +
  guides(fill = guide_colourbar(order = 1, barheight = grid::unit(13, "mm"),
                               barwidth = grid::unit(3, "mm")),
         size = guide_legend(order = 2, override.aes = list(fill = "black", alpha = 1))) +
  theme(plot.title = element_text(size = 11, face = "plain", hjust = 0.5),
        axis.text.x = element_text(size = 10, angle = 0, hjust = 0.5),
        axis.text.y = element_text(size = 10, face = "italic"),
        axis.title = element_text(size = 10), axis.ticks = element_blank(),
        legend.title = element_text(size = 7), legend.text = element_text(size = 7),
        legend.key.height = grid::unit(3.2, "mm"), legend.spacing.y = grid::unit(1, "mm"),
        plot.margin = margin(6, 6, 6, 6),
        legend.position = "right", plot.title.position = "panel")
# Verify actual point colours and sizes against the original full 19C build.
subset_build <- ggplot_build(panel)
stopifnot(identical(as.character(subset_build$data[[1]]$fill),
                    as.character(original_fill$map(figure_data$mean_predicted_CCT3_effect_on_LR))))
original_size <- full_build$plot$scales$get_scales("size")
stopifnot(isTRUE(all.equal(subset_build$data[[1]]$size,
                          original_size$map(figure_data$receptor_pct_percent))))
message("Verified: all 27 displayed point colours and sizes match the full 19C scale mapping.")
# Add the heading shown above the row labels in the supplied PDF.
g <- ggplotGrob(panel)
ax <- g$layout[g$layout$name == "axis-l", , drop = FALSE]
pn <- g$layout[g$layout$name == "panel", , drop = FALSE]
if (nrow(ax) != 1L || nrow(pn) != 1L) stop("Cannot locate panel or left axis for LR heading.")
if (nrow(ax) == 1L && nrow(pn) == 1L) {
  g <- gtable::gtable_add_rows(g, grid::unit(3, "mm"), pos = pn$t - 1L)
  g <- gtable::gtable_add_grob(g,
    grid::textGrob("Ligands Receptors", x = grid::unit(1, "npc"), just = "right",
                   gp = grid::gpar(fontsize = 8, fontface = "bold")),
    t = pn$t, l = ax$l, r = ax$r, clip = "off", name = "lr_heading")
}
output <- file.path(out_dir, "Figure6B.svg")
ggsave(output, plot = g, device = svglite::svglite, width = 7.3, height = 3.3, units = "in", bg = "white")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_end.txt"))
message("Saved: ", normalizePath(output))
