#!/usr/bin/env Rscript
# Figure 6C/D: original full analysis; export only selected spatial panels.
############################################################

#

# Logic:
#   HCC tumor:
#     Sender = HCC hepatocyte/tumor-enriched spatial spots
#     CCT3 effect = effect of CCT3 on each ligand in HCC sender spots
#
#   Adjacent liver:
#     Sender = adjacent hepatocyte-enriched spatial spots
#     CCT3 effect = effect of CCT3 on each ligand in adjacent hepatocyte spots
#
#   Receiver compartments:
#     T_NK, Myeloid_DC, B_Plasma, Stromal
#
#   Spatial validation score:
#     predicted spatial CCT3 effect on LR =
#       beta(CCT3 -> ligand in sender spots) × mean receptor expression in receiver spots
#
#   Dot size:
#     receptor-positive fraction in receiver compartment
#
#   Stars:
#     BH-adjusted CCT3-ligand FDR
#
# Outputs: two SVG panels, analytical tables and provenance.
#
# Important:
#   This validates the same NicheNet/scRNA LR axes in spatial transcriptomics.
#   It does not use CytoSignal and does not require CytoSignal.
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(openxlsx)
  library(Matrix)
  library(svglite)
  
})

set.seed(123)

############################################################
# 0. User settings
############################################################

sample_table <- tibble::tribble(
  ~sample_id, ~Tissue,     ~rds_path,
  "P1N",     "Adjacent", "./Rawdata/data/STDataofHCC/P1N_Spatial.rds",
  "P2N",     "Adjacent", "./Rawdata/data/STDataofHCC/P2N_Spatial.rds",
  "P5N",     "Adjacent", "./Rawdata/data/STDataofHCC/P5N_Spatial.rds",
  "P10T",    "Tumor",    "./Rawdata/data/STDataofHCC/P10T_Spatial.rds",
  "P11T",    "Tumor",    "./Rawdata/data/STDataofHCC/P11T_Spatial.rds",
  "P1T",     "Tumor",    "./Rawdata/data/STDataofHCC/P1T_Spatial.rds",
  "P3T",     "Tumor",    "./Rawdata/data/STDataofHCC/P3T_Spatial.rds",
  "P5T",     "Tumor",    "./Rawdata/data/STDataofHCC/P5T_Spatial.rds",
  "P7T",     "Tumor",    "./Rawdata/data/STDataofHCC/P7T_Spatial.rds",
  "P8T",     "Tumor",    "./Rawdata/data/STDataofHCC/P8T_Spatial.rds",
  "P9T",     "Tumor",    "./Rawdata/data/STDataofHCC/P9T_Spatial.rds"
) %>%
  mutate(
    Tissue = factor(Tissue, levels = c("Adjacent", "Tumor")),
    patient_id = sub("[NT]$", "", sample_id)
  )

NicheNet_prior_model <- Sys.getenv("NICHENET_PRIOR", "NicheNet_prior_model")
# Override the spatial input directory without changing sample order.
spatial_dir <- Sys.getenv("SPATIAL_DIR", "Rawdata/data/STDataofHCC")
sample_table$rds_path <- file.path(spatial_dir, basename(sample_table$rds_path))

out_dir <- Sys.getenv("SPATIAL_OUT", "Figure6CD")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "SVG"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "Tables"), recursive = TRUE, showWarnings = FALSE)

min_features_per_spot <- 200
n_variable_features <- 3000
n_pcs <- 20
cluster_resolution <- 0.8

sender_quantile_cutoff <- 0.60
min_sender_spots_per_tissue <- 30
min_receiver_spots <- 20

############################################################
# 1. Same ligand-receptor axes as Figure8.pdf
############################################################

figure8_lr_order_top_to_bottom <- c(
  "GDF5-BMPR2",
  "GDF5-ACVR2A",
  "GDF5-BMPR1A",
  "GDF5-ACVR2B",
  "GDF5-ACVR1",
  "SOSTDC1-LRP6",
  "SST-SSTR2",
  "COL4A5-CD47",
  "COL4A5-ITGB1",
  "BMP2-ACVR2A",
  "BMP2-BMPR1A",
  "BMP2-BMPR2",
  "BMP2-ACVR2B",
  "BMP2-BMPR1B",
  "BMP2-ENG",
  "BMP2-ACVR1",
  "DKK1-KREMEN1",
  "DKK1-LRP6",
  "DKK1-LRP5",
  "ADAM23-ITGA5",
  "CCL21-CCR7",
  "CCL21-ACKR2",
  "CCL21-CXCR3",
  "PLA2G2A-ITGA5",
  "IFNG-IFNGR1",
  "IFNG-IFNGR2",
  "IL1RN-IL1R2",
  "IL1RN-IL1R1",
  "CD274-NCR3",
  "CD274-PDCD1",
  "CD274-CD80",
  "CD274-EPHA3",
  "FGF2-CD44",
  "FGF2-SDC4",
  "FGF2-FGFR1",
  "FGF2-FGFR2",
  "FGF2-FGFR4",
  "FGF2-NRP1",
  "FGF2-SDC2",
  "FGF2-SDC3",
  "FGF2-FGFRL1",
  "FGF2-SDC1",
  "SELPLG-SELL",
  "ICAM1-EGFR",
  "C5-C5AR1",
  "CXCL9-ACKR1",
  "TNFSF8-TNFRSF8",
  "CXCL9-CXCR3",
  "CXCL9-DPP4",
  "PLA2G2A-ERBB3",
  "PLA2G2A-ITGAV",
  "TNF-TNFRSF1B",
  "TNF-LTBR",
  "TNF-TNFRSF1A",
  "TNF-TNFRSF21",
  "TNF-TRAF2",
  "PLA2G2A-ITGB1",
  "PLA2G2A-ITGA4",
  "CSF1-CSF2RA",
  "CSF1-CSF1R",
  "CSF1-CSF3R",
  "CSF1-SIRPA",
  "IL10-IL10RA",
  "IL10-IL10RB",
  "HEBP1-FPR3",
  "HEBP1-FPR2",
  "ICAM1-ITGB2",
  "ICAM1-EZR",
  "ICAM1-ITGAX",
  "ICAM1-IL2RG",
  "ICAM1-MSN",
  "ICAM1-SPN",
  "ICAM1-ITGAL",
  "ICAM1-ITGAM",
  "ICAM1-IL2RA",
  "ICAM1-CDH5"
)

figure8_lr_levels_for_ggplot <- rev(figure8_lr_order_top_to_bottom)

figure8_lr_pairs <- tibble(pair = figure8_lr_order_top_to_bottom) %>%
  tidyr::separate(pair, into = c("ligand", "receptor"), sep = "-", remove = FALSE) %>%
  mutate(
    axis = case_when(
      ligand %in% c("ICAM1", "SELPLG") ~ "Adhesion",
      ligand %in% c("CXCL9", "CCL21") ~ "Chemokine",
      ligand %in% c("CD274", "IL10", "IL1RN") ~ "Immune_checkpoint_suppression",
      ligand %in% c("TNF", "TNFSF8", "IFNG") ~ "Inflammatory_cytokine",
      ligand %in% c("CSF1", "HEBP1", "C5") ~ "Myeloid_recruitment",
      ligand %in% c("FGF2", "BMP2", "GDF5", "DKK1", "SOSTDC1", "SST") ~ "Developmental_stromal",
      ligand %in% c("COL4A5", "PLA2G2A", "ADAM23") ~ "ECM_receptor",
      TRUE ~ "Other"
    )
  )

receiver_compartments <- c("T_NK", "Myeloid_DC", "B_Plasma", "Stromal")

############################################################
# 2. Signatures
############################################################

hepatocyte_signature <- c(
  "ALB", "APOA1", "APOA2", "TTR", "TF", "FGB", "FGG",
  "HP", "SERPINA1", "APOC3", "APOB", "ASGR1",
  "CYP3A4", "CYP2E1", "HNF4A"
)

hepatocyte_tumor_signature <- c(
  "ALB", "APOA1", "APOA2", "TTR", "TF", "FGB", "FGG",
  "HP", "KRT8", "KRT18", "EPCAM", "KRT19",
  "AFP", "GPC3", "PROM1", "SOX9"
)

receiver_signature_sets <- list(
  T_NK = c(
    "CD3D", "CD3E", "CD2", "TRAC", "CD8A", "CD8B",
    "NKG7", "GNLY", "PRF1", "GZMB", "KLRD1", "NCAM1"
  ),
  Myeloid_DC = c(
    "LYZ", "LST1", "S100A8", "S100A9", "FCGR3A",
    "CTSS", "CST3", "TYROBP", "CD68", "CD14",
    "C1QA", "C1QB", "C1QC", "FCER1A", "CLEC10A",
    "CD1C", "ITGAX"
  ),
  B_Plasma = c(
    "MS4A1", "CD79A", "CD79B", "BANK1",
    "MZB1", "JCHAIN", "SDC1", "IGHG1", "IGKC"
  ),
  Stromal = c(
    "PECAM1", "VWF", "KDR", "FLT1", "CLDN5", "ENG",
    "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM",
    "ACTA2", "TAGLN", "PDGFRA"
  )
)

theme_pub <- theme_classic(base_size = 11) +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black", face = "bold"),
    axis.line = element_line(color = "black", linewidth = 0.35),
    axis.ticks = element_line(color = "black", linewidth = 0.35),
    plot.title = element_text(face = "bold", color = "black", size = 11),
    plot.subtitle = element_text(color = "black", size = 9),
    legend.title = element_text(color = "black", size = 8),
    legend.text = element_text(color = "black", size = 7),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", color = "black")
  )

pal_hcc <- c(
  "#2166AC", "#67A9CF", "#D1E5F0",
  "#F7F7F7",
  "#FDD49E", "#FC8D59", "#D7301F", "#990000"
)

pal_adjacent <- c(
  "#004D40", "#00897B", "#80CBC4",
  "#F7F7F7",
  "#F8BBD0", "#EC407A", "#AD1457", "#4A0033"
)

############################################################
# 3. Helper functions
############################################################

safe_write_xlsx <- function(x, file, overwrite = TRUE) {
  if (is.list(x)) {
    names(x) <- substr(names(x), 1, 31)
    names(x) <- make.unique(names(x), sep = "_")
  }
  openxlsx::write.xlsx(x, file = file, overwrite = overwrite)
}

get_assay_counts_safe <- function(object, assay_use = NULL) {
  if (is.null(assay_use)) {
    assay_use <- ifelse("Spatial" %in% Assays(object), "Spatial", DefaultAssay(object))
  }
  
  counts <- tryCatch({
    if ("layer" %in% names(formals(GetAssayData))) {
      GetAssayData(object, assay = assay_use, layer = "counts")
    } else {
      GetAssayData(object, assay = assay_use, slot = "counts")
    }
  }, error = function(e) NULL)
  
  if (is.null(counts) || nrow(counts) == 0 || ncol(counts) == 0) {
    counts <- tryCatch({
      if ("layer" %in% names(formals(GetAssayData))) {
        GetAssayData(object, assay = assay_use, layer = "data")
      } else {
        GetAssayData(object, assay = assay_use, slot = "data")
      }
    }, error = function(e) NULL)
  }
  
  if (is.null(counts) || nrow(counts) == 0 || ncol(counts) == 0) {
    stop("No usable counts/data matrix found in assay: ", assay_use)
  }
  
  counts
}

get_assay_data_safe <- function(object, assay_use = NULL, slot_use = "data") {
  if (is.null(assay_use)) assay_use <- DefaultAssay(object)
  
  if ("layer" %in% names(formals(GetAssayData))) {
    GetAssayData(object, assay = assay_use, layer = slot_use)
  } else {
    GetAssayData(object, assay = assay_use, slot = slot_use)
  }
}

available_genes <- function(object, genes) {
  genes <- unique(as.character(genes))
  genes[genes %in% rownames(object)]
}

safe_module_score <- function(object, genes, score_name, assay_use = NULL) {
  if (is.null(assay_use)) assay_use <- DefaultAssay(object)
  genes_use <- available_genes(object, genes)
  
  if (length(genes_use) < 2) {
    object[[score_name]] <- NA_real_
    warning("Fewer than 2 genes found for ", score_name, ": ", paste(genes_use, collapse = ", "))
    return(object)
  }
  
  object <- AddModuleScore(
    object = object,
    features = list(genes_use),
    name = paste0(score_name, "_tmp"),
    assay = assay_use
  )
  
  tmp_col <- paste0(score_name, "_tmp1")
  object[[score_name]] <- object@meta.data[[tmp_col]]
  object
}

make_expression_only_object <- function(raw_obj, sample_id, tissue_group, patient_id) {
  assay_use <- ifelse("Spatial" %in% Assays(raw_obj), "Spatial", DefaultAssay(raw_obj))
  counts <- get_assay_counts_safe(raw_obj, assay_use = assay_use)
  
  meta <- raw_obj@meta.data
  meta$sample_id <- sample_id
  meta$Tissue <- tissue_group
  meta$patient_id <- patient_id
  
  clean_obj <- CreateSeuratObject(
    counts = counts,
    assay = "RNA",
    meta.data = meta,
    project = paste0("HCC_ST_", sample_id),
    min.features = min_features_per_spot
  )
  
  clean_obj <- RenameCells(clean_obj, add.cell.id = sample_id)
  clean_obj$sample_id <- sample_id
  clean_obj$Tissue <- tissue_group
  clean_obj$patient_id <- patient_id
  DefaultAssay(clean_obj) <- "RNA"
  
  clean_obj
}

assign_receiver_compartment <- function(meta_df) {
  score_cols <- paste0(receiver_compartments, "_Score")
  score_cols <- score_cols[score_cols %in% colnames(meta_df)]
  
  if (length(score_cols) == 0) {
    meta_df$Receiver_compartment <- NA_character_
    return(meta_df)
  }
  
  zmat <- as.data.frame(scale(as.matrix(meta_df[, score_cols, drop = FALSE])))
  zmat[is.na(zmat)] <- -Inf
  colnames(zmat) <- gsub("_Score$", "", score_cols)
  
  max_idx <- max.col(zmat, ties.method = "first")
  max_val <- apply(zmat, 1, max, na.rm = TRUE)
  assigned <- colnames(zmat)[max_idx]
  assigned[!is.finite(max_val)] <- NA_character_
  
  meta_df$Receiver_compartment <- assigned
  meta_df$Receiver_compartment <- factor(meta_df$Receiver_compartment, levels = receiver_compartments)
  
  meta_df
}

p_to_star <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.0001 ~ "****",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ ""
  )
}

safe_lm_cct3_ligand_effect <- function(df, ligand_col = "ligand_expr", cct3_col = "CCT3_expr", sample_col = "sample_id") {
  df <- df %>%
    filter(
      is.finite(.data[[ligand_col]]),
      is.finite(.data[[cct3_col]]),
      !is.na(.data[[sample_col]])
    )
  
  if (nrow(df) < 10) {
    return(tibble(beta_CCT3 = NA_real_, p_value = NA_real_, n = nrow(df), method = "insufficient_data"))
  }
  
  if (length(unique(df[[ligand_col]])) < 2 || length(unique(df[[cct3_col]])) < 2) {
    return(tibble(beta_CCT3 = NA_real_, p_value = NA_real_, n = nrow(df), method = "no_variation"))
  }
  
  if (length(unique(df[[sample_col]])) >= 2) {
    fit <- tryCatch({
      lm(
        as.formula(paste0(ligand_col, " ~ ", cct3_col, " + factor(", sample_col, ")")),
        data = df
      )
    }, error = function(e) NULL)
    
    if (!is.null(fit)) {
      sm <- summary(fit)$coefficients
      if (cct3_col %in% rownames(sm)) {
        return(tibble(
          beta_CCT3 = unname(sm[cct3_col, "Estimate"]),
          p_value = unname(sm[cct3_col, "Pr(>|t|)"]),
          n = nrow(df),
          method = "linear_model_CCT3_adjusted_for_sample"
        ))
      }
    }
  }
  
  fit <- tryCatch({
    lm(
      as.formula(paste0(ligand_col, " ~ ", cct3_col)),
      data = df
    )
  }, error = function(e) NULL)
  
  if (!is.null(fit)) {
    sm <- summary(fit)$coefficients
    if (cct3_col %in% rownames(sm)) {
      return(tibble(
        beta_CCT3 = unname(sm[cct3_col, "Estimate"]),
        p_value = unname(sm[cct3_col, "Pr(>|t|)"]),
        n = nrow(df),
        method = "linear_model_CCT3_only"
      ))
    }
  }
  
  return(tibble(beta_CCT3 = NA_real_, p_value = NA_real_, n = nrow(df), method = "model_failed"))
}

load_nichenet_prior_model <- function(prior_dir) {
  if (is.null(prior_dir) || !dir.exists(prior_dir)) {
    # Optional prior: used only to annotate coverage.
    return(list(
      ligand_target_matrix = NULL,
      lr_network = NULL,
      weighted_networks = NULL,
      loaded = FALSE,
      message = paste0("Folder not found: ", prior_dir)
    ))
  }
  
  rds_files <- list.files(prior_dir, pattern = "\\.rds$", full.names = TRUE, recursive = TRUE)
  
  ligand_target_file <- rds_files[grepl("ligand.*target|ligand_target", basename(rds_files), ignore.case = TRUE)][1]
  lr_network_file <- rds_files[grepl("lr.*network|ligand.*receptor|lr_network", basename(rds_files), ignore.case = TRUE)][1]
  weighted_networks_file <- rds_files[grepl("weighted.*network|weighted_network", basename(rds_files), ignore.case = TRUE)][1]
  
  ligand_target_matrix <- NULL
  lr_network <- NULL
  weighted_networks <- NULL
  
  if (!is.na(ligand_target_file) && file.exists(ligand_target_file)) {
    ligand_target_matrix <- readRDS(ligand_target_file)
  }
  
  if (!is.na(lr_network_file) && file.exists(lr_network_file)) {
    lr_network <- readRDS(lr_network_file)
  }
  
  if (!is.na(weighted_networks_file) && file.exists(weighted_networks_file)) {
    weighted_networks <- readRDS(weighted_networks_file)
  }
  
  if (!is.null(lr_network)) {
    lr_network <- as_tibble(lr_network)
    
    if (all(c("from", "to") %in% colnames(lr_network))) {
      lr_network <- lr_network %>%
        mutate(
          from = as.character(from),
          to = as.character(to)
        ) %>%
        distinct(from, to, .keep_all = TRUE)
    } else if (all(c("ligand", "receptor") %in% colnames(lr_network))) {
      lr_network <- lr_network %>%
        rename(from = ligand, to = receptor) %>%
        mutate(
          from = as.character(from),
          to = as.character(to)
        ) %>%
        distinct(from, to, .keep_all = TRUE)
    } else {
      warning("LR network loaded but column names are not recognized. Expected from/to or ligand/receptor.")
      lr_network <- NULL
    }
  }
  
  list(
    ligand_target_matrix = ligand_target_matrix,
    lr_network = lr_network,
    weighted_networks = weighted_networks,
    loaded = TRUE,
    message = paste0("Loaded prior files from: ", prior_dir)
  )
}

############################################################
# 4. Load optional NicheNet prior folder
############################################################

nichenet_prior <- load_nichenet_prior_model(NicheNet_prior_model)

if (!is.null(nichenet_prior$lr_network)) {
  message("NicheNet LR network loaded from folder: ", NicheNet_prior_model)
  message("LR network rows: ", nrow(nichenet_prior$lr_network))
} else {
  message("Optional LR prior coverage annotation not available.")
}

############################################################
# 5. Load and merge spatial objects
############################################################

missing_files <- sample_table %>% filter(!file.exists(rds_path))

if (nrow(missing_files) > 0) {
  stop("Missing RDS files:\n", paste(missing_files$rds_path, collapse = "\n"))
}

# Capture inputs and software environment for this run.
prior_files <- if (dir.exists(NicheNet_prior_model)) list.files(NicheNet_prior_model, pattern = "[.]rds$", full.names = TRUE, recursive = TRUE) else character()
provenance_files <- c(sample_table$rds_path, prior_files)
sample_ids_order <- as.character(sample_table$sample_id)

objects_raw <- setNames(vector("list", length(sample_ids_order)), sample_ids_order)
objects_clean <- setNames(vector("list", length(sample_ids_order)), sample_ids_order)

for (i in seq_along(sample_ids_order)) {
  sid <- sample_ids_order[i]
  message("Loading raw spatial object: ", sid)
  objects_raw[[sid]] <- readRDS(sample_table$rds_path[i])
  
  message("Creating expression-only object: ", sid)
  objects_clean[[sid]] <- make_expression_only_object(
    raw_obj = objects_raw[[sid]],
    sample_id = sid,
    tissue_group = as.character(sample_table$Tissue[i]),
    patient_id = as.character(sample_table$patient_id[i])
  )
}

combined <- merge(
  x = objects_clean[[sample_ids_order[1]]],
  y = objects_clean[sample_ids_order[-1]],
  project = "HCC_ST_Figure8_exact_LR_spatial_validation"
)

DefaultAssay(combined) <- "RNA"
# Optional Seurat v5 compatibility; use the original environment for exact reproduction.
if (identical(Sys.getenv("SPATIAL_JOIN_LAYERS", "0"), "1") &&
    inherits(combined[["RNA"]], "Assay5")) {
  combined <- SeuratObject::JoinLayers(combined, assay = "RNA")
}
combined$Tissue <- factor(as.character(combined$Tissue), levels = c("Adjacent", "Tumor"))

message("Merged object:")
print(table(combined$Tissue))
print(table(combined$sample_id))
print(dim(combined))

############################################################
# 6. Normalize and score sender/receiver signatures
############################################################

combined <- NormalizeData(combined, normalization.method = "LogNormalize", scale.factor = 10000)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = n_variable_features)
combined <- ScaleData(combined, features = rownames(combined), verbose = FALSE)
combined <- RunPCA(combined, features = VariableFeatures(combined), verbose = FALSE)
combined <- FindNeighbors(combined, reduction = "pca", dims = 1:n_pcs)
combined <- FindClusters(combined, resolution = cluster_resolution)
combined <- RunUMAP(combined, dims = 1:n_pcs)

if (!("CCT3" %in% rownames(combined))) {
  stop("CCT3 not found in spatial object. Check gene symbols.")
}

combined <- safe_module_score(
  object = combined,
  genes = hepatocyte_signature,
  score_name = "Hepatocyte_Score",
  assay_use = DefaultAssay(combined)
)

combined <- safe_module_score(
  object = combined,
  genes = hepatocyte_tumor_signature,
  score_name = "Hepatocyte_Tumor_Score",
  assay_use = DefaultAssay(combined)
)

for (nm in names(receiver_signature_sets)) {
  combined <- safe_module_score(
    object = combined,
    genes = receiver_signature_sets[[nm]],
    score_name = paste0(nm, "_Score"),
    assay_use = DefaultAssay(combined)
  )
}

combined$CCT3_expr <- FetchData(combined, vars = "CCT3")[, 1]
combined@meta.data <- assign_receiver_compartment(combined@meta.data)

############################################################
# 7. Define correct spatial sender populations
############################################################

adjacent_hep_cutoff <- quantile(
  combined$Hepatocyte_Score[combined$Tissue == "Adjacent"],
  probs = sender_quantile_cutoff,
  na.rm = TRUE
)

tumor_hep_tumor_cutoff <- quantile(
  combined$Hepatocyte_Tumor_Score[combined$Tissue == "Tumor"],
  probs = sender_quantile_cutoff,
  na.rm = TRUE
)

combined$Sender_population <- "Other"

combined$Sender_population[
  combined$Tissue == "Adjacent" &
    combined$Hepatocyte_Score >= adjacent_hep_cutoff
] <- "Adjacent_Hepatocyte"

combined$Sender_population[
  combined$Tissue == "Tumor" &
    combined$Hepatocyte_Tumor_Score >= tumor_hep_tumor_cutoff
] <- "HCC_Hepatocyte_Tumor"

combined$Sender_population <- factor(
  combined$Sender_population,
  levels = c("Other", "Adjacent_Hepatocyte", "HCC_Hepatocyte_Tumor")
)

message("Sender population:")
print(table(combined$Tissue, combined$Sender_population, useNA = "ifany"))

message("Receiver compartment:")
print(table(combined$Tissue, combined$Receiver_compartment, useNA = "ifany"))

############################################################
# 8. Gene coverage for exact Figure8 axes
############################################################

all_needed_genes <- unique(c(figure8_lr_pairs$ligand, figure8_lr_pairs$receptor, "CCT3"))

figure8_gene_coverage <- tibble(gene = all_needed_genes) %>%
  mutate(present_in_spatial = gene %in% rownames(combined))

figure8_lr_coverage <- figure8_lr_pairs %>%
  mutate(
    ligand_present = ligand %in% rownames(combined),
    receptor_present = receptor %in% rownames(combined),
    pair_present = ligand_present & receptor_present
  )

if (!is.null(nichenet_prior$lr_network)) {
  lr_prior_pairs <- nichenet_prior$lr_network %>%
    transmute(
      ligand = from,
      receptor = to,
      in_nichenet_prior = TRUE
    ) %>%
    distinct(ligand, receptor, .keep_all = TRUE)
  
  figure8_lr_coverage <- figure8_lr_coverage %>%
    left_join(lr_prior_pairs, by = c("ligand", "receptor")) %>%
    mutate(in_nichenet_prior = ifelse(is.na(in_nichenet_prior), FALSE, in_nichenet_prior))
} else {
  figure8_lr_coverage <- figure8_lr_coverage %>%
    mutate(in_nichenet_prior = NA)
}

figure8_lr_use <- figure8_lr_coverage %>%
  filter(pair_present) %>%
  select(pair, ligand, receptor, axis, ligand_present, receptor_present, in_nichenet_prior)

if (nrow(figure8_lr_use) == 0) {
  stop("None of the Figure8 ligand-receptor pairs are scoreable in spatial data.")
}

message("Scoreable Figure8 LR pairs: ", nrow(figure8_lr_use), " / ", nrow(figure8_lr_pairs))

############################################################
# 9. Compute CCT3 effect on ligands in sender spots
############################################################

expr_data <- get_assay_data_safe(
  combined,
  assay_use = DefaultAssay(combined),
  slot_use = "data"
)

sender_cells_adjacent <- colnames(combined)[
  combined$Tissue == "Adjacent" &
    combined$Sender_population == "Adjacent_Hepatocyte"
]

sender_cells_tumor <- colnames(combined)[
  combined$Tissue == "Tumor" &
    combined$Sender_population == "HCC_Hepatocyte_Tumor"
]

if (length(sender_cells_adjacent) < min_sender_spots_per_tissue) {
  warning("Few adjacent hepatocyte sender spots: ", length(sender_cells_adjacent))
}

if (length(sender_cells_tumor) < min_sender_spots_per_tissue) {
  warning("Few HCC hepatocyte/tumor sender spots: ", length(sender_cells_tumor))
}

compute_ligand_effects_for_tissue <- function(tissue_use, sender_cells, lr_use, expr_data, meta_data) {
  ligands_use <- unique(lr_use$ligand)
  ligands_use <- ligands_use[ligands_use %in% rownames(expr_data)]
  
  out <- lapply(ligands_use, function(lig) {
    df <- meta_data[sender_cells, , drop = FALSE] %>%
      rownames_to_column("spot_id") %>%
      mutate(
        ligand = lig,
        ligand_expr = as.numeric(expr_data[lig, sender_cells]),
        CCT3_expr = as.numeric(expr_data["CCT3", sender_cells]),
        Tissue = tissue_use
      )
    
    res <- safe_lm_cct3_ligand_effect(
      df = df,
      ligand_col = "ligand_expr",
      cct3_col = "CCT3_expr",
      sample_col = "sample_id"
    )
    
    res %>%
      mutate(
        Tissue = tissue_use,
        ligand = lig,
        n_sender_spots = nrow(df),
        mean_ligand_expr_sender = mean(df$ligand_expr, na.rm = TRUE),
        pct_ligand_positive_sender = mean(df$ligand_expr > 0, na.rm = TRUE) * 100,
        mean_CCT3_sender = mean(df$CCT3_expr, na.rm = TRUE),
        pct_CCT3_positive_sender = mean(df$CCT3_expr > 0, na.rm = TRUE) * 100
      )
  }) %>%
    bind_rows() %>%
    group_by(Tissue) %>%
    mutate(
      ligand_FDR = p.adjust(p_value, method = "BH"),
      ligand_significance = p_to_star(ligand_FDR)
    ) %>%
    ungroup()
  
  out
}

ligand_effects_adjacent <- compute_ligand_effects_for_tissue(
  tissue_use = "Adjacent",
  sender_cells = sender_cells_adjacent,
  lr_use = figure8_lr_use,
  expr_data = expr_data,
  meta_data = combined@meta.data
)

ligand_effects_tumor <- compute_ligand_effects_for_tissue(
  tissue_use = "Tumor",
  sender_cells = sender_cells_tumor,
  lr_use = figure8_lr_use,
  expr_data = expr_data,
  meta_data = combined@meta.data
)

ligand_effects_all <- bind_rows(ligand_effects_adjacent, ligand_effects_tumor)

############################################################
# 10. Compute receptor expression in receiver compartments
############################################################

compute_receptor_summary_for_tissue <- function(tissue_use, lr_use, expr_data, meta_data) {
  receptors_use <- unique(lr_use$receptor)
  receptors_use <- receptors_use[receptors_use %in% rownames(expr_data)]
  
  out <- list()
  
  for (receiver_use in receiver_compartments) {
    cells_receiver <- rownames(meta_data)[
      meta_data$Tissue == tissue_use &
        as.character(meta_data$Receiver_compartment) == receiver_use
    ]
    
    cells_receiver <- cells_receiver[cells_receiver %in% colnames(expr_data)]
    
    if (length(cells_receiver) < min_receiver_spots) {
      warning("Few receiver spots for ", tissue_use, " / ", receiver_use, ": ", length(cells_receiver))
    }
    
    if (length(cells_receiver) == 0) next
    
    tmp <- lapply(receptors_use, function(rec) {
      rec_expr <- as.numeric(expr_data[rec, cells_receiver])
      
      tibble(
        Tissue = tissue_use,
        Receiver_compartment = receiver_use,
        receptor = rec,
        n_receiver_spots = length(cells_receiver),
        mean_receptor_expr = mean(rec_expr, na.rm = TRUE),
        median_receptor_expr = median(rec_expr, na.rm = TRUE),
        receptor_pct_percent = mean(rec_expr > 0, na.rm = TRUE) * 100
      )
    }) %>%
      bind_rows()
    
    out[[receiver_use]] <- tmp
  }
  
  bind_rows(out)
}

receptor_summary_adjacent <- compute_receptor_summary_for_tissue(
  tissue_use = "Adjacent",
  lr_use = figure8_lr_use,
  expr_data = expr_data,
  meta_data = combined@meta.data
)

receptor_summary_tumor <- compute_receptor_summary_for_tissue(
  tissue_use = "Tumor",
  lr_use = figure8_lr_use,
  expr_data = expr_data,
  meta_data = combined@meta.data
)

receptor_summary_all <- bind_rows(receptor_summary_adjacent, receptor_summary_tumor)

############################################################
# 11. Build Figure8-like spatial validation table
############################################################

full_grid <- expand.grid(
  Tissue = c("Tumor", "Adjacent"),
  Receiver_compartment = receiver_compartments,
  pair = figure8_lr_order_top_to_bottom,
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  left_join(figure8_lr_pairs, by = "pair")

plot_table <- full_grid %>%
  left_join(
    figure8_lr_use %>%
      select(pair, ligand, receptor, in_nichenet_prior),
    by = c("pair", "ligand", "receptor")
  ) %>%
  left_join(
    ligand_effects_all %>%
      select(
        Tissue,
        ligand,
        beta_CCT3,
        p_value,
        ligand_FDR,
        ligand_significance,
        method,
        n_sender_spots,
        mean_ligand_expr_sender,
        pct_ligand_positive_sender,
        mean_CCT3_sender,
        pct_CCT3_positive_sender
      ),
    by = c("Tissue", "ligand")
  ) %>%
  left_join(
    receptor_summary_all,
    by = c("Tissue", "Receiver_compartment", "receptor")
  ) %>%
  mutate(
    predicted_spatial_CCT3_effect_on_LR = beta_CCT3 * mean_receptor_expr,
    pair = factor(pair, levels = figure8_lr_levels_for_ggplot),
    Receiver_compartment = factor(Receiver_compartment, levels = receiver_compartments),
    receptor_pct_percent = ifelse(is.na(receptor_pct_percent), 0, receptor_pct_percent),
    ligand_significance = ifelse(is.na(ligand_significance), "", ligand_significance)
  )

############################################################
# 12. Export tables
############################################################

safe_write_xlsx(
  list(
    Figure8_spatial_plot_table = plot_table,
    Ligand_CCT3_effects = ligand_effects_all,
    Receptor_summary = receptor_summary_all,
    LR_gene_coverage = figure8_lr_coverage,
    Gene_coverage = figure8_gene_coverage,
    Sender_spot_summary = tibble(
      Tissue = c("Adjacent", "Tumor"),
      Sender_population = c("Adjacent_Hepatocyte", "HCC_Hepatocyte_Tumor"),
      n_sender_spots = c(length(sender_cells_adjacent), length(sender_cells_tumor))
    )
  ),
  file.path(out_dir, "Tables", "01_Figure8_exact_LR_spatial_validation_tables.xlsx"),
  overwrite = TRUE
)

############################################################
# 13. Plot function
############################################################

make_figure8_spatial_plot <- function(plot_df, tissue_use, title_use, fill_limits = NULL, fill_colors = pal_hcc) {
  df <- plot_df %>%
    filter(Tissue == tissue_use) %>%
    mutate(
      pair = as.character(pair),
      pair = factor(pair, levels = figure8_lr_levels_for_ggplot),
      Receiver_compartment = factor(Receiver_compartment, levels = receiver_compartments)
    )
  
  p <- ggplot(
    df,
    aes(
      x = Receiver_compartment,
      y = pair
    )
  ) +
    geom_point(
      aes(
        size = receptor_pct_percent,
        fill = predicted_spatial_CCT3_effect_on_LR
      ),
      shape = 21,
      color = "black",
      stroke = 0.22,
      alpha = 0.92,
      na.rm = TRUE
    ) +
    geom_text(
      aes(label = ligand_significance),
      size = 1.8,
      color = "black",
      nudge_x = 0.30,
      na.rm = TRUE
    ) +
    scale_y_discrete(
      limits = figure8_lr_levels_for_ggplot,
      drop = FALSE
    ) +
    scale_size_continuous(
      name = "Receiver receptor %\nexpressed",
      range = c(0.25, 4.2),
      limits = c(0, 100),
      breaks = c(0, 10, 25, 50, 75, 100)
    ) +
    theme_pub +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
      axis.text.y = element_text(size = 5.6),
      legend.position = "right",
      plot.margin = margin(5.5, 5.5, 5.5, 5.5)
    ) +
    labs(
      title = title_use,
      subtitle = "Dot fill = spatial CCT3 effect on ligand × receptor expression; stars = CCT3-ligand FDR; size = receptor-positive fraction",
      x = "Receiver compartment",
      y = paste0(tissue_use, " ligand-receptor pair")
    )
  
  if (is.null(fill_limits)) {
    p <- p +
      scale_fill_gradientn(
        colors = fill_colors,
        name = "Predicted spatial\nCCT3 effect on LR",
        na.value = "grey90"
      )
  } else {
    p <- p +
      scale_fill_gradientn(
        colors = fill_colors,
        limits = fill_limits,
        name = "Predicted spatial\nCCT3 effect on LR",
        na.value = "grey90"
      )
  }
  
  p
}

hcc_range <- range(
  plot_table$predicted_spatial_CCT3_effect_on_LR[plot_table$Tissue == "Tumor"],
  na.rm = TRUE
)

adj_range <- range(
  plot_table$predicted_spatial_CCT3_effect_on_LR[plot_table$Tissue == "Adjacent"],
  na.rm = TRUE
)

p_hcc <- make_figure8_spatial_plot(
  plot_df = plot_table,
  tissue_use = "Tumor",
  title_use = "HCC tumor: spatial validation of exact scRNA/NicheNet CCT3-associated LR axes",
  fill_limits = hcc_range,
  fill_colors = pal_hcc
)

p_adjacent <- make_figure8_spatial_plot(
  plot_df = plot_table,
  tissue_use = "Adjacent",
  title_use = "Adjacent liver: spatial validation of exact scRNA/NicheNet CCT3-associated LR axes",
  fill_limits = adj_range,
  fill_colors = pal_adjacent
)

# Publication display subset. The full plots above are built in memory only.
# Retain the original tissue-specific colour ranges, including Stromal.
figure6_pairs <- c("HEBP1-FPR3", "PLA2G2A-ITGB1", "PLA2G2A-ITGA4",
                   "C5-C5AR1", "IFNG-IFNGR1", "IFNG-IFNGR2",
                   "DKK1-KREMEN1", "COL4A5-ITGB1", "COL4A5-CD47")
figure6_receivers <- c("T_NK", "Myeloid_DC", "B_Plasma")
dc_label <- Sys.getenv("FIG6_DC_LABEL", "DC")
# DC is a historical display label, not a dendritic-cell-only compartment.
stopifnot(all(is.finite(hcc_range)), all(is.finite(adj_range)))
panel_data <- plot_table %>%
  filter(as.character(pair) %in% figure6_pairs,
         as.character(Receiver_compartment) %in% figure6_receivers) %>%
  mutate(pair = factor(as.character(pair), levels = rev(figure6_pairs)),
         Receiver_compartment = factor(as.character(Receiver_compartment),
                                       levels = figure6_receivers))
stopifnot(nrow(panel_data) == 54L,
          !anyDuplicated(panel_data[c("Tissue", "pair", "Receiver_compartment")]))


make_publication_panel <- function(reference_plot, tissue, panel, title, y_title) {
  d <- filter(panel_data, Tissue == tissue)
  # Reuse original geometries, alpha, stroke, scale and size mapping.
  p <- reference_plot %+% d
  p <- p + scale_y_discrete(limits = rev(figure6_pairs), drop = FALSE) +
    scale_x_discrete(limits = figure6_receivers,
                     labels = c(T_NK = "T_NK", Myeloid_DC = dc_label, B_Plasma = "B_Plasma"),
                     drop = FALSE) +
    labs(title = title, subtitle = NULL, x = "Receiver compartment", y = y_title) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 10),
          axis.text.y = element_text(size = 10, face = "italic"),
          axis.title = element_text(face = "plain", size = 10),
          plot.title = element_text(face = "plain", size = 11, hjust = 0.5),
          legend.position = "right") +
    guides(fill = guide_colourbar(order = 1), size = guide_legend(order = 2))
  # Verify mapping using the trained original and publication scales.
  original <- ggplot_build(reference_plot)$plot$scales
  selected <- ggplot_build(p)$plot$scales
  for (aesthetic in c("fill", "size")) {
    values <- if (aesthetic == "fill") d$predicted_spatial_CCT3_effect_on_LR else d$receptor_pct_percent
    stopifnot(isTRUE(all.equal(original$get_scales(aesthetic)$map(values),
                              selected$get_scales(aesthetic)$map(values))))
  }
  # Store the mapped colours and sizes for independent inspection.
  audit <- d
  audit$original_fill <- original$get_scales("fill")$map(d$predicted_spatial_CCT3_effect_on_LR)
  audit$panel_fill <- selected$get_scales("fill")$map(d$predicted_spatial_CCT3_effect_on_LR)
  audit$mapped_size <- selected$get_scales("size")$map(d$receptor_pct_percent)
  p
}
p6c <- make_publication_panel(p_hcc, "Tumor", "C",
  "HCC tumor: Spatial validation of CCT3-associated LR axes", "HCC ligand-receptor pair")
p6d <- make_publication_panel(p_adjacent, "Adjacent", "D",
  "Adjacent liver: Spatial validation CCT3-associated LR axes", "Adjacent ligand-receptor pair")
# These are the only figure exports. Dimensions are reconstructed from the PDF.
ggsave(file.path(out_dir, "SVG", "Figure6C_HCC_spatial_validation.svg"),
       p6c, width = 8, height = 3.8, device = svglite::svglite)
ggsave(file.path(out_dir, "SVG", "Figure6D_Adjacent_spatial_validation.svg"),
       p6d, width = 8, height = 3.8, device = svglite::svglite)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_end.txt"))
message("Completed Figure 6C and 6D. Original scale mapping checks passed.")
