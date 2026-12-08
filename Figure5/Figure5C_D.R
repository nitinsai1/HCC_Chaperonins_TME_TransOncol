############################################################
# Spatial transcriptomics validation of scRNA-seq Figure 5
#
# Correct biological logic:
#   HCC/Tumor:
#     Sender CCT3 = CCT3 expression in Hepatocyte_Tumor-enriched spatial spots
#
#   Adjacent/healthy-like liver:
#     Sender CCT3 = CCT3 expression in Hepatocyte-enriched spatial spots only
#     Tumor markers are NOT used to define adjacent hepatocytes
#
# Main outputs:
#   1. HCC hepatocyte/tumor CCT3 vs TME compartment fractions
#   2. Adjacent hepatocyte CCT3 vs liver compartment fractions
#   3. HCC hepatocyte/tumor CCT3 vs TME state fractions
#   4. Adjacent hepatocyte CCT3 vs liver state fractions
#   5. Direct HCC vs Adjacent comparison:
#        - CCT3 higher in HCC hepatocyte/tumor spots
#        - test direction of immune/TME differences without prespecifying results
#
# Exports only SVG plots; all numerical analyses remain in memory.
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(Matrix)
  library(svglite)
  library(patchwork)
})

set.seed(123)
# Revised Figure 5C/D: original assignment reproduced; direction audited.

############################################################
# 0. Input files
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

out_dir <- "Figure5CD_SVG_only"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "SVG"), recursive = TRUE, showWarnings = FALSE)

min_features_per_spot <- 200
n_variable_features <- 3000
n_pcs <- 20
cluster_resolution <- 0.8
hepatocyte_quantile_cutoff <- 0.60
min_sender_spots_per_sample <- 20
epsilon <- 1e-6

############################################################
# 1. Spatial signatures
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

compartment_signature_sets <- list(
  Hepatocyte = hepatocyte_signature,
  Hepatocyte_Tumor = hepatocyte_tumor_signature,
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
  ),
  T_NK = c(
    "CD3D", "CD3E", "CD2", "TRAC", "CD8A", "CD8B",
    "NKG7", "GNLY", "PRF1", "GZMB", "KLRD1", "NCAM1"
  )
)

state_signature_sets <- list(
  Hepatocyte = hepatocyte_signature,
  Hepatocyte_Tumor = hepatocyte_tumor_signature,
  Macrophage_Mono = c(
    "CD68", "CD14", "LYZ", "LST1", "FCGR3A",
    "C1QA", "C1QB", "C1QC", "MARCO", "APOE",
    "TREM2", "MSR1"
  ),
  Myeloid = c(
    "LYZ", "S100A8", "S100A9", "TYROBP",
    "FCGR3A", "LST1", "CTSS"
  ),
  B_Plasma = c(
    "MS4A1", "CD79A", "CD79B", "BANK1",
    "MZB1", "JCHAIN", "SDC1"
  ),
  Exhausted_T = c(
    "PDCD1", "CTLA4", "HAVCR2", "LAG3",
    "TIGIT", "TOX", "CXCL13", "ENTPD1"
  ),
  Treg = c(
    "FOXP3", "IL2RA", "CTLA4", "IKZF2",
    "TIGIT", "TNFRSF18"
  ),
  CD8_T = c(
    "CD8A", "CD8B", "GZMB", "PRF1",
    "NKG7", "GZMH", "GZMK"
  ),
  Dendritic = c(
    "FCER1A", "CLEC10A", "CD1C", "ITGAX",
    "LAMP3", "CCR7", "IRF8"
  ),
  Fibroblast = c(
    "COL1A1", "COL1A2", "COL3A1", "DCN",
    "LUM", "PDGFRA", "ACTA2", "TAGLN"
  ),
  T_NK = c(
    "CD3D", "CD3E", "TRAC", "NKG7",
    "GNLY", "KLRD1", "NCAM1", "PRF1"
  ),
  CD4_T = c(
    "CD4", "IL7R", "CCR7", "LTB", "TCF7", "SELL"
  ),
  Endothelial = c(
    "PECAM1", "VWF", "KDR", "FLT1", "CLDN5", "ENG", "ESAM"
  )
)

compartment_order_hcc <- c(
  "Hepatocyte_Tumor",
  "Myeloid_DC",
  "B_Plasma",
  "Stromal",
  "T_NK"
)

compartment_order_adjacent <- c(
  "Stromal",
  "T_NK",
  "Myeloid_DC",
  "B_Plasma",
  "Hepatocyte"
)

state_order_hcc <- c(
  "Hepatocyte_Tumor",
  "Macrophage_Mono",
  "Myeloid",
  "B_Plasma",
  "Exhausted_T",
  "Treg",
  "CD8_T",
  "Dendritic",
  "Fibroblast",
  "T_NK",
  "CD4_T",
  "Endothelial"
)

state_order_adjacent <- c(
  "Endothelial",
  "Dendritic",
  "T_NK",
  "Myeloid",
  "Macrophage_Mono",
  "CD4_T",
  "CD8_T",
  "Fibroblast",
  "Treg",
  "Exhausted_T",
  "B_Plasma",
  "Hepatocyte"
)

immune_compartment_order <- c(
  "T_NK",
  "Myeloid_DC",
  "B_Plasma",
  "Stromal"
)

immune_state_order <- c(
  "T_NK",
  "CD8_T",
  "CD4_T",
  "Treg",
  "Exhausted_T",
  "Myeloid",
  "Macrophage_Mono",
  "Dendritic",
  "B_Plasma",
  "Fibroblast",
  "Endothelial"
)

compartment_colors <- c(
  "Hepatocyte" = "#E6D72A",
  "Hepatocyte_Tumor" = "#8B1A1A",
  "Myeloid_DC" = "#F4A582",
  "B_Plasma" = "#F4B6C2",
  "Stromal" = "#4393C3",
  "T_NK" = "#80CDC1"
)

state_colors <- c(
  "Hepatocyte" = "#E6D72A",
  "Hepatocyte_Tumor" = "#8B1A1A",
  "Macrophage_Mono" = "#A6611A",
  "Myeloid" = "#DFC27D",
  "B_Plasma" = "#F4B6C2",
  "Exhausted_T" = "#C7EAE5",
  "Treg" = "#B8B65C",
  "CD8_T" = "#80CDC1",
  "Dendritic" = "#018571",
  "Fibroblast" = "#4393C3",
  "T_NK" = "#5AB4AC",
  "CD4_T" = "#01665E",
  "Endothelial" = "#FDB863"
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
    legend.text = element_text(color = "black", size = 7)
  )

############################################################
# 2. Helper functions
############################################################


get_assay_counts_safe <- function(object, assay_use = NULL) {
  if (is.null(assay_use)) {
    assay_use <- ifelse("Spatial" %in% Assays(object), "Spatial", DefaultAssay(object))
  }
  
  counts <- tryCatch({
    if (packageVersion("SeuratObject") >= "5.0.0") {
      GetAssayData(object, assay = assay_use, layer = "counts")
    } else {
      GetAssayData(object, assay = assay_use, slot = "counts")
    }
  }, error = function(e) NULL)
  
  if (is.null(counts) || nrow(counts) == 0 || ncol(counts) == 0) {
    stop("No usable raw counts matrix found in assay: ", assay_use)
  }
  
  counts
}

get_assay_data_safe <- function(object, assay_use = NULL, slot_use = "data") {
  if (is.null(assay_use)) assay_use <- DefaultAssay(object)
  
  if (packageVersion("SeuratObject") >= "5.0.0") {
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

assign_tissue_specific_dominant <- function(meta_df, tissue_col, tissue_to_signatures, score_suffix) {
  out <- rep(NA_character_, nrow(meta_df))
  
  for (tissue_use in names(tissue_to_signatures)) {
    idx <- which(as.character(meta_df[[tissue_col]]) == tissue_use)
    if (length(idx) == 0) next
    
    sigs <- tissue_to_signatures[[tissue_use]]
    score_cols <- paste0(sigs, score_suffix)
    score_cols <- score_cols[score_cols %in% colnames(meta_df)]
    if (length(score_cols) == 0) next
    
    mat <- as.matrix(meta_df[idx, score_cols, drop = FALSE])
    mat_scaled <- scale(mat)
    mat_scaled[is.na(mat_scaled)] <- -Inf
    colnames(mat_scaled) <- gsub(paste0(score_suffix, "$"), "", score_cols)
    
    max_idx <- max.col(mat_scaled, ties.method = "first")
    max_val <- apply(mat_scaled, 1, max, na.rm = TRUE)
    assigned <- colnames(mat_scaled)[max_idx]
    assigned[!is.finite(max_val)] <- NA_character_
    out[idx] <- assigned
  }
  
  out
}

safe_spearman <- function(x, y) {
  df <- tibble(
    x = as.numeric(x),
    y = as.numeric(y)
  ) %>%
    filter(is.finite(x), is.finite(y))
  
  if (nrow(df) < 3) {
    return(tibble(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  }
  
  if (length(unique(df$x)) < 2 || length(unique(df$y)) < 2) {
    return(tibble(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  }
  
  ct <- suppressWarnings(
    tryCatch(
      cor.test(df$x, df$y, method = "spearman", exact = FALSE),
      error = function(e) NULL
    )
  )
  
  if (is.null(ct)) {
    return(tibble(n = nrow(df), rho = NA_real_, p_value = NA_real_))
  }
  
  tibble(
    n = nrow(df),
    rho = unname(ct$estimate),
    p_value = ct$p.value
  )
}

safe_wilcox <- function(value, group) {
  df <- tibble(
    value = as.numeric(value),
    group = factor(as.character(group))
  ) %>%
    filter(is.finite(value), !is.na(group))
  
  if (nrow(df) < 4) return(NA_real_)
  if (length(unique(df$group)) != 2) return(NA_real_)
  if (any(table(df$group) < 2)) return(NA_real_)
  
  suppressWarnings(
    tryCatch(
      wilcox.test(value ~ group, data = df, exact = FALSE)$p.value,
      error = function(e) NA_real_
    )
  )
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

format_p <- function(p, prefix = "Wilcoxon p") {
  if (is.na(p)) return(paste0(prefix, " = NA"))
  if (p == 0) return(paste0(prefix, " < 0.0001"))
  if (p < 0.0001) return(paste0(prefix, " < 0.0001"))
  paste0(prefix, " = ", signif(p, 3))
}

complete_fraction_table <- function(df, category_col, category_levels) {
  sample_info <- df %>%
    distinct(sample_id, Tissue, patient_id)
  
  grid <- tidyr::expand_grid(
    sample_info,
    category_value = category_levels
  )
  
  colnames(grid)[colnames(grid) == "category_value"] <- category_col
  
  df_complete <- grid %>%
    left_join(df, by = c("sample_id", "Tissue", "patient_id", category_col)) %>%
    mutate(
      n_spots = ifelse(is.na(n_spots), 0L, n_spots),
      total_spots = ifelse(is.na(total_spots), 0L, total_spots),
      fraction = ifelse(is.na(fraction), 0, fraction)
    )
  
  df_complete %>% group_by(sample_id, Tissue, patient_id) %>% mutate(total_spots = max(total_spots)) %>% ungroup()
}

############################################################
# 3. Load and merge spatial objects
############################################################

missing_files <- sample_table %>%
  filter(!file.exists(rds_path))

if (nrow(missing_files) > 0) {
  stop("Missing RDS files:\n", paste(missing_files$rds_path, collapse = "\n"))
}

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
  project = "HCC_ST_CCT3_Figure5_like_final"
)

DefaultAssay(combined) <- "RNA"
combined$Tissue <- factor(as.character(combined$Tissue), levels = c("Adjacent", "Tumor"))

message("Merged object:")
print(table(combined$Tissue))
print(table(combined$sample_id))
print(dim(combined))

############################################################
# 4. Normalize, cluster, and score signatures
############################################################

if (inherits(combined[["RNA"]], "Assay5")) combined <- JoinLayers(combined, assay = "RNA")
combined <- NormalizeData(combined, normalization.method = "LogNormalize", scale.factor = 10000)
if (!("CCT3" %in% rownames(combined))) {
  stop("CCT3 not found in spatial object. Check gene symbols.")
}

for (nm in names(compartment_signature_sets)) {
  combined <- safe_module_score(
    object = combined,
    genes = compartment_signature_sets[[nm]],
    score_name = paste0(nm, "_Score"),
    assay_use = DefaultAssay(combined)
  )
}

for (nm in names(state_signature_sets)) {
  combined <- safe_module_score(
    object = combined,
    genes = state_signature_sets[[nm]],
    score_name = paste0(nm, "_StateScore"),
    assay_use = DefaultAssay(combined)
  )
}

combined$CCT3_expr <- as.numeric(get_assay_data_safe(combined, "RNA", "data")["CCT3", colnames(combined)])

############################################################
# 5. Tissue-specific compartment/state assignment
############################################################

combined$Spatial_compartment <- assign_tissue_specific_dominant(
  meta_df = combined@meta.data,
  tissue_col = "Tissue",
  tissue_to_signatures = list(
    Adjacent = c("Hepatocyte", "Myeloid_DC", "B_Plasma", "Stromal", "T_NK"),
    Tumor = c("Hepatocyte_Tumor", "Myeloid_DC", "B_Plasma", "Stromal", "T_NK")
  ),
  score_suffix = "_Score"
)

combined$Spatial_state <- assign_tissue_specific_dominant(
  meta_df = combined@meta.data,
  tissue_col = "Tissue",
  tissue_to_signatures = list(
    Adjacent = c(
      "Hepatocyte",
      "Macrophage_Mono",
      "Myeloid",
      "B_Plasma",
      "Exhausted_T",
      "Treg",
      "CD8_T",
      "Dendritic",
      "Fibroblast",
      "T_NK",
      "CD4_T",
      "Endothelial"
    ),
    Tumor = c(
      "Hepatocyte_Tumor",
      "Macrophage_Mono",
      "Myeloid",
      "B_Plasma",
      "Exhausted_T",
      "Treg",
      "CD8_T",
      "Dendritic",
      "Fibroblast",
      "T_NK",
      "CD4_T",
      "Endothelial"
    )
  ),
  score_suffix = "_StateScore"
)

combined$Spatial_compartment <- factor(
  combined$Spatial_compartment,
  levels = c(
    "Hepatocyte",
    "Hepatocyte_Tumor",
    "Myeloid_DC",
    "B_Plasma",
    "Stromal",
    "T_NK"
  )
)

combined$Spatial_state <- factor(
  combined$Spatial_state,
  levels = c(
    "Hepatocyte",
    "Hepatocyte_Tumor",
    "Macrophage_Mono",
    "Myeloid",
    "B_Plasma",
    "Exhausted_T",
    "Treg",
    "CD8_T",
    "Dendritic",
    "Fibroblast",
    "T_NK",
    "CD4_T",
    "Endothelial"
  )
)

message("Spatial compartment distribution:")
print(table(combined$Tissue, combined$Spatial_compartment, useNA = "ifany"))

message("Spatial state distribution:")
print(table(combined$Tissue, combined$Spatial_state, useNA = "ifany"))

############################################################
# 6. Correct sender populations
############################################################

hep_cutoff_adjacent <- quantile(
  combined$Hepatocyte_Score[combined$Tissue == "Adjacent"],
  probs = hepatocyte_quantile_cutoff,
  na.rm = TRUE
)

hep_tumor_cutoff_tumor <- quantile(
  combined$Hepatocyte_Tumor_Score[combined$Tissue == "Tumor"],
  probs = hepatocyte_quantile_cutoff,
  na.rm = TRUE
)

combined$Sender_population <- "Other"

combined$Sender_population[
  combined$Tissue == "Adjacent" &
    combined$Hepatocyte_Score >= hep_cutoff_adjacent
] <- "Adjacent_Hepatocyte"

combined$Sender_population[
  combined$Tissue == "Tumor" &
    combined$Hepatocyte_Tumor_Score >= hep_tumor_cutoff_tumor
] <- "HCC_Hepatocyte_Tumor"

combined$Sender_population <- factor(
  combined$Sender_population,
  levels = c("Other", "Adjacent_Hepatocyte", "HCC_Hepatocyte_Tumor")
)

message("Sender population distribution:")
print(table(combined$Tissue, combined$Sender_population, useNA = "ifany"))

############################################################
# 7. Metadata and sample-level sender CCT3
############################################################

meta_all <- combined@meta.data %>%
  rownames_to_column("spot_id") %>%
  mutate(
    Tissue = factor(as.character(Tissue), levels = c("Adjacent", "Tumor")),
    sample_id = as.character(sample_id),
    patient_id = as.character(patient_id),
    Spatial_compartment = as.character(Spatial_compartment),
    Spatial_state = as.character(Spatial_state),
    Sender_label = case_when(
      Tissue == "Adjacent" & Sender_population == "Adjacent_Hepatocyte" ~ "Adjacent hepatocyte",
      Tissue == "Tumor" & Sender_population == "HCC_Hepatocyte_Tumor" ~ "HCC hepatocyte/tumor",
      TRUE ~ "Other"
    )
  )

sender_spot_table <- meta_all %>%
  filter(Sender_label %in% c("Adjacent hepatocyte", "HCC hepatocyte/tumor")) %>%
  mutate(
    Sender_label = factor(
      Sender_label,
      levels = c("Adjacent hepatocyte", "HCC hepatocyte/tumor")
    )
  )

sender_cct3_by_sample <- sender_spot_table %>%
  group_by(sample_id, Tissue, patient_id, Sender_label) %>%
  summarise(
    n_sender_spots = n(),
    mean_sender_CCT3 = mean(CCT3_expr, na.rm = TRUE),
    median_sender_CCT3 = median(CCT3_expr, na.rm = TRUE),
    pct_sender_CCT3_positive = mean(CCT3_expr > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  filter(n_sender_spots >= min_sender_spots_per_sample)

############################################################
# 8. Sample-level compartment and state fractions
############################################################

compartment_fraction_raw <- meta_all %>%
  filter(!is.na(Spatial_compartment)) %>%
  count(sample_id, Tissue, patient_id, Spatial_compartment, name = "n_spots") %>%
  group_by(sample_id, Tissue, patient_id) %>%
  mutate(
    total_spots = sum(n_spots),
    fraction = n_spots / total_spots
  ) %>%
  ungroup()

state_fraction_raw <- meta_all %>%
  filter(!is.na(Spatial_state)) %>%
  count(sample_id, Tissue, patient_id, Spatial_state, name = "n_spots") %>%
  group_by(sample_id, Tissue, patient_id) %>%
  mutate(
    total_spots = sum(n_spots),
    fraction = n_spots / total_spots
  ) %>%
  ungroup()

compartment_fraction_by_sample <- complete_fraction_table(
  df = compartment_fraction_raw,
  category_col = "Spatial_compartment",
  category_levels = c(
    "Hepatocyte",
    "Hepatocyte_Tumor",
    "Myeloid_DC",
    "B_Plasma",
    "Stromal",
    "T_NK"
  )
)

state_fraction_by_sample <- complete_fraction_table(
  df = state_fraction_raw,
  category_col = "Spatial_state",
  category_levels = c(
    "Hepatocyte",
    "Hepatocyte_Tumor",
    "Macrophage_Mono",
    "Myeloid",
    "B_Plasma",
    "Exhausted_T",
    "Treg",
    "CD8_T",
    "Dendritic",
    "Fibroblast",
    "T_NK",
    "CD4_T",
    "Endothelial"
  )
)

############################################################
# 9. Direction-audited, descriptive section-level comparisons
############################################################
# Each section contributes equally. Two patients have paired sections.
# No independent-section significance tests or spot-level P values.
# Primary panels reproduce the original tissue-specific assignment.

compare <- function(dat, category, value, order) {
  d <- dat %>% transmute(sample_id, patient_id, Tissue,
                         population = as.character(.data[[category]]),
                         value = .data[[value]]) %>%
    filter(population %in% order)
  stopifnot(!anyDuplicated(d[c('sample_id','population')]),
            all(is.finite(d$value)))
  stopifnot(all(table(d$population) == nrow(sample_table)))
  ans <- d %>% group_by(population) %>% summarise(
    n_HCC = sum(Tissue == 'Tumor'), n_Adjacent = sum(Tissue == 'Adjacent'),
    mean_HCC = mean(value[Tissue == 'Tumor']),
    mean_Adjacent = mean(value[Tissue == 'Adjacent']),
    delta_HCC_minus_Adjacent = mean_HCC - mean_Adjacent,
    delta_Adjacent_minus_HCC = -delta_HCC_minus_Adjacent,
    .groups = 'drop') %>% mutate(direction = case_when(
      delta_HCC_minus_Adjacent < 0 ~ 'Lower in HCC',
      delta_HCC_minus_Adjacent > 0 ~ 'Higher in HCC',
      TRUE ~ 'No difference'))
  stopifnot(all(ans$n_HCC == 8), all(ans$n_Adjacent == 3))
  paired <- d %>% select(patient_id, Tissue, population, value) %>%
    pivot_wider(names_from = Tissue, values_from = value) %>%
    filter(is.finite(Tumor), is.finite(Adjacent)) %>%
    mutate(paired_HCC_minus_Adjacent = Tumor - Adjacent)
  list(summary = ans, section = d, paired = paired)
}

plot_delta <- function(tab, order, colors, panel, metric) {
  df <- tab %>% mutate(population = factor(population, levels = rev(order)))
  ggplot(df, aes(delta_HCC_minus_Adjacent, population, fill = population)) +
    geom_col(width = .72, color = 'black', linewidth = .25) +
    geom_vline(xintercept = 0, linewidth = .4) +
    scale_fill_manual(values = colors) + theme_pub +
    theme(legend.position = 'none') +
    labs(title = panel, subtitle = 'Negative: lower in HCC; positive: higher in HCC',
         x = metric, y = NULL)
}

save_plot <- function(plot, name, width, height) {
  ggsave(file.path(out_dir, 'SVG', paste0(name, '.svg')), plot,
         width = width, height = height, device = svglite::svglite)
}

C <- compare(compartment_fraction_by_sample, 'Spatial_compartment', 'fraction', immune_compartment_order)
D <- compare(state_fraction_by_sample, 'Spatial_state', 'fraction', immune_state_order)
pC <- plot_delta(C$summary, immune_compartment_order, compartment_colors,
                 'C  Immune/TME compartments', 'Mean dominant-spot fraction difference: HCC - Adjacent')
pD <- plot_delta(D$summary, immune_state_order, state_colors,
                 'D  Immune/TME states', 'Mean dominant-spot fraction difference: HCC - Adjacent')
save_plot(pC, 'Figure5C', 7, 4)
save_plot(pD, 'Figure5D', 7, 5.5)
save_plot(pC / pD, 'Figure5CD', 7, 9.5)

# Exploratory within-HCC associations: independent HCC sections (one per patient).
# These are distinct from the between-tissue contrasts; nominal P and BH FDR.
cor_hcc <- function(dat) {
  dat %>% filter(Tissue == 'Tumor') %>%
    inner_join(sender_cct3_by_sample %>% select(sample_id, mean_sender_CCT3), by = 'sample_id') %>%
    group_by(population) %>% group_modify(~safe_spearman(.x$mean_sender_CCT3, .x$value)) %>% ungroup()
}
correlations <- bind_rows(cor_hcc(C$section) %>% mutate(panel = 'Compartment_fraction'),
                          cor_hcc(D$section) %>% mutate(panel = 'State_fraction')) %>%
  mutate(FDR_all = p.adjust(p_value, method = 'BH'))

print(C$summary); print(D$summary)
message('Interpret signs as computed; do not reverse or omit discordant populations.')
