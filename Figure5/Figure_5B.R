# Figure 5B — CCT3 in hepatocyte/tumor-enriched spatial spots
# Run from repository root: Rscript Figure_5B.R
# Only Figure_5B.svg is written; counts, tests and versions print to stdout.
# CR2-only figure; post hoc all-section analysis. Report previously obtained
# permutation results separately in the manuscript/reviewer response.
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(Matrix)
  library(svglite)
})

for (pkg in c("clubSandwich")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Install required package: ", pkg)
  }
}
set.seed(123)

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

min_features_per_spot <- 200
n_variable_features <- 3000
n_pcs <- 20
cluster_resolution <- 0.8
hepatocyte_high_quantile <- 0.60

hepatocyte_tumor_signature <- c(
  "ALB", "APOA1", "APOA2", "TTR", "TF",
  "FGB", "FGG", "HP",
  "KRT8", "KRT18", "EPCAM", "KRT19",
  "AFP", "GPC3", "PROM1", "SOX9"
)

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
    stop("No usable raw counts matrix found in assay: ", assay_use)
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

missing_files <- sample_table %>% filter(!file.exists(rds_path))

if (nrow(missing_files) > 0) {
  stop("Missing RDS files:\n", paste(missing_files$rds_path, collapse = "\n"))
}

sample_ids_order <- as.character(sample_table$sample_id)

objects_raw <- setNames(vector("list", length(sample_ids_order)), sample_ids_order)
objects_clean <- setNames(vector("list", length(sample_ids_order)), sample_ids_order)

for (i in seq_along(sample_ids_order)) {
  sid <- sample_ids_order[i]
  message("Loading raw object: ", sid)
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
  project = "HCC_ST_CCT3_hepatocyte_expression"
)

DefaultAssay(combined) <- "RNA"
combined$Tissue <- factor(as.character(combined$Tissue), levels = c("Adjacent", "Tumor"))

message("Merged object:")
print(table(combined$Tissue))
print(table(combined$sample_id))
print(dim(combined))

############################################################
# 3. Normalize, cluster, and score hepatocyte/tumor signature
############################################################

if (inherits(combined[["RNA"]], "Assay5")) {
  combined <- JoinLayers(combined, assay = "RNA")
}
combined <- NormalizeData(combined, normalization.method = "LogNormalize", scale.factor = 10000)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = n_variable_features)
combined <- ScaleData(combined, features = rownames(combined), verbose = FALSE)
combined <- RunPCA(combined, features = VariableFeatures(combined), verbose = FALSE)
combined <- FindNeighbors(combined, reduction = "pca", dims = 1:n_pcs)
combined <- FindClusters(combined, resolution = cluster_resolution)

if (!("CCT3" %in% rownames(combined))) {
  stop("CCT3 not found in spatial object. Check gene symbols.")
}

combined <- safe_module_score(
  object = combined,
  genes = hepatocyte_tumor_signature,
  score_name = "Hepatocyte_Tumor_Score",
  assay_use = DefaultAssay(combined)
)

combined$CCT3_expr <- FetchData(combined, vars = "CCT3")[, 1]

# Retain all QC-passing spots, including zero CCT3 expression.
spots <- combined@meta.data %>%
  rownames_to_column("spot_id") %>%
  select(spot_id, sample_id, patient_id, Tissue, CCT3_expr,
         Hepatocyte_Tumor_Score)
stopifnot(all(is.finite(spots$CCT3_expr)),
          all(is.finite(spots$Hepatocyte_Tumor_Score)))

# Within-section enrichment (ties at threshold retained).
sensitivity <- spots %>% group_by(sample_id) %>%
  filter(Hepatocyte_Tumor_Score >= quantile(Hepatocyte_Tumor_Score, hepatocyte_high_quantile)) %>%
  ungroup()
if (!setequal(unique(sensitivity$sample_id), sample_table$sample_id)) {
  stop("Not all input sections contain QC-passing spots.")
}

analyse <- function(dat, label) {
  section <- dat %>% group_by(patient_id, sample_id, Tissue) %>%
    summarise(n_spots = n(), mean_CCT3 = mean(CCT3_expr), .groups = "drop")
  stopifnot(!anyDuplicated(section[c("patient_id", "Tissue")]),
            all(c("Adjacent", "Tumor") %in% as.character(section$Tissue)))
  counts <- sample_table %>% select(patient_id, sample_id, Tissue) %>%
    left_join(section, by = c("patient_id", "sample_id", "Tissue")) %>%
    mutate(n_spots = coalesce(n_spots, 0L))
  paired_ids <- section %>% count(patient_id) %>% filter(n == 2) %>% pull(patient_id)
  cat("\n", label, "\n", sep = "")
  print(counts, n = Inf)
  print(section %>% group_by(Tissue) %>% summarise(
    patients = n_distinct(patient_id), sections = n(), spots = sum(n_spots),
    mean_section_CCT3 = mean(mean_CCT3), .groups = "drop"))
  cat("Unique patients:", n_distinct(section$patient_id),
      "\nMatched patients:", paste(paired_ids, collapse = ", "),
      "\nExcluded sections:", paste(counts$sample_id[counts$n_spots == 0], collapse = ", "),
      "\n")
  # Additional post hoc robustness analysis: equal section weights,
  # patient-clustered CR2 covariance and Satterthwaite inference.
  fit <- lm(mean_CCT3 ~ Tissue, data = section)
  term <- match("TissueTumor", names(coef(fit)))
  stopifnot(!is.na(term))
  robust <- tryCatch({
    V <- clubSandwich::vcovCR(fit, cluster = section$patient_id, type = "CR2")
    ct <- as.data.frame(clubSandwich::coef_test(
      fit, vcov = V, test = "Satterthwaite", coefs = term))
    stopifnot(nrow(ct) == 1L, all(c("p_Satt", "df_Satt", "SE") %in% names(ct)))
    beta <- unname(coef(fit)[term])
    se <- ct$SE[1]
    df <- ct$df_Satt[1]
    stopifnot(is.finite(se), se > 0, is.finite(df), df > 0,
              is.finite(ct$p_Satt[1]))
    ci <- beta + c(-1, 1) * qt(0.975, df) * se
    list(p = ct$p_Satt[1], beta = beta, se = se, df = df, ci = ci)
  }, error = function(e) {
    warning("CR2 inference unavailable: ", conditionMessage(e))
    list(p = NA_real_, beta = unname(coef(fit)[term]),
         se = NA_real_, df = NA_real_, ci = c(NA_real_, NA_real_))
  })
  cat("Post hoc patient-clustered CR2 regression:\n")
  print(robust)
  list(section = section, paired = filter(section, patient_id %in% paired_ids),
       label = label, robust = robust)
}
r <- analyse(sensitivity, "Within-section threshold (post hoc CR2)")
if (!is.finite(r$robust$p)) stop("CR2 inference failed; no figure exported.")

# Publication panel: all-section CR2 analysis only.
cols <- c(Adjacent = "#9999A5", Tumor = "#398052")
subtitle_text <- paste0(
  "CR2 (post hoc) p = ", format.pval(r$robust$p, digits = 3),
  "\nDifference = ", sprintf("%.3f", r$robust$beta),
  "; 95% CI [", paste(sprintf("%.3f", r$robust$ci), collapse = ", "), "]",
  "\n", n_distinct(r$section$patient_id), " patients; ", nrow(r$section),
  " sections; ", format(sum(r$section$n_spots), big.mark = ",", scientific = FALSE), " spots")
fig <- ggplot(r$section, aes(Tissue, mean_CCT3, fill = Tissue)) +
  geom_line(data = r$paired, aes(group = patient_id), color = "grey35", linewidth = 0.5) +
  geom_point(shape = 23, size = 3.3, color = "black") +
  stat_summary(fun = mean, geom = "point", shape = 95, size = 10, color = "black") +
  scale_x_discrete(labels = c(Adjacent = "Adjacent liver", Tumor = "HCC")) +
  scale_fill_manual(values = cols) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.03, 0.10))) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", axis.text = element_text(color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
        plot.subtitle = element_text(hjust = 0.5, size = 9),
        plot.caption = element_text(size = 8, hjust = 0.5)) +
  labs(title = "CCT3 expression in spatial hepatocyte/tumor-enriched spots",
       subtitle = subtitle_text, x = NULL, y = "Mean normalized CCT3 expression per section",
       caption = "Diamonds: section means; bars: group means.\nGrey lines connect matched patients.")
ggsave("Figure_5B.svg", fig, width = 5.2, height = 4.8, device = svglite::svglite)
cat("clubSandwich version:", as.character(packageVersion("clubSandwich")), "\n")
print(sessionInfo())
