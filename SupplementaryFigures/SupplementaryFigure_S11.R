#!/usr/bin/env Rscript
# Supplementary Figure S11 only. Uses original saved DEG/TF/fgsea results.
required_packages <- c(
  "Seurat",
  "SeuratObject",
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "lme4",
  "lmerTest",
  "openxlsx",
  "patchwork",
  "svglite"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages) > 0) {
  stop(
    paste0(
      "Install missing packages first:\n",
      paste(
        "install.packages('",
        missing_packages,
        "')",
        sep = "",
        collapse = "\n"
      )
    )
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(openxlsx)
  library(patchwork)
  library(svglite)
  library(stringr)
})


############################################################
# 2. USER SETTINGS
############################################################

INPUT_RDS <- "CCT3_high_vs_low_DEG_pathway_TF_activity_results.rds"

OUTPUT_DIR <- "CCT3_MYC_PLA2G2A_advanced_mechanistic_analysis"

EXPRESSION_ASSAY <- "RNA"

PATIENT_COLUMN <- NULL

STATE_COLUMN <- NULL

CCT3_GROUP_COLUMN <- "CCT3_group"

MYC_TF_NAME <- "MYC"

MIN_CELLS_PER_PATIENT <- 20

MIN_CELLS_PER_STATE <- 50

MIN_PATIENTS_PER_STATE <- 3

MIN_TF_SD <- 1e-6

# Fast prefilter: only the top candidate TFs proceed to mixed-model testing.
# This reduces runtime while keeping the final inference patient-aware.
MAX_TF_CANDIDATES_FOR_MIXED_MODELS <- 100

MAX_CELLS_FOR_TF_PREFILTER <- 20000

N_BOOT <- 1000

MAX_CELLS_PER_PATIENT_BOOTSTRAP <- 1000

MAX_PLOT_CELLS <- 50000

TOP_TF_MEDIATORS_TO_PLOT <- 20

RUN_STATE_SPECIFIC_ANALYSIS <- TRUE

RUN_TF_MEDIATOR_SCREEN <- TRUE

RUN_BOOTSTRAP_MEDIATION <- TRUE

set.seed(1234)


args <- commandArgs(TRUE)
if(length(args)>0) INPUT_RDS <- args[1]
out_pdf <- if(length(args)>1) args[2] else "SupplementaryFigureS11.pdf"
RUN_STATE_SPECIFIC_ANALYSIS <- FALSE
zscore_safe <- function(x) {

  x <- as.numeric(x)

  if (
    length(x) == 0 ||
    all(is.na(x))
  ) {
    return(
      rep(
        NA_real_,
        length(x)
      )
    )
  }

  x_sd <- sd(
    x,
    na.rm = TRUE
  )

  if (
    !is.finite(x_sd) ||
    x_sd == 0
  ) {
    return(
      rep(
        0,
        length(x)
      )
    )
  }

  as.numeric(
    scale(x)
  )
}


format_p <- function(p) {

  if (
    length(p) == 0 ||
    is.na(p)
  ) {
    return("P = NA")
  }

  if (p < 0.001) {
    return("P < 0.001")
  }

  paste0(
    "P = ",
    formatC(
      p,
      format = "f",
      digits = 3
    )
  )
}


safe_quantile <- function(
    x,
    probability
) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  as.numeric(
    quantile(
      x,
      probs = probability,
      na.rm = TRUE,
      names = FALSE
    )
  )
}


safe_spearman <- function(
    x,
    y,
    comparison_name
) {

  keep <- complete.cases(
    x,
    y
  ) &
    is.finite(x) &
    is.finite(y)

  x <- x[keep]
  y <- y[keep]

  if (
    length(x) < 3 ||
    length(unique(x)) < 2 ||
    length(unique(y)) < 2
  ) {

    return(
      data.frame(
        Comparison = comparison_name,
        N = length(x),
        Spearman_rho = NA_real_,
        P_value = NA_real_,
        stringsAsFactors = FALSE
      )
    )
  }

  test <- suppressWarnings(
    cor.test(
      x,
      y,
      method = "spearman",
      exact = FALSE
    )
  )

  data.frame(
    Comparison = comparison_name,
    N = length(x),
    Spearman_rho = unname(
      test$estimate
    ),
    P_value = test$p.value,
    stringsAsFactors = FALSE
  )
}


extract_fixed_effects <- function(
    model,
    model_name,
    model_type,
    n_cells,
    n_patients,
    formula_text
) {

  coefficient_matrix <- coef(
    summary(model)
  )

  coefficient_df <- as.data.frame(
    coefficient_matrix,
    check.names = FALSE
  )

  coefficient_df$Term <- rownames(
    coefficient_df
  )

  rownames(
    coefficient_df
  ) <- NULL

  estimate_column <- which(
    colnames(
      coefficient_df
    ) == "Estimate"
  )

  se_column <- which(
    colnames(
      coefficient_df
    ) == "Std. Error"
  )

  p_column <- grep(
    "^Pr\\(",
    colnames(
      coefficient_df
    )
  )

  if (length(estimate_column) == 0) {
    stop(
      paste0(
        "Estimate column not found for model: ",
        model_name
      )
    )
  }

  if (length(se_column) == 0) {
    stop(
      paste0(
        "Std. Error column not found for model: ",
        model_name
      )
    )
  }

  result <- data.frame(
    Model = rep(
      model_name,
      nrow(coefficient_df)
    ),
    Model_type = rep(
      model_type,
      nrow(coefficient_df)
    ),
    Formula = rep(
      formula_text,
      nrow(coefficient_df)
    ),
    N_cells = rep(
      n_cells,
      nrow(coefficient_df)
    ),
    N_patients = rep(
      n_patients,
      nrow(coefficient_df)
    ),
    Term = coefficient_df$Term,
    Estimate = as.numeric(
      coefficient_df[
        ,
        estimate_column[1]
      ]
    ),
    Std_error = as.numeric(
      coefficient_df[
        ,
        se_column[1]
      ]
    ),
    stringsAsFactors = FALSE
  )

  if (length(p_column) > 0) {

    result$P_value <- as.numeric(
      coefficient_df[
        ,
        p_column[1]
      ]
    )

  } else {

    result$P_value <- NA_real_
  }

  result$CI_low <- result$Estimate -
    1.96 *
    result$Std_error

  result$CI_high <- result$Estimate +
    1.96 *
    result$Std_error

  result
}


term_variables <- function(term) {

  tryCatch(
    all.vars(
      as.formula(
        paste0("~ ", term)
      )
    ),
    error = function(e) character(0)
  )
}


validate_fixed_terms <- function(
    fixed_terms,
    data
) {

  keep <- vapply(
    fixed_terms,
    function(term) {

      variables <- term_variables(term)

      length(variables) > 0 &&
        all(
          variables %in%
            colnames(data)
        )
    },
    FUN.VALUE = logical(1)
  )

  fixed_terms[keep]
}


fit_patient_aware_lmer <- function(
    response,
    fixed_terms,
    data,
    model_name
) {

  fixed_terms <- validate_fixed_terms(
    fixed_terms = fixed_terms,
    data = data
  )

  if (length(fixed_terms) == 0) {
    stop(
      paste0(
        "No valid fixed effects found for: ",
        model_name
      )
    )
  }

  fixed_variables <- unique(
    unlist(
      lapply(
        fixed_terms,
        term_variables
      ),
      use.names = FALSE
    )
  )

  model_variables <- unique(
    c(
      response,
      fixed_variables,
      "patient"
    )
  )

  model_data <- data[
    complete.cases(
      data[
        model_variables
      ]
    ),
    ,
    drop = FALSE
  ]

  model_data <- model_data[
    is.finite(
      model_data[[response]]
    ),
    ,
    drop = FALSE
  ]

  n_patients <- dplyr::n_distinct(
    model_data$patient
  )

  fixed_part <- paste(
    fixed_terms,
    collapse = " + "
  )

  if (n_patients >= 3) {

    formula_text <- paste0(
      response,
      " ~ ",
      fixed_part,
      " + (1 | patient)"
    )

    model <- lmerTest::lmer(
      formula = as.formula(
        formula_text
      ),
      data = model_data,
      REML = FALSE,
      control = lme4::lmerControl(
        optimizer = "bobyqa",
        optCtrl = list(
          maxfun = 100000
        )
      )
    )

    model_type <- "mixed_effects"

  } else {

    formula_text <- paste0(
      response,
      " ~ ",
      fixed_part
    )

    model <- lm(
      formula = as.formula(
        formula_text
      ),
      data = model_data
    )

    model_type <- "linear_model"
  }

  list(
    model = model,
    results = extract_fixed_effects(
      model = model,
      model_name = model_name,
      model_type = model_type,
      n_cells = nrow(model_data),
      n_patients = n_patients,
      formula_text = formula_text
    ),
    data = model_data,
    model_type = model_type,
    formula = formula_text
  )
}


fit_patient_aware_glmer <- function(
    response,
    fixed_terms,
    data,
    model_name
) {

  fixed_terms <- validate_fixed_terms(
    fixed_terms = fixed_terms,
    data = data
  )

  if (length(fixed_terms) == 0) {
    stop(
      paste0(
        "No valid fixed effects found for: ",
        model_name
      )
    )
  }

  fixed_variables <- unique(
    unlist(
      lapply(
        fixed_terms,
        term_variables
      ),
      use.names = FALSE
    )
  )

  model_variables <- unique(
    c(
      response,
      fixed_variables,
      "patient"
    )
  )

  model_data <- data[
    complete.cases(
      data[
        model_variables
      ]
    ),
    ,
    drop = FALSE
  ]

  n_patients <- dplyr::n_distinct(
    model_data$patient
  )

  fixed_part <- paste(
    fixed_terms,
    collapse = " + "
  )

  if (n_patients >= 3) {

    formula_text <- paste0(
      response,
      " ~ ",
      fixed_part,
      " + (1 | patient)"
    )

    model <- lme4::glmer(
      formula = as.formula(
        formula_text
      ),
      data = model_data,
      family = binomial(),
      control = lme4::glmerControl(
        optimizer = "bobyqa",
        optCtrl = list(
          maxfun = 100000
        )
      )
    )

    model_type <- "mixed_effects_logistic"

  } else {

    formula_text <- paste0(
      response,
      " ~ ",
      fixed_part
    )

    model <- glm(
      formula = as.formula(
        formula_text
      ),
      data = model_data,
      family = binomial()
    )

    model_type <- "logistic_model"
  }

  results <- extract_fixed_effects(
    model = model,
    model_name = model_name,
    model_type = model_type,
    n_cells = nrow(model_data),
    n_patients = n_patients,
    formula_text = formula_text
  )

  results$Odds_ratio <- exp(
    results$Estimate
  )

  results$OR_CI_low <- exp(
    results$CI_low
  )

  results$OR_CI_high <- exp(
    results$CI_high
  )

  list(
    model = model,
    results = results,
    data = model_data,
    model_type = model_type,
    formula = formula_text
  )
}


get_term_result <- function(
    result_table,
    term_pattern,
    exact = TRUE
) {

  if (exact) {

    x <- result_table %>%
      filter(
        Term == term_pattern
      )

  } else {

    x <- result_table %>%
      filter(
        grepl(
          term_pattern,
          Term
        )
      )
  }

  if (nrow(x) == 0) {
    return(NULL)
  }

  x[1, , drop = FALSE]
}


bootstrap_pvalue <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  p_lower <- (
    sum(
      x <= 0
    ) + 1
  ) / (
    length(x) + 1
  )

  p_upper <- (
    sum(
      x >= 0
    ) + 1
  ) / (
    length(x) + 1
  )

  min(
    1,
    2 *
      min(
        p_lower,
        p_upper
      )
  )
}


############################################################
# 5. READ INPUT RDS
############################################################

if (!file.exists(INPUT_RDS)) {

  stop(
    paste0(
      "Input RDS file not found:\n",
      INPUT_RDS
    )
  )
}

input_results <- readRDS(
  INPUT_RDS
)

message(
  "Objects detected in input RDS:"
)

print(
  names(input_results)
)


############################################################
# 6. EXTRACT REQUIRED OBJECTS
############################################################

if (
  !"hcc_de" %in%
  names(input_results)
) {

  stop(
    "The input RDS does not contain 'hcc_de'."
  )
}

if (
  !"tf_activity_matrix" %in%
  names(input_results)
) {

  stop(
    "The input RDS does not contain 'tf_activity_matrix'."
  )
}

hcc <- input_results$hcc_de

tf_activity_matrix <- input_results$tf_activity_matrix


if (!inherits(hcc, "Seurat")) {
  stop(
    "input_results$hcc_de is not a Seurat object."
  )
}

if (
  is.null(
    rownames(tf_activity_matrix)
  ) ||
  is.null(
    colnames(tf_activity_matrix)
  )
) {

  stop(
    paste0(
      "tf_activity_matrix must have TF names as row names ",
      "and cell IDs as column names."
    )
  )
}


############################################################
# 7. CHECK ASSAY AND REQUIRED GENES
############################################################

if (
  !EXPRESSION_ASSAY %in%
  Assays(hcc)
) {

  stop(
    paste0(
      "Assay '",
      EXPRESSION_ASSAY,
      "' not found. Available assays: ",
      paste(
        Assays(hcc),
        collapse = ", "
      )
    )
  )
}

DefaultAssay(hcc) <- EXPRESSION_ASSAY

required_genes <- c(
  "CCT3",
  "PLA2G2A"
)

missing_genes <- setdiff(
  required_genes,
  rownames(
    hcc[[EXPRESSION_ASSAY]]
  )
)

if (length(missing_genes) > 0) {

  stop(
    paste0(
      "Missing required genes: ",
      paste(
        missing_genes,
        collapse = ", "
      )
    )
  )
}


############################################################
# 8. DETECT PATIENT COLUMN
############################################################

meta <- hcc@meta.data

if (is.null(PATIENT_COLUMN)) {

  patient_candidates <- c(
    "patient",
    "Patient",
    "patient_id",
    "Patient_ID",
    "donor",
    "Donor",
    "sc_sample",
    "sample_id",
    "Sample",
    "orig.ident"
  )

  detected_patient_columns <- intersect(
    patient_candidates,
    colnames(meta)
  )

  if (
    length(
      detected_patient_columns
    ) == 0
  ) {

    stop(
      paste0(
        "No patient/sample column was detected.\n",
        "Available metadata columns:\n",
        paste(
          colnames(meta),
          collapse = ", "
        )
      )
    )
  }

  PATIENT_COLUMN <- detected_patient_columns[1]
}

message(
  "Patient/sample column used: ",
  PATIENT_COLUMN
)


############################################################
# 9. DETECT STATE COLUMN
############################################################

if (
  RUN_STATE_SPECIFIC_ANALYSIS &&
  is.null(STATE_COLUMN)
) {

  state_candidates <- c(
    "cell_state",
    "Cell_state",
    "state",
    "State",
    "celltype",
    "cell_type",
    "CellType",
    "Cell_type",
    "seurat_clusters",
    "cluster",
    "Cluster"
  )

  detected_state_columns <- intersect(
    state_candidates,
    colnames(meta)
  )

  if (
    length(
      detected_state_columns
    ) > 0
  ) {

    STATE_COLUMN <- detected_state_columns[1]

    message(
      "State/cluster column used: ",
      STATE_COLUMN
    )

  } else {

    warning(
      paste0(
        "No state/cluster column detected. ",
        "State-specific analysis will be skipped."
      )
    )

    RUN_STATE_SPECIFIC_ANALYSIS <- FALSE
  }
}


############################################################
# 10. EXTRACT MYC ACTIVITY
############################################################

myc_row <- which(
  toupper(
    rownames(
      tf_activity_matrix
    )
  ) ==
    toupper(
      MYC_TF_NAME
    )
)

if (length(myc_row) == 0) {

  myc_matches <- grep(
    "MYC",
    rownames(
      tf_activity_matrix
    ),
    ignore.case = TRUE,
    value = TRUE
  )

  stop(
    paste0(
      "Exact MYC row not found in tf_activity_matrix.\n",
      "MYC-related TF names found: ",
      paste(
        myc_matches,
        collapse = ", "
      )
    )
  )
}

myc_row <- myc_row[1]

myc_activity_vector <- as.numeric(
  tf_activity_matrix[
    myc_row,
    ,
    drop = TRUE
  ]
)

names(
  myc_activity_vector
) <- colnames(
  tf_activity_matrix
)


############################################################
# 11. IDENTIFY COMMON CELLS
############################################################

common_cells <- intersect(
  colnames(hcc),
  names(
    myc_activity_vector
  )
)

message(
  "Cells in Seurat object: ",
  ncol(hcc)
)

message(
  "Cells in TF activity matrix: ",
  length(
    myc_activity_vector
  )
)

message(
  "Common cells: ",
  length(common_cells)
)

if (length(common_cells) < 10) {

  stop(
    paste0(
      "Too few common cells between hcc_de and tf_activity_matrix: ",
      length(common_cells)
    )
  )
}


############################################################
# 12. EXTRACT EXPRESSION DATA
############################################################

if (
  utils::packageVersion(
    "SeuratObject"
  ) >=
    package_version(
      "5.0.0"
    )
) {

  expression_df <- FetchData(
    object = hcc,
    vars = c(
      "CCT3",
      "PLA2G2A"
    ),
    cells = common_cells,
    layer = "data"
  )

} else {

  expression_df <- FetchData(
    object = hcc,
    vars = c(
      "CCT3",
      "PLA2G2A"
    ),
    cells = common_cells,
    slot = "data"
  )
}


############################################################
# 13. BUILD MASTER ANALYSIS DATA FRAME
############################################################

analysis_df <- expression_df

analysis_df$cell_id <- rownames(
  analysis_df
)

analysis_df$MYC_activity <- as.numeric(
  myc_activity_vector[
    analysis_df$cell_id
  ]
)

analysis_df$patient <- as.character(
  hcc@meta.data[
    analysis_df$cell_id,
    PATIENT_COLUMN
  ]
)

if (
  !is.null(
    CCT3_GROUP_COLUMN
  ) &&
  CCT3_GROUP_COLUMN %in%
    colnames(
      hcc@meta.data
    )
) {

  analysis_df$CCT3_group <- as.character(
    hcc@meta.data[
      analysis_df$cell_id,
      CCT3_GROUP_COLUMN
    ]
  )

} else {

  analysis_df <- analysis_df %>%
    group_by(patient) %>%
    mutate(
      CCT3_group = ifelse(
        CCT3 >
          median(
            CCT3,
            na.rm = TRUE
          ),
        "CCT3_high",
        "CCT3_low"
      )
    ) %>%
    ungroup()
}


############################################################
# 14. STANDARDIZE CCT3 GROUP NAMES
############################################################

analysis_df$CCT3_group <- case_when(

  tolower(
    analysis_df$CCT3_group
  ) %in% c(
    "cct3_low",
    "cct3-low",
    "low"
  ) ~
    "CCT3_low",

  tolower(
    analysis_df$CCT3_group
  ) %in% c(
    "cct3_high",
    "cct3-high",
    "high"
  ) ~
    "CCT3_high",

  TRUE ~
    analysis_df$CCT3_group
)

analysis_df$CCT3_group <- factor(
  analysis_df$CCT3_group,
  levels = c(
    "CCT3_low",
    "CCT3_high"
  )
)


############################################################
# 15. ADD STATE/CELL-CLUSTER INFORMATION
############################################################

if (
  RUN_STATE_SPECIFIC_ANALYSIS &&
  !is.null(STATE_COLUMN)
) {

  analysis_df$cell_state <- as.character(
    hcc@meta.data[
      analysis_df$cell_id,
      STATE_COLUMN
    ]
  )
}


############################################################
# 16. ADD AVAILABLE COVARIATES
############################################################

possible_covariates <- unique(
  c(
    paste0(
      "nFeature_",
      EXPRESSION_ASSAY
    ),
    "nFeature_RNA",
    "S.Score",
    "G2M.Score",
    "percent.mt",
    "percent_mito"
  )
)

available_covariates <- intersect(
  possible_covariates,
  colnames(
    hcc@meta.data
  )
)


############################################################
# Remove duplicate nFeature columns
############################################################

nfeature_candidates <- available_covariates[
  grepl(
    "^nFeature",
    available_covariates
  )
]

if (
  length(
    nfeature_candidates
  ) > 1
) {

  preferred_nfeature <- paste0(
    "nFeature_",
    EXPRESSION_ASSAY
  )

  if (
    preferred_nfeature %in%
    nfeature_candidates
  ) {

    available_covariates <- setdiff(
      available_covariates,
      nfeature_candidates
    )

    available_covariates <- c(
      available_covariates,
      preferred_nfeature
    )

  } else {

    available_covariates <- setdiff(
      available_covariates,
      nfeature_candidates[-1]
    )
  }
}


############################################################
# Remove duplicate mitochondrial columns
############################################################

mito_candidates <- intersect(
  c(
    "percent.mt",
    "percent_mito"
  ),
  available_covariates
)

if (
  length(
    mito_candidates
  ) > 1
) {

  available_covariates <- setdiff(
    available_covariates,
    mito_candidates[-1]
  )
}


############################################################
# Add covariates
############################################################

for (
  covariate in
  available_covariates
) {

  analysis_df[[covariate]] <- hcc@meta.data[
    analysis_df$cell_id,
    covariate
  ]
}


############################################################
# 17. FILTER ANALYSIS DATA
############################################################

analysis_df <- analysis_df %>%
  filter(
    is.finite(CCT3),
    is.finite(PLA2G2A),
    is.finite(MYC_activity),
    !is.na(patient),
    patient != ""
  )


############################################################
# Remove patients with too few cells
############################################################

valid_patients <- analysis_df %>%
  count(
    patient,
    name = "n_cells"
  ) %>%
  filter(
    n_cells >=
      MIN_CELLS_PER_PATIENT
  ) %>%
  pull(patient)

analysis_df <- analysis_df %>%
  filter(
    patient %in%
      valid_patients
  )

message(
  "Final cells used: ",
  nrow(analysis_df)
)

message(
  "Final patients used: ",
  n_distinct(
    analysis_df$patient
  )
)


############################################################
# 18. DEFINE DETECTION STATUS
############################################################

analysis_df$PLA2G2A_positive <- ifelse(
  analysis_df$PLA2G2A > 0,
  1L,
  0L
)


############################################################
# 19. STANDARDIZE VARIABLES
############################################################

analysis_df$MYC_z <- zscore_safe(
  analysis_df$MYC_activity
)

analysis_df$CCT3_z <- zscore_safe(
  analysis_df$CCT3
)

analysis_df$PLA2G2A_z <- zscore_safe(
  analysis_df$PLA2G2A
)


############################################################
# Standardize covariates
############################################################

covariate_z_names <- character(0)

for (
  covariate in
  available_covariates
) {

  new_name <- paste0(
    make.names(
      covariate
    ),
    "_z"
  )

  analysis_df[[new_name]] <- zscore_safe(
    analysis_df[[covariate]]
  )

  covariate_z_names <- c(
    covariate_z_names,
    new_name
  )
}


############################################################
# Remove zero-variance covariates
############################################################

if (
  length(
    covariate_z_names
  ) > 0
) {

  covariate_z_names <- covariate_z_names[
    vapply(
      analysis_df[
        covariate_z_names
      ],
      function(x) {

        current_sd <- sd(
          x,
          na.rm = TRUE
        )

        is.finite(
          current_sd
        ) &&
          current_sd >
            0
      },
      FUN.VALUE = logical(1)
    )
  ]
}


############################################################
# 20. PRIMARY MODEL
#
# PLA2G2A ~ CCT3 * MYC + covariates + patient
############################################################

interaction_model <- fit_patient_aware_lmer(
  response = "PLA2G2A_z",
  fixed_terms = c(
    "CCT3_z * MYC_z",
    covariate_z_names
  ),
  data = analysis_df,
  model_name =
    "PLA2G2A continuous: CCT3 x MYC interaction"
)

interaction_results <- interaction_model$results


############################################################
# 21. HURDLE MODEL PART 1
#
# Does CCT3 predict PLA2G2A detection?
############################################################

detection_model <- fit_patient_aware_glmer(
  response = "PLA2G2A_positive",
  fixed_terms = c(
    "CCT3_z * MYC_z",
    covariate_z_names
  ),
  data = analysis_df,
  model_name =
    "PLA2G2A detection: CCT3 x MYC interaction"
)

detection_results <- detection_model$results


############################################################
# 22. HURDLE MODEL PART 2
#
# Among PLA2G2A-positive cells, does CCT3 predict abundance?
############################################################

positive_df <- analysis_df %>%
  filter(
    PLA2G2A_positive == 1
  )

positive_expression_model <- fit_patient_aware_lmer(
  response = "PLA2G2A_z",
  fixed_terms = c(
    "CCT3_z * MYC_z",
    covariate_z_names
  ),
  data = positive_df,
  model_name =
    "PLA2G2A abundance among positive cells: CCT3 x MYC interaction"
)

positive_expression_results <-
  positive_expression_model$results


############################################################
# 23. SIMPLE ADJUSTED CONTINUOUS MODEL
#
# PLA2G2A ~ CCT3 + MYC + covariates + patient
############################################################

continuous_adjusted_model <- fit_patient_aware_lmer(
  response = "PLA2G2A_z",
  fixed_terms = c(
    "CCT3_z",
    "MYC_z",
    covariate_z_names
  ),
  data = analysis_df,
  model_name =
    "PLA2G2A continuous: CCT3 adjusted for MYC"
)

continuous_adjusted_results <-
  continuous_adjusted_model$results


############################################################
# 24. MYC -> CCT3 MODEL
############################################################

myc_to_cct3_model <- fit_patient_aware_lmer(
  response = "CCT3_z",
  fixed_terms = c(
    "MYC_z",
    covariate_z_names
  ),
  data = analysis_df,
  model_name =
    "MYC activity to CCT3"
)

myc_to_cct3_results <-
  myc_to_cct3_model$results


############################################################
# 25. PATIENT-PAIRED CCT3-HIGH VS CCT3-LOW VALIDATION
############################################################

paired_patient_df <- analysis_df %>%
  filter(
    !is.na(CCT3_group)
  ) %>%
  group_by(
    patient,
    CCT3_group
  ) %>%
  summarise(
    n_cells = n(),
    mean_CCT3 = mean(
      CCT3,
      na.rm = TRUE
    ),
    mean_MYC_activity = mean(
      MYC_activity,
      na.rm = TRUE
    ),
    mean_PLA2G2A = mean(
      PLA2G2A,
      na.rm = TRUE
    ),
    PLA2G2A_positive_fraction = mean(
      PLA2G2A_positive,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


############################################################
# Keep patients with both groups
############################################################

paired_complete_patients <- paired_patient_df %>%
  count(
    patient,
    name = "n_groups"
  ) %>%
  filter(
    n_groups == 2
  ) %>%
  pull(patient)

paired_test_df <- paired_patient_df %>%
  filter(
    patient %in%
      paired_complete_patients
  )


############################################################
# Wide paired table
############################################################

paired_wide <- paired_test_df %>%
  select(
    patient,
    CCT3_group,
    mean_PLA2G2A,
    PLA2G2A_positive_fraction
  ) %>%
  pivot_wider(
    names_from =
      CCT3_group,
    values_from = c(
      mean_PLA2G2A,
      PLA2G2A_positive_fraction
    )
  )


############################################################
# Paired Wilcoxon tests
############################################################

paired_expression_test <- NULL

paired_detection_test <- NULL

if (
  nrow(
    paired_wide
  ) >= 3
) {

  paired_expression_test <- wilcox.test(
    paired_wide$mean_PLA2G2A_CCT3_high,
    paired_wide$mean_PLA2G2A_CCT3_low,
    paired = TRUE,
    exact = FALSE
  )

  paired_detection_test <- wilcox.test(
    paired_wide$PLA2G2A_positive_fraction_CCT3_high,
    paired_wide$PLA2G2A_positive_fraction_CCT3_low,
    paired = TRUE,
    exact = FALSE
  )
}


paired_test_results <- data.frame(

  Test = c(
    "Paired patient-level mean PLA2G2A: CCT3-high versus CCT3-low",
    "Paired patient-level PLA2G2A-positive fraction: CCT3-high versus CCT3-low"
  ),

  N_patients = c(
    nrow(
      paired_wide
    ),
    nrow(
      paired_wide
    )
  ),

  P_value = c(
    if (
      !is.null(
        paired_expression_test
      )
    ) {
      paired_expression_test$p.value
    } else {
      NA_real_
    },
    if (
      !is.null(
        paired_detection_test
      )
    ) {
      paired_detection_test$p.value
    } else {
      NA_real_
    }
  ),

  stringsAsFactors = FALSE
)


############################################################
# 30. PLOT DATA DOWNSAMPLING
############################################################

if (
  nrow(
    analysis_df
  ) >
    MAX_PLOT_CELLS
) {

  plot_df <- analysis_df %>%
    slice_sample(
      n =
        MAX_PLOT_CELLS
    )

} else {

  plot_df <- analysis_df
}


############################################################
# 31. PLOT 1
# MYC activity in CCT3-high versus CCT3-low
############################################################

group_model <- fit_patient_aware_lmer(
  response = "MYC_z",
  fixed_terms = c(
    "CCT3_group",
    covariate_z_names
  ),
  data = analysis_df %>%
    filter(
      !is.na(
        CCT3_group
      )
    ),
  model_name =
    "MYC activity in CCT3-high versus CCT3-low"
)

group_effect <- get_term_result(
  group_model$results,
  "^CCT3_group",
  exact = FALSE
)

group_p <- if (
  !is.null(
    group_effect
  )
) {
  group_effect$P_value
} else {
  NA_real_
}


p1 <- ggplot(
  analysis_df %>%
    filter(
      !is.na(
        CCT3_group
      )
    ),
  aes(
    x =
      CCT3_group,
    y =
      MYC_activity,
    fill =
      CCT3_group
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.80
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(
      analysis_df$MYC_activity,
      na.rm = TRUE
    ),
    label =
      format_p(
        group_p
      ),
    fontface = "bold",
    size = 4
  ) +
  labs(
    x = "CCT3 group",
    y = "MYC TF activity"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    legend.position = "none",
    axis.title =
      element_text(
        face = "bold"
      ),
    axis.text =
      element_text(
        colour = "black"
      )
  )


############################################################
# 32. PLOT 2
# CCT3 x MYC interaction effect
############################################################

interaction_row <- get_term_result(
  interaction_results,
  "CCT3_z:MYC_z"
)

interaction_p <- if (
  !is.null(
    interaction_row
  )
) {
  interaction_row$P_value
} else {
  NA_real_
}


interaction_plot_df <- plot_df %>%
  mutate(
    MYC_group = ifelse(
      MYC_activity >=
        median(
          MYC_activity,
          na.rm = TRUE
        ),
      "MYC_high",
      "MYC_low"
    ),
    MYC_group = factor(
      MYC_group,
      levels = c(
        "MYC_low",
        "MYC_high"
      )
    )
  )


p2 <- ggplot(
  interaction_plot_df,
  aes(
    x = CCT3,
    y = PLA2G2A,
    linetype = MYC_group
  )
) +
  geom_point(
    #alpha = 0.15,
    size = 2.0
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 1
  ) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = paste0(
      "CCT3 x MYC\n",
      format_p(
        interaction_p
      )
    ),
    hjust = 1.1,
    vjust = 1.5,
    fontface = "bold",
    size = 4
  ) +
  labs(
    x = "CCT3 expression",
    y = "PLA2G2A expression",
    linetype = "MYC activity"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    axis.title =
      element_text(
        face = "bold"
      ),
    axis.text =
      element_text(
        colour = "black"
      )
  )


############################################################
# 33. PLOT 3
# Hurdle model: PLA2G2A detection
############################################################

detection_cct3_row <- get_term_result(
  detection_results,
  "CCT3_z"
)

detection_p <- if (
  !is.null(
    detection_cct3_row
  )
) {
  detection_cct3_row$P_value
} else {
  NA_real_
}

detection_or <- if (
  !is.null(
    detection_cct3_row
  )
) {
  detection_cct3_row$Odds_ratio
} else {
  NA_real_
}


detection_plot_df <- analysis_df %>%
  mutate(
    CCT3_quartile = ntile(
      CCT3,
      4
    ),
    CCT3_quartile = factor(
      CCT3_quartile,
      levels = 1:4,
      labels = c(
        "Q1",
        "Q2",
        "Q3",
        "Q4"
      )
    )
  ) %>%
  group_by(
    CCT3_quartile
  ) %>%
  summarise(
    PLA2G2A_positive_fraction = mean(
      PLA2G2A_positive,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


p3 <- ggplot(
  detection_plot_df,
  aes(
    x = CCT3_quartile,
    y =
      PLA2G2A_positive_fraction
  )
) +
  geom_col() +
  annotate(
    "text",
    x = 2.5,
    y = max(
      detection_plot_df$
        PLA2G2A_positive_fraction,
      na.rm = TRUE
    ),
    label = paste0(
      "OR = ",
      round(
        detection_or,
        2
      ),
      "\n",
      format_p(
        detection_p
      )
    ),
    fontface = "bold",
    size = 4
  ) +
  labs(
    x = "CCT3 expression quartile",
    y = "Fraction PLA2G2A-positive"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    axis.title =
      element_text(
        face = "bold"
      ),
    axis.text =
      element_text(
        colour = "black"
      )
  )


############################################################
# 34. PLOT 4
# PLA2G2A abundance among positive cells
############################################################

positive_cct3_row <- get_term_result(
  positive_expression_results,
  "CCT3_z"
)

positive_expression_p <- if (
  !is.null(
    positive_cct3_row
  )
) {
  positive_cct3_row$P_value
} else {
  NA_real_
}


p4 <- ggplot(
  positive_df,
  aes(
    x = CCT3,
    y = PLA2G2A
  )
) +
  geom_point(
    #alpha = 0.20,
    size = 2.0
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 1
  ) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = format_p(
      positive_expression_p
    ),
    hjust = 1.1,
    vjust = 1.5,
    fontface = "bold",
    size = 4
  ) +
  labs(
    x = "CCT3 expression",
    y = "PLA2G2A expression\namong PLA2G2A-positive cells"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    axis.title =
      element_text(
        face = "bold"
      ),
    axis.text =
      element_text(
        colour = "black"
      )
  )


############################################################
# 35. PLOT 5
# Patient-paired PLA2G2A expression
############################################################

paired_expression_p <- if (
  !is.null(
    paired_expression_test
  )
) {
  paired_expression_test$p.value
} else {
  NA_real_
}


p5 <- ggplot(
  paired_test_df,
  aes(
    x = CCT3_group,
    y = mean_PLA2G2A,
    group = patient
  )
) +
  geom_line(
    alpha = 0.65
  ) +
  geom_point(
    size = 2.5
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(
      paired_test_df$mean_PLA2G2A,
      na.rm = TRUE
    ),
    label = format_p(
      paired_expression_p
    ),
    fontface = "bold",
    size = 4
  ) +
  labs(
    x = "CCT3 group",
    y = "Mean PLA2G2A expression\nper patient"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    axis.title =
      element_text(
        face = "bold"
      ),
    axis.text =
      element_text(
        colour = "black"
      )
  )


############################################################
# 36. PLOT 6
# Patient-paired PLA2G2A-positive fraction
############################################################

paired_detection_p <- if (
  !is.null(
    paired_detection_test
  )
) {
  paired_detection_test$p.value
} else {
  NA_real_
}


p6 <- ggplot(
  paired_test_df,
  aes(
    x = CCT3_group,
    y =
      PLA2G2A_positive_fraction,
    group = patient
  )
) +
  geom_line(
    alpha = 0.65
  ) +
  geom_point(
    size = 2.5
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(
      paired_test_df$
        PLA2G2A_positive_fraction,
      na.rm = TRUE
    ),
    label = format_p(
      paired_detection_p
    ),
    fontface = "bold",
    size = 4
  ) +
  labs(
    x = "CCT3 group",
    y = "PLA2G2A-positive fraction\nper patient"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    axis.title =
      element_text(
        face = "bold"
      ),
    axis.text =
      element_text(
        colour = "black"
      )
  )



if (!all(c("tf_activity_results","fgsea_all") %in% names(input_results))) stop("Missing TF or fgsea results in input RDS")
tf_activity_results <- input_results$tf_activity_results
fgsea_all <- input_results$fgsea_all
top_fgsea_plot <- fgsea_all %>%
  dplyr::filter(
    !is.na(padj),
    is.finite(NES)
  ) %>%
  # Select the 30 most statistically significant pathways
  dplyr::arrange(
    padj,
    dplyr::desc(abs(NES))
  ) %>%
  dplyr::slice_head(n = 30) %>%
  dplyr::mutate(
    pathway_clean = stringr::str_replace_all(
      pathway,
      "HALLMARK_|GOBP_|REACTOME_",
      ""
    ),
    pathway_clean = stringr::str_replace_all(
      pathway_clean,
      "_",
      " "
    ),
    pathway_clean = stringr::str_to_sentence(pathway_clean),
    pathway_short = stringr::str_trunc(
      pathway_clean,
      70
    ),
    pathway_short = make.unique(
      pathway_short,
      sep = " "
    ),
    direction = ifelse(
      NES > 0,
      "Enriched in CCT3-high",
      "Enriched in CCT3-low"
    )
  ) %>%
  # Order the selected pathways from highest to lowest NES
  dplyr::arrange(
    dplyr::desc(NES)
  ) %>%
  dplyr::mutate(
    pathway_short = factor(
      pathway_short,
      levels = rev(unique(pathway_short))
    )
  )

p_gsea <- ggplot(
  top_fgsea_plot,
  aes(
    x = NES,
    y = pathway_short,
    fill = direction
  )
) +
  geom_col(
    color = "black",
    linewidth = 0.2,
    width = 0.75
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.4
  ) +
  scale_fill_manual(
    values = c(
      "Enriched in CCT3-high" = "#B40426",
      "Enriched in CCT3-low" = "#2166AC"
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.y = element_text(
      size = 7,
      color = "black"
    ),
    axis.text.x = element_text(
      color = "black"
    ),
    axis.title = element_text(
      face = "bold",
      color = "black"
    ),
    legend.title = element_blank(),
    legend.position = "top",
    plot.title = element_text(
      face = "bold",
      color = "black"
    )
  ) +
  labs(
    title = "Pathway enrichment of CCT3-high versus CCT3-low HCC tumor cells",
    subtitle = "Ranked gene-set enrichment using CCT3-high vs CCT3-low differential expression",
    x = "Normalized enrichment score",
    y = ""
  )


tf_plot_df <- tf_activity_results %>% filter(!is.na(wilcoxon_FDR), is.finite(activity_difference_high_minus_low)) %>% arrange(wilcoxon_FDR) %>% slice_head(n=30) %>% arrange(desc(activity_difference_high_minus_low)) %>% mutate(TF=factor(TF,levels=rev(unique(TF))),direction=ifelse(activity_difference_high_minus_low>0,"Higher in CCT3-high","Lower in CCT3-high"))
pA <- ggplot(tf_plot_df,aes(activity_difference_high_minus_low,TF,fill=direction))+geom_col(colour="black",linewidth=.2,width=.75)+scale_fill_manual(values=c("Higher in CCT3-high"="#35A853","Lower in CCT3-high"="#D8B09C"))+theme_classic(base_size=9)+theme(legend.position="top",legend.title=element_blank(),axis.text.y=element_text(size=7),plot.title=element_text(size=9))+labs(title="DoRothEA/VIPER TF activity in CCT3-high versus CCT3-low tumor cells",x="Mean TF activity difference, CCT3-high minus CCT3-low",y="Transcription factors (TFs)")
pB <- p1+scale_fill_manual(values=c(CCT3_low="#D9DF55",CCT3_high="#E98EB4"))+labs(x=NULL)
pC <- p_gsea+scale_fill_manual(values=c("Enriched in CCT3-high"="#7564AD","Enriched in CCT3-low"="#2166AC"))+theme(plot.title=element_text(size=9),plot.subtitle=element_text(size=8))
pD <- p2+aes(colour=MYC_group)+scale_colour_manual(values=c(MYC_low="#439B85",MYC_high="#E68BA8"))+guides(colour="none")
pE <- p3+aes(fill=CCT3_quartile)+scale_fill_manual(values=c("#4DAF4A","#FF8C26","#F06067","#92509E"),guide="none")
pF <- p4
pG <- p5+labs(x=NULL)
pH <- p6+labs(x=NULL)
layout <- c(area(1,1,2,2),area(1,3),area(3,1,4,2),area(2,3),area(3,3,4,3),area(5,1),area(5,2),area(5,3))
fig <- wrap_plots(list(pA,pB,pC,pD,pE,pF,pG,pH),design=layout)+plot_annotation(tag_levels="A")
dir.create(dirname(out_pdf),recursive=TRUE,showWarnings=FALSE)
ggsave(out_pdf,fig,width=11.7,height=16.54,device=if(capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf)
