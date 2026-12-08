############################################################
# TCGA-LIHC: Kaplan-Meier plots with baseline group sizes
# Run from the directory containing the original design files.
############################################################
library(survival)
library(survminer)
library(ggplot2)

# Set to c("CCT6A") to reproduce only the supplied analysis.
genes <- c("CCT3", "CCT4", "CCT5", "CCT6A", "CCT7")
# Set to the exact patient identifier column if available.
# If NULL, each design-file row is assumed to be one patient.
patient_id_col <- NULL
# The original script uses prepared survival design files.
# No expression re-normalization or new cohort matching is performed.
plots <- list()
results <- list()

for (gene in genes) {
  design_file <- file.path(gene, paste0("LIHC_Design_for_surivial_", gene, ".txt"))
  if (!file.exists(design_file)) {
    warning("Missing design file: ", design_file, immediate. = TRUE)
    next
  }
  dat <- read.delim(design_file, header = TRUE, stringsAsFactors = FALSE)
  required <- c("TIME", "STATUS", gene)
  if (!all(required %in% names(dat))) stop("Missing required columns in ", design_file)
  if (!all(vapply(dat[required], is.numeric, logical(1)))) {
    stop("TIME, STATUS and expression must be numeric: ", design_file)
  }
  keep <- Reduce(`&`, lapply(dat[required], is.finite))
  message(gene, ": excluded ", sum(!keep), " rows with missing/nonfinite values")
  dat <- dat[keep, , drop = FALSE]
  if (any(dat$TIME < 0) || any(!dat$STATUS %in% c(0, 1))) {
    stop("Invalid survival data: TIME must be nonnegative and STATUS must be 0/1")
  }
  if (!is.null(patient_id_col)) {
    if (!patient_id_col %in% names(dat)) stop("Patient ID column not found")
    ids <- trimws(as.character(dat[[patient_id_col]]))
    if (anyNA(ids) || any(ids == "") || anyDuplicated(ids)) {
      stop("Missing or duplicated patient IDs in ", design_file)
    }
  }
  if (nrow(dat) < 2L || length(unique(dat[[gene]])) < 2L || sum(dat$STATUS) == 0L) {
    stop("Insufficient survival data for ", gene)
  }

  # Original outcome-optimized cutpoint; default minprop = 0.10.
  ca <- surv_cutpoint(dat, time = "TIME", event = "STATUS",
                      variables = gene, minprop = 0.10)
  cat_dat <- surv_categorize(ca)
  # Retain low/high model order to preserve low as Cox reference.
  cat_dat$group <- factor(cat_dat[[gene]], levels = c("low", "high"))
  if (anyNA(cat_dat$group) || any(table(cat_dat$group) == 0L)) {
    stop("Invalid expression grouping for ", gene)
  }
  fit <- survfit(Surv(TIME, STATUS) ~ group, data = cat_dat, na.action = na.fail)
  n_low <- sum(cat_dat$group == "low")
  n_high <- sum(cat_dat$group == "high")
  stopifnot(sum(fit$n) == n_low + n_high,
            identical(as.integer(fit$n), c(n_low, n_high)))

  surv_diff <- survdiff(Surv(TIME, STATUS) ~ group, data = cat_dat)
  p <- pchisq(surv_diff$chisq, df = length(surv_diff$n) - 1L, lower.tail = FALSE)
  cox_fit <- coxph(Surv(TIME, STATUS) ~ group, data = cat_dat)
  print(fit)
  print(surv_diff)
  print(summary(cox_fit))
  message(sprintf("%s: High n = %d; Low n = %d; Total n = %d", gene, n_high, n_low, n_high + n_low))

  # Legend labels follow fit order (low, high); reverse display only.
  km <- ggsurvplot(
    fit, data = cat_dat, pval = TRUE, conf.int = FALSE,
    risk.table = FALSE, censor = TRUE,
    xlab = "time (days)", ylab = "Survival probability",
    break.time.by = 500,
    palette = c("#fdc086", "#386cb0"),
    legend.title = "",
    legend.labs = c(sprintf("%s (low, n=%d)", gene, n_low),
                    sprintf("%s (high, n=%d)", gene, n_high)),
    ggtheme = theme_classic(base_size = 12),
    pval.coord = c(0, 0.1)
  )
  km$plot <- km$plot +
    guides(colour = guide_legend(reverse = TRUE)) +
    theme(legend.position = c(0.98, 0.98),
          legend.justification = c(1, 1),
          legend.background = element_blank(),
          legend.key = element_blank(),
          legend.text = element_text(size = 9),
          legend.key.width = grid::unit(0.5, "cm"),
          axis.title = element_text(size = 12),
          axis.text = element_text(size = 10, colour = "black"))
  plots[[gene]] <- km$plot
  ggsave(paste0(gene, "_LIHC_Kaplan_Meier_survival_plot.pdf"),
         plot = km$plot, width = 4.5, height = 3.8, units = "in")
  results[[gene]] <- data.frame(Gene = gene,
    N_high = n_high, N_low = n_low, N_total = n_high + n_low,
    Deaths_high = sum(cat_dat$STATUS[cat_dat$group == "high"]),
    Deaths_low = sum(cat_dat$STATUS[cat_dat$group == "low"]),
    Cutpoint = ca$cutpoint[gene, "cutpoint"], Logrank_P_nominal = p)
}
if (!length(plots)) stop("No survival design files found. Check working directory.")
print(do.call(rbind, results), row.names = FALSE)
if (all(genes %in% names(plots)) && length(genes) == 5L) {
  combined <- ggpubr::ggarrange(plotlist = unname(plots[genes]), ncol = 3, nrow = 2)
  ggsave("Figure2E.pdf", plot = combined, width = 13.5, height = 7.6, units = "in")
  print(combined)
} else if (length(plots) == 1L) {
  print(plots[[1L]])
}
# Outcome-optimized cutpoints make ordinary log-rank P values nominal
# and exploratory; this does not implement cutpoint-adjusted inference.
