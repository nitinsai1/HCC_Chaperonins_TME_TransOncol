############################################################
# TCGA-LIHC: Kaplan-Meier plots with baseline group sizes
# Run from the directory containing the original design files.
############################################################
library(survival)
library(survminer)
library(ggplot2)
library(patchwork)
if (!requireNamespace("ltc", quietly = TRUE)) stop("Install ltc: install.packages('ltc')")
km_colours <- as.character(ltc::ltc("expevo", n=2, type="discrete"))
group_order <- c("low", "high")
fmt_days <- function(x) ifelse(is.finite(x), trimws(formatC(x, format="fg", digits=8)), "NR")
th <- theme_classic(base_size=12) + theme(axis.text=element_text(colour="black"), axis.title=element_text(colour="black"), legend.title=element_blank(), plot.title=element_text(face="bold"))
median_results <- list()

# Set to c("CCT6A") to reproduce only the supplied analysis.
genes <- c("CCT3", "CCT4", "CCT5", "CCT6A", "CCT7")
# Save individual PDFs in a dedicated output folder.
output_dir <- file.path(getwd(), "pdfs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) stop("Cannot create PDF output folder: ", output_dir)
# Check all requested inputs before plotting.
design_files <- file.path(genes, paste0("LIHC_Design_for_surivial_", genes, ".txt"))
if (any(!file.exists(design_files))) {
  stop("Missing design files: ", paste(design_files[!file.exists(design_files)], collapse = "; "),
       "\nRun from the directory containing the CCT gene folders.")
}
pdf_paths <- character(0)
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

  # Figure 6E style; preserve original outcome-optimized grouping.
  stats <- as.data.frame(summary(fit)$table)
  idx <- match(paste0("group=", group_order), rownames(stats))
  stopifnot(!anyNA(idx))
  med <- stats[idx, "median"]
  lower <- stats[idx, "0.95LCL"]
  upper <- stats[idx, "0.95UCL"]
  median_results[[gene]] <- data.frame(Gene=gene, Group=group_order,
    N=c(n_low,n_high), Deaths=as.integer(tapply(cat_dat$STATUS,cat_dat$group,sum)),
    Median_days=med, Lower_95CI_days=lower, Upper_95CI_days=upper,
    Median_years=med/365.25)
  subtitle <- paste(c("Median overall survival", sprintf(
    "%s: %s days (95%% CI %s-%s)", c("Low","High"),
    fmt_days(med), fmt_days(lower), fmt_days(upper))), collapse="\n")
  legend_labels <- sprintf("%s expression (n = %d)", c("Low","High"), c(n_low,n_high))
  p_label <- if (p < 0.0001) "p < 0.0001" else paste0("p = ",formatC(p,digits=3,format="g"))
  # Match Figure 6E time spacing, keeping the entire observed follow-up.
  km <- ggsurvplot(fit, data=cat_dat, pval=p_label, conf.int=TRUE,
    conf.int.alpha=.12, risk.table=TRUE, risk.table.title="Number at risk",
    risk.table.height=.25, risk.table.col="strata", risk.table.y.text.col=FALSE,
    censor=TRUE, censor.size=2, surv.median.line="none",
    xlab="Time (days)", ylab="Overall survival probability",
    break.time.by=1000, palette=km_colours, legend="top", legend.title="",
    legend.labs=legend_labels, ggtheme=th, tables.theme=theme_cleantable(),
    title=paste("Overall survival by", gene, "expression"))
  km$plot <- km$plot + labs(subtitle=subtitle) +
    theme(plot.subtitle=element_text(size=10,lineheight=1.1))
  # Draw median reference lines only for estimable medians. No invented values.
  reached <- med[is.finite(med)]
  if (length(reached)) {
    km$plot <- km$plot + annotate("segment", x=0,xend=max(reached),
      y=.5,yend=.5,linetype=2,colour="black",linewidth=.4) +
      geom_segment(data=data.frame(median=reached),
        aes(x=median,xend=median,y=0,yend=.5), inherit.aes=FALSE,
        linetype=2,colour="black",linewidth=.4)
  }
  # Rebuild the table with explicit group keys; never relabel by row position.
  source <- km$table$data
  stopifnot(all(c("time","strata","n.risk") %in% names(source)))
  times <- sort(unique(source$time))
  risk <- do.call(rbind,lapply(group_order,function(g) {
    d <- cat_dat[cat_dat$group==g,,drop=FALSE]
    data.frame(group=g,time=times,n.risk=vapply(times,function(t) sum(d$TIME>=t),numeric(1)))
  }))
  source_group <- as.character(source$strata)
  source_group <- ifelse(source_group %in% legend_labels,
    group_order[match(source_group,legend_labels)],sub("^group=","",source_group))
  check <- data.frame(group=source_group,time=source$time,source_risk=source$n.risk)
  stopifnot(!anyDuplicated(check[c("group","time")]),nrow(check)==nrow(risk))
  verified <- merge(risk,check,by=c("group","time"),all=TRUE)
  stopifnot(nrow(verified)==nrow(risk),!anyNA(verified),all(verified$n.risk==verified$source_risk))
  risk$group <- factor(risk$group,levels=rev(group_order))
  xlim <- km$table$coordinates$limits$x
  if (is.null(xlim)) xlim <- range(c(0,fit$time,times))
  xs <- km$table$scales$get_scales("x")
  km$table <- ggplot(risk,aes(x=time,y=group,label=n.risk,colour=group)) +
    geom_text(size=4.5,show.legend=FALSE) +
    scale_colour_manual(values=setNames(km_colours,group_order),guide="none") +
    scale_y_discrete(limits=rev(group_order),breaks=rev(group_order),labels=c("High","Low"),drop=FALSE) +
    coord_cartesian(xlim=xlim,clip="off") + th + theme_cleantable() +
    labs(title="Number at risk",x=NULL,y=NULL) +
    theme(legend.position="none",axis.text.y=element_text(colour="black",margin=margin(r=8)),
          plot.margin=margin(5.5,12,5.5,5.5))
  if (!is.null(xs)) km$table <- km$table + xs else km$table <- km$table + scale_x_continuous(breaks=times)
  plots[[gene]] <- wrap_plots(km$plot,km$table,ncol=1,heights=c(3,1))
  pdf_file <- file.path(output_dir, paste0(gene,"_LIHC_Kaplan_Meier_survival_plot.pdf"))
  ggsave(filename=pdf_file,
         plot=plots[[gene]],width=7,height=7,units="in",bg="white",
         device=if(capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf)
  if (!file.exists(pdf_file) || is.na(file.info(pdf_file)$size) || file.info(pdf_file)$size <= 0) stop("PDF export failed: ", pdf_file)
  pdf_paths <- c(pdf_paths, pdf_file)
  message("Saved PDF: ", normalizePath(pdf_file))
  results[[gene]] <- data.frame(Gene = gene,
    N_high = n_high, N_low = n_low, N_total = n_high + n_low,
    Deaths_high = sum(cat_dat$STATUS[cat_dat$group == "high"]),
    Deaths_low = sum(cat_dat$STATUS[cat_dat$group == "low"]),
    Cutpoint = ca$cutpoint[gene, "cutpoint"], Logrank_P_nominal = p)
}
if (!length(plots)) stop("No survival design files found. Check working directory.")
print(do.call(rbind, results), row.names = FALSE)
print(do.call(rbind, median_results), row.names=FALSE)
# Individual PDFs only; no combined Figure2E.pdf export.
stopifnot(length(pdf_paths) == length(genes))
message("All individual PDFs saved in: ", normalizePath(output_dir))
# Outcome-optimized cutpoints make ordinary log-rank P values nominal
# and exploratory; this does not implement cutpoint-adjusted inference.
