#!/usr/bin/env Rscript
# Figure 6E/F: TCGA-LIHC survival analysis; run from original analysis directory.
# Install dependencies separately (record versions with sessionInfo / renv).
# Optional environment variables: TCGA_SE_RDS, TCGA_CLINICAL_RDS, OUTPUT_DIR.
pkgs <- c('TCGAbiolinks','SummarizedExperiment','dplyr','tidyr','tibble','ggplot2','survival','survminer','svglite','broom','patchwork')
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop('Install required packages: ', paste(missing, collapse=', '))
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(survival); library(patchwork)})
set.seed(123)
out <- Sys.getenv('OUTPUT_DIR','Figure6_survival_spatial')
for(d in c('SVG','PDF','Tables','RDS')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
write_tab <- function(x,n) write.table(x,file.path(out,'Tables',paste0(n,'.tsv')),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
save_plot <- function(p,n,w,h) {
  ggsave(file.path(out,'SVG',paste0(n,'.svg')),p,width=w,height=h,device=svglite::svglite,bg='white')
  ggsave(file.path(out,'PDF',paste0(n,'.pdf')),p,width=w,height=h,bg='white')
}
red <- '#B40426'
genes <- c('CCT3','PLA2G2A','ITGB1')
th <- theme_classic(base_size=12)+theme(axis.text=element_text(colour='black'),axis.title=element_text(colour='black'),legend.title=element_blank(),plot.title=element_text(face='bold'))
# 1. Obtain or reuse the original GDC snapshots (recommended for exact reproduction).
se_path <- Sys.getenv('TCGA_SE_RDS',file.path(out,'RDS','TCGA_LIHC_STAR_Counts_SE.rds'))
cl_path <- Sys.getenv('TCGA_CLINICAL_RDS',file.path(out,'RDS','TCGA_LIHC_clinical.rds'))
if(file.exists(se_path)) {se <- readRDS(se_path)} else {
 q <- TCGAbiolinks::GDCquery(project='TCGA-LIHC',data.category='Transcriptome Profiling',data.type='Gene Expression Quantification',workflow.type='STAR - Counts',sample.type='Primary Tumor')
 write_tab(TCGAbiolinks::getResults(q),'GDC_manifest')
 TCGAbiolinks::GDCdownload(q,method='api'); se <- TCGAbiolinks::GDCprepare(q)
 saveRDS(se,file.path(out,'RDS','TCGA_LIHC_STAR_Counts_SE.rds'))
}
if(file.exists(cl_path)) {cl <- readRDS(cl_path)} else {
 cl <- TCGAbiolinks::GDCquery_clinic(project='TCGA-LIHC',type='clinical'); saveRDS(cl,file.path(out,'RDS','TCGA_LIHC_clinical.rds'))
}
# Use the same gene-symbol summation and library denominator as submitted code.
if(!'unstranded' %in% SummarizedExperiment::assayNames(se)) stop('Expected unstranded STAR counts; verify original assay.')
counts <- SummarizedExperiment::assay(se,'unstranded')
ann <- as.data.frame(SummarizedExperiment::rowData(se))
sc <- intersect(c('gene_name','external_gene_name','gene_symbol','symbol','hgnc_symbol'),names(ann))[1]
if(is.na(sc)) stop('No gene symbol annotation.')
sym <- as.character(ann[[sc]])
keep <- !is.na(sym)&sym!=''&!grepl('^ENSG',sym)
if(any(!is.finite(counts[keep,])) || any(counts[keep,]<0)) stop('Invalid raw counts.')
mat <- rowsum(as.matrix(counts[keep,,drop=FALSE]),sym[keep],reorder=FALSE)
if(!all(genes %in% rownames(mat))) stop('Missing axis genes.')
bar <- colnames(mat); lib <- colSums(mat)
valid <- is.finite(lib)&lib>0 & !is.na(bar)&grepl('^TCGA-[A-Za-z0-9]{2}-[A-Za-z0-9]{4}-01',bar)
# Do not silently include unverified sample types.
write_tab(data.frame(barcode=bar,library_size=lib,retained=valid),'Expression_sample_QC')
if(!any(valid)) stop('No verified primary-tumor barcodes; inspect colData and sample identifiers.')
x <- log2(sweep(mat[genes,valid,drop=FALSE],2,lib[valid],'/')*1e6+1)
expr <- as.data.frame(t(x)); expr$sample_id <- substr(bar[valid],1,12)
expr <- expr %>% group_by(sample_id) %>% summarise(across(all_of(genes),mean),n_profiles=n(),.groups='drop')
# 2. Clinical endpoint and missingness. No imputation; explicit unknown categories.
cl <- as.data.frame(cl)
col <- function(n) if(n %in% names(cl)) as.character(cl[[n]]) else rep(NA_character_,nrow(cl))
num <- function(n) suppressWarnings(as.numeric(col(n)))
clean <- function(x) {x <- trimws(x); x[tolower(x) %in% c('','na','n/a','not reported','not available','not applicable','unknown','[not available]','[not applicable]','[unknown]','--','indeterminate')] <- NA_character_; x}
vital <- tolower(clean(col('vital_status')))
status <- ifelse(vital=='dead',1L,ifelse(vital=='alive',0L,NA_integer_))
clin <- data.frame(sample_id=col('submitter_id'),status=status,time=ifelse(status==1,num('days_to_death'),num('days_to_last_follow_up')),age=num('age_at_diagnosis')/365.25,gender=clean(col('gender')),stage=clean(col('ajcc_pathologic_stage')),grade=clean(col('tumor_grade')))
clin <- distinct(clin)
if(anyDuplicated(clin$sample_id)) stop('Conflicting clinical records per patient; reconcile against original clinical source.')
# Retain original detailed stage/grade categories; no data-driven collapsing.
for(v in c('gender','stage','grade')) clin[[v]] <- factor(clin[[v]])
if('male' %in% levels(clin$gender)) clin$gender <- relevel(clin$gender,'male')
joined <- left_join(expr,clin,by='sample_id')
elig <- with(joined,is.finite(time)&time>0&status %in% c(0L,1L)) & complete.cases(joined[,genes])
dat <- joined[elig,,drop=FALSE]
if(nrow(dat)<30 || anyDuplicated(dat$sample_id)) stop('Insufficient or nonunique patient records.')
# 3. Score: equal weights, computed in survival-eligible cohort as in original.
mu <- vapply(dat[genes],mean,numeric(1)); sig <- vapply(dat[genes],sd,numeric(1))
if(any(!is.finite(sig)|sig<=0)) stop('Nonvariable axis gene.')
z <- sweep(sweep(as.matrix(dat[genes]),2,mu,'-'),2,sig,'/')
dat$axis_score <- rowSums(z)
cutoff <- median(dat$axis_score)
dat$axis_group <- factor(ifelse(dat$axis_score>=cutoff,'High','Low'),levels=c('Low','High'))
write_tab(data.frame(gene=genes,mean=mu,sd=sig,weight=1),'Score_parameters')
write_tab(data.frame(median_cutoff=cutoff,n=nrow(dat),events=sum(dat$status)),'Score_cutoff')
write_tab(data.frame(step=c('Verified primary profiles','Unique expression patients','Survival eligible patients'),n=c(sum(valid),nrow(expr),nrow(dat))),'Cohort_flow')
write_tab(dat,'Survival_input')
write_tab(dat %>% group_by(axis_group) %>% summarise(n=n(),events=sum(status),censored=sum(status==0),.groups='drop'),'KM_group_counts')
if(nlevels(droplevels(dat$axis_group))!=2) stop('Median did not generate two groups.')
# 4. Figure 6E: KM with 95% CI, log-rank P, censor marks, risk table.
km <- survfit(Surv(time,status)~axis_group,data=dat)
# Group-specific Kaplan-Meier median overall survival (days), with 95% CI.
# NA means the median or confidence limit was not reached/estimable.
km_stats <- as.data.frame(summary(km)$table)
km_stats$axis_group <- sub('^axis_group=', '', rownames(km_stats))
km_summary <- dat %>% group_by(axis_group) %>%
  summarise(n=n(), events=sum(status), censored=sum(status==0), .groups='drop') %>%
  left_join(data.frame(axis_group=km_stats$axis_group,
                       median_survival_days=km_stats[['median']],
                       median_lower_95CI_days=km_stats[['0.95LCL']],
                       median_upper_95CI_days=km_stats[['0.95UCL']]), by='axis_group') %>%
  mutate(median_survival_years=median_survival_days/365.25,
         median_lower_95CI_years=median_lower_95CI_days/365.25,
         median_upper_95CI_years=median_upper_95CI_days/365.25)
stopifnot(nrow(km_summary)==2L, sum(km_summary$n)==nrow(dat),
          sum(km_summary$events)==sum(dat$status))
write_tab(km_summary,'KM_median_survival_by_group')
print(km_summary, width=Inf)
# Dynamic patient counts in the original Low/High legend order.
group_n <- table(dat$axis_group)
legend_labels <- sprintf('%s axis score (n = %d)', names(group_n), as.integer(group_n))
lr <- survdiff(Surv(time,status)~axis_group,data=dat)
p_lr <- pchisq(lr$chisq,length(lr$n)-1,lower.tail=FALSE)
fmtp <- function(p) ifelse(p<0.0001,'p < 0.0001',paste0('p = ',formatC(p,digits=3,format='g')))
write_tab(data.frame(logrank_chisq=lr$chisq,p=p_lr),'KM_logrank')
if (!requireNamespace('ltc', quietly=TRUE)) stop("Install ltc: install.packages('ltc')")
# Use the first two discrete trio1 colours for Low and High, respectively.
km_colours <- as.character(ltc::ltc('trio1', n=2, type='discrete'))
km_plot <- survminer::ggsurvplot(km,data=dat,palette=km_colours,legend.labs=legend_labels,legend='top',legend.title='',risk.table=TRUE,risk.table.title="Number at risk",risk.table.height=.25,surv.median.line='hv',risk.table.col='strata',risk.table.y.text.col=FALSE,conf.int=TRUE,conf.int.alpha=.12,censor=TRUE,censor.size=2,pval=fmtp(p_lr),xlab='Time (days)',ylab='Overall survival probability',break.time.by=1000,ggtheme=th,tables.theme=survminer::theme_cleantable(),title='E  Overall survival by composite axis score')
# Report exact KM medians and confidence limits in the main panel, not the risk table.
# NR indicates a median or confidence limit that is not estimable.
fmt_days <- function(x) {
  ifelse(is.finite(x), trimws(formatC(x, format='fg', digits=8)), 'NR')
}
median_lines <- with(km_summary, sprintf(
  '%s: %s days (95%% CI %s-%s)',
  axis_group, fmt_days(median_survival_days),
  fmt_days(median_lower_95CI_days), fmt_days(median_upper_95CI_days)))
km_plot$plot <- km_plot$plot +
  labs(subtitle=paste(c('Median overall survival', median_lines), collapse='\n')) +
  theme(plot.subtitle=element_text(size=10, lineheight=1.1))
# Construct the risk table with explicit group identities. Do not relabel
# survminer's reversed y mapping: this can swap High and Low labels.
# Retain the same displayed time points; display number at risk only.
# Cumulative deaths remain in the underlying audit table, not in the figure.
risk_source <- km_plot$table$data
stopifnot(all(c('time','strata','n.risk','cum.n.event') %in% names(risk_source)))
risk_times <- sort(unique(risk_source$time))
group_order <- levels(dat$axis_group)
stopifnot(identical(group_order, c('Low','High')),
          length(risk_times)>0L, all(is.finite(risk_times)))
risk_df <- bind_rows(lapply(group_order, function(g) {
  d <- dat[dat$axis_group == g, , drop=FALSE]
  data.frame(axis_group=g, time=risk_times,
             n.risk=vapply(risk_times, function(t) sum(d$time >= t), numeric(1)),
             cum.n.event=vapply(risk_times, function(t) sum(d$status == 1L & d$time <= t), numeric(1)))
}))
# Cross-check against the original survminer table by group AND time, never
# by row position. Abort before export if the values do not agree.
source_group <- sub(' axis score.*$', '', sub('^axis_group=', '', as.character(risk_source$strata)))
source_check <- data.frame(axis_group=source_group, time=risk_source$time,
                           source_risk=risk_source$n.risk,
                           source_events=risk_source$cum.n.event)
stopifnot(!anyDuplicated(source_check[c('axis_group','time')]),
          setequal(unique(source_check$axis_group), group_order),
          nrow(source_check)==nrow(risk_df))
risk_check <- left_join(risk_df, source_check, by=c('axis_group','time'))
stopifnot(!anyNA(risk_check),
          all(risk_check$n.risk==risk_check$source_risk),
          all(risk_check$cum.n.event==risk_check$source_events))
# Low appears above High; named colors are independent of factor order.
risk_df$axis_group <- factor(risk_df$axis_group, levels=rev(group_order))
risk_df$label <- sprintf('%d', risk_df$n.risk)
risk_colours <- setNames(km_colours, group_order)
# Keep the original table's x-axis scale/coordinate window so its columns
# align with the main survival plot. Use a fresh theme with plain text labels
# to avoid merging element_markdown with element_text across ggplot2 versions.
risk_xlim <- km_plot$table$coordinates$limits$x
if (is.null(risk_xlim)) risk_xlim <- range(c(0, km$time, risk_times))
risk_xscale <- km_plot$table$scales$get_scales('x')
km_plot$table <- ggplot(risk_df, aes(x=time, y=axis_group,
                                    label=label, colour=axis_group)) +
  geom_text(size=4.5, show.legend=FALSE) +
  scale_colour_manual(values=risk_colours, guide='none') +
  scale_y_discrete(limits=rev(group_order), breaks=rev(group_order),
                   labels=rev(group_order), drop=FALSE) +
  coord_cartesian(xlim=risk_xlim, clip='off') +
  th + survminer::theme_cleantable() +
  labs(title='Number at risk', x=NULL, y=NULL) +
  theme(legend.position='none', axis.text.y=element_text(colour='black',
        margin=margin(r=8)), plot.margin=margin(5.5, 12, 5.5, 5.5))
if (!is.null(risk_xscale)) {
  km_plot$table <- km_plot$table + risk_xscale
} else {
  km_plot$table <- km_plot$table + scale_x_continuous(breaks=risk_times)
}
# Save the verified underlying table for manuscript reproducibility.
write_tab(risk_df %>% mutate(axis_group=as.character(axis_group)) %>%
            arrange(match(axis_group, group_order), time), 'KM_risk_table_verified')
# Export the actual ggplot components as one explicit patchwork object.
# Avoid relying on the ggsurvplot list's print method on a PDF device.
km_export <- patchwork::wrap_plots(
  km_plot$plot, km_plot$table, ncol=1, heights=c(3,1)
)
# Explicit plot argument ensures both the curve and risk table are drawn.
ggsave(filename=file.path(out,'PDF','Figure6E_KM_axis_score.pdf'),
       plot=km_export, device=if(capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf,
       width=7,height=7,units='in',bg='white')
ggsave(filename=file.path(out,'SVG','Figure6E_KM_axis_score.svg'),
       plot=km_export,device=svglite::svglite,
       width=7,height=7,units='in',bg='white')
# 5. Figure 6F: adjusted continuous Cox, with documented separation handling.
# Retain the original detailed model when stable. Otherwise use fixed clinical
# grouping, then Firth penalization if needed. Never select by axis-score P.
covars <- c('age','gender','stage','grade')
qc <- data.frame(covariate=covars,nonmissing=vapply(dat[covars],function(x) sum(!is.na(x)),integer(1)),distinct=vapply(dat[covars],function(x) length(unique(na.omit(x))),integer(1)))
qc$missing <- nrow(dat)-qc$nonmissing
qc$retained <- qc$nonmissing/nrow(dat)>=.5 & qc$distinct>=2
write_tab(qc,'Covariate_missingness_selection')
use <- qc$covariate[qc$retained]
if(!length(use)) stop('No usable clinical covariates; cannot label model adjusted.')
cc0 <- droplevels(dat[complete.cases(dat[,c('time','status','axis_score',use)]),,drop=FALSE])
check_data <- function(d,vars) {
 if(nrow(d)<30 || sum(d$status)<5) stop('Insufficient complete cases or events for adjusted Cox.')
 if(any(vapply(d[vars],function(x) length(unique(x))<2,logical(1)))) stop('Constant covariate in complete cases; review model.')
}
category_counts <- function(d,vars,label) {
 bind_rows(lapply(intersect(vars,c('gender','stage','grade','stage_group','grade_group')),function(v) {
  data.frame(level=as.character(d[[v]]),status=d$status) %>% group_by(level) %>% summarise(n=n(),events=sum(status),censored=sum(status==0),.groups='drop') %>% mutate(covariate=v,model=label)
 }))
}
# Capture warnings and errors, retaining their full text for the audit.
fit_attempt <- function(formula,data) {
 w <- character()
 fit <- tryCatch(withCallingHandlers(coxph(formula,data=data,ties='efron',x=TRUE,y=TRUE,model=TRUE,singular.ok=FALSE,na.action=na.fail),warning=function(z) {w <<- c(w,conditionMessage(z)); invokeRestart('muffleWarning')}),error=function(e) e)
 if(inherits(fit,'error')) return(list(fit=NULL,ok=FALSE,reason=paste(c(w,conditionMessage(fit)),collapse='; ')))
 b <- coef(fit); v <- vcov(fit)
 ok <- !length(w) && all(is.finite(b)) && all(is.finite(v)) && all(diag(v)>0) && all(is.finite(exp(b+1.96*sqrt(diag(v))))) && all(exp(b-1.96*sqrt(diag(v)))>0)
 list(fit=fit,ok=ok,reason=if(ok) 'OK' else paste(c(w,'Unstable or nonfinite estimates if applicable'),collapse='; '))
}
fit_checked <- function(formula,data) {
 a <- fit_attempt(formula,data)
 if(!a$ok) stop(a$reason)
 a$fit
}
check_data(cc0,use)
f0 <- reformulate(c('axis_score',use),response='Surv(time,status)')
mm <- model.matrix(f0,data=cc0)
mm <- mm[,colnames(mm)!='(Intercept)',drop=FALSE]
write_tab(data.frame(coefficient_index=seq_len(ncol(mm)),coefficient=colnames(mm)), 'Cox_detailed_coefficient_index')
counts0 <- category_counts(cc0,use,'Detailed')
write_tab(counts0,'Cox_category_event_counts')
a0 <- fit_attempt(f0,cc0)
audit <- data.frame(model='Detailed conventional Cox',n=nrow(cc0),events=sum(cc0$status),accepted=a0$ok,reason=a0$reason)
write_tab(audit,'Cox_model_selection')
# Fixed clinical grouping; unfamiliar codes are not guessed or silently merged.
group_stage <- function(x) {
 x <- toupper(trimws(as.character(x))); x <- sub('^STAGE[[:space:]]*','',x)
 factor(ifelse(grepl('^(I|II)[ABC]?$',x),'I-II',ifelse(grepl('^(III|IV)[ABC]?$',x),'III-IV',NA_character_)),levels=c('I-II','III-IV'))
}
group_grade <- function(x) {
 x <- toupper(trimws(as.character(x))); x <- sub('^GRADE[[:space:]]*','G',x)
 factor(ifelse(x %in% c('G1','G2','1','2'),'G1-G2',ifelse(x %in% c('G3','G4','3','4'),'G3-G4',NA_character_)),levels=c('G1-G2','G3-G4'))
}
cc <- cc0; f <- f0; fit <- a0$fit; method <- 'Conventional Cox (detailed categories)'; selected <- a0$ok
if(!selected) {
 message('Detailed Cox unstable: ',a0$reason)
 d <- cc0; grouped_use <- use
 if('stage' %in% use) {d$stage_group <- group_stage(d$stage); grouped_use[grouped_use=='stage'] <- 'stage_group'}
 if('grade' %in% use) {d$grade_group <- group_grade(d$grade); grouped_use[grouped_use=='grade'] <- 'grade_group'}
 d <- droplevels(d[complete.cases(d[,grouped_use,drop=FALSE]),,drop=FALSE])
 write_tab(bind_rows(counts0,category_counts(d,grouped_use,'Grouped')),'Cox_category_event_counts')
 fg <- reformulate(c('axis_score',grouped_use),response='Surv(time,status)')
 ag <- tryCatch({check_data(d,grouped_use); fit_attempt(fg,d)},error=function(e) list(fit=NULL,ok=FALSE,reason=conditionMessage(e)))
 audit <- bind_rows(audit,data.frame(model='Grouped conventional Cox',n=nrow(d),events=sum(d$status),accepted=ag$ok,reason=ag$reason))
 if(ag$ok) {cc <- d; f <- fg; use <- grouped_use; fit <- ag$fit; selected <- TRUE; method <- 'Conventional Cox (grouped categories)'}
}
# Firth fallback preserves the original clinical covariates and complete cases.
# cox.zph is not a validated direct test for a coxphf object.
if(!selected) {
 if(!requireNamespace('coxphf',quietly=TRUE)) stop('Both conventional models unstable. Install coxphf and rerun. See Cox_model_selection.tsv.')
 fw <- character()
 fit <- tryCatch(withCallingHandlers(coxphf::coxphf(f0,data=cc0,firth=TRUE,pl=TRUE,maxit=500,maxstep=.1),warning=function(w) {fw <<- c(fw,conditionMessage(w)); invokeRestart('muffleWarning')}),error=function(e) e)
 ok <- !inherits(fit,'error') && !length(fw)
 if(ok) ok <- all(is.finite(c(coef(fit),fit$ci.lower,fit$ci.upper,fit$prob))) && all(fit$ci.lower>0) && all(fit$ci.upper>=fit$ci.lower) && all(fit$prob>=0 & fit$prob<=1) && all(fit$iter<500) && all(fit$iter.ci<500)
 audit <- bind_rows(audit,data.frame(model='Firth Cox (detailed)',n=nrow(cc0),events=sum(cc0$status),accepted=ok,reason=if(ok) 'OK' else paste(c(fw,if(inherits(fit,'error')) conditionMessage(fit) else 'Invalid estimates or convergence diagnostics'),collapse='; ')))
 write_tab(audit,'Cox_model_selection')
 if(!ok) stop('Firth model also unstable; review exported diagnostics. No valid adjusted HR can be reported.')
 cc <- cc0; f <- f0; method <- 'Firth penalized Cox (detailed categories)'
}
write_tab(audit,'Cox_model_selection')
write_tab(data.frame(sample_id=dat$sample_id,in_adjusted_model=dat$sample_id %in% cc$sample_id),'Cox_inclusion')
write_tab(data.frame(method=method,formula=paste(deparse(f),collapse=' '),covariates=paste(use,collapse=', '),n=nrow(cc),events=sum(cc$status)), 'Cox_final_model')
uni <- fit_checked(Surv(time,status)~axis_score,dat)
uni_cc <- fit_checked(Surv(time,status)~axis_score,cc)
model_table <- function(fit,label,d,formula_use,method_use) {
 if(inherits(fit,'coxphf')) {
  b <- coef(fit)
  tab <- data.frame(term=names(b),estimate=exp(unname(b)),conf.low=as.numeric(fit$ci.lower),conf.high=as.numeric(fit$ci.upper),p.value=as.numeric(fit$prob))
 } else tab <- broom::tidy(fit,exponentiate=TRUE,conf.int=TRUE)
 tab %>% mutate(model=label,method=method_use,n=nrow(d),events=sum(d$status),parameters=length(coef(fit)),events_per_parameter=sum(d$status)/length(coef(fit)),formula=paste(deparse(formula_use),collapse=' '))
}
res <- model_table(fit,'Adjusted',cc,f,method)
u1 <- model_table(uni,'Unadjusted full cohort',dat,Surv(time,status)~axis_score,'Conventional Cox')
u2 <- model_table(uni_cc,'Unadjusted complete cases',cc,Surv(time,status)~axis_score,'Conventional Cox')
allres <- bind_rows(res,u1,u2)
write_tab(allres,'Cox_all_coefficients')
write_tab(distinct(allres,model,method,n,events,parameters,events_per_parameter,formula),'Cox_model_counts')
ph_safe <- function(mod,file) {
 if(!inherits(mod,'coxph')) {
  write_tab(data.frame(term='Not assessed',chisq=NA_real_,df=NA_real_,p=NA_real_,note='cox.zph not directly applicable to Firth fit'),file); return(NULL)
 }
 z <- tryCatch(cox.zph(mod,transform='km',terms=TRUE,global=TRUE),error=function(e)e)
 if(inherits(z,'error')) {write_tab(data.frame(term='Not assessed',chisq=NA_real_,df=NA_real_,p=NA_real_,note=conditionMessage(z)),file); return(NULL)}
 write_tab(tibble::rownames_to_column(as.data.frame(z$table),'term'),file); z
}
ph <- ph_safe(fit,'Cox_PH_Schoenfeld')
ph_uni <- ph_safe(uni,'Cox_PH_unadjusted')
ph_cc <- ph_safe(uni_cc,'Cox_PH_unadjusted_complete_cases')
# Post hoc PH sensitivity: stratify violating categorical clinical covariates.
# Retain a common complete-case cohort; never stratify away the axis score.
ph_sensitivity <- list()
if(!is.null(ph)) {
 bad <- setdiff(rownames(ph$table)[which(ph$table[,'p']<.05)],'GLOBAL')
 strat <- intersect(bad,use[vapply(cc[use],is.factor,logical(1))])
 if(length(strat)) {
  fs <- reformulate(c('axis_score',setdiff(use,strat),paste0('strata(',strat,')')),response='Surv(time,status)')
  ats <- fit_attempt(fs,cc)
  write_tab(data.frame(formula=paste(deparse(fs),collapse=' '),accepted=ats$ok,reason=ats$reason),'Cox_PH_stratified_status')
  if(ats$ok) {
   ph_sensitivity$stratified <- ats$fit
   write_tab(model_table(ats$fit,'PH sensitivity: stratified',cc,fs,'Stratified Cox'),'Cox_PH_stratified_coefficients')
   ph_safe(ats$fit,'Cox_PH_stratified_tests')
  }
 }
 # Time-dependent coefficient sensitivity for axis and/or age if flagged.
 # HR(t) for a one-unit increment = exp(beta + gamma*log(t/365.25)).
 tv <- intersect(bad,c('axis_score','age'))
 if(length(tv)) {
  ft <- reformulate(c('axis_score',setdiff(use,strat),if(length(strat)) paste0('strata(',strat,')'),paste0('tt(',tv,')')),response='Surv(time,status)')
  wt <- character()
  mt <- tryCatch(withCallingHandlers(coxph(ft,data=cc,ties='efron',tt=function(x,t,...) x*log(t/365.25),singular.ok=FALSE,na.action=na.fail),warning=function(w){wt <<- c(wt,conditionMessage(w)); invokeRestart('muffleWarning')}),error=function(e)e)
  ok <- !inherits(mt,'error') && !length(wt) && all(is.finite(coef(mt))) && all(is.finite(vcov(mt)))
  write_tab(data.frame(formula=paste(deparse(ft),collapse=' '),accepted=ok,reason=if(ok) 'OK' else paste(c(wt,if(inherits(mt,'error')) conditionMessage(mt) else 'Invalid fit'),collapse='; ')),'Cox_PH_timevarying_status')
  if(ok) {
   ph_sensitivity$timevarying <- mt
   write_tab(model_table(mt,'PH sensitivity: time varying',cc,ft,'Time-varying coefficient Cox'),'Cox_PH_timevarying_coefficients')
   b <- coef(mt); V <- vcov(mt)
   times <- c(365.25,730.5,1095.75); times <- times[times<=max(cc$time)]
   if(length(times)) write_tab(bind_rows(lapply(times,function(t){
    L <- setNames(rep(0,length(b)),names(b)); L['axis_score'] <- 1
    if('tt(axis_score)' %in% names(b)) L['tt(axis_score)'] <- log(t/365.25)
    est <- sum(L*b); se <- sqrt(drop(t(L)%*%V%*%L))
    data.frame(time_days=t,HR=exp(est),lower=exp(est-1.96*se),upper=exp(est+1.96*se),n_at_risk=sum(cc$time>=t))
   })),'Cox_PH_timevarying_axis_HR')
  }
 }
}
saveRDS(ph_sensitivity,file.path(out,'RDS','PH_sensitivity_models.rds'))
# Nonlinearity assessment only for a valid conventional adjusted model.
if(inherits(fit,'coxph') && length(unique(cc$axis_score))>=5) {
 spline_fit <- tryCatch(fit_checked(reformulate(c('splines::ns(axis_score,df=3)',use),response='Surv(time,status)'),cc),error=function(e)e)
 if(inherits(spline_fit,'error')) writeLines(conditionMessage(spline_fit),file.path(out,'Tables','Cox_nonlinearity_status.txt')) else write_tab(tibble::rownames_to_column(as.data.frame(anova(fit,spline_fit,test='Chisq')),'model'),'Cox_nonlinearity_LRT')
} else writeLines('Conventional nested likelihood ratio test not applicable to selected model or insufficient unique scores.',file.path(out,'Tables','Cox_nonlinearity_status.txt'))
saveRDS(list(adjusted=fit,detailed_attempt=a0,unadjusted=uni,unadjusted_cc=uni_cc,PH=ph,PH_unadjusted=ph_uni,PH_unadjusted_cc=ph_cc,KM=km,selection=audit),file.path(out,'RDS','Survival_models.rds'))
a <- filter(res,term=='axis_score')
if(nrow(a)!=1 || any(!is.finite(unlist(a[c('estimate','conf.low','conf.high','p.value')])))) stop('Invalid axis HR.')
if(!is.null(ph) && any(ph$table[,'p']<.05,na.rm=TRUE)) warning('PH test indicates possible violation; review before publication.')
if(is.null(ph)) warning('Adjusted PH assessment unavailable; do not claim PH assumption verified.')
if(sum(cc$status)/length(coef(fit))<10) warning('Limited events per parameter; interpret adjusted model cautiously.')
pf <- ggplot(a,aes(x=estimate,y='Continuous axis score'))+geom_vline(xintercept=1,linetype=2,colour='grey55')+geom_segment(aes(x=conf.low,xend=conf.high,yend='Continuous axis score'),colour=red,linewidth=.8)+geom_point(colour=red,size=3)+scale_x_log10()+th+labs(title='F  Multivariable Cox regression',subtitle=sprintf('HR %.2f (95%% CI %.2f-%.2f); %s',a$estimate,a$conf.low,a$conf.high,fmtp(a$p.value)),x='Hazard ratio (log scale)',y=NULL,caption=sprintf('%s\nN = %d; deaths = %d\nAdjusted for %s',method,nrow(cc),sum(cc$status),paste(use,collapse=', ')))+theme(plot.caption=element_text(hjust=0),axis.ticks.y=element_blank())
save_plot(pf,'Figure6F_Adjusted_Cox_axis_score',7,3.8)

# Final reproducibility record. The original output directory is retained for cached TCGA inputs.
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
message('Completed Figure 6E and 6F. Review model counts, covariate selection and PH diagnostics before manuscript revision.')
