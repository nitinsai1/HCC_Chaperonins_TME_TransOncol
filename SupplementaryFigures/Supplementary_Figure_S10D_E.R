# GSE14520 independent overall survival replication (GPL3921)
# Essential manuscript panels only; all statistical tables retained.
# Run with Rscript or source() from the repository root.
# Dependencies: install.packages(c("survival","ggplot2","patchwork","svglite","BiocManager"))
# BiocManager::install(c("GEOquery","Biobase"))
# Downloads only GSE14520; reuses verified local inputs if present.
set.seed(12345)
folder <- "Independent_HCC_Survival_Results/GSE14520"
B <- 1000L
pkgs <- c("survival","ggplot2","patchwork","svglite")
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install packages: ",paste(missing,collapse=", "))
library(survival)
library(ggplot2)
library(patchwork)
read_tab <- function(f) read.delim(file.path(folder,f),check.names=FALSE,
  stringsAsFactors=FALSE,na.strings=c("",".","NA","N/A"),quote="",comment.char="")
write_tab <- function(x,f) write.table(x,file.path(folder,f),sep="\t",
  row.names=FALSE,quote=FALSE,na="NA")
# 1. Download and reconstruct the exact GPL3921 expression input.
# Published GEO series matrix is used as supplied (no extra log transform).
# Cache downloads; set refresh_inputs=TRUE to rebuild from GEO.
options(timeout=max(3600,getOption("timeout")))
refresh_inputs <- FALSE
raw_dir <- file.path("Independent_HCC_Survival","GSE14520")
dir.create(raw_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
genes <- c("CCT3","PLA2G2A","ITGB1")
expected_mapping <- data.frame(
 Gene=rep(genes,c(1,1,5)),
 Probe=c("200910_at","203649_s_at","211945_s_at","215878_at",
         "215879_at","216178_x_at","216190_x_at"), stringsAsFactors=FALSE)
# Preserve original probe choices including the two ITGB1 x_at probes.
# Their cross-hybridization potential is a limitation of this analysis.
map_equal <- function(a,b) identical(sort(paste(a$Gene,a$Probe)),sort(paste(b$Gene,b$Probe)))
expr_file <- file.path(folder,"Three_gene_expression.tsv")
map_file <- file.path(folder,"Gene_probe_mapping.tsv")
if(refresh_inputs || !file.exists(expr_file) || !file.exists(map_file)) {
 if(!requireNamespace("GEOquery",quietly=TRUE) || !requireNamespace("Biobase",quietly=TRUE))
  stop("Install Bioconductor dependencies: BiocManager::install(c('GEOquery','Biobase'))")
 eset_file <- file.path(raw_dir,"GSE14520_GPL3921_ExpressionSet.rds")
 series_file <- file.path(raw_dir,"GSE14520.rds")
 if(file.exists(eset_file) && !refresh_inputs) {
  eset <- readRDS(eset_file)
 } else {
  if(file.exists(series_file) && !refresh_inputs) {
   series <- readRDS(series_file)
  } else {
   message("Downloading GSE14520 series matrix and GPL annotations from GEO")
   series <- GEOquery::getGEO("GSE14520",GSEMatrix=TRUE,AnnotGPL=TRUE,destdir=raw_dir)
   saveRDS(series,series_file)
  }
  ids <- vapply(series,Biobase::annotation,character(1))
  if(sum(ids=="GPL3921")!=1L) stop("Expected exactly one GPL3921 ExpressionSet")
  eset <- series[[which(ids=="GPL3921")]]
  saveRDS(eset,eset_file)
 }
 stopifnot(Biobase::annotation(eset)=="GPL3921")
 expression <- Biobase::exprs(eset)
 annotation <- Biobase::fData(eset)
 original_clinical <- Biobase::pData(eset)
 stopifnot(!anyDuplicated(rownames(expression)),!anyDuplicated(colnames(expression)),ncol(expression)==445L)
 # Reproduce original exact-symbol annotation rule and validate against the
 # original uploaded Gene_probe_mapping.tsv before using any expression.
 candidates <- grep("gene.?symbol|^symbol$",names(annotation),ignore.case=TRUE,value=TRUE)
 if(!length(candidates)) stop("No gene symbol annotation column found")
 symbol_col <- candidates[1]
 symbols <- trimws(as.character(annotation[[symbol_col]]))
 mapping <- do.call(rbind,lapply(genes,function(g) {
  probes <- intersect(unique(rownames(annotation)[!is.na(symbols)&symbols==g]),rownames(expression))
  if(!length(probes)) stop("No exact-symbol probes for ",g)
  data.frame(Gene=g,Probe=probes)
 }))
 if(!map_equal(mapping,expected_mapping)) {
  write_tab(mapping,"Observed_gene_probe_mapping.tsv")
  stop("GEO annotation differs from original seven-probe mapping; inspect Observed_gene_probe_mapping.tsv. No silent substitution.")
 }
 # Average all originally mapped probes on the supplied normalized scale.
 gene_expr <- as.data.frame(setNames(lapply(genes,function(g)
  colMeans(expression[mapping$Probe[mapping$Gene==g],,drop=FALSE],na.rm=TRUE)),genes))
 gene_expr$GEO_sample <- colnames(expression)
 stopifnot(all(vapply(gene_expr[genes],function(x)all(is.finite(x)),logical(1))))
 write_tab(mapping,"Gene_probe_mapping.tsv")
 write_tab(gene_expr,"Three_gene_expression.tsv")
 write_tab(data.frame(GEO_sample=rownames(original_clinical),original_clinical,check.names=FALSE),"Original_clinical_metadata.tsv")
 saveRDS(expression,file.path(raw_dir,"GSE14520_GPL3921_expression.rds"))
 saveRDS(annotation,file.path(raw_dir,"GSE14520_GPL3921_annotation.rds"))
 saveRDS(original_clinical,file.path(raw_dir,"GSE14520_GPL3921_clinical.rds"))
} else {
 message("Using cached three-gene expression and probe mapping")
 if(!map_equal(read_tab("Gene_probe_mapping.tsv"),expected_mapping)) stop("Cached probe mapping differs from original mapping")
}
# 2. Download original supplementary OS and clinical metadata.
clinical_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",
 "GSE14nnn/GSE14520/suppl/GSE14520_Extra_Supplement.txt.gz")
clinical_txt <- file.path(folder,"GSE14520_Extra_Supplement.txt")
clinical_gz <- file.path(raw_dir,"GSE14520_Extra_Supplement.txt.gz")
if(refresh_inputs || !file.exists(clinical_txt)) {
 if(refresh_inputs || !file.exists(clinical_gz)) {
  tmp <- paste0(clinical_gz,".part")
  success <- FALSE
  for(attempt in seq_len(3L)) {
   unlink(tmp)
   success <- tryCatch({
    status <- download.file(clinical_url,tmp,mode="wb",method="libcurl")
    if(status!=0L) stop("Download returned nonzero status")
    con <- file(tmp,"rb"); magic <- readBin(con,"raw",2); close(con)
    if(!identical(magic,as.raw(c(31,139)))) stop("Not a gzip file")
    TRUE
   },error=function(e){message(conditionMessage(e)); FALSE})
   if(success) break
   if(attempt<3L) Sys.sleep(2^attempt)
  }
  if(!success) {unlink(tmp); stop("Clinical download failed: ",clinical_url)}
  if(!file.rename(tmp,clinical_gz)) stop("Cannot move clinical download")
 }
 lines <- (function(){con <- gzfile(clinical_gz,"rt"); on.exit(close(con)); readLines(con,warn=FALSE)})()
 if(length(lines)<2L || !grepl("Survival months",lines[1],fixed=TRUE)) stop("Unexpected clinical supplement header")
 writeLines(lines,clinical_txt)
}
# Record input checksums for reproducibility (not remote authenticity checks).
input_paths <- c(expr_file,map_file,clinical_txt)
write_tab(data.frame(File=basename(input_paths),MD5=unname(tools::md5sum(input_paths)),
 Source=c("GEO GSE14520 GPL3921 series matrix","GPL3921 exact-symbol mapping",clinical_url)),"Input_manifest.tsv")
# Reset RNG after download/preprocessing to preserve original bootstrap sequence.
set.seed(12345)

clinical <- read_tab("GSE14520_Extra_Supplement.txt")
expr <- read_tab("Three_gene_expression.tsv")
genes <- c("CCT3","PLA2G2A","ITGB1")
stopifnot(all(c("Affy_GSM","ID","Tissue Type","Survival months",
 "Survival status","Age","TNM staging") %in% names(clinical)),
 all(c("GEO_sample",genes) %in% names(expr)),
 !anyDuplicated(expr$GEO_sample), nrow(expr)==445L)
num <- function(x) as.numeric(as.character(x))
meta <- data.frame(GEO_sample=trimws(clinical[["Affy_GSM"]]),
 patient_id=trimws(clinical[["ID"]]),
 tissue=ifelse(clinical[["Tissue Type"]]=="Tumor","tumor",
 ifelse(clinical[["Tissue Type"]]=="Non-Tumor","adjacent","normal")),
 OS_time=num(clinical[["Survival months"]]),
 OS_event=num(clinical[["Survival status"]]), time_unit="months",
 age=num(clinical[["Age"]]),stage=toupper(trimws(clinical[["TNM staging"]])))
stopifnot(!anyDuplicated(meta$GEO_sample))
verified <- meta[match(expr$GEO_sample,meta$GEO_sample),]
stopifnot(!anyNA(verified$GEO_sample))
write_tab(verified,"Verified_survival_metadata.tsv")
d <- merge(subset(verified,tissue=="tumor"),expr,by="GEO_sample")
stopifnot(!anyNA(d$patient_id),all(nzchar(d$patient_id)),!anyDuplicated(d$patient_id))
n_tumor <- nrow(d)
stopifnot(all(is.na(d$OS_event)|d$OS_event %in% c(0,1)))
d <- subset(d,is.finite(OS_time)&OS_time>0&OS_event %in% c(0,1))
for(g in genes) d[[g]] <- num(d[[g]])
d <- d[Reduce(`&`,lapply(d[genes],is.finite)),]
stopifnot(nrow(d)>0,all(sapply(d[genes],sd)>0))
scale_genes <- function(x,train=x){
 for(g in genes){
  s <- sd(train[[g]])
  if(!is.finite(s)||s<=0) stop("Invalid gene SD")
  x[[paste0("Z_",g)]] <- (x[[g]]-mean(train[[g]]))/s
 }
 x$axis_score <- x$Z_CCT3+x$Z_PLA2G2A+x$Z_ITGB1
 x
}
d <- scale_genes(d)
d$axis_group <- factor(ifelse(d$axis_score>median(d$axis_score),"High","Low"),
 levels=c("Low","High"))
d$OS_days <- d$OS_time*365.25/12
d$stage_group <- factor(ifelse(d$stage %in% c("I","IA","IB","II","IIA","IIB"),
 "I-II",ifelse(d$stage %in% c("III","IIIA","IIIB","IIIC","IV","IVA","IVB"),
 "III-IV",NA)),levels=c("I-II","III-IV"))
d$age[!is.finite(d$age)|d$age<=0] <- NA
cc <- droplevels(d[complete.cases(d[,c("age","stage_group")]),])
qc <- data.frame(Cohort=c("Matched tumors","OS eligible","Complete cases"),
 N=c(n_tumor,nrow(d),nrow(cc)),Deaths=c(NA,sum(d$OS_event),sum(cc$OS_event)))
print(qc); write_tab(qc,"Cohort_summary.tsv")
if(!identical(as.integer(c(n_tumor,nrow(d),sum(d$OS_event),nrow(cc),sum(cc$OS_event))),
 c(225L,221L,85L,219L,84L))) stop("Cohort differs from verified input; inspect QC.")
write_tab(d,"GSE14520_Patient_level_survival.tsv")
saveRDS(d,file.path(folder,"GSE14520_Patient_level_survival.rds"))
# Kaplan-Meier, median split fixed without outcome optimization
km <- survfit(Surv(OS_days,OS_event)~axis_group,data=d)
lr <- survdiff(Surv(OS_days,OS_event)~axis_group,data=d)
p <- pchisq(lr$chisq,length(lr$n)-1,lower.tail=FALSE)
# KM numerical results retained; main Figure 6E already provides risk table.
ks <- aggregate(OS_event~axis_group,d,function(x)c(N=length(x),Deaths=sum(x)))
write_tab(data.frame(Group=ks$axis_group,N=ks$OS_event[,1],Deaths=ks$OS_event[,2],
 Logrank_P=p,Cutoff=median(d$axis_score)),"KM_group_summary.tsv")
# Identical complete cases for model comparisons
forms <- list(M1=Surv(OS_days,OS_event)~Z_CCT3,
 M2=Surv(OS_days,OS_event)~axis_score,
 M3=Surv(OS_days,OS_event)~age+stage_group,
 M4=Surv(OS_days,OS_event)~age+stage_group+Z_CCT3,
 M5=Surv(OS_days,OS_event)~age+stage_group+axis_score,
 M6=Surv(OS_days,OS_event)~age+stage_group+Z_CCT3+axis_score)
labels <- c(M1="CCT3",M2="Axis score",M3="Clinical",M4="Clinical + CCT3",
 M5="Clinical + axis",M6="Clinical + CCT3 + axis")
write_tab(data.frame(Model=names(labels),Predictors=unname(labels),Formula=vapply(forms,function(f)paste(deparse(f),collapse=" "),character(1))),"Model_definitions.tsv")
fit <- function(f,data) {
 m <- coxph(f,data=data,ties="efron",x=TRUE,y=TRUE,model=TRUE,
 singular.ok=FALSE,na.action=na.fail)
 if(any(!is.finite(coef(m)))) stop("Invalid Cox coefficients")
 m
}
mods <- lapply(forms,fit,data=cc)
extract_hr <- function(m,id){
 s <- summary(m)
 data.frame(Model=id,Variable=rownames(s$coefficients),
 HR=s$conf.int[,"exp(coef)"],Lower=s$conf.int[,"lower .95"],
 Upper=s$conf.int[,"upper .95"],P=s$coefficients[,"Pr(>|z|)"],
 N=m$n,Deaths=m$nevent,row.names=NULL)
}
hr <- do.call(rbind,Map(extract_hr,mods,names(mods)))
write_tab(hr,"Cox_HR.tsv")
unadj <- list(Axis=fit(forms$M2,d),CCT3=fit(forms$M1,d),
 High_low=fit(Surv(OS_days,OS_event)~axis_group,d))
write_tab(do.call(rbind,Map(extract_hr,unadj,names(unadj))),"Unadjusted_survival_HR.tsv")
ph <- do.call(rbind,lapply(names(mods),function(id){
 z <- cox.zph(mods[[id]])$table
 data.frame(Model=id,Variable=rownames(z),Chisq=z[,"chisq"],df=z[,"df"],P=z[,"p"])
}))
write_tab(ph,"PH_diagnostics.tsv")
lrt_one <- function(a,b,models=mods){
 lr <- 2*(as.numeric(logLik(models[[b]]))-as.numeric(logLik(models[[a]])))
 df <- length(coef(models[[b]]))-length(coef(models[[a]]))
 stopifnot(df>0,lr>=-1e-6)
 data.frame(Comparison=paste(b,"vs",a),LR=max(0,lr),df=df,
 P=pchisq(max(0,lr),df,lower.tail=FALSE))
}
lrt <- do.call(rbind,Map(lrt_one,c("M3","M3","M4","M5"),c("M4","M5","M6","M6")))
lrt$P_BH <- p.adjust(lrt$P,"BH"); write_tab(lrt,"Nested_LRT.tsv")
cstat <- function(m,data){
 tmp <- data.frame(OS_days=data$OS_days,OS_event=data$OS_event,
 lp=as.numeric(predict(m,newdata=data,type="lp",reference="zero")))
 x <- concordance(Surv(OS_days,OS_event)~lp,data=tmp,reverse=TRUE)
 c(C=x$concordance,SE=sqrt(x$var))
}
cs <- t(vapply(mods,cstat,numeric(2),data=cc))
app <- setNames(cs[,"C"],names(mods))
perf <- data.frame(Model=names(mods),Predictors=unname(labels),C_index=app,
 Lower=pmax(0,app-1.96*cs[,"SE"]),Upper=pmin(1,app+1.96*cs[,"SE"]),
 AIC=vapply(mods,AIC,numeric(1)),BIC=vapply(mods,BIC,numeric(1)))
# Resample the entire survival-eligible cohort; repeat scaling and CC selection.
bt <- be <- matrix(NA_real_,B,length(mods),dimnames=list(NULL,names(mods)))
for(b in seq_len(B)){
 res <- tryCatch(withCallingHandlers({
  raw <- d[sample.int(nrow(d),nrow(d),replace=TRUE),]
  tr <- scale_genes(raw,raw); te <- scale_genes(d,raw)
  tr <- tr[complete.cases(tr[,c("age","stage_group")]),]
  te <- te[complete.cases(te[,c("age","stage_group")]),]
  if(any(table(tr$stage_group)==0)) stop("Missing stage level")
  mm <- lapply(forms,fit,data=tr)
  list(tr=vapply(mm,function(m)cstat(m,tr)[["C"]],numeric(1)),
       te=vapply(mm,function(m)cstat(m,te)[["C"]],numeric(1)))
 },warning=function(w)stop(conditionMessage(w))),error=function(e)NULL)
 if(!is.null(res)){bt[b,]<-res$tr;be[b,]<-res$te}
}
ok <- complete.cases(bt)&complete.cases(be)
write_tab(data.frame(Requested=B,Successful=sum(ok)),"Bootstrap_QC.tsv")
if(sum(ok)<100) stop("Too few successful bootstrap replicates")
if(sum(ok)<.8*B) warning("More than 20% bootstrap failures")
bt<-bt[ok,,drop=FALSE];be<-be[ok,,drop=FALSE]
corrected <- app-colMeans(bt-be)
perf$Corrected_C_index <- corrected
write_tab(perf,"Model_performance.tsv")
delta <- do.call(rbind,Map(function(a,b){
 ci<-quantile(bt[,b]-bt[,a],c(.025,.975))
 data.frame(Comparison=paste(b,"vs",a),Delta_C=unname(app[b]-app[a]),
 Lower=unname(ci[1]),Upper=unname(ci[2]),
 Corrected_delta=unname(corrected[b]-corrected[a]))
},c("M1","M3","M4","M4"),c("M2","M5","M5","M6")))
write_tab(delta,"Incremental_C_index.tsv")
# Sensitivity: time-dependent effects for all gene predictors.
# Common stratification for stage and log-time interaction for age.
# No fixed-risk C-index is reported for these time-varying models.
tv <- function(f) coxph(f,data=cc,ties="efron",singular.ok=FALSE,
 tt=function(x,t,...) x*log(pmax(t,1)/365.25))
tvmods <- list(
 M3=tv(Surv(OS_days,OS_event)~age+tt(age)+strata(stage_group)),
 M4=tv(Surv(OS_days,OS_event)~age+tt(age)+strata(stage_group)+Z_CCT3+tt(Z_CCT3)),
 M5=tv(Surv(OS_days,OS_event)~age+tt(age)+strata(stage_group)+axis_score+tt(axis_score)),
 M6=tv(Surv(OS_days,OS_event)~age+tt(age)+strata(stage_group)+Z_CCT3+tt(Z_CCT3)+axis_score+tt(axis_score)))
tvlrt <- rbind(lrt_one("M3","M5",tvmods),lrt_one("M4","M6",tvmods))
write_tab(tvlrt,"Time_varying_LRT.tsv")
tvhr <- do.call(rbind,lapply(c("M5","M6"),function(id){
 m<-tvmods[[id]]; beta<-coef(m); V<-vcov(m)
 do.call(rbind,lapply(1:3,function(y){
 a<-setNames(rep(0,length(beta)),names(beta));a["axis_score"]<-1
 a["tt(axis_score)"]<-log(y)
 est<-sum(a*beta); se<-sqrt(drop(t(a)%*%V%*%a))
 data.frame(Model=id,Year=y,HR=exp(est),Lower=exp(est-1.96*se),
 Upper=exp(est+1.96*se),P=2*pnorm(-abs(est/se)))
 }))
}))
write_tab(tvhr,"Time_varying_HR.tsv")
# Publication figures
forest <- subset(hr,(Model=="M4"&Variable=="Z_CCT3")|
 (Model %in% c("M5","M6")&Variable=="axis_score"))
forest$Label <- unname(c(M4="CCT3 adjusted",M5="Axis adjusted",M6="Axis conditional on CCT3")[forest$Model])
forest$Numerical <- sprintf("%.2f (%.2f–%.2f); P=%s",forest$HR,forest$Lower,
 forest$Upper,format.pval(forest$P,digits=2,eps=.0001))
th <- theme_classic(base_size=12)
pA <- ggplot(forest,aes(HR,Label))+geom_vline(xintercept=1,lty=2)+
 geom_segment(aes(x=Lower,xend=Upper,yend=Label))+geom_point(color="#B2182B",size=3)+
 geom_text(aes(x=Upper,label=Numerical),hjust=-.1,size=3)+
 scale_x_log10(expand=expansion(mult=c(.1,.9)))+
 labs(title="Adjusted Cox regression",x="HR (95% CI)",y=NULL)+th
pC <- ggplot(delta,aes(Delta_C,Comparison))+geom_vline(xintercept=0,lty=2)+
 geom_segment(aes(x=Lower,xend=Upper,yend=Comparison))+geom_point(color="#2166AC",size=3)+
 geom_point(aes(x=Corrected_delta),color="#B2182B",shape=17,size=3)+
 labs(title="Incremental discrimination",subtitle="95% intervals for apparent differences only",x="Delta C-index",y=NULL,caption="Blue circles: apparent; red triangles: optimism-corrected")+th
# Essential panels: original A and C (relabelled A and B).
# Time-varying results and full C-index values remain in TSV outputs.
final <- (pA | pC) + plot_annotation(
 title="GSE14520: independent prognostic association replication",
 subtitle=sprintf("N = %d; deaths = %d; adjusted for age and TNM stage",nrow(cc),sum(cc$OS_event)),
 tag_levels="A")
ggsave(file.path(folder,"Supplementary_Figure_GSE14520_Independent_Essential.pdf"),final,width=13,height=5.5,bg="white")
ggsave(file.path(folder,"Supplementary_Figure_GSE14520_Independent_Essential.svg"),final,width=13,height=5.5,device=svglite::svglite,bg="white")
saveRDS(list(models=mods,unadjusted=unadj,PH=ph,time_varying=tvmods,bootstrap_train=bt,bootstrap_test=be),file.path(folder,"GSE14520_Survival_models.rds"))
capture.output(sessionInfo(),file=file.path(folder,"GSE14520_SessionInfo.txt"))
print(hr);print(perf);print(delta);print(lrt);print(tvlrt)
# Cohort-specific standardization and model refitting: independent association
# replication, NOT external validation of frozen TCGA model coefficients.
