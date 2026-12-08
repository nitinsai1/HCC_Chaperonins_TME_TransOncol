# TCGA-LIHC: incremental prognostic information of CCT3-PLA2G2A-ITGB1
# Essential manuscript panels only; full statistical outputs retained.
# Run with Rscript or source() after editing paths below.
# Dependencies: BiocManager::install('SummarizedExperiment');
# install.packages(c('survival','ggplot2','patchwork','svglite'))
set.seed(123)
se_path <- './Figure6_survival_spatial/RDS/TCGA_LIHC_STAR_Counts_SE.rds'
cl_path <- './Figure6_survival_spatial/RDS/TCGA_LIHC_clinical.rds'
out <- 'Figure6_Incremental_Prognostic_Analysis'
B <- 1000L
strict_reproduction <- TRUE
pkgs <- c('SummarizedExperiment','survival','ggplot2','patchwork','svglite')
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop('Install packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({library(survival); library(ggplot2); library(patchwork)})
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write_tab <- function(x,n) write.table(x,file.path(out,paste0(n,'.tsv')),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
writeLines(capture.output(sessionInfo()),file.path(out,'SessionInfo.txt'))
genes <- c('CCT3','PLA2G2A','ITGB1')
# 1. Exact expression preprocessing recovered from original script
se <- readRDS(se_path); cl <- as.data.frame(readRDS(cl_path))
if(!'unstranded' %in% SummarizedExperiment::assayNames(se)) stop('Expected unstranded STAR counts')
counts <- SummarizedExperiment::assay(se,'unstranded')
ann <- as.data.frame(SummarizedExperiment::rowData(se))
sc <- intersect(c('gene_name','external_gene_name','gene_symbol','symbol','hgnc_symbol'),names(ann))[1]
if(is.na(sc)) stop('No gene symbol annotation')
sym <- as.character(ann[[sc]])
keep <- !is.na(sym)&sym!=''&!grepl('^ENSG',sym)
if(any(!is.finite(counts[keep,])) || any(counts[keep,]<0)) stop('Invalid raw counts')
mat <- rowsum(as.matrix(counts[keep,,drop=FALSE]),sym[keep],reorder=FALSE)
if(!all(genes %in% rownames(mat))) stop('Missing axis genes')
bar <- colnames(mat); lib <- colSums(mat)
valid <- is.finite(lib)&lib>0 & !is.na(bar)&grepl('^TCGA-[A-Za-z0-9]{2}-[A-Za-z0-9]{4}-01',bar)
write_tab(data.frame(barcode=bar,library_size=lib,retained=valid),'Expression_sample_QC')
if(!any(valid)) stop('No verified primary-tumor barcodes')
x <- log2(sweep(mat[genes,valid,drop=FALSE],2,lib[valid],'/')*1e6+1)
expr <- as.data.frame(t(x)); expr$sample_id <- substr(bar[valid],1,12)
expr <- aggregate(expr[genes],list(sample_id=expr$sample_id),mean)
# 2. Original clinical endpoint and grouping
col <- function(n) if(n %in% names(cl)) as.character(cl[[n]]) else rep(NA_character_,nrow(cl))
num <- function(n) suppressWarnings(as.numeric(col(n)))
clean <- function(x) {x <- trimws(x); x[tolower(x) %in% c('','na','n/a','not reported','not available','not applicable','unknown','[not available]','[not applicable]','[unknown]','--','indeterminate')] <- NA_character_; x}
required <- c('submitter_id','vital_status','days_to_death','days_to_last_follow_up','age_at_diagnosis','ajcc_pathologic_stage','tumor_grade')
if(!all(required %in% names(cl))) stop('Missing clinical fields: ',paste(setdiff(required,names(cl)),collapse=', '))
vital <- tolower(clean(col('vital_status')))
status <- ifelse(vital=='dead',1L,ifelse(vital=='alive',0L,NA_integer_))
clin <- unique(data.frame(sample_id=col('submitter_id'),status=status,time=ifelse(status==1,num('days_to_death'),num('days_to_last_follow_up')),age=num('age_at_diagnosis')/365.25,gender=clean(col('gender')),stage=clean(col('ajcc_pathologic_stage')),grade=clean(col('tumor_grade'))))
if(anyNA(clin$sample_id)||anyDuplicated(clin$sample_id)) stop('Missing or conflicting clinical identifiers')
joined <- merge(expr,clin,by='sample_id',all.x=TRUE,sort=FALSE)
elig <- with(joined,is.finite(time)&time>0&status %in% c(0L,1L)) & complete.cases(joined[,genes])
dat <- joined[elig,,drop=FALSE]
if(nrow(dat)<30||anyDuplicated(dat$sample_id)) stop('Insufficient or duplicate patient data')
group_stage <- function(x) {x <- toupper(trimws(as.character(x))); x <- sub('^STAGE[[:space:]]*','',x); factor(ifelse(grepl('^(I|II)[ABC]?$',x),'I-II',ifelse(grepl('^(III|IV)[ABC]?$',x),'III-IV',NA_character_)),levels=c('I-II','III-IV'))}
group_grade <- function(x) {x <- toupper(trimws(as.character(x))); x <- sub('^GRADE[[:space:]]*','G',x); factor(ifelse(x %in% c('G1','G2','1','2'),'G1-G2',ifelse(x %in% c('G3','G4','3','4'),'G3-G4',NA_character_)),levels=c('G1-G2','G3-G4'))}
scale_params <- function(d) {m <- vapply(d[genes],mean,numeric(1)); s <- vapply(d[genes],sd,numeric(1)); if(any(!is.finite(s)|s<=0)) stop('Invalid gene SD'); list(m=m,s=s)}
score <- function(d,p) {z <- sweep(sweep(as.matrix(d[genes]),2,p$m,'-'),2,p$s,'/'); d$Z_CCT3 <- z[,1]; d$axis_score <- rowSums(z); d}
p <- scale_params(dat); dat <- score(dat,p)
dat$axis_group <- factor(ifelse(dat$axis_score>=median(dat$axis_score),'High','Low'),levels=c('Low','High'))
dat$stage_group <- group_stage(dat$stage); dat$grade_group <- group_grade(dat$grade)
ok <- complete.cases(dat[,c('age','stage_group','grade_group')]) & is.finite(dat$age)
cc <- droplevels(dat[ok,,drop=FALSE])
write_tab(data.frame(step=c('Survival eligible','Complete cases'),N=c(nrow(dat),nrow(cc)),Deaths=c(sum(dat$status),sum(cc$status))),'Cohort_summary')
write_tab(data.frame(Group=levels(dat$axis_group),N=as.integer(table(dat$axis_group)),Deaths=as.integer(tapply(dat$status,dat$axis_group,sum))),'KM_group_counts')
write_tab(data.frame(Gene=genes,Mean=p$m,SD=p$s),'Score_parameters')
write_tab(dat,'Survival_input'); write_tab(cc,'Complete_case_input')
saveRDS(dat,file.path(out,'Patient_level_survival_data.rds'))
# 3. Fit all models on identical complete cases
forms <- list(M1=Surv(time,status)~Z_CCT3,M2=Surv(time,status)~axis_score,M3=Surv(time,status)~age+stage_group+grade_group,M4=Surv(time,status)~age+stage_group+grade_group+Z_CCT3,M5=Surv(time,status)~age+stage_group+grade_group+axis_score,M6=Surv(time,status)~age+stage_group+grade_group+Z_CCT3+axis_score)
labels <- c(M1='CCT3',M2='Axis score',M3='Clinical',M4='Clinical + CCT3',M5='Clinical + axis score',M6='Clinical + CCT3 + axis score')
fit <- function(f,d) {m <- withCallingHandlers(coxph(f,data=d,ties='efron',x=TRUE,y=TRUE,model=TRUE,na.action=na.fail,singular.ok=FALSE),warning=function(w) stop(conditionMessage(w))); if(any(!is.finite(coef(m)))) stop('Nonfinite coefficients'); m}
mods <- lapply(forms,fit,d=cc)
stopifnot(all(vapply(mods,function(m)m$n,numeric(1))==nrow(cc)))
ref <- summary(mods$M5)$conf.int['axis_score',c('exp(coef)','lower .95','upper .95')]
check <- data.frame(metric=c('Survival N','Survival deaths','Complete-case N','Complete-case deaths','HR','Lower CI','Upper CI'),expected=c(334,130,307,112,1.29,1.13,1.46),observed=c(nrow(dat),sum(dat$status),nrow(cc),sum(cc$status),unname(ref)))
check$match <- abs(check$observed-check$expected)<c(rep(.001,4),rep(.00501,3))
write_tab(check,'Figure6_reproduction_check'); print(check)
if(!all(check$match)) {if(strict_reproduction) stop('Figure 6 reference mismatch; inspect reproduction table before continuing') else warning('Figure 6 reference mismatch; results may not match original cohort')}
write_tab(data.frame(Model=names(labels),Predictors=unname(labels),Formula=vapply(forms,function(f)paste(deparse(f),collapse=' '),character(1))),'Model_definitions')
# 4. Apparent model performance and coefficients
cstat <- function(m,d) {dd <- data.frame(time=d$time,status=d$status,lp=as.numeric(predict(m,newdata=d,type='lp',reference='zero'))); survival::concordance(Surv(time,status)~lp,data=dd,reverse=TRUE,timewt='n')}
perf <- do.call(rbind,lapply(names(mods),function(id){m<-mods[[id]]; z<-cstat(m,cc); se<-sqrt(z$var); data.frame(Model=id,Label=labels[id],N=m$n,Deaths=m$nevent,C=z$concordance,Lower=max(0,z$concordance-1.96*se),Upper=min(1,z$concordance+1.96*se),AIC=AIC(m),BIC=BIC(m),row.names=NULL)}))
coef_table <- function(m,id) {s<-summary(m); data.frame(Model=id,Term=rownames(s$coefficients),HR=s$conf.int[,'exp(coef)'],Lower=s$conf.int[,'lower .95'],Upper=s$conf.int[,'upper .95'],P=s$coefficients[,'Pr(>|z|)'],row.names=NULL)}
ct <- do.call(rbind,Map(coef_table,mods,names(mods))); write_tab(ct,'Cox_coefficients')
lrt <- function(a,b,lab) {lr<-2*(as.numeric(logLik(b))-as.numeric(logLik(a))); df<-length(coef(b))-length(coef(a)); if(lr< -1e-6||df<=0)stop('Invalid nested comparison'); data.frame(Comparison=lab,LR=max(0,lr),DF=df,P=pchisq(max(0,lr),df,lower.tail=FALSE))}
lr <- rbind(lrt(mods$M3,mods$M4,'M4 vs M3'),lrt(mods$M3,mods$M5,'M5 vs M3'),lrt(mods$M4,mods$M6,'M6 vs M4'),lrt(mods$M5,mods$M6,'M6 vs M5'))
lr$P_BH <- p.adjust(lr$P,'BH'); write_tab(lr,'Nested_LRT')
ph <- do.call(rbind,lapply(names(mods),function(id){z<-cox.zph(mods[[id]],transform='km')$table; data.frame(Model=id,Term=rownames(z),Chi_square=z[,'chisq'],DF=z[,'df'],P=z[,'p'],row.names=NULL)})); write_tab(ph,'PH_diagnostics')
# 5. Paired bootstrap: resample the full survival-eligible cohort,
# refit scaling in each training resample, then use its complete cases.
# This preserves the original score development population.
set.seed(123); ids<-names(mods); app<-setNames(perf$C,perf$Model)
trainC<-testC<-matrix(NA_real_,B,length(ids),dimnames=list(NULL,ids)); failures<-rep('',B)
for(b in seq_len(B)) {
 ans<-tryCatch({
  tr<-dat[sample.int(nrow(dat),nrow(dat),replace=TRUE),,drop=FALSE]
  pp<-scale_params(tr); tr<-score(tr,pp); te<-score(cc,pp)
  tr<-tr[complete.cases(tr[,c('age','stage_group','grade_group')]) & is.finite(tr$age),,drop=FALSE]
  if(any(table(tr$stage_group)==0)||any(table(tr$grade_group)==0))stop('Absent clinical level')
  mm<-lapply(forms,fit,d=tr)
  a<-vapply(mm,function(m)cstat(m,tr)$concordance,numeric(1)); z<-vapply(mm,function(m)cstat(m,te)$concordance,numeric(1))
  if(any(!is.finite(c(a,z))))stop('Invalid concordance'); list(a=a,z=z)
 },error=function(e){failures[b]<<-conditionMessage(e);NULL})
 if(!is.null(ans)){trainC[b,]<-ans$a;testC[b,]<-ans$z}
 if(b%%100==0)message('Bootstrap ',b,'/',B)
}
validB<-complete.cases(trainC)&complete.cases(testC)
write_tab(data.frame(Replicate=seq_len(B),Success=validB,Failure=failures),'Bootstrap_QC')
if(sum(validB)<max(100,.8*B))stop('Too many failed bootstrap fits; inspect Bootstrap_QC')
trainC<-trainC[validB,,drop=FALSE];testC<-testC[validB,,drop=FALSE]
corrected<-app-colMeans(trainC-testC)
perf$Corrected_C<-unname(corrected[perf$Model]);perf$Bootstrap_N<-sum(validB);write_tab(perf,'Model_performance')
pairs<-data.frame(a=c('M1','M3','M3','M4','M4'),b=c('M2','M4','M5','M5','M6'))
delta<-do.call(rbind,lapply(seq_len(nrow(pairs)),function(i){a<-pairs$a[i];b<-pairs$b[i];q<-quantile(trainC[,b]-trainC[,a],c(.025,.975),names=FALSE);data.frame(Comparison=paste(b,'vs',a),Delta=unname(app[b]-app[a]),Lower=q[1],Upper=q[2],Corrected_delta=unname(corrected[b]-corrected[a]),Delta_AIC=perf$AIC[match(b,perf$Model)]-perf$AIC[match(a,perf$Model)])}))
write_tab(delta,'Incremental_C_index')
# 6. Time-dependent effects sensitivity: identical clinical specification
# across models; allow both gene effects to vary with log(time/1 year).
# Clinical categorical PH violations are handled using strata; age using tt.
flag<-unique(ph$Term[ph$Model %in% c('M3','M4','M5','M6')&ph$P<.05])
clinical<-c('age',if('age'%in%flag)'tt(age)',if('stage_group'%in%flag)'strata(stage_group)' else 'stage_group',if('grade_group'%in%flag)'strata(grade_group)' else 'grade_group')
ttf<-function(x,t,...)x*log(pmax(t,1)/365.25)
tvfit<-function(terms) withCallingHandlers(coxph(reformulate(c(clinical,terms),response='Surv(time,status)'),data=cc,tt=ttf,ties='efron',singular.ok=FALSE,na.action=na.fail),warning=function(w)stop(conditionMessage(w)))
tv<-list(M3=tvfit(character()),M4=tvfit(c('Z_CCT3','tt(Z_CCT3)')),M5=tvfit(c('axis_score','tt(axis_score)')),M6=tvfit(c('Z_CCT3','tt(Z_CCT3)','axis_score','tt(axis_score)')))
tvlr<-rbind(lrt(tv$M3,tv$M5,'M5 vs M3 (time-varying)'),lrt(tv$M4,tv$M6,'M6 vs M4 (time-varying)'));write_tab(tvlr,'Time_varying_LRT')
hrtime<-function(m,id,v){b<-coef(m);V<-vcov(m);do.call(rbind,lapply(1:3,function(y){L<-setNames(rep(0,length(b)),names(b));L[v]<-1;L[paste0('tt(',v,')')]<-log(y);est<-sum(L*b);se<-sqrt(drop(t(L)%*%V%*%L));data.frame(Model=id,Term=v,Year=y,HR=exp(est),Lower=exp(est-1.96*se),Upper=exp(est+1.96*se),P=2*pnorm(-abs(est/se)),At_risk=sum(cc$time>=365.25*y))}))}
hr<-rbind(hrtime(tv$M4,'M4','Z_CCT3'),hrtime(tv$M5,'M5','axis_score'),hrtime(tv$M6,'M6','axis_score'));write_tab(hr,'Time_varying_HR')
# 7. Figure: intervals apply only to apparent estimates, not corrected points.
th<-theme_classic(base_size=11)+theme(legend.position='bottom',plot.title=element_text(face='bold'),axis.text=element_text(colour='black'))
cols<-c(Apparent='#2166AC',Corrected='#B2182B')
perf$Label<-factor(perf$Label,levels=rev(perf$Label));delta$Comparison<-factor(delta$Comparison,levels=rev(delta$Comparison))
pB<-ggplot(delta,aes(y=Comparison))+geom_vline(xintercept=0,linetype=2,colour='grey65')+geom_segment(aes(x=Lower,xend=Upper,yend=Comparison),colour='grey55')+geom_point(aes(x=Delta,colour='Apparent'),size=2.8)+geom_point(aes(x=Corrected_delta,colour='Corrected'),shape=17,size=2.8)+scale_colour_manual(values=cols,name=NULL)+labs(title='Incremental discrimination',subtitle='95% intervals for apparent differences only',x='Difference in C-index',y=NULL)+th
lrplot<-rbind(lr[,c('Comparison','P')],tvlr[,c('Comparison','P')]);lrplot$Comparison<-factor(lrplot$Comparison,levels=rev(lrplot$Comparison));lrplot$logP<--log10(pmax(lrplot$P,.Machine$double.xmin))
pC<-ggplot(lrplot,aes(x=logP,y=Comparison))+geom_vline(xintercept=-log10(.05),linetype=2,colour='grey65')+geom_point(colour='#B2182B',size=3)+labs(title='Nested model comparisons',subtitle='Nominal likelihood ratio test P values',x=expression(-log[10](italic(P))),y=NULL)+th
h<-hr[hr$Model %in% c('M5','M6'),];h$Model<-factor(h$Model,levels=c('M5','M6'),labels=c('Clinical + axis','Clinical + CCT3 + axis'))
pD<-ggplot(h,aes(x=factor(Year),y=HR,colour=Model))+geom_hline(yintercept=1,linetype=2,colour='grey65')+geom_errorbar(aes(ymin=Lower,ymax=Upper),width=.12,position=position_dodge(.4))+geom_point(size=3,position=position_dodge(.4))+scale_y_log10()+scale_colour_manual(values=c('#B2182B','#762A83'),name=NULL)+labs(title='Time-varying axis-score association',x='Years',y='HR (95% CI)')+th
# Essential panels: original B, C, D (relabelled A, B, C).
# Keep all comparisons, including nonsignificant results.
fig <- ((pB | pC) / pD) + plot_layout(heights=c(1,1)) +
  plot_annotation(tag_levels='A', title='TCGA-LIHC: incremental prognostic value',
    subtitle=sprintf('N = %d; deaths = %d', nrow(cc), sum(cc$status)))
ggsave(file.path(out,'Supplementary_Figure_TCGA_Incremental_Essential.svg'),fig,width=14,height=9,device=svglite::svglite,bg='white')
ggsave(file.path(out,'Supplementary_Figure_TCGA_Incremental_Essential.pdf'),fig,width=14,height=9,bg='white')
saveRDS(list(models=mods,time_varying=tv,scaling=p,bootstrap_train=trainC,bootstrap_test=testC,performance=perf,delta=delta,LRT=lr,TV_LRT=tvlr),file.path(out,'Incremental_models.rds'))
capture.output({print(check);print(perf);print(delta);print(lr);print(tvlr);print(hr);cat('\nConventional Cox discrimination is descriptive if PH fails. Time-varying LRT is a sensitivity test. Bootstrap correction is internal validation; no external validation. Corrected C-index point estimates have no CI in this script.\n')},file=file.path(out,'Reviewer_summary.txt'))
print(perf);print(delta);print(lr);print(tvlr);message('Outputs: ',normalizePath(out))
