#!/usr/bin/env Rscript
# Spatial-only reviewer-specific Figure 5 extension. Does not overwrite Figure 5A-D.
# No single-cell references, RCTD, spacexr or external gene databases.
# The original all-spot continuous model remains the primary analysis to avoid
# outcome-driven switching after earlier results; enriched spots are a planned sensitivity.
# Run from repository root. R >= 4.2; Seurat v4/v5.
# install.packages(c('Seurat','Matrix','RANN','dplyr','ggplot2','svglite','patchwork'))
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(RANN); library(dplyr)
  library(ggplot2); library(patchwork)
})
set.seed(123)
root <- './Rawdata/data/STDataofHCC'
out <- 'Spatial_Figure5_All_TME_Final_Figure'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
ids <- c('P1T','P3T','P5T','P7T','P8T','P9T','P10T','P11T')
paths <- file.path(root,paste0(ids,'_Spatial.rds'))
# Optional independent histology/deconvolution estimates, NOT module scores.
# CSV columns: sample_id, spot_id (original RDS barcode), malignant_fraction [0,1].
# If supplied, all analyzed spots must have a valid estimate; no silent fallback.
fraction_file <- ''
# Optional existing, independently validated malignant-fraction metadata column
# in each original spatial object. Set explicitly only after checking provenance.
# Leave empty for transcriptional proxy; do not use a module score here.
fraction_metadata_col <- ''
# Optional existing binary histology mask metadata column (0/1).
mask_metadata_col <- ''
if(nzchar(fraction_file)&&nzchar(fraction_metadata_col)) stop('Choose one fraction source')
# Optional histology-defined intratumoral mask: CSV sample_id, spot_id, in_tumor (0/1).
# Without mask, analysis is within HCC sections, not histologically confirmed tumor nests.
mask_file <- ''
if(nzchar(mask_file)&&nzchar(mask_metadata_col)) stop('Choose one mask source')
min_features <- 200L; min_focal <- 30L
min_match <- 0.90
if(any(!file.exists(paths))) stop('Missing RDS: ',paste(paths[!file.exists(paths)],collapse='; '))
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
# Original marker panels; use continuous mean log-normalized marker expression,
# not mutually exclusive dominant labels or compositional fractions.
# Pan-leukocyte primary endpoint is newly specified; PTPRC is the CD45 gene.
# Preserve distinct original Figure 5C and 5D marker definitions.
comp_order <- c('T_NK','Myeloid_DC','B_Plasma','Stromal')
state_order <- c('T_NK','CD8_T','CD4_T','Treg','Exhausted_T','Myeloid',
                 'Macrophage_Mono','Dendritic','B_Plasma','Fibroblast','Endothelial')
comp <- compartment_signature_sets[comp_order]
state <- state_signature_sets[state_order]
names(comp) <- paste0('C_',names(comp))
names(state) <- paste0('D_',names(state))
sigs <- c(list(Pan_immune=c('PTPRC','CORO1A','LAPTM5','CD53','LCP1'),
               Hepatocyte_Tumor=hepatocyte_tumor_signature,
               Tumor_marker=c('AFP','GPC3','EPCAM','KRT19','PROM1','SOX9')),
          comp,state)
endpoints <- setdiff(names(sigs),c('Hepatocyte_Tumor','Tumor_marker'))
read_external <- function(path,col) {
  if(!nzchar(path)) return(NULL)
  a <- read.csv(path,stringsAsFactors=FALSE,colClasses=c(sample_id='character',spot_id='character'))
  if(!all(c('sample_id','spot_id',col)%in%names(a))) stop('Missing columns: ',path)
  a$key <- paste(a$sample_id,a$spot_id,sep='::')
  if(anyDuplicated(a$key)||anyNA(a[[col]])||!is.numeric(a[[col]])||any(!is.finite(a[[col]]))) stop('Invalid external data: ',path)
  a
}
frac <- read_external(fraction_file,'malignant_fraction')
mask <- read_external(mask_file,'in_tumor')
if(!is.null(frac)&&any(frac$malignant_fraction<0|frac$malignant_fraction>1)) stop('Fractions must be in [0,1]')
if(!is.null(mask)&&any(!mask$in_tumor%in%c(0,1))) stop('Mask must be 0/1')
use_fraction <- !is.null(frac)||nzchar(fraction_metadata_col)
content_label <- if(!use_fraction) 'Tumor-marker proxy' else 'Estimated malignant fraction'
use_mask <- !is.null(mask)||nzchar(mask_metadata_col)
metadata_values <- function(obj, spots, column, binary=FALSE) {
  m <- obj[[]]
  if(!column %in% names(m)||anyDuplicated(rownames(m))) stop('Missing/ambiguous spatial metadata: ',column)
  v <- m[[column]][match(spots,rownames(m))]
  if(is.logical(v)) v <- as.integer(v)
  if(!is.numeric(v)||any(!is.finite(v))||any(v<0|v>1)|| (binary&&any(!v%in%c(0,1)))) stop('Invalid values in spatial metadata: ',column)
  v
}
# Coordinate matching: exact barcode first, then globally unique canonical barcode.
# Never match by row order; never use ambiguous stripped identifiers.
match_coords <- function(obj, spots, sid) {
  sources <- lapply(Images(obj),function(im) tryCatch(as.data.frame(GetTissueCoordinates(obj,image=im)),error=function(e) NULL))
  sources <- c(sources,list(as.data.frame(obj[[]])))
  canon <- function(x) sub('(-1|\\.1)$','',sub(paste0('^',sid,'_'),'',x))
  pairs <- list(c('imagecol','imagerow'),c('x','y'),c('X','Y'),c('pxl_col_in_fullres','pxl_row_in_fullres'),c('spatial_x','spatial_y'),c('coord_x','coord_y'),c('x_coord','y_coord'))
  candidates <- list()
  for(a in sources) {
    if(is.null(a)||!nrow(a)) next
    for(p in pairs) {
      if(!all(p%in%names(a))) next
      for(b in unique(c(intersect(c('cell','barcode','spot_id'),names(a)),'.rownames'))) {
        key <- if(b=='.rownames') rownames(a) else as.character(a[[b]])
        if(anyNA(key)||anyDuplicated(key)) next
        idx <- match(spots,key)
        s <- canon(spots); t <- canon(key)
        u <- is.na(idx)&!duplicated(s)&!duplicated(s,fromLast=TRUE)
        j <- match(s,t); good <- !is.na(j)&!duplicated(t)[j]&!duplicated(t,fromLast=TRUE)[j]
        good[is.na(good)] <- FALSE
        idx[u&good] <- j[u&good]
        idx[!is.na(idx)&(duplicated(idx)|duplicated(idx,fromLast=TRUE))] <- NA_integer_
        xy <- data.frame(x=as.numeric(as.character(a[[p[1]]][idx])),y=as.numeric(as.character(a[[p[2]]][idx])))
        valid <- is.finite(xy$x)&is.finite(xy$y)
        if(anyDuplicated(xy[valid,,drop=FALSE])) next
        candidates[[length(candidates)+1L]] <- list(xy=xy,n=sum(valid),source=paste(p,collapse=','))
      }
    }
  }
  if(!length(candidates)) stop('No unambiguous physical coordinates')
  best <- candidates[[which.max(vapply(candidates,function(a)a$n,numeric(1)))]]
  if(best$n/length(spots)<min_match) stop('Coordinate match below threshold: ',best$n,'/',length(spots))
  best
}
get_counts <- function(obj) {
  assay <- if('Spatial'%in%Assays(obj)) 'Spatial' else if('RNA'%in%Assays(obj)) 'RNA' else stop('No Spatial/RNA assay')
  a <- tryCatch(GetAssayData(obj,assay=assay,layer='counts'),error=function(e) NULL)
  if(is.null(a)) a <- GetAssayData(obj,assay=assay,slot='counts')
  if(!nrow(a)||!ncol(a)) stop('No raw counts; normalized data cannot replace counts')
  a <- as(a,'dgCMatrix')
  if(any(!is.finite(a@x)|a@x<0|abs(a@x-round(a@x))>1e-6)) stop('Counts not nonnegative integers')
  if(anyDuplicated(rownames(a))||anyDuplicated(colnames(a))) stop('Duplicate gene/spot IDs')
  a
}
# Harmonize feature availability BEFORE scoring, retaining all eight sections.
# An absent feature is not assumed to be a measured zero.
original_sigs <- sigs
metadata_inventory <- list()
feature_sets <- setNames(lapply(seq_along(ids), function(i) {
  message('Checking marker availability: ', ids[i])
  obj <- readRDS(paths[i])
  md <- obj[[]]
  metadata_inventory[[ids[i]]] <<- data.frame(sample_id=ids[i],column=names(md),class=vapply(md,function(x)paste(class(x),collapse=';'),character(1)),stringsAsFactors=FALSE)
  rownames(get_counts(obj))
}), ids)
common_features <- Reduce(intersect, feature_sets)
if(!'CCT3' %in% common_features) stop('CCT3 is absent from at least one section.')
common_sigs <- lapply(original_sigs, function(g) intersect(g, common_features))
min_markers <- vapply(original_sigs, function(g) max(2L, ceiling(length(g)/2)), numeric(1))
adequate <- lengths(common_sigs) >= min_markers
harmonization <- bind_rows(lapply(names(original_sigs), function(nm) {
  data.frame(signature=nm, n_expected=length(original_sigs[[nm]]),
    n_common=length(common_sigs[[nm]]), min_required=min_markers[[nm]],
    retained=adequate[[nm]],
    common_genes=paste(common_sigs[[nm]],collapse=';'),
    removed_genes=paste(setdiff(original_sigs[[nm]],common_sigs[[nm]]),collapse=';'))
}))
raw_coverage <- bind_rows(lapply(ids,function(sid) bind_rows(lapply(names(original_sigs),function(nm) {
  g <- intersect(original_sigs[[nm]],feature_sets[[sid]])
  data.frame(sample_id=sid,signature=nm,n_expected=length(original_sigs[[nm]]),
    n_present=length(g),genes=paste(g,collapse=';'),
    missing_genes=paste(setdiff(original_sigs[[nm]],g),collapse=';'))
}))))
print(harmonization)
essential <- c('Pan_immune','Hepatocyte_Tumor',if(!use_fraction) 'Tumor_marker')
if(any(!adequate[essential])) stop('Insufficient common markers for essential signatures: ',
  paste(essential[!adequate[essential]],collapse=', '),
  '. Check common marker coverage printed in the console.')
if(any(!adequate)) warning('Excluded insufficient common marker panels: ',paste(names(adequate)[!adequate],collapse=', '))
sigs <- common_sigs[adequate]
endpoints <- setdiff(names(sigs),c('Hepatocyte_Tumor','Tumor_marker'))
# Preserve original planned multiplicity family even if some endpoints are unavailable.
n_secondary_planned <- length(setdiff(names(original_sigs),c('Hepatocyte_Tumor','Tumor_marker','Pan_immune')))
message('Common features: ',length(common_features),'; retained signatures: ',length(sigs))
print(harmonization)
z <- function(x) {s <- sd(x); if(!is.finite(s)||s<1e-10) rep(NA_real_,length(x)) else (x-mean(x))/s}
qc <- list(); coverage <- list(); spots_list <- list()
for(i in seq_along(ids)) {
  sid <- ids[i]; message('Reading ',sid)
  result <- tryCatch({
    obj <- readRDS(paths[i]); a <- get_counts(obj)
    nraw <- ncol(a); keep <- Matrix::colSums(a>0)>=min_features & Matrix::colSums(a)>0
    a <- a[,keep,drop=FALSE]; if(ncol(a)<min_focal) stop('Too few QC spots')
    cc <- match_coords(obj,colnames(a),sid); xy <- cc$xy
    valid <- is.finite(xy$x)&is.finite(xy$y); nqc <- ncol(a)
    a <- a[,valid,drop=FALSE]; xy <- xy[valid,,drop=FALSE]
    key <- paste(sid,colnames(a),sep='::')
    if(use_mask) {
      m <- if(nzchar(mask_metadata_col)) metadata_values(obj,colnames(a),mask_metadata_col,TRUE) else mask$in_tumor[match(key,mask$key)]
      if(anyNA(m)) stop('Missing mask values')
      a <- a[,m==1,drop=FALSE]; xy <- xy[m==1,,drop=FALSE]; key <- key[m==1]
    }
    if(ncol(a)<min_focal) stop('Too few mapped/masked spots')
    if(!'CCT3'%in%rownames(a)) stop('CCT3 absent')
    depth <- Matrix::colSums(a)
    # Match original LogNormalize scale factor without rebuilding/merging objects.
    g <- intersect(unique(c('CCT3',unlist(sigs))),rownames(a))
    norm <- log1p(as.matrix(a[g,,drop=FALSE])/rep(depth,each=length(g))*10000)
    d <- data.frame(sample_id=sid,patient_id=sub('T$','',sid),spot_id=colnames(a),x=xy$x,y=xy$y,
                    CCT3=as.numeric(norm['CCT3',]),depth=log1p(depth),stringsAsFactors=FALSE)
    cov <- lapply(names(sigs),function(nm) {
      genes <- intersect(sigs[[nm]],g)
      if(!identical(genes,sigs[[nm]])) stop('Harmonized panel unexpectedly missing: ',nm)
      d[[nm]] <<- colMeans(norm[genes,,drop=FALSE])
      data.frame(sample_id=sid,signature=nm,n_expected=length(original_sigs[[nm]]),n_present=length(genes),genes=paste(genes,collapse=';'))
    })
    if(anyNA(d$Hepatocyte_Tumor)) stop('Insufficient hepatocyte/tumor signature coverage')
    if(!use_fraction) {
      d$content <- d$Tumor_marker
      if(any(!is.finite(d$content))) stop('Invalid tumor marker proxy')
    } else {
      d$content <- if(nzchar(fraction_metadata_col)) metadata_values(obj,colnames(a),fraction_metadata_col) else frac$malignant_fraction[match(key,frac$key)]
      if(anyNA(d$content)) stop('Missing malignant fractions')
    }
    list(data=d,coverage=bind_rows(cov),qc=data.frame(sample_id=sid,raw=nraw,QC=nqc,mapped=cc$n,analyzed=nrow(d),coordinate_source=cc$source,status='OK'))
  },error=function(e) list(qc=data.frame(sample_id=sid,status=conditionMessage(e))))
  qc[[sid]] <- result$qc
  if(!is.null(result$data)) {spots_list[[sid]] <- result$data; coverage[[sid]] <- result$coverage}
}
qc <- bind_rows(qc)
if(any(qc$status!='OK')) { print(qc); stop('One or more sections failed; resolve before running all eight sections.') }
# Enforce identical marker panels across sections, not changing gene sets per patient.
cv <- bind_rows(coverage)
if(any(vapply(split(cv$genes,cv$signature),function(x)length(unique(x))>1,logical(1)))) stop('Marker availability differs between sections. Harmonize to common gene panel before inference.')
# kNN with distance cap: first-ring k=4/6, expanded ring k=8.
# Distance cap limits long links; it cannot guarantee no crossing of histological gaps.
# Require at least 3 neighbors for each focal spot. Neighbor candidates include all
# QC-passing spots (including immune-rich spots), NOT only hepatocyte-enriched spots.
make_neighborhood <- function(d,k) {
  xy <- as.matrix(d[,c('x','y')]); n <- nrow(d)
  nn <- RANN::nn2(xy,k=min(n,k+1L))
  # Unique coordinates verified above: nearest self is first.
  stopifnot(all(nn$nn.idx[,1]==seq_len(n)))
  spacing <- median(nn$nn.dists[,2]); if(!is.finite(spacing)||spacing<=0) stop('Invalid spacing')
  cap <- spacing*if(k<=6) 1.25 else 2.1
  idx <- nn$nn.idx[,-1,drop=FALSE]; dist <- nn$nn.dists[,-1,drop=FALSE]
  idx[dist>cap] <- NA_integer_
  # Explicitly ignore only missing neighbor positions, not missing expression values.
  neigh <- function(v) {
    if(any(!is.finite(v))) return(rep(NA_real_,n))
    m <- matrix(v[idx],nrow=n); a <- rowMeans(m,na.rm=TRUE); a[!is.finite(a)] <- NA_real_; a
  }
  d$n_neighbors <- rowSums(!is.na(idx)); d$spacing <- spacing; d$cap <- cap
  for(nm in c(endpoints,'content','Hepatocyte_Tumor','depth')) d[[paste0('N_',nm)]] <- neigh(d[[nm]])
  d$sender <- d$Hepatocyte_Tumor>=quantile(d$Hepatocyte_Tumor,.60)
  d$block <- interaction(floor((d$x-min(d$x))/(8*spacing)),floor((d$y-min(d$y))/(8*spacing)),drop=TRUE)
  d
}
# Section coefficients only. No spot-level p-values. Across-patient inference uses
# equal-weight independent patient coefficients; local covariance is not explicitly
# modeled. Spatial block fixed effects are a sensitivity to broad spatial gradients.
fit_pair <- function(d,endpoint,pop,k,contrast='continuous') {
  sel <- d$n_neighbors>=3 & (pop=='All_spots' | d$sender)
  a <- d[sel,,drop=FALSE]
  y <- paste0('N_',endpoint)
  req <- c(y,'CCT3','content','N_content','depth','N_depth','Hepatocyte_Tumor','N_Hepatocyte_Tumor')
  a <- a[complete.cases(a[,req]),,drop=FALSE]
  # Quartiles are defined within each eligible focal population; ties never overlap.
  # This is a new exploratory contrast, not a replacement for the continuous primary test.
  if(contrast=='high_low' && nrow(a)) {
    q <- quantile(a$CCT3,c(.25,.75))
    if(q[1]<q[2]) {
      a <- a[a$CCT3<=q[1]|a$CCT3>=q[2],,drop=FALSE]
      a$High <- as.integer(a$CCT3>=q[2])
      if(sum(a$High==0)<10||sum(a$High==1)<10) a <- a[FALSE,,drop=FALSE]
    } else a <- a[FALSE,,drop=FALSE]
  }
  n <- nrow(a)
  ans <- data.frame(sample_id=d$sample_id[1],patient_id=d$patient_id[1],endpoint=endpoint,population=pop,k=k,
                    model=c('Unadjusted','Adjusted','Spatial_block_adjusted','Broad_hepatocyte_adjusted'),n_focal=n,beta=NA_real_,status='Not estimable')
  if(n<min_focal) return(ans)
  a$Y <- z(a[[y]]); a$X <- if(contrast=='high_low') a$High else z(a$CCT3)
  a$M <- z(a$content); a$NM <- z(a$N_content); a$D <- z(a$depth); a$ND <- z(a$N_depth)
  a$H <- z(a$Hepatocyte_Tumor); a$NH <- z(a$N_Hepatocyte_Tumor)
  forms <- list(Y~X,Y~X+M+NM+D+ND,Y~X+M+NM+D+ND+factor(block),Y~X+H+NH+D+ND)
  for(j in seq_along(forms)) {
    fit <- tryCatch(lm(forms[[j]],data=a,na.action=na.fail),error=function(e) NULL)
    if(!is.null(fit)&&fit$rank==length(coef(fit))&&df.residual(fit)>=10&&is.finite(coef(fit)['X'])) {
      ans$beta[j] <- unname(coef(fit)['X']); ans$status[j] <- 'OK'
    }
  }
  ans
}
# Primary: all focal spots, k=6, Pan_immune, adjusted. Enriched focal subset,
# subtype endpoints, unadjusted, alternate k and blocks are secondary/sensitivity.
all_fits <- list(); highlow_fits <- list(); neighborhoods <- list(); quartiles <- list()
for(sid in ids) for(k in c(4L,6L,8L)) {
  d <- make_neighborhood(spots_list[[sid]],k)
  if(k==6) {
    neighborhoods[[sid]] <- d
    # Descriptive high/low comparison: disjoint within-section quartiles, no p-values.
    a <- d[d$n_neighbors>=3 & is.finite(d$N_Pan_immune),,drop=FALSE]
    q <- if(nrow(a)) quantile(a$CCT3,c(.25,.75)) else c(NA_real_,NA_real_); if(length(q)==2&&all(is.finite(q))&&q[1]<q[2]) {
      a$group <- ifelse(a$CCT3<=q[1],'Low',ifelse(a$CCT3>=q[2],'High','Middle'))
      quartiles[[sid]] <- a %>% filter(group!='Middle') %>% group_by(sample_id,patient_id,group) %>% summarise(n=n(),mean_neighbor_immune=mean(N_Pan_immune),.groups='drop')
    }
  }
  for(pop in c('All_spots','Hepatocyte_tumor_enriched')) for(e in endpoints) {
    all_fits[[length(all_fits)+1L]] <- fit_pair(d,e,pop,k)
    if(k==6) highlow_fits[[length(highlow_fits)+1L]] <- fit_pair(d,e,pop,k,'high_low')
  }
}
fits <- bind_rows(all_fits)
# Compare unadjusted vs adjusted on the same eligible sections/patients.
# A missing adjusted coefficient excludes that section from both comparisons.
paired <- fits %>% group_by(sample_id,endpoint,population,k) %>% mutate(pair_ok=all(is.finite(beta[model%in%c('Unadjusted','Adjusted')]))) %>% ungroup()
paired <- paired %>% filter(is.finite(beta),!model%in%c('Unadjusted','Adjusted')|pair_ok)
pat <- paired %>% group_by(patient_id,endpoint,population,k,model) %>% summarise(beta=mean(beta),n_sections=n(),.groups='drop')
summary_fun <- function(x) {
  n <- length(x); m <- if(n) mean(x) else NA_real_; se <- if(n>1) sd(x)/sqrt(n) else NA_real_
  crit <- if(n>1) qt(.975,n-1) else NA_real_
  p <- if(n>=4&&is.finite(se)&&se>0) 2*pt(-abs(m/se),n-1) else NA_real_
  # Exact sign test as distribution-light direction check (zero slopes omitted).
  nz <- x[x!=0]; signp <- if(length(nz)) binom.test(sum(nz<0),length(nz),p=.5)$p.value else NA_real_
  data.frame(n_patients=n,mean_beta=m,lower=m-crit*se,upper=m+crit*se,p_value=p,sign_p=signp,n_negative=sum(x<0))
}
if(!nrow(pat)) stop('No estimable models; check section effects in memory')
res <- pat %>% group_by(endpoint,population,k,model) %>% group_modify(~summary_fun(.x$beta)) %>% ungroup()
# BH across secondary endpoints within each model/population/k analysis family.
res <- res %>% group_by(population,k,model) %>% mutate(FDR_secondary=ifelse(endpoint=='Pan_immune',NA_real_,p.adjust(ifelse(endpoint=='Pan_immune',NA_real_,p_value),method='BH',n=n_secondary_planned))) %>% ungroup()
# The primary endpoint is a single previously designated test; all other contrasts exploratory.
res <- res %>% mutate(primary=endpoint=='Pan_immune'&population=='All_spots'&k==6&model=='Adjusted',content_adjustment=content_label)
primary <- res %>% filter(primary)
if(nrow(primary)!=1||primary$n_patients<4) stop('Primary endpoint not estimable in >=4 patients; check QC and model results in memory.')
loo <- pat %>% filter(endpoint=='Pan_immune',population=='All_spots',k==6,model=='Adjusted')
loo_out <- bind_rows(lapply(loo$patient_id,function(p) cbind(omitted=p,summary_fun(loo$beta[loo$patient_id!=p]))))
# Additional direct high-versus-low contrast (exploratory; no spot-level p-values).
# Coefficient = high minus low in outcome SD units, not a continuous standardized slope.
hl <- bind_rows(highlow_fits)
hlpat <- hl %>% group_by(sample_id,endpoint,population,k) %>%
  mutate(pair_ok=all(is.finite(beta[model%in%c('Unadjusted','Adjusted')]))) %>% ungroup() %>%
  filter(is.finite(beta),model%in%c('Unadjusted','Adjusted'),pair_ok) %>%
  group_by(patient_id,endpoint,population,k,model) %>% summarise(beta=mean(beta),.groups='drop')
if(nrow(hlpat)) {
  hlres <- hlpat %>% group_by(endpoint,population,k,model) %>% group_modify(~summary_fun(.x$beta)) %>% ungroup() %>%
    group_by(population,model) %>% mutate(FDR_exploratory=p.adjust(p_value,method='BH',n=n_secondary_planned+1L)) %>% ungroup()
} else hlres <- data.frame(endpoint=character(),population=character(),k=integer(),model=character(),n_patients=integer(),mean_beta=numeric(),lower=numeric(),upper=numeric(),p_value=numeric(),sign_p=numeric(),n_negative=integer(),FDR_exploratory=numeric())
hlres$content_adjustment <- rep(content_label,nrow(hlres))
# Single supplementary figure, no p-value labels or significance stars.
# Retain effect sizes, uncertainty and both adjustment models for transparency.
# Final display: continuous and high-low estimates, matching Figure 5C/D rows.
# Retain the pan-immune primary endpoint as its own panel, and retain all
# original cellular populations regardless of direction or significance.
# Both models must use the same patients (enforced upstream).
models <- c('Unadjusted','Adjusted')
make_panel <- function(x, keys, labs_y, title, xlab, pop='All_spots', show_n=TRUE) {
  a <- x[x$k==6 & x$population==pop & x$model %in% models & x$endpoint %in% keys,,drop=FALSE]
  if(anyDuplicated(a[,c('endpoint','model')])) stop('Duplicate summary rows')
  # Explicit placeholders make unavailable estimates visible, not silently omitted.
  grid <- expand.grid(endpoint=keys,model=models,stringsAsFactors=FALSE)
  a <- merge(grid,a,by=c('endpoint','model'),all.x=TRUE,sort=FALSE)
  a$available <- is.finite(a$mean_beta)&is.finite(a$lower)&is.finite(a$upper)
  a$endpoint <- factor(a$endpoint,levels=rev(keys))
  a$model <- factor(a$model,levels=models)
  # Fixed numeric offsets keep the two model rows distinct even if missing.
  a$y <- as.integer(a$endpoint)+ifelse(a$model=='Adjusted',-.13,.13)
  ok <- a[a$available,,drop=FALSE]; miss <- a[!a$available,,drop=FALSE]
  lim <- range(c(0,ok$lower,ok$upper),finite=TRUE)
  pad <- max(.05*diff(lim),.03)
  p <- ggplot(a,aes(x=mean_beta,y=y,colour=model,shape=model))+
    geom_vline(xintercept=0,linetype=2,colour='grey55',linewidth=.4)+
    geom_segment(data=ok,aes(x=lower,xend=upper,yend=y),linewidth=.45)+
    geom_point(data=ok,size=2)+
    geom_text(data=miss,aes(x=0,label='NE'),size=2.7,show.legend=FALSE)+
    scale_y_continuous(breaks=seq_along(keys),labels=rev(labs_y),limits=c(.5,length(keys)+.5))+
    scale_colour_manual(values=c(Unadjusted='#777777',Adjusted='#B40426'),drop=FALSE)+
    scale_shape_manual(values=c(Unadjusted=16,Adjusted=17),drop=FALSE)+
    labs(title=title,x=xlab,y=NULL,colour=NULL,shape=NULL)+
    theme_classic(base_size=11)+theme(plot.title=element_text(face='bold',size=11),
      axis.text.y=element_text(size=9),legend.position='bottom',plot.margin=margin(7,8,7,8))
  if(show_n && nrow(ok)) {
    nr <- range(ok$n_patients)
    p <- p+labs(subtitle=paste0('Patients per estimable effect: ',if(nr[1]==nr[2]) nr[1] else paste(nr,collapse='–')))
  }
  p
}
# All displayed populations in the final manuscript Figure 5C and 5D.
# Distinct C/D definitions for T_NK and B_Plasma must not be collapsed.
# Pan_immune is an additional endpoint retained from the earlier analysis.
keys <- c('Pan_immune', paste0('C_',comp_order), paste0('D_',state_order))
labels <- c('Pan-immune (additional)',
  'T/NK (compartment)', 'Myeloid/DC', 'B/plasma (compartment)', 'Stromal',
  'T/NK (state)', 'CD8 T', 'CD4 T', 'Treg',
  'Exhausted T', 'Myeloid', 'Macrophage/monocyte',
  'Dendritic', 'B/plasma (state)', 'Fibroblast', 'Endothelial')
stopifnot(length(keys)==16L,length(keys)==length(labels),
          all(keys %in% names(original_sigs)))
x_cont <- 'Standardized coefficient (95% CI)'
x_hl <- 'High minus low (outcome SD; 95% CI)'
common_limit <- function(x) {
  a <- x[x$k==6 & x$endpoint %in% keys & x$model %in% models,,drop=FALSE]
  lim <- range(c(0,a$lower,a$upper),finite=TRUE); pad <- max(.05*diff(lim),.03)
  lim+c(-pad,pad)
}
cl <- common_limit(res); hl_lim <- common_limit(hlres)
# Main figure uses all focal spots; sensitivity figure uses enriched focal spots.
# Both figures retain identical population order and scales within each contrast.
make_figure <- function(pop, title, stem) {
  pA <- make_panel(res,keys,labels,'Continuous CCT3',x_cont,pop=pop)+coord_cartesian(xlim=cl)
  pB <- make_panel(hlres,keys,labels,'CCT3-high versus low',x_hl,pop=pop)+coord_cartesian(xlim=hl_lim)
  # Separate pan-immune, compartment and state groups without changing values.
  pA <- pA+geom_hline(yintercept=c(11.5,15.5),colour='grey85',linewidth=.35)
  pB <- pB+geom_hline(yintercept=c(11.5,15.5),colour='grey85',linewidth=.35)
  fig <- (pA|pB)+plot_layout(guides='collect')+
    plot_annotation(tag_levels='A',title=title,
      subtitle=paste('Six nearest neighbors (up to six; minimum three);',content_label),
      caption=paste('Equal-weight patient means and patient-level 95% confidence intervals; NE = not estimable.',
        'Marker scores are not measured cell fractions. Negative effects indicate lower neighboring enrichment.',
        'All 15 original TME signatures and additional pan-immune endpoint shown; exploratory analysis.',sep='\n'),
      theme=theme(plot.title=element_text(face='bold',size=15),plot.caption=element_text(hjust=0,size=9)))
  fig <- fig & theme(legend.position='bottom')
  ggsave(file.path(out,paste0(stem,'.svg')),fig,device=svglite::svglite,width=13,height=9,units='in',bg='white')
  ggsave(file.path(out,paste0(stem,'.pdf')),fig,device=grDevices::pdf,width=13,height=9,units='in',bg='white')
}
make_figure('All_spots','Exploratory CCT3 neighborhood associations in HCC',
            'Supplementary_Figure_F5_All_TME_Neighborhood')
print(primary)
message('Completed: ',normalizePath(out))
