# Figure 5A: common-scale spatial CCT3 maps and descriptive Moran's I
# Run from repository root. Only Figure_5A.svg is written.
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
  library(svglite)
  library(RANN)
})
set.seed(123)
ids <- c('P1N','P2N','P5N','P10T','P11T','P1T','P3T','P5T','P7T','P8T','P9T')
samples <- data.frame(sample_id=ids, patient_id=sub('[NT]$', '', ids),
                      Tissue=ifelse(grepl('N$',ids),'Adjacent','Tumor'),
                      path=file.path('Rawdata/data/STDataofHCC',paste0(ids,'_Spatial.rds')))
plot_ids <- c('P5N','P9T','P10T','P11T') # original Figure 5A; use ids for all 11
min_features <- 200L
scale_factor <- 10000
k_neighbors <- 6L
prefer_histology <- TRUE
# Optional verified image selection, e.g. c(P1T="actual_image_name").
image_override <- setNames(character(), character())
if (any(!file.exists(samples$path))) stop('Missing RDS files: ',paste(samples$path[!file.exists(samples$path)],collapse=', '))

get_counts <- function(obj, assay) {
  m <- if (packageVersion('SeuratObject') >= '5.0.0') {
    SeuratObject::GetAssayData(obj, assay=assay, layer='counts')
  } else {
    SeuratObject::GetAssayData(obj, assay=assay, slot='counts')
  }
  if (!nrow(m) || !ncol(m) || any(!is.finite(m)) || any(m < 0)) stop('Invalid raw counts')
  m
}

# Coordinate IDs must match barcodes, never row order.
get_coords <- function(obj, image_id, barcodes, allow_metadata=TRUE) {
  candidates <- list()
  if (!is.null(image_id)) {
    candidates <- list(
      tryCatch(as.data.frame(GetTissueCoordinates(obj, image=image_id)),error=function(e) NULL),
      tryCatch(as.data.frame(obj@images[[image_id]]@coordinates),error=function(e) NULL)
    )
  }
  if (allow_metadata) candidates <- c(candidates,list(obj@meta.data))
  pairs <- list(c('imagecol','imagerow'),c('x','y'),c('X','Y'),
                c('pxl_col_in_fullres','pxl_row_in_fullres'),c('col','row'),
                c('array_col','array_row'),c('spatial_x','spatial_y'),c('coord_x','coord_y'))
  for (cd in candidates) {
    if (is.null(cd) || !nrow(cd)) next
    keys <- if ('cell' %in% names(cd)) as.character(cd$cell) else if ('spot_id' %in% names(cd)) as.character(cd$spot_id) else rownames(cd)
    if (is.null(keys) || anyDuplicated(keys)) next
    idx <- match(barcodes,keys)
    if (anyNA(idx)) {
      canon <- function(x) sub('(-1|\\.1)$','',x)
      if (!anyDuplicated(canon(keys)) && !anyDuplicated(canon(barcodes))) idx <- match(canon(barcodes),canon(keys))
    }
    if (anyNA(idx)) next
    for (xy in pairs) {
      if (!all(xy %in% names(cd))) next
      x <- as.numeric(as.character(cd[[xy[1]]][idx])); y <- as.numeric(as.character(cd[[xy[2]]][idx]))
      if (all(is.finite(x)) && all(is.finite(y)) && !anyDuplicated(data.frame(x,y))) return(data.frame(spot_id=barcodes,x=x,y=y))
    }
  }
  stop('No unambiguous complete coordinate match for QC-passing spots')
}

# Directed, row-standardized k-nearest-neighbor graph, within each section.
# Moran I is descriptive; no spot-level p-values are used as biological inference.
moran_I <- function(x, xy, k=6L) {
  n <- length(x)
  if (n < 3L || var(x)==0) return(NA_real_)
  k <- min(k,n-1L)
  nn <- RANN::nn2(as.matrix(xy),k=k+1L)$nn.idx
  nbr <- t(vapply(seq_len(n),function(i) head(nn[i,nn[i,]!=i],k),integer(k)))
  z <- x-mean(x)
  # S0 = n for row-standardized weights, so n/S0 = 1.
  sum(z*rowMeans(matrix(z[nbr],nrow=n,ncol=k)))/sum(z^2)
}

records <- setNames(vector('list',length(ids)),ids)
for (i in seq_len(nrow(samples))) {
  sid <- samples$sample_id[i]
  message('Processing ',sid)
  obj <- readRDS(samples$path[i])
  assay <- if ('Spatial' %in% Assays(obj)) 'Spatial' else DefaultAssay(obj)
  m <- get_counts(obj,assay)
  if (!'CCT3' %in% rownames(m)) stop('CCT3 missing in ',sid)
  totals <- Matrix::colSums(m)
  keep <- Matrix::colSums(m > 0) >= min_features & totals > 0
  if (!any(keep)) stop('No eligible spots in ',sid)
  bc <- colnames(m)[keep]
  # Exactly the per-spot Seurat LogNormalize formula, without using stored data.
  expr <- log1p(scale_factor*as.numeric(m['CCT3',bc])/as.numeric(totals[keep]))
  im <- Images(obj)
  image_id <- NULL
  coords <- NULL
  coord_status <- "unresolved"
  if (length(im)) {
    message(sid, ": image slots = ", paste(im, collapse=", "))
    candidates <- setNames(lapply(im, function(nm) {
      tryCatch(get_coords(obj,nm,bc,allow_metadata=FALSE),
               error=function(e) NULL)
    }), im)
    complete <- names(candidates)[!vapply(candidates,is.null,logical(1))]
    message(sid, ": images with complete QC barcode match = ",
            if (length(complete)) paste(complete,collapse=", ") else "none")
    if (sid %in% names(image_override)) {
      chosen <- unname(image_override[sid])
      if (!chosen %in% complete) stop(sid, ": override lacks complete barcode coverage: ",chosen)
      image_id <- chosen
    } else if (length(complete)==1L) {
      image_id <- complete[1]
    } else if (length(complete)>1L) {
      # Accept duplicate coordinate representations only when coordinates agree.
      ref <- candidates[[complete[1]]][,c("x","y")]
      same <- vapply(complete,function(nm) {
        isTRUE(all.equal(ref,candidates[[nm]][,c("x","y")],check.attributes=FALSE))
      },logical(1))
      if (all(same)) {
        image_id <- complete[1]
        message(sid, ": identical coordinate representations; using ",image_id)
      }
    }
    if (!is.null(image_id)) {
      coords <- candidates[[image_id]]
      coord_status <- paste0("image:",image_id)
    }
  }
  # Metadata fallback only when there is no ambiguity across image slots.
  if (is.null(coords) && length(im)<=1L) {
    coords <- tryCatch(get_coords(obj,NULL,bc),error=function(e) NULL)
    if (!is.null(coords)) coord_status <- "metadata"
  }
  if (is.null(coords)) {
    warning(sid, ": no uniquely resolved complete coordinate system; ",
            "retaining expression and QC counts; Moran I unavailable. ",
            "Inspect image slots and set image_override if appropriate.")
    if (sid %in% plot_ids) stop(sid, ": coordinates required for Figure 5A; verify image_override.")
    coords <- data.frame(spot_id=bc,x=NA_real_,y=NA_real_)
  }
  df <- coords
  df$CCT3 <- expr
  df$sample_id <- sid
  df$patient_id <- samples$patient_id[i]
  df$Tissue <- samples$Tissue[i]
  mi <- if (all(is.finite(df$x)) && all(is.finite(df$y))) {
    moran_I(expr,df[,c('x','y')],k_neighbors)
  } else NA_real_
  records[[sid]] <- list(df=df,n_raw=ncol(m),image_id=image_id,
                         coord_status=coord_status,moran=mi)
  # Retain only the four original objects for optional H&E rendering.
  if (sid %in% plot_ids && prefer_histology) records[[sid]]$obj <- obj
}
all_spots <- do.call(rbind,lapply(records,`[[`,'df'))
upper <- max(all_spots$CCT3)
if (!is.finite(upper) || upper <= 0) stop('No positive CCT3 expression')
limits <- c(0,upper)
breaks <- pretty(limits,n=4)
breaks <- breaks[breaks>=0 & breaks<=upper]
# A fixed sequential low-to-high scale; no clipping or section-wise rescaling.
palette <- c('#313695','#4575B4','#74ADD1','#ABD9E9','#E0F3F8','#FFFFBF','#FDAE61','#F46D43','#D73027','#A50026')
legend_title <- 'CCT3 log-normalized expression'
shared_scale <- function(aesthetic) {
  fun <- if (aesthetic=='fill') scale_fill_gradientn else scale_color_gradientn
  fun(colours=palette,limits=limits,breaks=breaks,na.value='transparent',
      name=legend_title,guide=guide_colorbar(direction='horizontal',barwidth=grid::unit(55,'mm'),barheight=grid::unit(3,'mm')))
}
make_he <- function(sid) {
  rec <- records[[sid]]
  if (is.null(rec$image_id) || is.null(rec$obj)) stop('No image')
  obj <- subset(rec$obj,cells=rec$df$spot_id)
  values <- setNames(rec$df$CCT3,rec$df$spot_id)
  obj$CCT3_common_normalized <- unname(values[colnames(obj)])
  if (anyNA(obj$CCT3_common_normalized)) stop('Expression match failed')
  SpatialFeaturePlot(obj,features='CCT3_common_normalized',images=rec$image_id,
                     alpha=c(1,1),image.alpha=0.45,pt.size.factor=1.6,
                     crop=TRUE,combine=FALSE)[[1]] +
    shared_scale('fill') + ggtitle(paste(sid,rec$df$Tissue[1])) +
    theme(plot.title=element_text(hjust=.5,size=11,face='bold'),legend.position='bottom')
}
make_coords <- function(sid) {
  df <- records[[sid]]$df
  ggplot(df,aes(x,y,colour=CCT3)) + geom_point(size=.65,alpha=1) +
    scale_y_reverse() + coord_fixed() + shared_scale('colour') +
    ggtitle(paste(sid,df$Tissue[1])) + theme_void(base_size=11) +
    theme(plot.title=element_text(hjust=.5,face='bold'),legend.position='bottom')
}
plots <- NULL
if (prefer_histology) {
  plots <- tryCatch(lapply(plot_ids, function(sid) {
    p <- make_he(sid); ggplot_build(p); p
  }),error=function(e) {message('H&E overlay unavailable: ',conditionMessage(e)); NULL})
}
mode <- if (is.null(plots)) 'Coordinate maps without H&E' else 'H&E overlays'
if (is.null(plots)) plots <- lapply(plot_ids,make_coords)
fig <- wrap_plots(plots,ncol=4,guides='collect') & theme(legend.position='bottom')
ggsave('Figure_5A.svg',fig,width=12,height=3.4*ceiling(length(plot_ids)/4),device=svglite::svglite,bg='white')
summary_table <- do.call(rbind,lapply(ids,function(sid) {
  r <- records[[sid]]; d <- r$df
  data.frame(sample_id=sid,patient_id=d$patient_id[1],Tissue=d$Tissue[1],
             raw_spots=r$n_raw,QC_spots=nrow(d),mean_CCT3=mean(d$CCT3),
             max_CCT3=max(d$CCT3),Moran_I=r$moran,
             coordinate_status=r$coord_status,shown_in_5A=sid %in% plot_ids)
}))
print(summary_table,row.names=FALSE)
cat("Moran I available for ",sum(is.finite(summary_table$Moran_I)),
    " of ",nrow(summary_table)," input objects.\n",sep="")
if (any(!is.finite(summary_table$Moran_I))) {
  cat("Moran I unavailable: ",paste(summary_table$sample_id[!is.finite(summary_table$Moran_I)],collapse=", "),"\n",sep="")
}
for (g in c('Adjacent','Tumor')) {
  d <- summary_table[summary_table$Tissue==g,]
  cat(g,': patients=',length(unique(d$patient_id)),', sections=',nrow(d),', QC spots=',sum(d$QC_spots),'\n',sep='')
}
cat('Full cohort: ',length(unique(summary_table$patient_id)),' patients; ',nrow(summary_table),' sections; ',sum(summary_table$QC_spots),' QC spots\n',sep='')
cat('Figure 5A: ',length(unique(all_spots$patient_id[all_spots$sample_id %in% plot_ids])),' patients; ',length(plot_ids),' sections; ',sum(summary_table$QC_spots[summary_table$shown_in_5A]),' spots\n',sep='')
cat('Shared scale: ',paste(limits,collapse=' to '),'\nRendering: ',mode,'\n',sep='')
print(sessionInfo())
