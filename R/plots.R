plotDispEsts.DESeqDataSet <- function( object, ymin, CV=FALSE,
  genecol = "black", fitcol = "red", finalcol = "dodgerblue",
  legend=TRUE, xlab, ylab, log = "xy", cex = 0.45, ... )
{
  if (missing(xlab)) xlab <- "mean of normalized counts"
  if (missing(ylab)) {
    if (CV) {
      ylab <- "coefficient of variation"
    } else {
      ylab <- "dispersion"
    }
  }
  
  px = mcols(object)$baseMean
  sel = (px>0)
  px = px[sel]

  # transformation of dispersion into CV or not
  f <- if (CV) sqrt else I
  
  py = f(mcols(object)$dispGeneEst[sel])
  if(missing(ymin))
      ymin = 10^floor(log10(min(py[py>0], na.rm=TRUE))-0.1)

  plot(px, pmax(py, ymin), xlab=xlab, ylab=ylab,
    log=log, pch=ifelse(py<ymin, 6, 20), col=genecol, cex=cex, ... )

  # use a circle over outliers
  pchOutlier <- ifelse(mcols(object)$dispOutlier[sel],1,16)
  cexOutlier <- ifelse(mcols(object)$dispOutlier[sel],2*cex,cex)
  lwdOutlier <- ifelse(mcols(object)$dispOutlier[sel],2,1)
  if (!is.null(dispersions(object))) {
    points(px, f(dispersions(object)[sel]), col=finalcol, cex=cexOutlier,
           pch=pchOutlier, lwd=lwdOutlier)
  }

  if (!is.null(mcols(object)$dispFit)) {
    points(px, f(mcols(object)$dispFit[sel]), col=fitcol, cex=cex, pch=16)
  }
  
  if (legend) {
    legend("bottomright",c("gene-est","fitted","final"),pch=16,
           col=c(genecol,fitcol,finalcol),bg="white")
  }
}

#' Plot dispersion estimates
#'
#' A simple helper function that plots the per-gene dispersion
#' estimates together with the fitted mean-dispersion relationship.
#'
#' @docType methods
#' @name plotDispEsts
#' @rdname plotDispEsts
#' @aliases plotDispEsts plotDispEsts,DESeqDataSet-method
#' 
#' @param object a DESeqDataSet, with dispersions estimated
#' @param ymin the lower bound for points on the plot, points beyond this
#'    are drawn as triangles at ymin
#' @param CV logical, whether to plot the asymptotic or biological
#' coefficient of variation (the square root of dispersion) on the y-axis.
#' As the mean grows to infinity, the square root of dispersion gives
#' the coefficient of variation for the counts. Default is \code{FALSE},
#' plotting dispersion.
#' @param genecol the color for gene-wise dispersion estimates
#' @param fitcol the color of the fitted estimates
#' @param finalcol the color of the final estimates used for testing
#' @param legend logical, whether to draw a legend
#' @param xlab xlab
#' @param ylab ylab
#' @param log log
#' @param cex cex
#' @param ... further arguments to \code{plot}
#'
#' @author Simon Anders
#'
#' @examples
#' 
#' dds <- makeExampleDESeqDataSet()
#' dds <- estimateSizeFactors(dds)
#' dds <- estimateDispersions(dds)
#' plotDispEsts(dds)
#'
#' @export
setMethod("plotDispEsts", signature(object="DESeqDataSet"), plotDispEsts.DESeqDataSet)

# Jan 2023 -- single function copied from `geneplotter` to reduce dependency count
# colors were changed for ease of viewing from red to blue
plotMA.dataframe <- function( object, ylim = NULL,
  colNonSig = "gray60", colSig = "blue", colLine = "grey40",
  log = "x", cex=0.45,
  xlab="mean of normalized counts", ylab="log fold change",
  ... ) {
  if ( !( ncol(object) == 3 & inherits( object[[1]], "numeric" ) & inherits( object[[2]], "numeric" )
    & inherits( object[[3]], "logical" ) ) ) {
    stop( "When called with a data.frame, plotMA expects the data frame
  to have 3 columns, two numeric ones for mean and log fold change,
  and a logical one for significance.")
  }
  colnames(object) <- c( "mean", "lfc", "sig" )
  object <- subset( object, mean != 0 )
  py <- object$lfc
  if ( is.null(ylim) )
    ylim <- c(-1,1) * quantile(abs(py[is.finite(py)]), probs=0.99) * 1.1
  plot(object$mean, pmax(ylim[1], pmin(ylim[2], py)),
       log=log, pch=ifelse(py<ylim[1], 6, ifelse(py>ylim[2], 2, 16)),
       cex=cex, col=ifelse( object$sig, colSig, colNonSig ), xlab=xlab, ylab=ylab, ylim=ylim, ...)
  abline( h=0, lwd=4, col=colLine )
}

plotMA.DESeqDataSet <- function(object, alpha=.1, main="",
                                xlab="mean of normalized counts", ylim,
                                colNonSig="gray60", colSig="blue", colLine="grey40",
                                returnData=FALSE,
                                MLE=FALSE, ...) {
    res <- results(object, ...)
    plotMA.DESeqResults(res, alpha=alpha, main=main, xlab=xlab, ylim=ylim, MLE=MLE)
}

plotMA.DESeqResults <- function(object, alpha, main="",
                                xlab="mean of normalized counts", ylim,
                                colNonSig="gray60", colSig="blue", colLine="grey40",
                                returnData=FALSE,
                                MLE=FALSE, ...) {

  sval <- "svalue" %in% names(object)

  if (sval) {
    test.col <- "svalue"
  } else {
    test.col <- "padj"
  }

  if (MLE) {
    if (is.null(object$lfcMLE)) {
      stop("lfcMLE column is not present: you should first run results() with addMLE=TRUE")
    }
    lfc.col <- "lfcMLE"
  } else {
    lfc.col <- "log2FoldChange"
  }
  
  if (missing(alpha)) {
    if (sval) {
      alpha <- 0.005
      message("thresholding s-values on alpha=0.005 to color points")
    } else {
      if (is.null(metadata(object)$alpha)) {
        alpha <- 0.1
      } else {
        alpha <- metadata(object)$alpha
      }
    }
  }

  isDE <- ifelse(is.na(object[[test.col]]), FALSE, object[[test.col]] < alpha)
  df <- data.frame(mean = object[["baseMean"]],
                   lfc = object[[lfc.col]],
                   isDE = isDE)

  if (returnData) {
    return(df)
  }

  if (missing(ylim)) {
    ylim <- NULL
  }

  plotMA.dataframe(
    df, ylim=ylim,
    colNonSig=colNonSig, colSig=colSig, colLine=colLine,
    xlab=xlab, main=main, ...)
}

#' MA-plot from base means and log fold changes
#'
#' A simple helper function that makes a so-called "MA-plot", i.e. a
#' scatter plot of log2 fold changes (on the y-axis) versus the mean of
#' normalized counts (on the x-axis).
#'
#' This function is essentially two lines of code: building a
#' \code{data.frame} and passing this to the \code{plotMA} method
#' for \code{data.frame}, now copied from the geneplotter package.
#' The code was modified in version 1.28 to change from red to blue points
#' for better visibility for users with color-blindness. The original plots
#' can still be made via the use of \code{returnData=TRUE} and passing the
#' resulting data.frame directly to \code{geneplotter::plotMA}.
#' The code of this function can be seen with:
#' \code{getMethod("plotMA","DESeqDataSet")}
#' If the \code{object} contains a column \code{svalue} then these
#' will be used for coloring the points (with a default \code{alpha=0.005}).
#'
#' @docType methods
#' @name plotMA
#' @rdname plotMA
#' @aliases plotMA plotMA,DESeqDataSet-method plotMA,DESeqResults-method
#' 
#' @param object a \code{DESeqResults} object produced by \code{\link{results}};
#' or a \code{DESeqDataSet} processed by \code{\link{DESeq}}, or the
#' individual functions \code{\link{nbinomWaldTest}} or \code{\link{nbinomLRT}}
#' @param alpha the significance level for thresholding adjusted p-values
#' @param main optional title for the plot
#' @param xlab optional defaults to "mean of normalized counts"
#' @param ylim optional y limits
#' @param colNonSig color to use for non-significant data points
#' @param colSig color to use for significant data points
#' @param colLine color to use for the horizontal (y=0) line
#' @param returnData logical, whether to return the data.frame used for plotting
#' @param MLE if \code{betaPrior=TRUE} was used,
#' whether to plot the MLE (unshrunken estimates), defaults to FALSE.
#' Requires that \code{\link{results}} was run with \code{addMLE=TRUE}.
#' Note that the MLE will be plotted regardless of this argument,
#' if DESeq() was run with \code{betaPrior=FALSE}. See \code{\link{lfcShrink}}
#' for examples on how to plot shrunken log2 fold changes.
#' @param ... further arguments passed to \code{plotMA} if object
#' is \code{DESeqResults} or to \code{\link{results}} if object is
#' \code{DESeqDataSet}
#'
#' @author Michael Love
#'
#' @examples
#'
#' dds <- makeExampleDESeqDataSet()
#' dds <- DESeq(dds)
#' plotMA(dds)
#' res <- results(dds)
#' plotMA(res)
#'
#' @importFrom graphics abline
#'
#' @export
setMethod("plotMA", signature(object="DESeqDataSet"), plotMA.DESeqDataSet)

#' @name plotMA
#' @rdname plotMA
#' @export
setMethod("plotMA", signature(object="DESeqResults"), plotMA.DESeqResults)

plotPCA.DESeqTransform = function(object, intgroup="condition",
                                  ntop=500, returnData=FALSE, pcsToUse=1:2)
{
  message(paste0("using ntop=",ntop," top features by variance"))
  
  # calculate the variance for each gene
  rv <- rowVars(assay(object))

  # select the ntop genes by variance
  select <- order(rv, decreasing=TRUE)[seq_len(min(ntop, length(rv)))]

  # perform a PCA on the data in assay(x) for the selected genes
  pca <- prcomp(t(assay(object)[select,]))

  # the contribution to the total variance for each component
  percentVar <- pca$sdev^2 / sum( pca$sdev^2 )

  if (!all(intgroup %in% names(colData(object)))) {
    stop("the argument 'intgroup' should specify columns of colData(dds)")
  }

  # add the intgroup factors together to create a new grouping factor
  group <- if (length(intgroup) > 1) {
    intgroup.df <- as.data.frame(colData(object)[, intgroup, drop=FALSE])
    factor(apply( intgroup.df, 1, paste, collapse=":"))
  } else {
    colData(object)[[intgroup]]
  }

  # assembly the data for the plot
  pcs <- paste0("PC", pcsToUse)
  d <- data.frame(V1=pca$x[,pcsToUse[1]],
                  V2=pca$x[,pcsToUse[2]],
                  group=group, name=colnames(object), colData(object))
  colnames(d)[1:2] <- pcs
  
  if (returnData) {
    attr(d, "percentVar") <- percentVar[pcsToUse]
    return(d)
  }

  ggplot2::ggplot(
    data=d,
    ggplot2::aes(
      x = .data[[ pcs[1] ]],
      y = .data[[ pcs[2] ]],
      color=group)
  ) +
    ggplot2::geom_point(size=3) + 
    ggplot2::xlab(paste0(pcs[1],": ",round(percentVar[pcsToUse[1]] * 100),"% variance")) +
      ggplot2::ylab(paste0(pcs[2],": ",round(percentVar[pcsToUse[2]] * 100),"% variance")) +
        ggplot2::coord_fixed()
}

#' Sample PCA plot for transformed data
#' 
#' This plot helps to check for batch effects and the like. 
#'
#' @docType methods
#' @name plotPCA
#' @rdname plotPCA
#' @aliases plotPCA plotPCA,DESeqTransform-method
#'
#' @param object a \code{\link{DESeqTransform}} object, with data in \code{assay(x)},
#' produced for example by either \code{\link{rlog}} or
#' \code{\link{varianceStabilizingTransformation}}.
#' @param intgroup interesting groups: a character vector of
#' names in \code{colData(x)} to use for grouping
#' @param ntop number of top genes to use for principal components,
#' selected by highest row variance
#' @param returnData should the function only return the data.frame of PC1 and PC2
#' with intgroup covariates for custom plotting (default is FALSE)
#' @param pcsToUse numeric of length 2, which PCs to plot
#' 
#' @return An object created by \code{ggplot}, which can be assigned and further customized.
#' 
#' @author Wolfgang Huber
#'
#' @note See the vignette for an example of variance stabilization and PCA plots.
#' Note that the source code of \code{plotPCA} is very simple.
#' The source can be found by typing \code{DESeq2:::plotPCA.DESeqTransform}
#' or \code{getMethod("plotPCA","DESeqTransform")}, or
#' browsed on github at \url{https://github.com/mikelove/DESeq2/blob/master/R/plots.R}
#' Users should find it easy to customize this function.
#' 
#' @examples
#'
#' # using rlog transformed data:
#' dds <- makeExampleDESeqDataSet(betaSD=1)
#' vsd <- vst(dds, nsub=500)
#' plotPCA(vsd)
#'
#' # also possible to perform custom transformation:
#' dds <- estimateSizeFactors(dds)
#' # shifted log of normalized counts
#' se <- SummarizedExperiment(log2(counts(dds, normalized=TRUE) + 1),
#'                            colData=colData(dds))
#' # the call to DESeqTransform() is needed to
#' # trigger our plotPCA method.
#' plotPCA( DESeqTransform( se ) )
#'
#' @importFrom ggplot2 ggplot geom_point xlab ylab coord_fixed aes
#' @export
setMethod("plotPCA", signature(object="DESeqTransform"), plotPCA.DESeqTransform)

#' Plot of normalized counts for a single gene
#'
#' Normalized counts plus a pseudocount of 0.5 are shown by default.
#' 
#' @param dds a \code{DESeqDataSet}
#' @param gene a character, specifying the name of the gene to plot
#' @param intgroup interesting groups: a character vector of names in \code{colData(x)} to use for grouping.
#' Must be factor variables. If you want to plot counts over numeric, choose \code{returnData=TRUE}
#' @param normalized whether the counts should be normalized by size factor
#' (default is TRUE)
#' @param transform whether to have log scale y-axis or not.
#' defaults to TRUE
#' @param main as in 'plot'
#' @param xlab as in 'plot'
#' @param returnData should the function only return the data.frame of counts and
#' covariates for custom plotting (default is FALSE)
#' @param replaced retained for backward compatibility, see \code{\link{counts}}
#' @param pc pseudocount for log transform
#' @param ... arguments passed to plot
#' 
#' @examples
#'
#' dds <- makeExampleDESeqDataSet()
#' plotCounts(dds, "gene1")
#' 
#' @export
plotCounts <- function(dds, gene, intgroup="condition",
                       normalized=TRUE, transform=TRUE,
                       main, xlab="group",
                       returnData=FALSE,
                       replaced=FALSE,
                       pc, ...) {

  stopifnot(length(gene) == 1 & (is.character(gene) | (is.numeric(gene) & (gene >= 1 & gene <= nrow(dds)))))
  if (!all(intgroup %in% names(colData(dds)))) stop("all variables in 'intgroup' must be columns of colData")
  if (!returnData) {
    if (!all(sapply(intgroup, function(v) is(colData(dds)[[v]], "factor")))) {
      stop("all variables in 'intgroup' should be factors, or choose returnData=TRUE and plot manually")
    }
  }
      

  if (missing(pc)) {
    pc <- if (transform) 0.5 else 0
  }
  
  if (is.null(sizeFactors(dds)) & is.null(normalizationFactors(dds))) {
    dds <- estimateSizeFactors(dds)
  }
  cnts <- counts(dds,normalized=normalized,replaced=replaced)[gene,]
  group <- if (length(intgroup) == 1) {
    colData(dds)[[intgroup]]
  } else if (length(intgroup) == 2) {
    lvls <- as.vector(t(outer(levels(colData(dds)[[intgroup[1]]]),
                              levels(colData(dds)[[intgroup[2]]]),
                              function(x,y) paste(x,y,sep=":"))))
    droplevels(factor(apply( as.data.frame(colData(dds)[, intgroup, drop=FALSE]),
                            1, paste, collapse=":"), levels=lvls))
  } else {
    factor(apply( as.data.frame(colData(dds)[, intgroup, drop=FALSE]),
                 1, paste, collapse=":"))
  }
  data <- data.frame(count=cnts + pc, group=as.integer(group))
  logxy <- if (transform) "y" else "" 
  if (missing(main)) {
    main <- if (is.numeric(gene)) {
      rownames(dds)[gene]
    } else {
      gene
    }
  }
  ylab <- ifelse(normalized,"normalized count","count")
  if (returnData) return(data.frame(count=data$count, colData(dds)[intgroup]))
  plot(data$group + runif(ncol(dds),-.05,.05), data$count, xlim=c(.5,max(data$group)+.5),
       log=logxy, xaxt="n", xlab=xlab, ylab=ylab, main=main, ...)
  axis(1, at=seq_along(levels(group)), levels(group))
}


#' Sparsity plot
#'
#' A simple plot of the concentration of counts in a single sample over the
#' sum of counts per gene. Not technically the same as "sparsity", but this
#' plot is useful diagnostic for datasets which might not fit a negative
#' binomial assumption: genes with many zeros and individual very large
#' counts are difficult to model with the negative binomial distribution.
#'
#' @param x a matrix or DESeqDataSet
#' @param normalized whether to normalize the counts from a DESeqDataSEt
#' @param ... passed to \code{plot}
#'
#' @examples
#'
#' dds <- makeExampleDESeqDataSet(n=1000,m=4,dispMeanRel=function(x) .5)
#' dds <- estimateSizeFactors(dds)
#' plotSparsity(dds)
#' 
#' @export
plotSparsity <- function(x, normalized=TRUE, ...) {
  if (is(x, "DESeqDataSet")) {
    x <- counts(x, normalized=normalized)
  }
  rs <- MatrixGenerics::rowSums(x)
  rmx <- apply(x, 1, max)
  plot(rs[rs > 0], (rmx/rs)[rs > 0], log="x", ylim=c(0,1), xlab="sum of counts per gene",
       ylab="max count / sum", main="Concentration of counts over total sum of counts", ...)
}

# convenience function for adding alpha transparency to named colors
## col2useful <- function(col,alpha) {
##   x <- col2rgb(col)/255
##   rgb(x[1],x[2],x[3],alpha)
## }

#' Plot the ECDF of outlier measures for each sample
#'
#' Plots the empirical cumulative distribution function (ECDF) across genes of
#' Cook's distance (\code{type="cooks"}) or of the absolute value of the robust
#' Pearson residuals (\code{type="robust"}), with one line per sample,
#' zoomed in on the upper tail.
#' When all samples are similar, the lines are close together. A sample with
#' more count outliers has a heavier upper tail, so its line is shifted to the
#' right at the top of the plot. The fraction of genes to the right of the
#' dashed line, the cutoff (see \code{\link{detectOutliers}}),
#' is the fraction of genes in which that sample has an outlier.
#' The samples with the heaviest tails are drawn in color and labeled, where
#' the heaviness of the tail of a sample is the \code{prob} quantile of its
#' values across genes. By default the samples to label are chosen
#' automatically: those for which the log of this quantile is more than
#' \code{zCutoff} median absolute deviations above the median over samples,
#' with a message if more than \code{maxLabel} samples qualify, in which case
#' the \code{maxLabel} most extreme are labeled. If no sample stands out, none is labeled,
#' and the subtitle says so.
#' Cook's distance is large only for counts which are too large, while the
#' robust residuals also detect counts which are too small (drop-outs).
#'
#' @param object a \code{DESeqDataSet} which has been processed by
#' \code{DESeq}, \code{nbinomWaldTest} or \code{nbinomLRT}, and therefore
#' contains the assay \code{"cooks"}; for \code{type="robust"},
#' \code{\link{addRobustResiduals}} must also have been run
#' @param type \code{"cooks"} for Cook's distance, or \code{"robust"} for the
#' absolute value of the robust Pearson residuals
#' @param cutoff the cutoff to draw, by default the one used by
#' \code{\link{detectOutliers}} (\code{cooksCutoff} or \code{robustCutoff})
#' @param prob the quantile of the values per sample used to rank samples
#' @param nLabel by default \code{NULL}, the samples to color and label are
#' chosen automatically, see above. Alternatively, a number of samples to color
#' and label, those with the largest \code{prob} quantile (0 for none)
#' @param zCutoff for the automatic choice of samples to label, the number of median
#' absolute deviations of the log of the \code{prob} quantile above the median
#' @param maxLabel for the automatic choice, the maximum number of samples to label
#' @param ylim the range of the ECDF to show
#' @param labels logical, whether to write the names of the labeled samples in a
#' column at the right of the plot (if \code{FALSE}, the lines of the labeled samples
#' are colored and a legend is shown)
#' @param lines logical, whether to draw a line from the ECDF of each labeled sample,
#' where it meets the dashed cutoff, to its label. The labels are in order of the
#' ECDF at the cutoff, with the sample with the most values beyond the cutoff at the bottom
#' @param returnData logical, whether to return a data frame instead of a plot
#'
#' @return a \code{ggplot} object, or if \code{returnData=TRUE}, a data frame
#' with one row per sample and the columns \code{sample}, \code{tailQuantile}
#' (the \code{prob} quantile of the values across genes, e.g. the 99th percentile
#' of Cook's distance), \code{logZScore} (how far the log of the tail quantile is above
#' the median across samples, in units of the median absolute deviation),
#' and \code{labeled} (logical, whether the sample is labeled in the plot)
#'
#' @seealso \code{\link{detectOutliers}}, \code{\link{addRobustResiduals}},
#' \code{\link{plotOutlierGene}}
#'
#' @examples
#'
#' set.seed(1)
#' dds <- makeExampleDESeqDataSet(n=500, m=20, interceptMean=7, outliers=list(geneFrac=.2))
#' dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
#' plotOutlierECDF(dds)
#' dds <- addRobustResiduals(dds)
#' plotOutlierECDF(dds, type="robust", nLabel=3)
#' head(plotOutlierECDF(dds, returnData=TRUE))
#'
#' @export
plotOutlierECDF <- function(object, type=c("cooks", "robust"), cutoff, prob=.99, nLabel=NULL,
                            zCutoff=3, maxLabel=10, ylim=c(.95, 1), labels=TRUE, lines=TRUE,
                            returnData=FALSE) {
  stopifnot(is(object, "DESeqDataSet"))
  type <- match.arg(type)
  if (!("cooks" %in% assayNames(object))) {
    stop("Cook's distances not found: DESeq, nbinomWaldTest or nbinomLRT should be run first")
  }
  if (type == "robust" && !("robustPearson" %in% assayNames(object))) {
    stop("robust residuals not found: addRobustResiduals should be run first")
  }
  stopifnot(is.numeric(prob) && length(prob) == 1 && prob > 0 && prob < 1)
  stopifnot(is.null(nLabel) || (is.numeric(nLabel) && length(nLabel) == 1 && nLabel >= 0))
  stopifnot(is.numeric(zCutoff) && length(zCutoff) == 1)
  stopifnot(is.numeric(maxLabel) && length(maxLabel) == 1 && maxLabel >= 1)
  stopifnot(is.numeric(ylim) && length(ylim) == 2 && ylim[1] < ylim[2])
  stopifnot(is.logical(labels) && length(labels) == 1 && is.logical(lines) && length(lines) == 1)
  if (type == "cooks") {
    vals <- assays(object)[["cooks"]]
    if (missing(cutoff)) cutoff <- detectOutliers(object)$cooksCutoff
    xlab <- "Cook's distance"; floor <- 1e-3; xmin <- 1e-2
  } else {
    vals <- abs(assays(object)[["robustPearson"]])
    if (missing(cutoff)) cutoff <- detectOutliers(object)$robustCutoff
    xlab <- "|robust residual|"; floor <- 1e-2; xmin <- 1
  }
  q <- apply(vals, 2, quantile, probs=prob, na.rm=TRUE)
  # z-score of the log of the quantile (robust: median and MAD over samples)
  lq <- log(pmax(q, floor))
  z <- if (mad(lq) > 0) (lq - median(lq)) / mad(lq) else rep(0, length(lq))
  autoLabel <- is.null(nLabel)
  if (autoLabel) {
    nStand <- sum(z > zCutoff)
    nLabel <- min(nStand, maxLabel)
    if (nStand > maxLabel) {
      message("plotOutlierECDF: labeling capped at ", maxLabel, " samples (",
              nStand, " samples have a z-score above ", zCutoff, ")")
    }
  }
  label <- rank(-z, ties.method="first") <= nLabel
  info <- data.frame(sample=colnames(object), tailQuantile=unname(q), logZScore=unname(z),
                     labeled=unname(label), stringsAsFactors=FALSE)
  if (returnData) return(info)

  long <- data.frame(sample=rep(colnames(vals), each=nrow(vals)), value=as.vector(vals),
                     stringsAsFactors=FALSE)
  long <- long[!is.na(long$value),]
  long$value <- pmax(long$value, floor)
  long$label <- long$sample %in% info$sample[info$labeled]
  # label the samples in a column at the right, with a line from the point where
  # the ECDF of the sample meets the cutoff (all lines end at the top, so labels
  # at the line ends would overlap). The samples are in order of the ECDF at the
  # cutoff, so the lines to the labels do not cross, with the sample having
  # the highest fraction of values beyond the cutoff at the bottom
  lab <- info$sample[info$labeled]
  ends <- data.frame(sample=lab,
                     start=vapply(lab, function(l) mean(pmax(vals[,l], floor) <= cutoff, na.rm=TRUE), numeric(1)),
                     z=info$logZScore[match(lab, info$sample)],
                     stringsAsFactors=FALSE)
  ends <- ends[order(-ends$start, ends$z),,drop=FALSE]
  ends$start <- pmax(ends$start, ylim[1])
  ends$y <- ylim[2] - diff(ylim) * (.04 + .08 * (seq_len(nrow(ends)) - 1))
  # the x-axis extends just past the label column, which is placed beyond the
  # 99.9th percentile of the values of the labeled samples (not the maximum,
  # as a single extreme value would stretch the axis, and the lines of the ECDFs
  # are cut off by the plot limits, where they are at the top of the plot)
  tail999 <- apply(vals[,if (nrow(ends) > 0) lab else colnames(vals),drop=FALSE], 2,
                   quantile, probs=.999, na.rm=TRUE)
  xcol <- max(1.1 * max(tail999, floor), 10 * xmin)
  xend <- xcol * .95
  # the label column at 85% of the x-axis, on the log scale
  xhi <- 10^(log10(xmin) + (log10(xcol) - log10(xmin)) / .85)
  p <- ggplot2::ggplot(long, ggplot2::aes(x=.data[["value"]], group=.data[["sample"]])) +
    ggplot2::stat_ecdf(data=long[!long$label,,drop=FALSE], color="grey70")
  if (nrow(ends) > 0) {
    p <- p +
      ggplot2::stat_ecdf(data=long[long$label,,drop=FALSE],
                         ggplot2::aes(color=.data[["sample"]]), show.legend=!labels)
    if (labels && lines) {
      p <- p + ggplot2::geom_segment(data=ends,
                            ggplot2::aes(x=cutoff, xend=xend, y=.data[["start"]], yend=.data[["y"]],
                                         color=.data[["sample"]]),
                            linewidth=.3, show.legend=FALSE, inherit.aes=FALSE)
    }
    if (labels) {
      p <- p + ggplot2::geom_text(data=ends,
                         ggplot2::aes(x=xcol, y=.data[["y"]],
                                      label=.data[["sample"]], color=.data[["sample"]]),
                         hjust=0, size=3, show.legend=FALSE, inherit.aes=FALSE)
    }
  }
  p +
    ggplot2::geom_vline(xintercept=cutoff, linetype=2) +
    ggplot2::scale_x_log10() +
    ggplot2::coord_cartesian(xlim=c(xmin, xhi), ylim=ylim) +
    ggplot2::labs(x=xlab, y="ECDF",
                  subtitle=if (autoLabel && nrow(ends) == 0) {
                    paste0("no sample stands out (z-score above ", zCutoff, ")")
                  })
}

#' Plot counts for a gene with a robust estimate of the expected value
#'
#' Plots the normalized counts of one gene for every sample, together with a
#' robust estimate of the expected value within each group of samples, in
#' order to see which counts deviate from the others and by how much.
#' This is useful to inspect genes with a large Cook's distance, see
#' \code{\link{detectOutliers}}. The fitted values of the model are not used
#' for this purpose as an outlier pulls the fit towards itself.
#' Instead, the center of each group is a Huber M-estimator of location,
#' computed on the log2 of the normalized counts plus one, as in
#' \code{\link{addRobustResiduals}}.
#' The scale is the approximate standard deviation of a negative binomial count
#' on the log2 scale, \eqn{\sqrt{1/\mu + \alpha_0} / \log(2)}{sqrt(1/mu + alpha0)/log(2)},
#' where \eqn{\mu}{mu} is the fitted normalized count of the group and
#' \eqn{\alpha_0}{alpha0} is a single dispersion for all genes: the median of the
#' gene-wise dispersion estimates over the genes with \code{baseMean} above the median
#' (not the fitted dispersion trend, which is inflated by genes with outliers;
#' see \code{\link{addRobustResiduals}}). The dispersion estimate of the
#' gene itself is not used, as it is inflated by its outliers.
#' If dispersions have not been estimated, \eqn{\alpha_0}{alpha0} is taken to be zero.
#' A count is flagged as an outlier if it is more than \code{k} scale units
#' from the center of its group. The plot shows the center, a band of
#' \code{k} scale units around it, and labels each outlier with its sample
#' and its normalized count. The y-axis is labeled in normalized counts on a log
#' scale (the points are at \eqn{\log_2(\textrm{normalized count} + 1)}{log2(normalized count + 1)},
#' so that zeros can be shown). Samples are not named on the x-axis, as they
#' are ordered by group.
#'
#' @param object a \code{DESeqDataSet}, with size factors (or normalization
#' factors); \code{DESeq} should have been run in order to use the dispersion trend
#' and to report Cook's distance
#' @param gene a gene name or a numeric index
#' @param intgroup a character vector of names in \code{colData(object)}
#' used to define the groups of samples, over which the center is estimated.
#' If more than one, the interaction of the variables is used.
#' @param k the number of scale units from the center to flag a count
#' as an outlier, and to draw the band
#' @param facetBy \code{NULL} (the default) or the name of a numeric variable in
#' \code{colData(object)}, such as a continuous batch variable in the design.
#' If given, the center and scale of each sample come from the robust fit of the
#' full design matrix of the model (as in \code{\link{addRobustResiduals}}),
#' instead of from a fit to each group, and the plot is split into panels over
#' \code{nbins} quantile bins of this variable. The panels only organize the display;
#' the fit uses all samples. Within each panel, the line and band for each group
#' are the means over the samples of the group in the bin of their centers
#' and scales, so they are approximate: the center and scale differ by sample
#' as the numeric variable changes. Outliers are flagged using the center and
#' scale of each sample, not the drawn band.
#' @param nbins the number of quantile bins for \code{facetBy}
#' @param returnData logical, whether to return a data frame instead of
#' a plot
#'
#' @return a \code{ggplot} object, or if \code{returnData=TRUE}, a data frame
#' with one row per sample, in the order of the plot, with the columns \code{sample},
#' \code{group}, (\code{bin}, if \code{facetBy} is used), \code{normalizedCount}, \code{y} (log2 of the normalized count
#' plus one), \code{center}, \code{scale}, \code{deviation} (\code{y - center}),
#' and \code{outlier} (logical). \code{y}, \code{center} and \code{deviation} are on
#' the \eqn{\log_2(\textrm{normalized count} + 1)}{log2(normalized count + 1)} scale,
#' and \code{scale} is a standard deviation on that scale; a message says so.
#'
#' @seealso \code{\link{detectOutliers}}, \code{\link{plotCounts}}
#'
#' @examples
#'
#' set.seed(1)
#' dds <- makeExampleDESeqDataSet(n=200, m=20, interceptMean=7, outliers=list(geneFrac=.2))
#' dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
#' truth <- assays(dds)[["trueOutlierLog2FC"]]
#' gene <- rownames(dds)[which(rowSums(truth != 0) > 0)[1]]
#' plotOutlierGene(dds, gene)
#' head(plotOutlierGene(dds, gene, returnData=TRUE))
#'
#' @export
plotOutlierGene <- function(object, gene, intgroup="condition", k=3, returnData=FALSE,
                            facetBy=NULL, nbins=4) {
  stopifnot(is(object, "DESeqDataSet"))
  stopifnot(length(gene) == 1)
  stopifnot(is.numeric(k) && length(k) == 1 && k > 0)
  if (is.numeric(gene)) {
    stopifnot(gene >= 1 && gene <= nrow(object))
    geneIdx <- as.integer(gene)
  } else {
    geneIdx <- match(gene, rownames(object))
    if (is.na(geneIdx)) stop("gene not found in rownames(object)")
  }
  geneName <- rownames(object)[geneIdx]
  if (is.null(geneName)) geneName <- as.character(geneIdx)
  if (!all(intgroup %in% names(colData(object)))) {
    stop("all variables in 'intgroup' must be columns of colData(object)")
  }
  group <- if (length(intgroup) == 1) {
    factor(colData(object)[[intgroup]])
  } else {
    factor(apply(as.data.frame(colData(object))[, intgroup, drop=FALSE], 1, paste, collapse=" : "))
  }
  nc <- counts(object, normalized=TRUE)[geneIdx,]
  y <- log2(nc + 1)
  if (is.null(facetBy)) {
    X <- model.matrix(~ 0 + group)
    bin <- factor(rep("all", ncol(object)))
  } else {
    stopifnot(is.character(facetBy) && length(facetBy) == 1)
    stopifnot(is.numeric(nbins) && length(nbins) == 1 && nbins >= 2)
    if (!facetBy %in% names(colData(object)) || !is.numeric(colData(object)[[facetBy]])) {
      stop("'facetBy' must be the name of a numeric column of colData(object)")
    }
    X <- attr(object, "dispModelMatrix")
    if (is.null(X)) stop("design matrix not found: DESeq should be run first")
    v <- colData(object)[[facetBy]]
    breaks <- unique(quantile(v, seq(0, 1, length.out=nbins + 1), names=FALSE))
    if (length(breaks) < 3) stop("'facetBy' has too few distinct values for 'nbins'")
    bin <- cut(v, breaks, include.lowest=TRUE, dig.lab=2)
  }
  # the same robust fit and scale as addRobustResiduals(), with the groups
  # in place of the design matrix, unless facetBy is used
  fit <- huberRegression(rbind(y), X, asymptoticDispersion(object))
  center <- fit$fitted[1,]
  scale <- fit$scale[1,]
  df <- data.frame(sample=colnames(object), group=group, bin=bin, normalizedCount=nc, y=y,
                   center=center, scale=scale, deviation=y - center,
                   outlier=abs(y - center) > k * scale,
                   row.names=NULL, stringsAsFactors=FALSE)
  df <- df[order(df$bin, df$group),,drop=FALSE]
  rownames(df) <- NULL
  if (returnData) {
    message("y, center and deviation are on the log2(normalized count + 1) scale, ",
            "and scale is a standard deviation on that scale")
    return(if (is.null(facetBy)) df[, names(df) != "bin"] else df)
  }

  df$sample <- factor(df$sample, levels=df$sample)
  # position of each sample in its panel, with a gap between groups
  df$x <- ave(seq_len(nrow(df)), df$bin, FUN=seq_along) + as.integer(df$group) - 1
  # one line and band per group within each panel (mean of the sample fits)
  bands <- do.call(rbind, lapply(split(df, list(df$bin, df$group), drop=TRUE), function(d) {
    data.frame(bin=d$bin[1], group=d$group[1], xmin=min(d$x) - .5, xmax=max(d$x) + .5,
               center=mean(d$center), lo=mean(d$center) - k * mean(d$scale),
               hi=mean(d$center) + k * mean(d$scale))
  }))
  cooksCutoff <- if ("cooks" %in% assayNames(object)) detectOutliers(object)$cooksCutoff else NA
  maxCooks <- mcols(object)$maxCooks
  highCooks <- !is.null(maxCooks) && !is.na(cooksCutoff) &&
    !is.na(maxCooks[geneIdx]) && maxCooks[geneIdx] > cooksCutoff
  # the plot is on the log2(normalized count + 1) scale, with the y-axis labeled
  # in normalized counts: 0, 1, 3, 10, 30, ... at log2(count + 1), leaving out 1
  # when 0 is shown, as the two would overlap
  yrange <- range(c(df$y, bands$lo, bands$hi))
  countBreaks <- c(0, as.vector(outer(c(1, 3), 10^(0:9))))
  countBreaks <- countBreaks[log2(countBreaks + 1) >= yrange[1] - .5 &
                             log2(countBreaks + 1) <= yrange[2] + .5]
  if (0 %in% countBreaks) countBreaks <- setdiff(countBreaks, 1)
  df$countLabel <- paste0(df$sample, " (", format(round(df$normalizedCount), big.mark=",",
                                                   scientific=FALSE, trim=TRUE), ")")
  ggplot2::ggplot(df, ggplot2::aes(x=.data[["x"]], y=.data[["y"]])) +
    ggplot2::geom_rect(data=bands,
                       ggplot2::aes(xmin=.data[["xmin"]], xmax=.data[["xmax"]],
                                    ymin=.data[["lo"]], ymax=.data[["hi"]]),
                       fill="grey85", inherit.aes=FALSE) +
    ggplot2::geom_segment(data=bands,
                          ggplot2::aes(x=.data[["xmin"]], xend=.data[["xmax"]],
                                       y=.data[["center"]], yend=.data[["center"]]),
                          inherit.aes=FALSE) +
    ggplot2::geom_point(ggplot2::aes(color=.data[["outlier"]], shape=.data[["group"]]), size=2) +
    ggplot2::geom_text(data=df[df$outlier,,drop=FALSE],
                       ggplot2::aes(label=.data[["countLabel"]]),
                       vjust=-1, size=3) +
    ggplot2::scale_color_manual(values=c("FALSE"="black", "TRUE"="firebrick"),
                                breaks=c("FALSE","TRUE")) +
    ggplot2::scale_x_continuous(breaks=NULL) +
    ggplot2::scale_y_continuous(breaks=log2(countBreaks + 1),
                                labels=format(countBreaks, big.mark=",", scientific=FALSE, trim=TRUE),
                                minor_breaks=NULL, expand=ggplot2::expansion(mult=c(.12, .12))) +
    ggplot2::labs(x=if (is.null(facetBy)) "samples" else
                    paste0("samples, in bins of ", facetBy, ", ordered by ", paste(intgroup, collapse=" : ")),
                  y="normalized count (log scale)", color="outlier",
                  shape=paste(intgroup, collapse=" : "),
                  title=paste0(geneName, if (highCooks) " (Cook's distance above cutoff)" else ""),
                  subtitle=if (is.null(facetBy)) {
                    paste0("line: robust center, band: +/- ", k,
                           " robust SDs, labels: sample (normalized count)")
                  } else {
                    paste0("line, band: approximate, mean of the robust fits of the samples in each group and bin, +/- ", k,
                           " robust SDs\nlabels: sample (normalized count), flagged by its own fit, not the drawn band")
                  }) +
    (if (is.null(facetBy)) NULL else ggplot2::facet_grid(cols=ggplot2::vars(.data[["bin"]]),
                                                         scales="free_x", space="free_x"))
}

# .data is the ggplot2/rlang pronoun, used inside aes()
utils::globalVariables(".data")
