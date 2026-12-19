context("outlier")

# a simulated dataset with outliers in 20% of the genes, some samples with many
# more outliers than others, fit once and shared by several tests below
sharedOutlierData <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      set.seed(36)
      dds <- makeExampleDESeqDataSet(n=1000, m=30, interceptMean=7, interceptSD=1.5,
                                     outliers=list(geneFrac=.2, sampleSD=1.5))
      cache <<- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
    }
    cache
  }
})

##############################################################################
# Cook's distance: flagging and the dispersion it uses
##############################################################################

test_that("outlier filtering works as expected", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=12, dispMeanRel = function(x) 4/x + .5)
  counts(dds)[1,] <- rep(0L, 12)
  counts(dds)[2,] <- c(100000L, rep(10L, 11))
  counts(dds)[3,] <- c(100000L, rep(0L, 11))
  dds0 <- DESeq(dds, warnOutliersFraction=1)
  pval0 <- results(dds0)[1:3,"pvalue"]
  # filtered, including with 6 replicates per group
  expect_true(all(is.na(pval0)))
  # counts untouched, no replacement
  expect_true(all(counts(dds0)==counts(dds)))
  expect_false("replaceCounts" %in% assayNames(dds0))
  # outlier replacement is no longer supported
  expect_error(DESeq(dds, minReplicatesForReplace=6), "no longer supported")
  expect_error(DESeq(dds, minReplicatesForReplace=7), "no longer supported")
  expect_silent(DESeq(dds, minReplicatesForReplace=Inf, quiet=TRUE, warnOutliersFraction=1))

  # check that outlier filtering catches throughout range of mu
  beta0 <- seq(from=1,to=16,length.out=100)
  idx <- rep(rep(c(TRUE,FALSE),c(1,9)),10)
  set.seed(1)
  #par(mfrow=c(2,3))
  for (disp0 in c(.01,.1)) {
    for (m in c(10,20,80)) {
      dds <- makeExampleDESeqDataSet(n=100, m=m, interceptMean=beta0, interceptSD=0,
                                     dispMeanRel=function(x) disp0)
      counts(dds)[idx,1] <- as.integer(1000 * 2^beta0[idx])
      dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
      res <- results(dds)
      cutoff <- qf(.99, 2, m-2)
      outlierCooks <- assays(dds)[["cooks"]][idx,1] > cutoff
      nonoutlierCooks <- mcols(dds)$maxCooks[!idx] < cutoff
      expect_true(all(is.na(res$pvalue[idx])))
      expect_true(all(outlierCooks))
      expect_true(all(nonoutlierCooks))
      col <- rep("black", 100)
      col[idx] <- "blue"
      #plot(2^beta0, mcols(dds)$maxCooks, col=col, log="xy",
      #     main=paste(m,"-",disp0), xlab="mean", ylab="cooks")
      #abline(h=qf(.99,2,m-2))
    }
  }

  dds <- makeExampleDESeqDataSet(n=100)
  counts(dds)[1,1] <- 1000000L
  dds <- DESeq(dds, test="LRT", reduced=~1, warnOutliersFraction=1)

  # check model matrix standard bug
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=20)
  counts(dds)[1,] <- c(100000L, rep(0L, 19))
  dds <- DESeq(dds, modelMatrixType="standard", warnOutliersFraction=1)
})

test_that("outlier filtering doesn't flag small counts", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=8, dispMeanRel=function(x) 0.01)
  counts(dds)[1,] <- c(0L, 0L, 0L, 100L, 2100L, 2200L, 2300L, 2400L)
  counts(dds)[2:3,1] <- 100000L
  counts(dds)[4,] <- rep(0L, 8)
  dds <- DESeq(dds, fitType="mean", warnOutliersFraction=1)
  res <- results(dds)
  expect_true(!is.na(res$pvalue[1]))
  expect_true(all(is.na(res$pvalue[2:3])))
})

test_that("the dispersion for Cook's distance is robust and stored in mcols", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=200, m=12, interceptMean=7)
  counts(dds)[2,] <- 0L
  ddsOut <- dds
  counts(ddsOut)[1,1] <- 100L * max(counts(dds)[1,])
  dds <- DESeq(dds, quiet=TRUE)
  ddsOut <- DESeq(ddsOut, quiet=TRUE, warnOutliersFraction=1)
  d <- mcols(dds)$dispCooks
  expect_true(is.na(d[2]))
  expect_true(all(d[-2] >= 0.04 * min(1, min(mcols(dds)$dispFit[-2]))))
  expect_match(mcols(mcols(dds))["dispCooks","description"], "Cook's")
  # the outlier count does not inflate the dispersion used for its Cook's distance
  expect_true(mcols(ddsOut)$dispCooks[1] < 2 * mcols(dds)$dispCooks[1])
  expect_true(mcols(ddsOut)$dispGeneEst[1] > 5 * mcols(dds)$dispGeneEst[1])
  expect_true(is.na(results(ddsOut)$pvalue[1]))
  # LRT and numeric covariates
  ddsLRT <- DESeq(dds, test="LRT", reduced=~1, quiet=TRUE)
  expect_equal(mcols(ddsLRT)$dispCooks, d)
  dds$x <- rnorm(12)
  design(dds) <- ~x
  dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
  expect_true(all(is.finite(mcols(dds)$dispCooks[-2])))
})

test_that("the trend for the Cook's dispersion is not evaluated at an inflated baseMean", {
  # one huge count pushes baseMean to the high end of the mean range, where a
  # (e.g. local) trend fit to few genes, many with outliers, can be high
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=500, m=20, interceptMean=7,
                                 dispMeanRel=function(x) 4/x + .1)
  counts(dds)[1,] <- as.integer(rnbinom(20, mu=100, size=10))
  counts(dds)[1,1] <- 400000L
  dds <- estimateSizeFactors(dds)
  dds <- estimateDispersions(dds, quiet=TRUE)
  f <- function(x) ifelse(x > 2000, 2, 4/x + .1)
  attr(f, "dispPriorVar") <- attr(dispersionFunction(dds), "dispPriorVar")
  dispersionFunction(dds) <- f
  dds <- nbinomWaldTest(dds, quiet=TRUE)
  expect_true(mcols(dds)$baseMean[1] > 2000)
  expect_true(mcols(dds)$dispFit[1] == 2)
  expect_true(mcols(dds)$dispCooks[1] < 0.5)
  expect_true(assays(dds)[["cooks"]][1,1] > qf(.99, 2, 18))
  expect_true(is.na(results(dds)$pvalue[1]))
})

test_that("a huge count is flagged with a numeric covariate and high dispersion", {
  for (seed in 1:3) {
    set.seed(seed)
    dds <- makeExampleDESeqDataSet(n=200, m=12, batchEffect=TRUE)
    design(dds) <- ~batch + condition
    counts(dds)[1,2] <- 100000L
    dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
    mm <- attr(dds, "dispModelMatrix")
    expect_true(cooksEligible(mm)[2])
    expect_true(assays(dds)[["cooks"]][1,2] > qf(.99, 3, 9))
    expect_true(is.na(results(dds)$pvalue[1]))
  }
})

test_that("few rows are flagged on simulated data without outliers", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=2000, m=8,
    dispMeanRel=function(x) pmin((4/x + .1) * exp(rnorm(length(x), 0, 1)), 2))
  dds <- DESeq(dds, quiet=TRUE)
  expect_true(detectOutliers(dds)$nOutlierRows <= 4)
})

test_that("outliers are flagged with numeric covariates, and not with one sample per cell", {
  set.seed(7)
  mk <- function(frac, design) {
    dds <- makeExampleDESeqDataSet(n=400, m=20, interceptMean=8, outliers=list(geneFrac=frac))
    if (design == "numeric") {
      # evenly spaced, so that no sample has a large leverage
      dds$ruv <- rep(seq(-1, 1, length.out=10), 2)
      design(dds) <- ~ ruv + condition
    }
    if (design == "one per cell") {
      dds$line <- factor(rep(1:10, 2))
      design(dds) <- ~ line + condition
    }
    dds
  }
  # numeric covariate, 20 samples: all samples have low leverage and are eligible
  num <- mk(.5, "numeric")
  expect_warning(DESeq(num, quiet=TRUE), "many outliers")
  ddsNum <- DESeq(num, quiet=TRUE, warnOutliersFraction=1)
  outNum <- detectOutliers(ddsNum)
  expect_true(all(outNum$samplesEligible))
  expect_gt(outNum$nOutlierRows, 20)
  expect_equal(sum(is.na(results(ddsNum)$pvalue) & !mcols(ddsNum)$allZero), outNum$nOutlierRows)
  # one sample per combination of line and condition: no sample is eligible,
  # no warning or message, and p-values are not set to NA
  one <- mk(.5, "one per cell")
  msgs <- testthat::capture_messages(expect_warning(ddsOne <- DESeq(one), NA))
  expect_false(any(grepl("outlier|Cook", msgs)))
  out <- detectOutliers(ddsOne)
  expect_equal(out$nOutlierRows, 0)
  expect_false(any(out$samplesEligible))
  expect_equal(out$fracLargeCooksRows, out$nLargeCooksRows / out$nTestedRows)
  res <- results(ddsOne)
  expect_false(any(is.na(res$pvalue) & !is.na(res$log2FoldChange)))
})

##############################################################################
# Samples eligible for flagging, and cells of the model matrix
##############################################################################

test_that("samples are eligible for outlier flagging by leverage", {
  # balanced additive design with 3 per cell: leverage p/m = 3/12
  b <- factor(rep(rep(c("A","B"), each=3), 2)); cnd <- factor(rep(c("x","y"), each=6))
  expect_true(all(cooksEligible(model.matrix(~ b + cnd))))
  # 2 per cell: leverage 3/8
  b <- factor(rep(rep(c("A","B"), each=2), 2)); cnd <- factor(rep(c("x","y"), each=4))
  expect_false(any(cooksEligible(model.matrix(~ b + cnd))))
  # one sample for each combination of two factors
  line <- factor(rep(1:4, 2)); cnd <- factor(rep(c("x","y"), each=4))
  expect_false(any(cooksEligible(model.matrix(~ line + cnd))))
  # numeric covariate with many samples
  set.seed(1)
  w <- rnorm(100); cnd <- factor(rep(c("x","y"), each=50))
  expect_true(all(cooksEligible(model.matrix(~ w + cnd))))
  # rank deficient model matrix
  X <- cbind(model.matrix(~ cnd), 1)
  expect_equal(designLeverage(X), rep(1/50, 100))
})

test_that("cells of the model matrix are defined consistently", {
  X <- rbind(c(1, 1, .5), c(1, 10, .5), c(11, 0, .5), c(1, 10, .5), c(1, 10, .5))
  expect_equal(nlevels(modelMatrixGroups(X)), 3)
  # with as many cells as parameters, the leverage is 1/(cell size), and
  # samples in cells of 3 or more are eligible for outlier flagging
  expect_equal(designLeverage(X), c(1, 1/3, 1, 1/3, 1/3))
  expect_equal(cooksEligible(X), c(FALSE, TRUE, FALSE, TRUE, TRUE))
  X <- model.matrix(~ factor(rep(c("A","B"), c(2, 3))))
  expect_equal(cooksEligible(X), c(FALSE, FALSE, TRUE, TRUE, TRUE))
})

test_that("modelMatrixGroups is numeric, tolerant to floating point error, and ordered by appearance", {
  X <- cbind(1, c(.3, .1 + .2, .7, .3 + 1e-12, .7), c(0, 0, 1, 0, 1))
  g <- modelMatrixGroups(X)
  expect_equal(as.integer(g), c(1, 1, 2, 1, 2))
  expect_equal(levels(g), c("1", "2"))
  # all distinct, and a single sample
  expect_equal(nlevels(modelMatrixGroups(cbind(1, rnorm(6)))), 6)
  expect_equal(as.integer(modelMatrixGroups(matrix(1, 1, 1))), 1)
  # identical to the previous definition on factor designs
  f <- factor(c("b","a","b","c","a","b"))
  expect_equal(as.integer(modelMatrixGroups(model.matrix(~ f))), c(1, 2, 1, 3, 2, 1))
})

##############################################################################
# Warnings and messages from DESeq
##############################################################################

test_that("DESeq warns when many rows have outliers", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=12)
  # add outliers to 30 rows
  counts(dds)[1:30,1] <- 100000L
  expect_warning(fit <- DESeq(dds, quiet=TRUE), "many outliers")
  # the same check with other thresholds, on the fitted object
  expect_warning(warnManyOutliers(fit, 0.5), NA)
  expect_warning(warnManyOutliers(fit, 1), NA)
  expect_error(DESeq(dds, warnOutliersFraction=1.5, quiet=TRUE))
  expect_error(DESeq(dds, warnOutliersFraction=-0.1, quiet=TRUE))
})

test_that("DESeq warns above warnOutliersFraction, with no message below", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=500, m=12)
  counts(dds)[1:3,1] <- 50000L
  # below the default fraction: no warning and no message about outliers
  msgs <- testthat::capture_messages(expect_warning(fit <- DESeq(dds), NA))
  expect_false(any(grepl("outlier", msgs)))
  # the warning is given only when the fraction is above warnOutliersFraction
  frac <- detectOutliers(fit)$fracOutlierRows
  expect_true(frac > 0)
  expect_silent(warnManyOutliers(fit, frac))
  expect_warning(warnManyOutliers(fit, 0.99 * frac), "many outliers")
})

test_that("DESeq messages when many samples and few covariates", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=60)
  msgs <- capture_messages(DESeq(dds))
  expect_true(any(grepl("Experiments with many samples", msgs)))
  dds$batch <- factor(rep(1:3, each=20))
  design(dds) <- ~batch + condition
  msgs <- capture_messages(DESeq(dds))
  expect_false(any(grepl("Experiments with many samples", msgs)))
  dds12 <- dds[,c(1:6,31:36)]
  design(dds12) <- ~condition
  msgs <- capture_messages(DESeq(dds12))
  expect_false(any(grepl("Experiments with many samples", msgs)))
  expect_length(capture_messages(DESeq(dds, quiet=TRUE)), 0)
})

##############################################################################
# detectOutliers, its printed summary, and topOutlierSamples
##############################################################################

test_that("detectOutliers returns outlier statistics", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=12)
  counts(dds)[1:10,3] <- 100000L
  counts(dds)[11,] <- 0L
  dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
  out <- detectOutliers(dds)
  expect_true(is.list(out))
  expect_equal(out$cooksCutoff, qf(.99, 2, 10))
  expect_equal(out$nOutlierRows, sum(mcols(dds)$maxCooks > out$cooksCutoff, na.rm=TRUE))
  # some of the ten rows have a high dispersion (about 0.5 at a mean of 10),
  # where the usual Cook's distance of a single count, however large, stays
  # below the cutoff (it approaches n/(alpha p), with n = 6 per group); they
  # are flagged by Cook's distance against a fit to the other samples
  expect_equal(out$nOutlierRows, 10L)
  expect_equal(out$nTestedRows, 99L)
  expect_equal(out$fracOutlierRows, out$nOutlierRows / 99)
  expect_true(all(out$samplesEligible))
  expect_equal(unname(out$outlierPerSample[3]), out$nOutlierRows)
  # custom cutoff
  expect_true(detectOutliers(dds, cooksCutoff=Inf)$nOutlierRows == 0)

  # samples in groups with less than 3 replicates are not considered
  dds2 <- makeExampleDESeqDataSet(n=100, m=4)
  counts(dds2)[1:10,1] <- 100000L
  dds2 <- DESeq(dds2, quiet=TRUE)
  expect_equal(detectOutliers(dds2)$nOutlierRows, 0)
  expect_false(any(detectOutliers(dds2)$samplesEligible))

  # groups with 3 to 6 replicates are flagged, as are 7 or more
  for (m in c(6, 14)) {
    dds3 <- makeExampleDESeqDataSet(n=100, m=m)
    counts(dds3)[1,1] <- 100000L
    dds3 <- DESeq(dds3, quiet=TRUE, warnOutliersFraction=1)
    expect_true(is.na(results(dds3)$pvalue[1]))
  }

  # not yet fit, or all samples in small groups
  dds4 <- makeExampleDESeqDataSet(n=100, m=12)
  expect_equal(detectOutliers(dds4)$nOutlierRows, 0)
  expect_error(detectOutliers(1:3))
})

test_that("detectOutliers returns a DESeqOutliers object with a per-sample table and print method", {
  dds <- sharedOutlierData()
  out <- detectOutliers(dds)
  expect_s3_class(out, "DESeqOutliers")
  # list access and subsetting are unchanged
  expect_equal(out[["nOutlierRows"]], out$nOutlierRows)
  expect_false(inherits(out[c("cooksCutoff", "nOutlierRows")], "DESeqOutliers"))
  ps <- out$perSample
  expect_equal(nrow(ps), 30)
  expect_true(all(c("sample", "condition", "cooksTotal", "cooksLarge", "cooksDropout") %in% names(ps)))
  expect_false("robustTotal" %in% names(ps))
  expect_equal(ps$cooksTotal, unname(out$outlierPerSample))
  expect_equal(ps$cooksLarge + ps$cooksDropout, ps$cooksTotal)
  expect_true(sum(ps$cooksLarge) > sum(ps$cooksDropout))
  txt <- capture.output(res <- print(out))
  expect_identical(res, out)
  expect_true(any(grepl("^DESeq outlier summary", txt)))
  expect_true(any(grepl("rows .*have an outlier count", txt)))
  expect_true(any(grepl("Cook's distance", txt)))
  expect_false(any(grepl("robust residual", txt)))
  expect_false(any(grepl("eligible", txt)))
  # the header says that these are the top samples
  expect_true(any(grepl("^Top 5 of 30 samples by Cook's distance", txt)))
  expect_true(any(grepl("topOutlierSamples()", txt, fixed=TRUE)))
  expect_true(any(grepl("^All samples with outliers", capture.output(print(out, n=30)))))
  # one sample per line, at most n of them
  topLines <- function(x) length(grep("^  sample[0-9]", x))
  expect_equal(topLines(capture.output(print(out, n=3))), 3)
  expect_equal(topLines(capture.output(print(out, n=2))), 2)
  # with robust residuals
  ddsR <- addRobustResiduals(dds)
  outR <- detectOutliers(ddsR)
  psR <- outR$perSample
  expect_equal(psR$robustLarge, unname(outR$robustPositivePerSample))
  expect_equal(psR$robustDropout, unname(outR$robustNegativePerSample))
  expect_equal(psR$robustTotal, psR$robustLarge + psR$robustDropout)
  txtR <- capture.output(print(outR))
  expect_true(any(grepl("Robust residuals beyond", txtR)))
  expect_true(any(grepl("robust residual", txtR)))
})

test_that("print of DESeqOutliers handles designs with no eligible samples and missing information", {
  set.seed(7)
  dds <- makeExampleDESeqDataSet(n=300, m=20, interceptMean=8, outliers=list(geneFrac=.5))
  dds$batch <- factor(rep(1:10, 2))
  design(dds) <- ~ batch + condition
  dds <- suppressMessages(DESeq(dds, quiet=TRUE))
  out <- detectOutliers(dds)
  expect_true(all(is.na(out$perSample$cooksTotal)))
  expect_equal(names(out$perSample)[2:3], c("batch", "condition"))
  txt <- capture.output(print(out))
  expect_true(any(grepl("no sample can be flagged", txt)))
  expect_true(any(grepl("addRobustResiduals", txt)))
  expect_false(any(grepl("^Top ", txt)))
  txtR <- capture.output(print(detectOutliers(addRobustResiduals(dds))))
  expect_false(any(grepl("See ?addRobustResiduals", txtR, fixed=TRUE)))
  expect_true(any(grepl("batch +condition +robust residual", txtR)))
  # no Cook's distances, and no outliers
  expect_true(any(grepl("not available", capture.output(print(detectOutliers(estimateSizeFactors(makeExampleDESeqDataSet(n=20, m=8))))))))
  clean <- suppressMessages(DESeq(makeExampleDESeqDataSet(n=100, m=12), quiet=TRUE))
  expect_true(any(grepl("No outlier counts found", capture.output(print(detectOutliers(clean))))))
})

test_that("topOutlierSamples returns the table of samples with the most outliers", {
  dds <- sharedOutlierData()
  all <- topOutlierSamples(dds)
  expect_equal(nrow(all), 30)
  expect_false(is.unsorted(rev(all$cooksTotal)))
  expect_equal(topOutlierSamples(detectOutliers(dds)), all)
  top3 <- topOutlierSamples(dds, n=3)
  expect_equal(nrow(top3), 3)
  expect_equal(top3$sample, all$sample[1:3])
  # with robust residuals: the union of the top n by each measure
  ddsR <- addRobustResiduals(dds)
  topR <- topOutlierSamples(ddsR, n=2)
  expect_true(nrow(topR) >= 2 && nrow(topR) <= 4)
  expect_true(all(c("robustTotal", "robustLarge", "robustDropout") %in% names(topR)))
  allR <- topOutlierSamples(ddsR)
  expect_true(all(topR$sample %in% head(allR$sample[order(-allR$robustTotal)], 2) |
                  topR$sample %in% head(allR$sample, 2)))
  expect_error(topOutlierSamples(1:3))
  expect_error(topOutlierSamples(dds, n=0))
  # covariates are right justified in the printed table
  dds$batch <- rep(c(1.5, 22.25), 15)
  design(dds) <- ~ batch + condition
  txt <- capture.output(print(detectOutliers(addRobustResiduals(suppressWarnings(suppressMessages(DESeq(dds, quiet=TRUE)))))))
  hdr <- grep("^  sample +batch", txt, value=TRUE)
  expect_length(hdr, 1)
  rows <- grep("^  sample[0-9]", txt, value=TRUE)
  endOfBatch <- regexpr("batch", hdr) + 4
  # every value ends under the last letter of the column name, and not later
  expect_true(all(substr(rows, endOfBatch, endOfBatch) != " "))
  expect_true(all(substr(rows, endOfBatch + 1, endOfBatch + 1) == " "))
})

##############################################################################
# Robust residuals: huberRegression, addRobustResiduals, pcaRobustResiduals
##############################################################################

test_that("huberRegression is robust and handles numeric covariates", {
  set.seed(2)
  m <- 20; n <- 50
  x <- rnorm(m)
  X <- cbind(1, x)
  Y <- matrix(rnorm(n * m, sd=.2), n, m) + outer(rep(6, n), rep(1, m)) + outer(rep(.8, n), x)
  Yc <- Y; Yc[1:10, 3] <- Yc[1:10, 3] + 4
  fit <- huberRegression(Yc, X, alpha0=.05)
  ols <- Yc %*% X %*% solve(crossprod(X))
  slope <- function(F) (F[,which.max(x)] - F[,which.min(x)]) / (max(x) - min(x))
  expect_lt(mean(abs(slope(fit$fitted) - .8)), mean(abs(slope(ols %*% t(X)) - .8)))
  expect_equal(dim(fit$scale), dim(Y))
  # intercept only: recovers the center despite a large outlier
  f1 <- huberRegression(Yc, matrix(1, m, 1), alpha0=.05)
  expect_lt(max(abs(f1$fitted[1:10, 1] - 6)), .5)
})

test_that("huberRegression fast path for block designs matches the general fit", {
  set.seed(5)
  g <- factor(rep(c("a","b","c"), c(5, 4, 6)))
  X <- model.matrix(~ g)
  Y <- matrix(rnorm(40 * 15, 6, .3), 40, 15); Y[1:10, 2] <- Y[1:10, 2] + 3; Y[11:20, 7] <- Y[11:20, 7] - 3
  fast <- huberRegression(Y, X, alpha0=.05)
  slow <- huberRegression(Y, X, alpha0=.05, fast=FALSE)
  expect_equal(unname(fast$fitted), unname(slow$fitted), tolerance=1e-5)
  expect_equal(unname(fast$scale), unname(slow$scale), tolerance=1e-5)
  # not a block design: more cells than parameters
  X2 <- cbind(1, rnorm(15))
  expect_equal(unname(huberRegression(Y, X2, .05)$fitted), unname(huberRegression(Y, X2, .05, fast=FALSE)$fitted))
})

test_that("the dispersion for robust residuals is the median gene-wise estimate for high count genes", {
  dds <- sharedOutlierData()
  bm <- mcols(dds)$baseMean
  expect_equal(asymptoticDispersion(dds),
               median(mcols(dds)$dispGeneEst[bm >= median(bm)]))
  # not inflated by genes with outliers, unlike the mean of the trend
  expect_lt(asymptoticDispersion(dds), .2)
  expect_equal(asymptoticDispersion(makeExampleDESeqDataSet(n=10, m=6)), 0)
  expect_error(addRobustResiduals(estimateSizeFactors(makeExampleDESeqDataSet(n=10, m=6))), "not found")
})

test_that("addRobustResiduals finds positive and negative outliers", {
  dds <- sharedOutlierData()
  expect_false("robustPearson" %in% names(detectOutliers(dds)))
  ddsR <- addRobustResiduals(dds)
  expect_true(all(c("log2Counts","log2FittedMestimator","robustPearson") %in% assayNames(ddsR)))
  expect_equal(dim(assays(ddsR)[["robustPearson"]]), dim(dds))
  r <- assays(ddsR)[["robustPearson"]]
  truth <- assays(ddsR)[["trueOutlierLog2FC"]]
  expect_lt(mean(abs(r[truth == 0]) > 3, na.rm=TRUE), .02)
  for (d in c(-1, 1)) {
    i <- which(sign(truth) == d & !is.na(r))
    expect_gt(mean(sign(r[i]) == d & abs(r[i]) > 3), .7)
  }
  out <- detectOutliers(ddsR)
  expect_equal(out$robustCutoff, 3)
  expect_equal(length(out$robustNegativePerSample), ncol(dds))
  expect_equal(out$robustPositivePerSample, setNames(as.integer(colSums(!is.na(r) & r > 3)), colnames(dds)))
  # the Cook's part is unchanged
  expect_equal(out$outlierPerSample, detectOutliers(dds)$outlierPerSample)
  # min count filter and all zero rows
  fit <- assays(ddsR)[["log2FittedMestimator"]]
  expect_true(all(is.na(r[!is.na(fit) & 2^fit - 1 < 5])))
  expect_error(addRobustResiduals(makeExampleDESeqDataSet(n=10, m=6)), "design matrix")
})

test_that("addRobustResiduals works with numeric covariates and factors", {
  set.seed(3)
  dds <- makeExampleDESeqDataSet(n=300, m=12, interceptMean=8)
  dds$ruv <- rnorm(12)
  design(dds) <- ~ ruv + condition
  dds <- DESeq(dds, quiet=TRUE)
  ddsR <- addRobustResiduals(dds)
  r <- assays(ddsR)[["robustPearson"]]
  expect_false(all(is.na(r)))
  expect_true(all(abs(r[!is.na(r)]) < 10))
  expect_equal(unname(detectOutliers(ddsR)$robustCutoff), 3)
  # unbalanced groups with fewer than 3 samples are fine
  dds2 <- makeExampleDESeqDataSet(n=100, m=7, interceptMean=8)
  dds2$condition <- factor(c(rep("A",5), "B", "B")); dds2$batch <- NULL
  dds2 <- DESeq(dds2, quiet=TRUE)
  expect_false(all(is.na(assays(addRobustResiduals(dds2))[["robustPearson"]][,6:7])))
})

test_that("pcaRobustResiduals works", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=200, m=12, interceptMean=7,
                                 outliers=list(geneFrac=.3, sampleSD=1.5))
  dds <- suppressWarnings(DESeq(dds, quiet=TRUE))
  expect_error(pcaRobustResiduals(dds), "addRobustResiduals")
  dds <- addRobustResiduals(dds)
  pc <- pcaRobustResiduals(dds)
  expect_equal(dim(pc), c(12, 4))
  expect_equal(rownames(pc), colnames(dds))
  pv <- attr(pc, "percentVar")
  expect_equal(length(pv), 4)
  expect_true(all(diff(pv) <= 0) && all(pv > 0) && sum(pv) <= 1)
  expect_equal(ncol(pcaRobustResiduals(dds, n=2)), 2)
  expect_equal(ncol(pcaRobustResiduals(dds, n=100)), 12)
  expect_error(pcaRobustResiduals(dds, n=0))
})

##############################################################################
# Plots: plotOutlierGene and plotOutlierECDF
##############################################################################

test_that("plotOutlierGene works", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=20, interceptMean=8, interceptSD=1,
                                 dispMeanRel=function(x) 0.05, betaSD=1, deFrac=.2)
  counts(dds)[1,3] <- 200000L
  counts(dds)[2,c(2,5)] <- 0L
  dds <- DESeq(dds, quiet=TRUE)
  # returns data, with a message about its scale
  expect_message(d <- plotOutlierGene(dds, 1, returnData=TRUE), "log2\\(normalized count \\+ 1\\) scale")
  expect_equal(nrow(d), 20)
  expect_true(all(c("sample","group","normalizedCount","y","center","scale","deviation","outlier") %in% names(d)))
  expect_equal(d$sample[d$outlier], "sample3")
  expect_true(d$deviation[d$sample == "sample3"] > 5)
  # robust center is not pulled by the outlier: close to the median of the group
  expect_equal(d$center[d$sample == "sample3"], median(d$y[d$group == "A"]), tolerance=.2)
  # gene by name, and drop-outs
  d2 <- suppressMessages(plotOutlierGene(dds, "gene2", returnData=TRUE))
  expect_true(all(d2$deviation[d2$sample %in% c("sample2","sample5")] < -3))
  expect_true(all(d2$outlier[d2$sample %in% c("sample2","sample5")]))
  # plot: the y-axis is labeled in normalized counts at log2(count + 1),
  # and outliers are labeled with their normalized count
  p <- plotOutlierGene(dds, 1)
  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$y, "normalized count (log scale)")
  yscale <- p$scales$get_scales("y")
  expect_equal(yscale$breaks, log2(as.numeric(gsub(",", "", yscale$labels)) + 1))
  lab <- p$layers[[4]]$data$countLabel
  expect_equal(lab, paste0("sample3 (", format(round(d$normalizedCount[d$outlier]), big.mark=",", trim=TRUE), ")"))
  expect_s3_class(plotOutlierGene(dds, "gene2", k=2), "ggplot")
  # more than one grouping variable
  dds$batch <- factor(rep(1:2, 10))
  d3 <- suppressMessages(plotOutlierGene(dds, 1, intgroup=c("condition","batch"), returnData=TRUE))
  expect_equal(nlevels(d3$group), 4)
  # without dispersions or Cook's distance
  dds0 <- estimateSizeFactors(makeExampleDESeqDataSet(n=10, m=10))
  expect_s3_class(plotOutlierGene(dds0, 1), "ggplot")
  # errors
  expect_error(plotOutlierGene(dds, "nope"), "not found")
  expect_error(plotOutlierGene(dds, 1000))
  expect_error(plotOutlierGene(dds, 1:2))
  expect_error(plotOutlierGene(dds, 1, intgroup="foo"), "intgroup")
  expect_error(plotOutlierGene(dds, 1, k=-1))
})

test_that("plotOutlierGene with facetBy uses the design-based fit", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=40, interceptMean=8, interceptSD=1,
                                 dispMeanRel=function(x) 0.05, betaSD=1, deFrac=.2,
                                 batchEffect=list(effectSD=1))
  counts(dds)[1,7] <- 200000L
  design(dds) <- ~batch + condition
  dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
  d <- suppressMessages(plotOutlierGene(dds, 1, facetBy="batch", returnData=TRUE))
  expect_equal(nrow(d), 40)
  expect_equal(nlevels(d$bin), 4)
  expect_true("bin" %in% names(d))
  expect_true("sample7" %in% d$sample[d$outlier])
  expect_true(d$deviation[d$sample == "sample7"] > 5)
  # the fit follows the batch variable: center varies within a group
  expect_true(sd(d$center[d$group == "A"]) > 0)
  # matches the fit of addRobustResiduals()
  dds <- addRobustResiduals(dds)
  dd <- d[match(colnames(dds), d$sample),]
  expect_equal(unname(dd$center), unname(assays(dds)[["log2FittedMestimator"]][1,]))
  expect_s3_class(plotOutlierGene(dds, 1, facetBy="batch", nbins=3), "ggplot")
  # no bin column without facetBy
  expect_false("bin" %in% names(suppressMessages(plotOutlierGene(dds, 1, returnData=TRUE))))
  expect_error(plotOutlierGene(dds, 1, facetBy="condition"), "numeric")
  expect_error(plotOutlierGene(dds, 1, facetBy="foo"), "numeric")
  expect_error(plotOutlierGene(dds, 1, facetBy="batch", nbins=1))
})

test_that("plotOutlierECDF works", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=300, m=20, interceptMean=7, interceptSD=1.5,
                                 outliers=list(geneFrac=.3, sampleSD=1.5))
  dds <- suppressWarnings(DESeq(dds, quiet=TRUE))
  info <- plotOutlierECDF(dds, nLabel=5, returnData=TRUE)
  expect_equal(nrow(info), 20)
  expect_equal(names(info), c("sample", "tailQuantile", "logZScore", "labeled"))
  expect_equal(sum(info$labeled), 5)
  # the labeled samples have the largest quantiles
  expect_true(min(info$tailQuantile[info$labeled]) >= max(info$tailQuantile[!info$labeled]))
  # logZScore is on the log scale
  lq <- log(info$tailQuantile)
  expect_equal(info$logZScore, (lq - median(lq)) / mad(lq))
  expect_equal(sum(plotOutlierECDF(dds, nLabel=2, returnData=TRUE)$labeled), 2)
  expect_equal(sum(plotOutlierECDF(dds, nLabel=0, returnData=TRUE)$labeled), 0)
  expect_s3_class(plotOutlierECDF(dds), "ggplot")
  expect_s3_class(plotOutlierECDF(dds, lines=FALSE), "ggplot")
  expect_s3_class(plotOutlierECDF(dds, labels=FALSE), "ggplot")
  expect_error(plotOutlierECDF(dds, lines="yes"))
  expect_s3_class(plotOutlierECDF(dds, cutoff=5, nLabel=0), "ggplot")
  expect_error(plotOutlierECDF(makeExampleDESeqDataSet(n=10, m=6)), "Cook")
  expect_error(plotOutlierECDF(dds, prob=2))
  expect_error(plotOutlierECDF(dds, maxLabel=0))
  # robust residuals
  expect_error(plotOutlierECDF(dds, type="robust"), "addRobustResiduals")
  ddsR <- addRobustResiduals(dds)
  infoR <- plotOutlierECDF(ddsR, type="robust", nLabel=5, returnData=TRUE)
  expect_equal(nrow(infoR), 20)
  expect_equal(sum(infoR$labeled), 5)
  expect_s3_class(plotOutlierECDF(ddsR, type="robust"), "ggplot")
  expect_s3_class(plotOutlierECDF(ddsR, type="robust", cutoff=4, nLabel=0), "ggplot")
  # the sample with the most Cook's outliers is among the most extreme by robust residuals too
  expect_true(infoR$sample[which.max(infoR$tailQuantile)] %in% info$sample[info$labeled])
})

test_that("plotOutlierECDF chooses the samples to label automatically", {
  dds <- sharedOutlierData()
  dds <- addRobustResiduals(dds)
  for (type in c("cooks", "robust")) {
    info <- plotOutlierECDF(dds, type=type, returnData=TRUE)
    expect_equal(sum(info$labeled), sum(info$logZScore > 3))
    expect_true(all(info$logZScore[info$labeled] > 3))
    expect_true(sum(info$labeled) >= 1)
    # a lower cutoff labels at least as many
    expect_gte(sum(plotOutlierECDF(dds, type=type, zCutoff=1, maxLabel=30, returnData=TRUE)$labeled),
               sum(info$labeled))
  }
  # the cap gives a message, and labels the most extreme samples
  expect_message(capped <- plotOutlierECDF(dds, zCutoff=0, maxLabel=3, returnData=TRUE),
                 "capped at 3 samples")
  expect_equal(sum(capped$labeled), 3)
  expect_equal(sort(capped$sample[capped$label]),
               sort(capped$sample[order(-capped$logZScore)[1:3]]))
  expect_message(plotOutlierECDF(dds, zCutoff=0, maxLabel=3), "capped at 3")
  # no message below the cap, or with a manual choice
  expect_silent(plotOutlierECDF(dds, returnData=TRUE))
  expect_silent(plotOutlierECDF(dds, nLabel=12, maxLabel=3, returnData=TRUE))
  # without outliers, no sample is labeled, and the plot says so
  set.seed(2)
  null <- suppressMessages(DESeq(makeExampleDESeqDataSet(n=1000, m=30, interceptMean=7, interceptSD=1.5), quiet=TRUE))
  expect_equal(sum(plotOutlierECDF(null, returnData=TRUE)$labeled), 0)
  expect_match(plotOutlierECDF(null)$labels$subtitle, "no sample stands out")
  expect_null(plotOutlierECDF(dds)$labels$subtitle)
})

##############################################################################
# Simulation: makeExampleDESeqDataSet with outliers, DE genes and batch
##############################################################################

test_that("makeExampleDESeqDataSet simulates outliers", {
  # no outliers by default, and the random stream is unchanged
  set.seed(1)
  dds0 <- makeExampleDESeqDataSet(n=200, m=10)
  set.seed(1)
  dds1 <- makeExampleDESeqDataSet(n=200, m=10, outliers=NULL)
  set.seed(1)
  dds2 <- makeExampleDESeqDataSet(n=200, m=10, outliers=FALSE)
  expect_identical(counts(dds0), counts(dds1))
  expect_identical(counts(dds0), counts(dds2))
  expect_false(any(c("originalCounts","trueOutlierLog2FC") %in% assayNames(dds0)))
  expect_false("outlierRate" %in% names(colData(dds0)))
  # reference using the same simulation steps as before
  set.seed(1)
  beta <- cbind(rnorm(200,4,2),rnorm(200,0,0))
  disp <- 4/(2^beta[,1]) + .1
  x <- model.matrix(~ factor(rep(c("A","B"),each=5)))
  mu <- t(2^(x %*% t(beta)))
  ref <- matrix(rnbinom(10*200, mu=mu, size=1/disp), ncol=10)
  expect_equivalent(counts(dds0), ref)

  # outliers
  set.seed(2)
  n <- 400; m <- 12
  dds <- makeExampleDESeqDataSet(n=n, m=m, outliers=TRUE)
  expect_true(all(c("originalCounts","trueOutlierLog2FC") %in% assayNames(dds)))
  par <- DESeq2:::defaultOutlierParams()
  tr <- assays(dds)[["trueOutlierLog2FC"]]
  orig <- assays(dds)[["originalCounts"]]
  expect_equal(dim(tr), dim(dds))
  # fixed number of outlier genes, 1 to m outlier samples per gene
  nPerGene <- rowSums(tr != 0)
  expect_equal(sum(nPerGene > 0), round(par$geneFrac * n))
  expect_true(all(nPerGene[nPerGene > 0] >= 1 & nPerGene[nPerGene > 0] <= m))
  # outlier type is fixed per sample
  expect_true(is.factor(dds$outlierType))
  expect_equal(levels(dds$outlierType), c("positive","negative"))
  expectedSign <- ifelse(dds$outlierType == "positive", 1, -1)
  for (j in seq_len(m)) {
    expect_true(all(sign(tr[tr[,j] != 0, j]) == expectedSign[j]))
  }
  # counts are only changed at outliers
  expect_true(all((counts(dds) == orig)[tr == 0]))
  expect_true(all(is.integer(counts(dds)), is.integer(orig)))
  # per-sample rates
  rate <- colData(dds)$outlierRate
  expect_equal(length(rate), m)
  expect_true(all(rate > 0))
  expect_equal(sum(rate), par$geneFrac * par$meanSamplesGeometric)
  # size of outliers
  expect_true(abs(median(log(abs(tr[tr != 0]))) - log(par$sizeLog2)) < .3)

  # overriding parameters
  set.seed(3)
  dds <- makeExampleDESeqDataSet(n=n, m=m, outliers=list(geneFrac=.1, sampleSD=0, meanSamplesGeometric=1))
  tr <- assays(dds)[["trueOutlierLog2FC"]]
  expect_equal(sum(rowSums(tr != 0) > 0), 40)
  expect_true(all(rowSums(tr != 0) <= 1))
  expect_equal(colData(dds)$outlierRate, rep(.1/m, m))
  # positive or negative outliers only
  set.seed(3)
  dds <- makeExampleDESeqDataSet(n=n, m=m, outliers=list(positiveFrac=1))
  expect_true(all(dds$outlierType == "positive"))
  expect_true(all(assays(dds)[["trueOutlierLog2FC"]] >= 0))
  dds <- makeExampleDESeqDataSet(n=n, m=m, outliers=list(positiveFrac=0))
  expect_true(all(dds$outlierType == "negative"))
  expect_true(all(assays(dds)[["trueOutlierLog2FC"]] <= 0))
  set.seed(3)
  dds <- makeExampleDESeqDataSet(n=n, m=m, outliers=list(geneFrac=0))
  expect_true(all(assays(dds)[["trueOutlierLog2FC"]] == 0))
  expect_identical(counts(dds), assays(dds)[["originalCounts"]])

  # errors
  expect_error(makeExampleDESeqDataSet(outliers=list(foo=1)), "unknown")
  expect_error(makeExampleDESeqDataSet(outliers=list(geneFrac=2)))
  expect_error(makeExampleDESeqDataSet(outliers=list(meanSamplesGeometric=.5)))
  expect_error(makeExampleDESeqDataSet(outliers=list(positiveFrac=1.5)))
  expect_error(makeExampleDESeqDataSet(outliers="yes"))
  expect_error(makeExampleDESeqDataSet(outliers=list(sizeLog2="a")), "single finite")

  # detectOutliers finds strong outliers and few others
  set.seed(4)
  dds <- makeExampleDESeqDataSet(n=500, m=20, interceptMean=8, interceptSD=1,
                                 dispMeanRel=function(x) 0.05,
                                 outliers=list(geneFrac=.1, sizeLog2=6, sampleSD=0, positiveFrac=1))
  dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
  tr <- assays(dds)[["trueOutlierLog2FC"]]
  isOut <- rowSums(tr != 0) > 0
  # genes with 1 or 2 outlier counts: with more, the outliers pull up the fitted
  # mean of their group, and no single count has a large Cook's distance
  fewOut <- isOut & rowSums(tr != 0) <= 2
  flagged <- mcols(dds)$maxCooks > detectOutliers(dds)$cooksCutoff
  expect_true(mean(flagged[fewOut], na.rm=TRUE) > .8)
  expect_true(mean(flagged[!isOut], na.rm=TRUE) < .05)

  # Cook's distance is much less sensitive to negative outliers (drop-outs)
  set.seed(4)
  dds <- makeExampleDESeqDataSet(n=500, m=20, interceptMean=8, interceptSD=1,
                                 dispMeanRel=function(x) 0.05,
                                 outliers=list(geneFrac=.1, sizeLog2=6, sampleSD=0, positiveFrac=0))
  dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
  isOut <- rowSums(assays(dds)[["trueOutlierLog2FC"]] != 0) > 0
  flagged <- mcols(dds)$maxCooks > detectOutliers(dds)$cooksCutoff
  expect_true(mean(flagged[isOut], na.rm=TRUE) < .2)
})

test_that("makeExampleDESeqDataSet simulates a fraction of DE genes", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=1000, m=20, betaSD=1, deFrac=0.05)
  expect_equal(sum(mcols(dds)$trueBeta != 0), 50)
  # default: all genes have a beta
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=1000, m=20, betaSD=1)
  expect_true(all(mcols(dds)$trueBeta != 0))
  # same stream as before when deFrac is 1
  set.seed(1)
  dds2 <- makeExampleDESeqDataSet(n=1000, m=20, betaSD=1, deFrac=1)
  expect_identical(counts(dds), counts(dds2))
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=10, betaSD=1, deFrac=0)
  expect_true(all(mcols(dds)$trueBeta == 0))
  expect_error(makeExampleDESeqDataSet(deFrac=1.5))
  expect_error(makeExampleDESeqDataSet(deFrac=-1))
})

test_that("makeExampleDESeqDataSet simulates a batch variable", {
  # no batch by default
  set.seed(1)
  dds0 <- makeExampleDESeqDataSet(n=200, m=10)
  set.seed(1)
  dds1 <- makeExampleDESeqDataSet(n=200, m=10, batchEffect=NULL)
  expect_identical(counts(dds0), counts(dds1))
  expect_false("batch" %in% names(colData(dds0)))
  expect_false("trueBatchBeta" %in% names(mcols(dds0)))

  set.seed(2)
  n <- 400; m <- 40
  dds <- makeExampleDESeqDataSet(n=n, m=m, betaSD=1, deFrac=.1, batchEffect=TRUE)
  par <- DESeq2:::defaultBatchParams()
  expect_true(is.numeric(dds$batch) && length(dds$batch) == m)
  expect_equal(design(dds), ~condition)
  # exactly round(geneFrac * n) genes are affected
  expect_equal(sum(mcols(dds)$trueBatchBeta != 0), round(par$geneFrac * n))
  # batch is associated with condition
  big <- makeExampleDESeqDataSet(n=10, m=400, batchEffect=list(shift=1.5))
  expect_equal(mean(big$batch[big$condition == "B"]) - mean(big$batch[big$condition == "A"]),
               1.5, tolerance=.2)
  expect_true(cor(big$batch, as.integer(big$condition)) > .3)
  # the descriptions are filled in
  expect_equal(nrow(mcols(colData(dds))), ncol(colData(dds)))
  # strong batch effects cause false positives, which adjusting for batch removes
  set.seed(3)
  dds <- makeExampleDESeqDataSet(n=500, m=40, interceptMean=7, interceptSD=1.5, betaSD=.75, deFrac=.05,
                                 batchEffect=list(shift=2, effectSD=.75))
  null <- mcols(dds)$trueBeta == 0
  dds <- DESeq(dds, quiet=TRUE)
  fp1 <- sum(results(dds)$padj[null] < .1, na.rm=TRUE)
  design(dds) <- ~batch + condition
  dds <- DESeq(dds, quiet=TRUE)
  fp2 <- sum(results(dds)$padj[null] < .1, na.rm=TRUE)
  expect_true(fp1 > 50)
  expect_true(fp2 < 15)

  # together with outliers
  set.seed(4)
  dds <- makeExampleDESeqDataSet(n=200, m=12, batchEffect=TRUE, outliers=TRUE)
  expect_true(all(c("condition","batch","outlierRate","outlierType") %in% names(colData(dds))))
  expect_equal(nrow(mcols(colData(dds))), 4)
  expect_true(all(c("originalCounts","trueOutlierLog2FC") %in% assayNames(dds)))

  # errors
  expect_error(makeExampleDESeqDataSet(batchEffect=list(foo=1)), "unknown")
  expect_error(makeExampleDESeqDataSet(batchEffect=list(geneFrac=2)))
  expect_error(makeExampleDESeqDataSet(batchEffect=list(effectSD=-1)))
  expect_error(makeExampleDESeqDataSet(batchEffect="yes"))
})
