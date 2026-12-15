context("outlier")
test_that("outlier filtering works as expected", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=12, dispMeanRel = function(x) 4/x + .5)
  counts(dds)[1,] <- rep(0L, 12)
  counts(dds)[2,] <- c(100000L, rep(10L, 11))
  counts(dds)[3,] <- c(100000L, rep(0L, 11))
  dds0 <- DESeq(dds)
  pval0 <- results(dds0)[1:3,"pvalue"]
  # filtered, including with 6 replicates per group
  expect_true(all(is.na(pval0)))
  # counts untouched, no replacement
  expect_true(all(counts(dds0)==counts(dds)))
  expect_false("replaceCounts" %in% assayNames(dds0))
  # outlier replacement is no longer supported
  expect_error(DESeq(dds, minReplicatesForReplace=6), "no longer supported")
  expect_error(DESeq(dds, minReplicatesForReplace=7), "no longer supported")
  expect_silent(DESeq(dds, minReplicatesForReplace=Inf, quiet=TRUE))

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
      dds <- DESeq(dds, quiet=TRUE, fitType="mean")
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
  dds <- DESeq(dds, test="LRT", reduced=~1)

  # check model matrix standard bug
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=20)
  counts(dds)[1,] <- c(100000L, rep(0L, 19))
  dds <- DESeq(dds, modelMatrixType="standard")
})

test_that("outlier filtering doesn't flag small counts", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=8, dispMeanRel=function(x) 0.01)
  counts(dds)[1,] <- c(0L, 0L, 0L, 100L, 2100L, 2200L, 2300L, 2400L)
  counts(dds)[2:3,1] <- 100000L
  counts(dds)[4,] <- rep(0L, 8)
  dds <- DESeq(dds, fitType="mean")
  res <- results(dds)
  expect_true(!is.na(res$pvalue[1]))
  expect_true(all(is.na(res$pvalue[2:3])))
})

test_that("DESeq warns when many rows have outliers", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=12)
  # add outliers to 30 rows
  counts(dds)[1:30,1] <- 100000L
  expect_warning(DESeq(dds, quiet=TRUE), "many outliers")
  expect_warning(DESeq(dds, warnOutliers=50, quiet=TRUE), NA)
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

test_that("detectOutliers returns outlier statistics", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=12)
  counts(dds)[1:10,3] <- 100000L
  counts(dds)[11,] <- 0L
  dds <- DESeq(dds, quiet=TRUE)
  out <- detectOutliers(dds)
  expect_true(is.list(out))
  expect_equal(out$cooksCutoff, qf(.99, 2, 10))
  expect_equal(out$nOutlierRows, sum(mcols(dds)$maxCooks > out$cooksCutoff, na.rm=TRUE))
  expect_true(out$nOutlierRows >= 10)
  expect_equal(out$nTestedRows, 99L)
  expect_equal(out$fracOutlierRows, out$nOutlierRows / 99)
  expect_true(all(out$samplesEligible))
  expect_equal(out$topSample, colnames(dds)[3])
  expect_equal(unname(out$outlierPerSample[3]), out$nOutlierRows)
  expect_equal(out$topSampleFrac, 1)
  # custom cutoff
  expect_true(detectOutliers(dds, cooksCutoff=Inf)$nOutlierRows == 0)

  # samples in groups with less than 3 replicates are not considered
  dds2 <- makeExampleDESeqDataSet(n=100, m=4)
  counts(dds2)[1:10,1] <- 100000L
  dds2 <- DESeq(dds2, quiet=TRUE)
  expect_equal(detectOutliers(dds2)$nOutlierRows, 0)
  expect_false(any(detectOutliers(dds2)$samplesEligible))

  # groups with 3 to 6 replicates are flagged, as are 7 or more
  for (m in c(6, 14, 20)) {
    dds3 <- makeExampleDESeqDataSet(n=100, m=m)
    counts(dds3)[1,1] <- 100000L
    dds3 <- DESeq(dds3, quiet=TRUE)
    expect_true(is.na(results(dds3)$pvalue[1]))
  }

  # not yet fit, or all samples in small groups
  dds4 <- makeExampleDESeqDataSet(n=100, m=12)
  expect_equal(detectOutliers(dds4)$nOutlierRows, 0)
  expect_error(detectOutliers(1:3))
})
