context("lfcShrink")
test_that("LFC shrinkage works", {
  
  # testing out various methods for LFC shrinkage
  set.seed(1)
  dds <- makeExampleDESeqDataSet(betaSD=1,n=200,m=20)
  expect_error(lfcShrink(dds, coef=2), "first run")
  dds <- DESeq(dds)
  res <- results(dds, name="condition_B_vs_A")

  # dds and res must match
  idx <- 1:(nrow(dds)/2)
  expect_error(lfcShrink(dds=dds, coef=2, res=res[idx,], type="normal"), "rownames")
  expect_error(lfcShrink(dds=dds, coef=2, res=res[idx,], type="apeglm"), "rownames")

  # some quick contrast tests
  expect_error(lfcShrink(dds=dds, contrast=c("treatment","B","A"), res=res, type="normal"))
  expect_error(lfcShrink(dds=dds, contrast=c("condition","C","A"), res=res, type="normal"))

  # try out various types and ways of specifying coefs
  res.n <- lfcShrink(dds=dds, coef="condition_B_vs_A", res=res, type="normal")
  res.n <- lfcShrink(dds=dds, coef=2, res=res, type="normal")
  res.n <- lfcShrink(dds=dds, coef=2, type="normal")
  res.ape <- lfcShrink(dds=dds, coef=2, type="apeglm")
  res.ash <- lfcShrink(dds=dds, res=res, type="ashr")

  # prior info
  #str(priorInfo(res.n))
  #str(priorInfo(res.ape))
  #str(priorInfo(res.ash))
  
  # ranged versions
  gr.res <- results(dds, name="condition_B_vs_A", format="GRanges")
  expect_error(lfcShrink(dds=dds, coef=2, type="normal", res=gr.res), "GRanges")
  gr.res <- lfcShrink(dds=dds, coef=2, type="normal", format="GRanges")
  gr.res <- lfcShrink(dds=dds, coef=2, type="apeglm", format="GRanges")
  gr.res <- lfcShrink(dds=dds, coef=2, type="ashr", format="GRanges")
  priorInfo(mcols(gr.res)) # still has priorInfo() on the metadata columns

  # plot against true
  ## par(mfrow=c(1,3))
  ## plot(mcols(dds)$trueBeta, res.n$log2FoldChange); abline(0,1,col="red")
  ## plot(mcols(dds)$trueBeta, res.ape$log2FoldChange); abline(0,1,col="red")
  ## plot(mcols(dds)$trueBeta, res.ash$log2FoldChange); abline(0,1,col="red")

  # LFC threshold for "normal" and "apeglm"
  res0 <- results(dds, name="condition_B_vs_A", lfcThreshold=1)
  res.n <- lfcShrink(dds=dds, coef=2, type="normal", lfcThreshold=1)
  res.ape <- lfcShrink(dds=dds, coef=2, type="apeglm", lfcThreshold=1)
  res.ash <- lfcShrink(dds=dds, coef=2, type="ashr", lfcThreshold=1)

  # this doesn't work in R-devel as of June 2019...
  #summary.res <- capture.output({ summary(res.n) })
  #expect_true(any(grepl("1.00", summary.res)))
  
  #plotMA(res0, ylim=c(-4,4), cex=1); abline(h=c(-1,1),col="dodgerblue")
  #plotMA(res.n, ylim=c(-4,4), cex=1); abline(h=c(-1,1),col="dodgerblue")
  #plotMA(res.ape, ylim=c(-4,4), cex=1); abline(h=c(-1,1),col="dodgerblue")
  
  # s-value returned
  res.ape <- lfcShrink(dds=dds, coef=2, type="apeglm", svalue=TRUE)
  expect_true("svalue" %in% names(res.ape))
  res.ash <- lfcShrink(dds=dds, res=res, type="ashr", svalue=TRUE)
  expect_true("svalue" %in% names(res.ash))

  # plotMA works with s-values
  plotMA(res.ape, cex=1)
  plotMA(res.ash, cex=1)
  dev.off()

  # summary works with s-values
  summary.res <- capture.output({ summary(res.ape) })
  summary.res <- capture.output({ summary(res.ash) })
  
  # summary after tresholded results() is correct
  res.thresh <- results(dds, lfcThreshold=1)
  lfc.thresh <- lfcShrink(dds, coef=2, res=res.thresh)
  summary.res <- capture.output({ summary(lfc.thresh) })
  expect_true(grepl("LFC > 1.00",summary.res[4]))

  # list returned
  res.ape <- lfcShrink(dds=dds, coef=2, type="apeglm", returnList=TRUE)
  names(res.ape)
  res.ash <- lfcShrink(dds=dds, res=res, type="ashr", returnList=TRUE)
  names(res.ash)

  # test wrong coef specified
  resInt <- results(dds, name="Intercept")
  expect_error(lfcShrink(dds=dds, coef=2, res=resInt, type="apeglm"))

  # test supplied model.matrix
  full <- model.matrix(~condition, colData(dds))
  dds <- DESeq(dds, full=full)
  res <- results(dds)
  res.normal <- lfcShrink(dds=dds, coef=2, res=res, type="normal")
  res.ape <- lfcShrink(dds=dds, coef=2, res=res, type="apeglm")

  # only running LRT upstream
  dds <- makeExampleDESeqDataSet(m=4, n=200)
  mm <- model.matrix(~condition, colData(dds))
  mm0 <- model.matrix(~1, colData(dds))
  dds <- DESeq(dds, full=mm, reduced=mm0, test="LRT")
  res.normal <- lfcShrink(dds, coef="conditionB", type="normal")

  # only running glmGamPoi
  dds <- makeExampleDESeqDataSet(m=4, n=200)
  dds <- DESeq(dds, test="LRT", reduced=~1,
               fitType="glmGamPoi", quiet=TRUE)
  res <- results(dds)
  expect_error(lfcShrink(dds, coef="conditionB", type="apeglm"), "standard errors")
  
})  

test_that("lfcShrink useReplaced fits on outlier-replaced counts", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=14, betaSD=1)
  counts(dds)[1,] <- c(100000L, rep(10L, 13))
  dds <- DESeq(dds, quiet=TRUE)
  expect_true("replaceCounts" %in% assayNames(dds))
  orig <- counts(dds)
  # same object with the replaced counts swapped in manually
  dds2 <- dds
  counts(dds2) <- assays(dds2)[["replaceCounts"]]
  for (type in c("apeglm","normal")) {
    # default prints a message about mixed count provenance
    expect_message(lfcShrink(dds, coef=2, type=type), "replaced outlier counts")
    expect_silent(res.q <- lfcShrink(dds, coef=2, type=type, quiet=TRUE))
    # default unchanged: same as explicit FALSE
    res.f <- lfcShrink(dds, coef=2, type=type, useReplaced=FALSE, quiet=TRUE)
    expect_equal(res.q, res.f)
    # useReplaced=TRUE equals manual swap
    res.t <- lfcShrink(dds, coef=2, type=type, useReplaced=TRUE, quiet=TRUE)
    res.m <- lfcShrink(dds2, coef=2, type=type, quiet=TRUE)
    expect_equal(res.t$log2FoldChange, res.m$log2FoldChange)
    expect_equal(res.t$lfcSE, res.m$lfcSE)
    expect_false(isTRUE(all.equal(res.t$log2FoldChange[1], res.f$log2FoldChange[1])))
    # caller's object not modified
    expect_identical(counts(dds), orig)
  }
  # no replacement: no message, useReplaced has no effect
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=4)
  dds <- DESeq(dds, quiet=TRUE)
  expect_false("replaceCounts" %in% assayNames(dds))
  msgs <- capture_messages(lfcShrink(dds, coef=2, type="apeglm"))
  expect_false(any(grepl("replaced outlier", msgs)))
  expect_equal(lfcShrink(dds, coef=2, type="apeglm", useReplaced=TRUE, quiet=TRUE),
               lfcShrink(dds, coef=2, type="apeglm", quiet=TRUE))
})

test_that("lfcShrink warns on MLE/shrunken LFC sign discordance after replacement", {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n=100, m=14, betaSD=0)
  # gene1: one huge outlier count in group B, while the remaining counts in B
  # are lower than in A. the replaced-count fit therefore calls gene1
  # significantly down, while the original counts give a positive shrunken LFC
  cts <- counts(dds)
  cts[1,] <- c(rep(100L, 7), 300000L, rep(20L, 6))
  counts(dds) <- cts
  dds0 <- dds
  dds <- DESeq(dds, quiet=TRUE)
  expect_true(mcols(dds)$replace[1])
  res <- results(dds)
  expect_true(res$padj[1] < 0.1)
  expect_true(res$log2FoldChange[1] < 0)

  for (type in c("apeglm","normal")) {
    # the warning fires, and is not suppressed by quiet=TRUE
    expect_warning(res.shr <- lfcShrink(dds, coef=2, type=type, quiet=TRUE),
                   "opposite sign")
    expect_true(res.shr$log2FoldChange[1] > 0)
    # each of the three suggested remedies avoids the warning
    expect_no_warning(lfcShrink(dds, coef=2, type=type, useReplaced=TRUE, quiet=TRUE))
    expect_no_warning(lfcShrink(dds, coef=2, type=type, lfcThreshold=1, quiet=TRUE))
  }
  expect_no_warning(lfcShrink(dds, coef=2, type="apeglm", svalue=TRUE, quiet=TRUE))
  # type='ashr' never refits and so is not checked
  expect_no_warning(lfcShrink(dds, coef=2, type="ashr", quiet=TRUE))
  # with no outlier replacement upstream there is nothing to check
  dds.norep <- DESeq(dds0, minReplicatesForReplace=Inf, quiet=TRUE)
  expect_false("replaceCounts" %in% assayNames(dds.norep))
  expect_no_warning(lfcShrink(dds.norep, coef=2, type="apeglm", quiet=TRUE))

  # replacement without a sign flip: no warning
  set.seed(1)
  dds2 <- makeExampleDESeqDataSet(n=100, m=14, betaSD=1)
  counts(dds2)[1,] <- c(100000L, rep(10L, 13))
  dds2 <- DESeq(dds2, quiet=TRUE)
  expect_true("replaceCounts" %in% assayNames(dds2))
  for (type in c("apeglm","normal")) {
    expect_no_warning(lfcShrink(dds2, coef=2, type=type, quiet=TRUE))
  }
})

