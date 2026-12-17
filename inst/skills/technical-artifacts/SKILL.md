---
name: deseq2-technical-artifacts
description: Diagnose unmeasured confounding (batch, RUVSeq) and count outliers in a DESeq2 analysis. Use when DESeq() warns about many outliers, p-values look inflated or the p-value histogram is odd, or the user asks about outlier samples, outlier counts, Cook's distance, drop-outs, or batch effects in bulk RNA-seq.
---

# DESeq2: technical artifacts (confounding and count outliers)

Full details are in `vignette("technical-artifacts", package="DESeq2")`. This
is the short version. All functions below are in DESeq2.

Headline: outliers indicate a problem with the model as specified. If
`DESeq()` warns about many outliers, do not proceed to interpret or report
results. Run the diagnostics below and find the cause first.

## 1. Unmeasured confounding

Look for structure in the data that the design does not explain.

- `vsd <- vst(dds, blind=FALSE)`, then `plotPCA(vsd, intgroup="condition")`:
  large spread within a condition along a leading PC is a warning sign.
- Subtract the per-condition mean of `assay(vsd)` and run PCA on what is left.
  If samples within a condition were exchangeable, no PC should stand out.
- The p-value histogram alone is not diagnostic: many problems give the same shape.
- To estimate the variation: `RUVSeq::RUVg(counts(dds), cIdx=controls, k=1)`, with
  controls from spike-ins, known non-changing genes, or empirical controls
  (e.g. the 80% of genes with the largest p-values in a first pass).
  Add the factors `W_1`... to the design, with the condition of interest **last**.
- Check that the estimated factor is associated with a leading PC and with the
  condition (that is why it matters), and that results for the condition are
  not driven by the choice of the number of factors. Estimated factors can
  absorb real signal.

## 2. Count outliers

Workflow:

1. `dds <- DESeq(dds)`. It warns if more than `warnOutliersFraction`
   (default 0.01) of the non-zero rows have an outlier by Cook's distance. With numeric covariates in the design it gives
   a message instead (see below).
2. `out <- detectOutliers(dds)`: prints the number of rows with outliers and the
   samples with the most. `topOutlierSamples(out, n=10)` returns the table
   (all samples if `n` is omitted).
3. `dds <- addRobustResiduals(dds)`: adds the assays `log2Counts`,
   `log2FittedMestimator` and `robustPearson`. It is a Huber M-estimator
   regression on log2 counts with the design matrix, so an outlier does not
   pull the fit towards itself. Unlike Cook's distance it detects counts that are
   too small (drop-outs), and it works with continuous covariates.
   Run `detectOutliers(dds)` again to get the robust per-sample counts
   (rows with |robust residual| > 3, split into large counts and drop-outs).
   About 1% of rows exceed 3 by chance, so this is a baseline for every sample.
4. Plots:
   - `plotOutlierECDF(dds)` and `plotOutlierECDF(dds, type="robust")`: one
     ECDF per sample, zoomed on the upper tail. A sample with more outliers is
     shifted to the right. Samples that stand out are labeled automatically
     (see `?plotOutlierECDF`; `returnData=TRUE` gives the table).
   - `pcaRobustResiduals(dds)` returns the first PCs of the robust residuals
     (samples by PCs, with `attr(, "percentVar")`). Use `pairs()` and color the
     samples labeled in the ECDF plot.
   - `plotOutlierGene(dds, gene)`: normalized counts of one gene with a robust
     center and a +/- `k` (default 3) robust SD band, outliers labeled by sample.
     With a numeric covariate in the design use `facetBy="batch"` (and
     `nbins`): the fit uses the whole design, the panels are quantile bins of the
     variable for display only, and the lines and bands per group are
     approximate (means over samples in the bin).

Notes:

- Cook's distance outliers only set p-values to `NA` in `results()` for samples in
  a group of 3 or more replicates (`results(dds, cooksCutoff=FALSE)` turns this
  off). With continuous covariates no sample is in such a group, so p-values are
  **not** set to `NA`: use the robust residuals to look at the outliers.
- Cook's distance is large only for counts that are too large.
- Many outlier rows concentrated in a few samples suggest sample quality problems.
  Many outliers spread over all samples suggest the model does not fit the data.
- In real data, outliers can be shared by related samples, and some genes are
  bimodal across samples, which is not an isolated outlier.

## Designs with continuous covariates

A numeric variable in the design (e.g. a recorded batch variable) means every
sample has a different design row, so no sample is in a group of 3 or more
replicates. Consequences and what to do:

- `results()` does **not** set p-values to `NA` for outliers, and `detectOutliers()`
  reports `nOutlierRows` as zero. `nLargeCooksRows` counts the rows with a large
  Cook's distance in any sample.
- `DESeq()` gives a message instead of the warning if `fracLargeCooksRows` is
  more than `warnOutliersFraction`. The printed `detectOutliers()` summary says to run
  `addRobustResiduals()` for more detail.
- Run `addRobustResiduals(dds)`: the robust fit uses the full design matrix, so it does not depend on
  groups of replicates, then `detectOutliers(dds)`, `plotOutlierECDF(dds, type="robust")`
  and `pcaRobustResiduals(dds)` as above.
- For single genes, `plotOutlierGene()` by group does not apply, as the expected
  count changes from sample to sample. Use `plotOutlierGene(dds, gene, facetBy="batch")`.
  Flags use each sample's own fit, so a flagged sample can sit close to the drawn band.
- Leaving the covariate out of the design makes samples at its extremes look like
  they have many outliers, so include it when it is measured.

## What to do about outliers

If few genes are affected, the default `results()` behavior is enough. If outliers are
widespread:

1. **Add a covariate to the design** (a measured variable or estimated factors) if it
   explains the large counts: a count that is large without the covariate can be
   unremarkable with it, which reduces its influence on the condition effect and can
   reduce false positives. It does not remove isolated outliers.
2. **Use a different model**: limma-voom (`robust=TRUE` in `eBayes`), or dream for
   repeated measures, which are less affected by single large counts.
3. **Down-weight** outlier counts or samples (observation weights in an assay named
   `"weights"`, see `?nbinomWaldTest`; edgeR `estimateGLMRobustDisp`; limma
   `voomWithQualityWeights`).
4. **Remove samples only for documented, independent quality failures** (RNA integrity,
   mapping rate, library complexity, contamination), decided before looking at which
   genes change, and report it. Many outlier counts is a reason to look at a sample,
   not by itself a reason to remove it. Do not remove samples because of outliers in
   genes of interest.
