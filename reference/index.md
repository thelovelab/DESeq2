# Package index

## Package overview

An overview of the package, which is designed for normalization,
visualization, and differential analysis of count data. It uses
empirical Bayes techniques to estimate priors for log2 fold changes and
dispersions, and to calculate posterior estimates of these quantities.

- [`DESeq2`](https://thelovelab.github.io/DESeq2/reference/DESeq2-package.md)
  [`DESeq2-package`](https://thelovelab.github.io/DESeq2/reference/DESeq2-package.md)
  : DESeq2 package for differential analysis of count data

## Main analysis

The core differential expression workflow.
[`DESeq()`](https://thelovelab.github.io/DESeq2/reference/DESeq.md) runs
the standard steps (size factors, dispersion estimation, and testing) on
a `DESeqDataSet`.
[`results()`](https://thelovelab.github.io/DESeq2/reference/results.md)
extracts a table of log2 fold changes and adjusted p-values for a chosen
contrast, and
[`lfcShrink()`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md)
provides shrunken log2 fold changes for ranking and visualization.
[`summary()`](https://rdrr.io/r/base/summary.html) and `show()` report
on the resulting `DESeqResults`.

- [`DESeq()`](https://thelovelab.github.io/DESeq2/reference/DESeq.md) :
  Differential expression analysis based on the Negative Binomial
  (a.k.a. Gamma-Poisson) distribution
- [`results()`](https://thelovelab.github.io/DESeq2/reference/results.md)
  [`resultsNames()`](https://thelovelab.github.io/DESeq2/reference/results.md)
  [`removeResults()`](https://thelovelab.github.io/DESeq2/reference/results.md)
  : Extract results from a DESeq analysis
- [`lfcShrink()`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md)
  : Shrink log2 fold changes
- [`summary(`*`<DESeqResults>`*`)`](https://thelovelab.github.io/DESeq2/reference/summary.md)
  : Summarize DESeq results
- [`show(`*`<DESeqResults>`*`)`](https://thelovelab.github.io/DESeq2/reference/show.md)
  : Show method for DESeqResults objects

## Data objects

Classes and constructors. A `DESeqDataSet` holds counts, sample
information, and a design formula, and can be built from a count matrix,
a `SummarizedExperiment`, or imported quantification data.
`DESeqResults` and `DESeqTransform` store the output of testing and of
transformations.
[`makeExampleDESeqDataSet()`](https://thelovelab.github.io/DESeq2/reference/makeExampleDESeqDataSet.md)
simulates data for examples, and
[`collapseReplicates()`](https://thelovelab.github.io/DESeq2/reference/collapseReplicates.md)
sums technical replicates.

- [`DESeqDataSet()`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
  [`DESeqDataSetFromMatrix()`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
  [`DESeqDataSetFromHTSeqCount()`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
  [`DESeqDataSetFromTximport()`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
  : DESeqDataSet object and constructors
- [`DESeqResults()`](https://thelovelab.github.io/DESeq2/reference/DESeqResults.md)
  : DESeqResults object and constructor
- [`DESeqTransform()`](https://thelovelab.github.io/DESeq2/reference/DESeqTransform.md)
  : DESeqTransform object and constructor
- [`makeExampleDESeqDataSet()`](https://thelovelab.github.io/DESeq2/reference/makeExampleDESeqDataSet.md)
  : Make a simulated DESeqDataSet
- [`collapseReplicates()`](https://thelovelab.github.io/DESeq2/reference/collapseReplicates.md)
  : Collapse technical replicates in a RangedSummarizedExperiment or
  DESeqDataSet

## Accessors

Get and set slots of DESeq2 objects: counts (raw and normalized), the
design formula, size factors or gene-specific normalization factors,
dispersion estimates and the fitted dispersion function, the prior
information stored in results, and the matrix of model coefficients.

- [`counts(`*`<DESeqDataSet>`*`)`](https://thelovelab.github.io/DESeq2/reference/counts.md)
  [`` `counts<-`( ``*`<DESeqDataSet>`*`,`*`<matrix>`*`)`](https://thelovelab.github.io/DESeq2/reference/counts.md)
  : Accessors for the 'counts' slot of a DESeqDataSet object.
- [`design(`*`<DESeqDataSet>`*`)`](https://thelovelab.github.io/DESeq2/reference/design.md)
  [`` `design<-`( ``*`<DESeqDataSet>`*`,`*`<formula>`*`)`](https://thelovelab.github.io/DESeq2/reference/design.md)
  [`` `design<-`( ``*`<DESeqDataSet>`*`,`*`<matrix>`*`)`](https://thelovelab.github.io/DESeq2/reference/design.md)
  : Accessors for the 'design' slot of a DESeqDataSet object.
- [`sizeFactors(`*`<DESeqDataSet>`*`)`](https://thelovelab.github.io/DESeq2/reference/sizeFactors.md)
  [`` `sizeFactors<-`( ``*`<DESeqDataSet>`*`,`*`<numeric>`*`)`](https://thelovelab.github.io/DESeq2/reference/sizeFactors.md)
  : Accessor functions for the 'sizeFactors' information in a
  DESeqDataSet object.
- [`normalizationFactors()`](https://thelovelab.github.io/DESeq2/reference/normalizationFactors.md)
  [`` `normalizationFactors<-`() ``](https://thelovelab.github.io/DESeq2/reference/normalizationFactors.md)
  : Accessor functions for the normalization factors in a DESeqDataSet
  object.
- [`dispersions()`](https://thelovelab.github.io/DESeq2/reference/dispersions.md)
  [`` `dispersions<-`() ``](https://thelovelab.github.io/DESeq2/reference/dispersions.md)
  : Accessor functions for the dispersion estimates in a DESeqDataSet
  object.
- [`dispersionFunction()`](https://thelovelab.github.io/DESeq2/reference/dispersionFunction.md)
  [`` `dispersionFunction<-`() ``](https://thelovelab.github.io/DESeq2/reference/dispersionFunction.md)
  : Accessors for the 'dispersionFunction' slot of a DESeqDataSet
  object.
- [`priorInfo()`](https://thelovelab.github.io/DESeq2/reference/priorInfo.md)
  [`` `priorInfo<-`() ``](https://thelovelab.github.io/DESeq2/reference/priorInfo.md)
  : Accessors for the 'priorInfo' slot of a DESeqResults object.
- [`coef(`*`<DESeqDataSet>`*`)`](https://thelovelab.github.io/DESeq2/reference/coef.md)
  : Extract a matrix of model coefficients/standard errors

## Plots

Diagnostic and exploratory plots.
[`plotCounts()`](https://thelovelab.github.io/DESeq2/reference/plotCounts.md)
shows normalized counts for a single gene by group,
[`plotMA()`](https://thelovelab.github.io/DESeq2/reference/plotMA.md)
shows log2 fold changes against mean expression, and
[`plotDispEsts()`](https://thelovelab.github.io/DESeq2/reference/plotDispEsts.md)
shows the dispersion estimates and fitted trend.
[`plotPCA()`](https://thelovelab.github.io/DESeq2/reference/plotPCA.md)
is used on transformed data, and
[`plotSparsity()`](https://thelovelab.github.io/DESeq2/reference/plotSparsity.md)
is a diagnostic for how concentrated a sample’s counts are in a few
genes, which can indicate data that do not fit the negative binomial
assumption.

- [`plotCounts()`](https://thelovelab.github.io/DESeq2/reference/plotCounts.md)
  : Plot of normalized counts for a single gene
- [`plotDispEsts(`*`<DESeqDataSet>`*`)`](https://thelovelab.github.io/DESeq2/reference/plotDispEsts.md)
  : Plot dispersion estimates
- [`plotMA(`*`<DESeqDataSet>`*`)`](https://thelovelab.github.io/DESeq2/reference/plotMA.md)
  [`plotMA(`*`<DESeqResults>`*`)`](https://thelovelab.github.io/DESeq2/reference/plotMA.md)
  : MA-plot from base means and log fold changes
- [`plotPCA(`*`<DESeqTransform>`*`)`](https://thelovelab.github.io/DESeq2/reference/plotPCA.md)
  : Sample PCA plot for transformed data
- [`plotSparsity()`](https://thelovelab.github.io/DESeq2/reference/plotSparsity.md)
  : Sparsity plot

## Outliers and residuals

Detection and diagnosis of count outliers and of samples with unusual
counts.
[`detectOutliers()`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)
summarizes count outliers identified by Cook’s distance, and is used by
[`DESeq()`](https://thelovelab.github.io/DESeq2/reference/DESeq.md) to
warn when many rows have outliers.
[`addRobustResiduals()`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)
adds robust Pearson residuals on the log scale, which
[`detectOutliers()`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)
then summarizes per sample for counts that are too large or too small.

- [`detectOutliers()`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)
  [`print(`*`<DESeqOutliers>`*`)`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)
  : Detect count outliers
- [`topOutlierSamples()`](https://thelovelab.github.io/DESeq2/reference/topOutlierSamples.md)
  : Samples with the most outliers
- [`addRobustResiduals()`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)
  : Robust Pearson residuals for detecting count outliers
- [`pcaRobustResiduals()`](https://thelovelab.github.io/DESeq2/reference/pcaRobustResiduals.md)
  : PCA of robust Pearson residuals
- [`plotOutlierGene()`](https://thelovelab.github.io/DESeq2/reference/plotOutlierGene.md)
  : Plot counts for a gene with a robust estimate of the expected value
- [`plotOutlierECDF()`](https://thelovelab.github.io/DESeq2/reference/plotOutlierECDF.md)
  : Plot the ECDF of outlier measures for each sample

## Testing

These functions are called internally by
[`DESeq()`](https://thelovelab.github.io/DESeq2/reference/DESeq.md) as
its last step. They are user-facing, but users often don’t need to call
them manually. After size factors and dispersions have been estimated,
[`nbinomWaldTest()`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
(the default, `test="Wald"`) or
[`nbinomLRT()`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md)
(`test="LRT"`) fits the negative binomial GLM and tests the
coefficients. They can also be run on their own on an object that
already has size factors and dispersions. The resulting tests are
summarized with
[`results()`](https://thelovelab.github.io/DESeq2/reference/results.md).

- [`nbinomWaldTest()`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
  : Wald test for the GLM coefficients
- [`nbinomLRT()`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md)
  : Likelihood ratio test (chi-squared test) for GLMs

## Transformations

Transformations of counts for visualization, clustering, and other
downstream methods that work best with roughly constant variance across
the mean.
[`vst()`](https://thelovelab.github.io/DESeq2/reference/vst.md) and
[`varianceStabilizingTransformation()`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md)
apply the variance stabilizing transformation, and
[`rlog()`](https://thelovelab.github.io/DESeq2/reference/rlog.md) the
regularized log
([`vst()`](https://thelovelab.github.io/DESeq2/reference/vst.md) is
recommended over
[`rlog()`](https://thelovelab.github.io/DESeq2/reference/rlog.md) for
speed and stability). The others give normalized or scaled values:
[`normTransform()`](https://thelovelab.github.io/DESeq2/reference/normTransform.md)
(log2 of normalized counts plus a pseudocount),
[`fpm()`](https://thelovelab.github.io/DESeq2/reference/fpm.md) and
[`fpkm()`](https://thelovelab.github.io/DESeq2/reference/fpkm.md), and
[`normalizeGeneLength()`](https://thelovelab.github.io/DESeq2/reference/normalizeGeneLength.md).

- [`vst()`](https://thelovelab.github.io/DESeq2/reference/vst.md) :
  Quickly estimate dispersion trend and apply a variance stabilizing
  transformation
- [`varianceStabilizingTransformation()`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md)
  [`getVarianceStabilizedData()`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md)
  : Apply a variance stabilizing transformation (VST) to the count data
- [`rlog()`](https://thelovelab.github.io/DESeq2/reference/rlog.md)
  [`rlogTransformation()`](https://thelovelab.github.io/DESeq2/reference/rlog.md)
  : Apply a 'regularized log' transformation
- [`normTransform()`](https://thelovelab.github.io/DESeq2/reference/normTransform.md)
  : Normalized counts transformation
- [`fpm()`](https://thelovelab.github.io/DESeq2/reference/fpm.md) : FPM:
  fragments per million mapped fragments
- [`fpkm()`](https://thelovelab.github.io/DESeq2/reference/fpkm.md) :
  FPKM: fragments per kilobase per million mapped fragments
- [`normalizeGeneLength()`](https://thelovelab.github.io/DESeq2/reference/normalizeGeneLength.md)
  : Normalize for gene length

## Estimation

The standard steps of
[`DESeq()`](https://thelovelab.github.io/DESeq2/reference/DESeq.md) are,
in order: `estimateSizeFactors()`, `estimateDispersions()`, and
[`nbinomWaldTest()`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
(or
[`nbinomLRT()`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md),
see Testing above). These are user-facing, but users often don’t need to
call them manually. `estimateSizeFactors()` uses
[`estimateSizeFactorsForMatrix()`](https://thelovelab.github.io/DESeq2/reference/estimateSizeFactorsForMatrix.md)
to compute the size factors. `estimateDispersions()` is composed of
three steps: gene-wise estimates
([`estimateDispersionsGeneEst()`](https://thelovelab.github.io/DESeq2/reference/estimateDispersionsGeneEst.md)),
a fitted dispersion trend
([`estimateDispersionsFit()`](https://thelovelab.github.io/DESeq2/reference/estimateDispersionsGeneEst.md)),
and shrinkage of the gene-wise estimates towards the trend to give the
final MAP estimates
([`estimateDispersionsMAP()`](https://thelovelab.github.io/DESeq2/reference/estimateDispersionsGeneEst.md)).
The last two, and the prior variance used for the shrinkage, are
documented on the same help page as
[`estimateDispersionsGeneEst()`](https://thelovelab.github.io/DESeq2/reference/estimateDispersionsGeneEst.md).
[`estimateBetaPriorVar()`](https://thelovelab.github.io/DESeq2/reference/estimateBetaPriorVar.md)
is used by
[`nbinomWaldTest()`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
when a prior on the log2 fold changes is requested (`betaPrior=TRUE`).
Outlier detection and robust residuals are documented in the Outliers
and residuals section.

- [`estimateSizeFactors(`*`<DESeqDataSet>`*`)`](https://thelovelab.github.io/DESeq2/reference/estimateSizeFactors.md)
  :

  Estimate the size factors for a `DESeqDataSet`

- [`estimateSizeFactorsForMatrix()`](https://thelovelab.github.io/DESeq2/reference/estimateSizeFactorsForMatrix.md)
  : Low-level function to estimate size factors with robust regression.

- [`estimateDispersions(`*`<DESeqDataSet>`*`)`](https://thelovelab.github.io/DESeq2/reference/estimateDispersions.md)
  : Estimate the dispersions for a DESeqDataSet

- [`estimateDispersionsGeneEst()`](https://thelovelab.github.io/DESeq2/reference/estimateDispersionsGeneEst.md)
  [`estimateDispersionsFit()`](https://thelovelab.github.io/DESeq2/reference/estimateDispersionsGeneEst.md)
  [`estimateDispersionsMAP()`](https://thelovelab.github.io/DESeq2/reference/estimateDispersionsGeneEst.md)
  [`estimateDispersionsPriorVar()`](https://thelovelab.github.io/DESeq2/reference/estimateDispersionsGeneEst.md)
  : Low-level functions to fit dispersion estimates

- [`estimateBetaPriorVar()`](https://thelovelab.github.io/DESeq2/reference/estimateBetaPriorVar.md)
  [`estimateMLEForBetaPriorVar()`](https://thelovelab.github.io/DESeq2/reference/estimateBetaPriorVar.md)
  : Steps for estimating the beta prior variance

## Deconvolution

[`unmix()`](https://thelovelab.github.io/DESeq2/reference/unmix.md)
estimates the contributions of pure components (e.g. reference profiles
for tissues or cell types) to mixed samples, by numerical optimization.
The components are added on the scale of gene expression (normalized
counts or TPMs), and the loss is computed in a variance stabilized
space.

- [`unmix()`](https://thelovelab.github.io/DESeq2/reference/unmix.md) :
  Unmix samples using loss in a variance stabilized space
