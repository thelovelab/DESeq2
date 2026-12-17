# Robust Pearson residuals for detecting count outliers

Adds assays with robust Pearson residuals of the log counts, which are
used by
[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)
to summarize, for each sample, how often it has counts that are much too
large or much too small. Cook's distance is much less sensitive to
counts that are too small, and the fitted values of the GLM are pulled
towards outliers. Here, the expected value is instead a Huber
M-estimator regression of \\\log_2(\textrm{normalized count} + 1)\\ on
the design matrix of the model (so numeric covariates, e.g. factors of
unwanted variation, are allowed). For a design with only factors, this
is a Huber M-estimator of location within each group of samples (see
[`plotOutlierGene`](https://thelovelab.github.io/DESeq2/reference/plotOutlierGene.md)
for a plot of the same quantities for one gene). The residual is divided
by an approximate standard deviation of the log2 count, \\\sqrt{1/\mu +
\alpha_0}/\log(2)\\, where \\\mu\\ is the fitted normalized count of the
sample (the back-transformed M-estimator fit, so the scale varies by
sample) and \\\alpha_0\\ is a single dispersion for all genes: the
median of the gene-wise dispersion estimates (`dispGeneEst` in `mcols`)
over the genes with `baseMean` above the median, i.e. the dispersion of
a typical gene at high counts. The fitted dispersion trend, including
its `asymptDisp` coefficient, is deliberately not used for this purpose:
the trend is a mean over genes, which is inflated by genes with outliers
(e.g. about 0.2 to 0.3 instead of 0.1 in simulations with outliers in 15
to 30% of genes), while the median is not, as long as less than half of
the genes have outliers. The gene-wise dispersion of the gene itself is
not used as it is inflated by its outliers. Residuals are `NA` for rows
with all zero counts, and where the fitted normalized count is below
`minCount`, as the log of small counts is discrete and the asymptotic
dispersion underestimates the variance at low counts.

## Usage

``` r
addRobustResiduals(object, minCount = 5, k = 1.345)
```

## Arguments

- object:

  a DESeqDataSet object which has already been processed by either
  DESeq, nbinomWaldTest or nbinomLRT (size factors or normalization
  factors, the gene-wise dispersion estimates and the design matrix are
  needed). There must be more samples than design parameters.

- minCount:

  the minimum fitted normalized count (back-transformed from the log2
  scale) for a residual to be reported

- k:

  the tuning constant of the Huber M-estimator

## Value

the object with additional assays: `log2Counts` (log2 of normalized
counts plus one), `log2FittedMestimator` (the M-estimator fit on that
scale), and `robustPearson` (the difference of the two divided by the
scale described above)

## See also

[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md),
[`plotOutlierGene`](https://thelovelab.github.io/DESeq2/reference/plotOutlierGene.md)

## Examples

``` r

set.seed(1)
dds <- makeExampleDESeqDataSet(n=500, m=20, interceptMean=7,
                               outliers=list(geneFrac=.2))
dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
dds <- addRobustResiduals(dds)
out <- detectOutliers(dds)
out$robustPositivePerSample
#>  sample1  sample2  sample3  sample4  sample5  sample6  sample7  sample8 
#>        2        1        0        4        2        0        0        1 
#>  sample9 sample10 sample11 sample12 sample13 sample14 sample15 sample16 
#>        1        1        1        1        2        3        2        1 
#> sample17 sample18 sample19 sample20 
#>        1        1        1        1 
out$robustNegativePerSample
#>  sample1  sample2  sample3  sample4  sample5  sample6  sample7  sample8 
#>        7       11       23        5        4       13       10        5 
#>  sample9 sample10 sample11 sample12 sample13 sample14 sample15 sample16 
#>       55        5       25        6        3        6        7       46 
#> sample17 sample18 sample19 sample20 
#>        2       10        6        5 
```
