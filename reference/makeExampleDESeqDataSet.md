# Make a simulated DESeqDataSet

Constructs a simulated dataset of Negative Binomial data from two
conditions. By default, there are no fold changes between the two
conditions, but this can be adjusted with the `betaSD` argument.

## Usage

``` r
makeExampleDESeqDataSet(
  n = 1000,
  m = 12,
  betaSD = 0,
  interceptMean = 4,
  interceptSD = 2,
  dispMeanRel = function(x) 4/x + 0.1,
  sizeFactors = rep(1, m),
  outliers = NULL,
  deFrac = 1,
  batchEffect = NULL
)
```

## Arguments

- n:

  number of rows

- m:

  number of columns

- betaSD:

  the standard deviation for non-intercept betas, i.e. beta ~
  N(0,betaSD) (for the fraction of genes set by `deFrac`)

- interceptMean:

  the mean of the intercept betas (log2 scale)

- interceptSD:

  the standard deviation of the intercept betas (log2 scale)

- dispMeanRel:

  a function specifying the relationship of the dispersions on
  `2^trueIntercept`

- sizeFactors:

  multiplicative factors for each sample

- outliers:

  `NULL` (the default) or `FALSE` for no outliers, `TRUE` to add count
  outliers using the default parameters below, or a named list
  overriding any of these parameters (the defaults resemble outliers
  seen in a large bulk RNA-seq cohort):

  - `geneFrac` (default 0.05): the fraction of genes with outliers.
    Exactly `round(geneFrac * n)` genes are chosen.

  - `meanSamplesGeometric` (default 2): the number of outlier samples in
    a gene with outliers is 1 plus a Geometric random variable, with
    this mean (at most `m`).

  - `sizeLog2` (default 4): the median absolute log2 fold change of the
    expected count for an outlier, relative to the expected count
    without the outlier. Whether the change is an increase (positive
    outlier) or a decrease (negative outlier, i.e. a drop-out) depends
    on the sample, see `positiveFrac`.

  - `sizeSD` (default 0.5): the standard deviation of the natural
    logarithm of the absolute log2 fold change of outliers, i.e. sizes
    are log-normally distributed around `sizeLog2`.

  - `sampleSD` (default 2): the standard deviation of the log of the
    per-sample outlier propensity, which is drawn once for the dataset.
    Samples with a higher propensity have outliers in more genes. Use 0
    for equal propensity across samples.

  - `positiveFrac` (default 0.5): the probability that a sample has
    positive outliers (large counts) instead of negative outliers
    (drop-outs, counts that are too small). The type of outlier is drawn
    once for each sample, and is the same for all outliers in that
    sample.

- deFrac:

  the fraction of genes with a non-zero beta (default 1, i.e. all genes
  have beta ~ N(0,betaSD)). If less than 1, exactly `round(deFrac * n)`
  genes are chosen to have non-zero betas, and the remaining genes have
  a beta of zero.

- batchEffect:

  `NULL` (the default) or `FALSE` for no batch variable, `TRUE` to add a
  continuous batch variable using the default parameters below, or a
  named list overriding any of these parameters. The batch variable is
  added to `colData(dds)$batch`, and is associated with `condition`, so
  that it is a confounder (it is not part of the design formula, which
  remains `~ condition`). It has a standard deviation of one within each
  condition, and a mean which differs by `shift` between the two
  conditions. It affects the expected counts of a fraction of the genes:

  - `geneFrac` (default 0.8): the fraction of genes affected by batch.
    Exactly `round(geneFrac * n)` genes are chosen, independently of
    which genes are differentially expressed, so some differentially
    expressed genes are not affected by batch, and some
    non-differentially expressed genes are.

  - `effectSD` (default 0.25): the standard deviation of the log2 fold
    change of the expected count per unit of the batch variable, for the
    affected genes (these are normally distributed with mean zero).

  - `shift` (default 1): the difference in the mean of the batch
    variable between the two conditions.

  The effects of batch are applied to the expected counts, before
  outliers are added.

## Value

a
[`DESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
with true dispersion, intercept and beta values in the metadata columns.
Note that the true betas are provided on the log2 scale. If a
`batchEffect` is requested, `colData(dds)$batch` contains the batch
variable and the metadata column `trueBatchBeta` contains the log2 fold
change per unit of batch for each gene. If `outliers` are requested,
then `colData(dds)$outlierRate` gives the per-sample probability of
having an outlier in a randomly chosen gene, `colData(dds)$outlierType`
gives the type of outlier for each sample ("positive" or "negative"),
the assay `"trueOutlierLog2FC"` gives the log2 fold change applied to
the expected count of each outlier (zero if not an outlier), and the
assay `"originalCounts"` gives the counts before the outliers were added
(these are identical to `counts(dds)` except at the outliers).

## Examples

``` r

dds <- makeExampleDESeqDataSet()
dds
#> class: DESeqDataSet 
#> dim: 1000 12 
#> metadata(1): version
#> assays(1): counts
#> rownames(1000): gene1 gene2 ... gene999 gene1000
#> rowData names(3): trueIntercept trueBeta trueDisp
#> colnames(12): sample1 sample2 ... sample11 sample12
#> colData names(1): condition

dds <- makeExampleDESeqDataSet(outliers=TRUE)
dds <- DESeq(dds, quiet=TRUE)
#> Warning: the software is identifying the data as having many outliers.
#>   This dataset has 14 of 1000 non-zero rows (1.4%) with large Cook's distance
#>   (more than DESeq argument 'warnOutliersFraction' = 0.01, see vignette for definition).
#>   You need to either identify issues with particular samples
#>   (see the 'note on many outliers' in the vignette), or switch
#>   to a different statistical model that is more robust to outliers.
#>   See ?detectOutliers for details.
detectOutliers(dds)
#> DESeq outlier summary
#> 
#> Cook's distance cutoff 7.56: 14 of 1000 rows (1.4%) have an outlier count
#> 
#> Top 5 of 12 samples by Cook's distance (all samples: topOutlierSamples())
#> Number of rows with outliers: total (large counts / drop-outs)
#>   sample    condition  Cook's distance
#>   sample6           A        9 (9 / 0)
#>   sample8           B        3 (3 / 0)
#>   sample4           A        1 (1 / 0)
#>   sample9           B        1 (1 / 0)
#>   sample10          B        1 (1 / 0)

dds <- makeExampleDESeqDataSet(m=20, betaSD=1, deFrac=0.1, batchEffect=TRUE)
dds$batch
#>  [1] -1.46564075 -0.10610122 -2.71959450 -0.19612329 -1.64952273  0.36747734
#>  [7] -0.65490730 -1.79390967 -0.99700184 -0.86845058  0.02186621  1.16902684
#> [13]  0.56718525  0.40775939  0.17068721  0.55856817  0.07261280  0.18966044
#> [19]  0.22679485 -0.11640880
```
