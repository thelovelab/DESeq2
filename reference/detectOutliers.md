# Detect count outliers

Summarizes count outliers identified by Cook's distance, as calculated
by [`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md),
[`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
or
[`nbinomLRT`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md).
This function is called by `DESeq` to give a warning when many rows
contain outliers. Rows with an outlier are assigned a p-value of `NA` by
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
(see its `cooksCutoff` argument). Counts are not modified.

## Usage

``` r
detectOutliers(object, cooksCutoff, robustCutoff = 3)

# S3 method for class 'DESeqOutliers'
print(x, n = 5, ...)
```

## Arguments

- object:

  a DESeqDataSet object, which has already been processed by either
  DESeq, nbinomWaldTest or nbinomLRT, and therefore contains a matrix in
  `assays(dds)[["cooks"]]`

- cooksCutoff:

  the threshold on Cook's distance for defining an outlier. Defaults to
  the .99 quantile of the F(p, m - p) distribution, where p is the
  number of parameters and m is the number of samples.

- robustCutoff:

  the threshold on the robust Pearson residuals (see
  [`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md))
  used for the per-sample summary of positive and negative outliers.
  Only used if the assay `"robustPearson"` is present.

- x:

  a `DESeqOutliers` object, as returned by `detectOutliers`

- n:

  for the `print` method, the number of samples to show for each of
  Cook's distance and the robust residuals (the samples with the most
  rows with outliers)

- ...:

  not used

## Value

an object of class `DESeqOutliers`, which is a list with elements
(printing it gives a summary, with the samples with the most outliers
and their covariates in the design):

- `cooksCutoff`: the threshold used

- `nOutlierRows`: number of rows with an outlier

- `nTestedRows`: number of rows with non-zero counts

- `fracOutlierRows`: `nOutlierRows / nTestedRows`

- `samplesEligible`: logical, samples considered (leverage of at most
  1/3, e.g. in a group with 3 or more replicates)

- `outlierPerSample`: for each eligible sample, the number of rows in
  which it has Cook's distance above the cutoff

- `nLargeCooksRows`, `fracLargeCooksRows`: the number (and fraction of
  `nTestedRows`) of rows in which any sample, eligible or not, has
  Cook's distance above the cutoff. This differs from `nOutlierRows` for
  designs in which samples are not eligible, e.g. one sample for each
  combination of two factors, where `nOutlierRows` is zero and
  [`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
  does not set p-values to `NA`

&nbsp;

- `outlierLargePerSample`, `outlierDropoutPerSample`: for each eligible
  sample, the split of `outlierPerSample` into rows in which the count
  is above (large count) or below (drop-out) the fitted value

- `perSample`: a data frame with one row per sample, with the variables
  of the design, `cooksTotal`, `cooksLarge` and `cooksDropout` (`NA` for
  samples which are not eligible), and, if
  [`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)
  has been run, `robustTotal`, `robustLarge` and `robustDropout`

If
[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)
has been run, the list also contains

- `robustCutoff`: the threshold used on the robust Pearson residuals

- `robustPositivePerSample`, `robustNegativePerSample`: for each sample,
  the number of rows with a robust Pearson residual above `robustCutoff`
  (count too large) or below `-robustCutoff` (count too small)

- `robustFractionPositive`, `robustFractionNegative`: the same, as a
  fraction of the rows with a residual (not `NA`) in that sample

- `nRobustOutlierRows`, `nRobustTestedRows`: the number of rows with a
  robust residual beyond `robustCutoff` in any sample, and the number of
  rows with a residual

If Cook's distances were not calculated, or there are no samples or
degrees of freedom for which to calculate them, `nOutlierRows` is zero.

## Details

Cook's distance is calculated for each count, using a dispersion
estimate which is not inflated by the outlier counts themselves (stored
in `mcols(object)$dispCooks`); see the section *Calculation of Cook's
distance* below.

Only samples with leverage of at most 1/3 in the design are considered,
that is, samples whose fitted value does not depend too heavily on the
sample itself. For a design with groups only, these are the samples in a
group with 3 or more replicates (including itself). For a design with
numeric covariates, this holds for most samples when there are many
samples relative to the number of coefficients. With fewer replicates it
is difficult to judge which sample might be an outlier.

## Calculation of Cook's distance

The following steps are carried out by
[`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md),
[`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
or
[`nbinomLRT`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md),
for each gene. The model matrix has \\p\\ columns and \\m\\ rows
(samples); \\K\\ is a count, \\x\\ the normalized count and \\s\\ the
size factor (or normalization factor).

1.  **Robust fit.** A Huber M-estimator regression of \\y = \log_2(x +
    1)\\ on the model matrix, the same fit as in
    [`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md).
    For a design with groups only, this is a robust center of the log
    counts within each group. \\\mu\\ is the fitted value transformed
    back to the scale of normalized counts.

2.  **Robust mean.** The mean of \\\mu\\ over the samples, multiplied by
    the ratio of the sum of \\x\\ to the sum of \\\mu\\, both over the
    counts within 3 standard deviations of the robust fit (with the
    standard deviation of
    [`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)).
    It is at least 5, and equals `baseMean` if no count is outside.

3.  **Dispersion for Cook's distance** (`dispCooks`). Counts with
    \\\|y - \textrm{fit}\| \> 3 \sigma\\ are left out, with \\\sigma =
    \sqrt{1/\mu + \alpha\_{tr}}/\log(2)\\, where \\\alpha\_{tr}\\ is the
    fitted dispersion trend at the robust mean. From the kept counts, a
    moment estimate \\\sum ((x - \mu)^2 - \mu/s) / \sum \mu^2\\, at
    least 0.04, is shrunk on the log scale toward \\\alpha\_{tr}\\, with
    weight \\v / (v + \psi_1((m-p)/2))\\ on the estimate, where \\v\\ is
    the prior variance of the log dispersions used for the dispersion
    estimates of `estimateDispersions`.

4.  **Cook's distance.** With \\\hat{\mu}\\ and \\h\\ the fitted mean
    and hat matrix diagonal of the negative binomial GLM, and \\\alpha =
    \\`dispCooks`: \$\$D = \frac{(K - \hat{\mu})^2}{\hat{\mu} + \alpha
    \hat{\mu}^2} \frac{1}{p} \frac{h}{(1-h)^2}\$\$

5.  **Fit to the other samples.** For the counts left out in step 3, the
    GLM is fit again with weight zero for those counts, and the
    dispersion fixed at the dispersion estimate of the gene
    (`mcols(object)$dispersion`). This gives the expected count
    \\\mu_0\\ of the sample from the other samples (at least one
    normalized count), and the standard error \\se\\ of \\\log \mu_0\\.
    A count above \\\mu_0\\ is compared with \\b = \mu_0 e^{3 se}\\, a
    count below with \\b = \mu_0 e^{-3 se}\\: \$\$D_0 = \frac{(K -
    b)^2}{b + \alpha b^2} \frac{h}{p}\$\$ (zero if the count lies
    between \\\mu_0\\ and \\b\\), with \\\alpha\\ the dispersion
    estimate of the gene. The Cook's distance of the count is the larger
    of \\D\\ and \\D_0\\.

Cook's distances are stored in `assays(object)[["cooks"]]`, and the
maximum over the eligible samples in `mcols(object)$maxCooks`.

## See also

[`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md),
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md),
[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)

## Examples

``` r

dds <- makeExampleDESeqDataSet(n=200, m=12)
counts(dds)[1:5,1] <- 100000L
dds <- DESeq(dds)
#> estimating size factors
#> estimating dispersions
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> final dispersion estimates
#> fitting model and testing
#> Warning: the software is identifying the data as having many outliers.
#>   This dataset has 5 of 200 non-zero rows (2.5%) with an outlier count
#>   (large Cook's distance), more than 'warnOutliersFraction' = 0.01.
#>   You need to either identify issues with particular samples
#>   (see the 'note on many outliers' in the vignette), or switch
#>   to a different statistical model that is more robust to outliers.
#>   See ?detectOutliers for details.
detectOutliers(dds)
#> DESeq outlier summary
#> 
#> Cook's distance cutoff 7.56: 5 of 200 rows (2.5%) have an outlier count
#> 
#> Top 5 of 12 samples by Cook's distance (all samples: topOutlierSamples())
#> Number of rows with outliers: total (large counts / drop-outs)
#>   sample   condition  Cook's distance
#>   sample1          A        5 (5 / 0)
```
