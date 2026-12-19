# Plot the ECDF of outlier measures for each sample

Plots the empirical cumulative distribution function (ECDF) across genes
of Cook's distance (`type="cooks"`) or of the absolute value of the
robust Pearson residuals (`type="robust"`), with one line per sample,
zoomed in on the upper tail. When all samples are similar, the lines are
close together. A sample with more count outliers has a heavier upper
tail, so its line is shifted to the right at the top of the plot. The
fraction of genes to the right of the dashed line, the cutoff (see
[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)),
is the fraction of genes in which that sample has an outlier. The
samples with the heaviest tails are drawn in color and labeled, where
the heaviness of the tail of a sample is the `prob` quantile of its
values across genes. By default the samples to label are chosen
automatically: those for which the log of this quantile is more than
`zCutoff` median absolute deviations above the median over samples, with
a message if more than `maxLabel` samples qualify, in which case the
`maxLabel` most extreme are labeled. If no sample stands out, none is
labeled, and the subtitle says so. Cook's distance is large only for
counts which are too large, while the robust residuals also detect
counts which are too small (drop-outs).

## Usage

``` r
plotOutlierECDF(
  object,
  type = c("cooks", "robust"),
  cutoff,
  prob = 0.99,
  nLabel = NULL,
  zCutoff = 3,
  maxLabel = 10,
  ylim = c(0.95, 1),
  labels = TRUE,
  lines = TRUE,
  returnData = FALSE
)
```

## Arguments

- object:

  a `DESeqDataSet` which has been processed by `DESeq`, `nbinomWaldTest`
  or `nbinomLRT`, and therefore contains the assay `"cooks"`; for
  `type="robust"`,
  [`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)
  must also have been run

- type:

  `"cooks"` for Cook's distance, or `"robust"` for the absolute value of
  the robust Pearson residuals

- cutoff:

  the cutoff to draw, by default the one used by
  [`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)
  (`cooksCutoff` or `robustCutoff`)

- prob:

  the quantile of the values per sample used to rank samples

- nLabel:

  by default `NULL`, the samples to color and label are chosen
  automatically, see above. Alternatively, a number of samples to color
  and label, those with the largest `prob` quantile (0 for none)

- zCutoff:

  for the automatic choice of samples to label, the number of median
  absolute deviations of the log of the `prob` quantile above the median

- maxLabel:

  for the automatic choice, the maximum number of samples to label

- ylim:

  the range of the ECDF to show

- labels:

  logical, whether to write the names of the labeled samples in a column
  at the right of the plot (if `FALSE`, the lines of the labeled samples
  are colored and a legend is shown)

- lines:

  logical, whether to draw a line from the ECDF of each labeled sample,
  where it meets the dashed cutoff, to its label. The labels are in
  order of the ECDF at the cutoff, with the sample with the most values
  beyond the cutoff at the bottom

- returnData:

  logical, whether to return a data frame instead of a plot

## Value

a `ggplot` object, or if `returnData=TRUE`, a data frame with one row
per sample and the columns `sample`, `tailQuantile` (the `prob` quantile
of the values across genes, e.g. the 99th percentile of Cook's
distance), `logZScore` (how far the log of the tail quantile is above
the median across samples, in units of the median absolute deviation),
and `labeled` (logical, whether the sample is labeled in the plot)

## See also

[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md),
[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md),
[`plotOutlierGene`](https://thelovelab.github.io/DESeq2/reference/plotOutlierGene.md)

## Examples

``` r

set.seed(1)
dds <- makeExampleDESeqDataSet(n=500, m=20, interceptMean=7, outliers=list(geneFrac=.2))
dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
plotOutlierECDF(dds)

dds <- addRobustResiduals(dds)
plotOutlierECDF(dds, type="robust", nLabel=3)

head(plotOutlierECDF(dds, returnData=TRUE))
#>    sample tailQuantile  logZScore labeled
#> 1 sample1    0.3084443 -0.8148490   FALSE
#> 2 sample2    0.3399959 -0.1878786   FALSE
#> 3 sample3    0.4111390  1.0352502   FALSE
#> 4 sample4    0.4296884  1.3193331   FALSE
#> 5 sample5    0.2708083 -1.6525741   FALSE
#> 6 sample6    0.3935456  0.7537057   FALSE
```
