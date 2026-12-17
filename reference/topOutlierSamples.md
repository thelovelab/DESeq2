# Samples with the most outliers

Returns a table of the samples with the most outlier rows, according to
Cook's distance and to the robust residuals (see
[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md),
for which this table is shown by `print`). The table has one row per
sample, with the variables of the design, and the number of rows with an
outlier count: in total, and split into counts which are too large and
counts which are too small (drop-outs), for Cook's distance (columns
`cooksTotal`, `cooksLarge`, `cooksDropout`, `NA` for samples which are
not eligible, see
[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md))
and, if
[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)
has been run, for the robust residuals (columns `robustTotal`,
`robustLarge`, `robustDropout`).

## Usage

``` r
topOutlierSamples(x, n = NULL)
```

## Arguments

- x:

  a `DESeqOutliers` object, as returned by
  [`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md),
  or a `DESeqDataSet`, for which `detectOutliers` is called

- n:

  the number of samples to return for each of Cook's distance and the
  robust residuals (the samples with the largest total number of rows
  with outliers). A sample can be among the top `n` for both, so up to
  `2 * n` samples are returned. By default `NULL`, all samples are
  returned.

## Value

a data frame, ordered by the number of rows with an outlier by Cook's
distance (or if not available, by the robust residuals)

## See also

[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md),
[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)

## Examples

``` r

set.seed(1)
dds <- makeExampleDESeqDataSet(n=500, m=20, interceptMean=7, outliers=list(geneFrac=.2))
dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
topOutlierSamples(dds, n=3)
#>     sample condition cooksTotal cooksLarge cooksDropout
#> 1  sample1         A          2          2            0
#> 2  sample4         A          2          2            0
#> 3 sample14         B          1          1            0
```
