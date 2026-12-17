# FPM: fragments per million mapped fragments

Calculates either a robust version (default) or the traditional matrix
of fragments/counts per million mapped fragments (FPM/CPM). Note: this
function is written very simply and can be easily altered to produce
other behavior by examining the source code.

## Usage

``` r
fpm(object, robust = TRUE)
```

## Arguments

- object:

  a `DESeqDataSet`

- robust:

  whether to use size factors to normalize rather than taking the column
  sums of the raw counts. If TRUE, the size factors and the geometric
  mean of column sums are multiplied to create a robust library size
  estimate. Robust normalization is not used if average transcript
  lengths are present.

## Value

a matrix which is normalized per million of mapped fragments, either
using the robust median ratio method (robust=TRUE, default) or using raw
counts (robust=FALSE).

## See also

[`fpkm`](https://thelovelab.github.io/DESeq2/reference/fpkm.md)

## Examples

``` r

# generate a dataset with size factors: .5, 1, 1, 2
dds <- makeExampleDESeqDataSet(m = 4, n = 1000,
                               interceptMean=log2(1e3),
                               interceptSD=0,
                               sizeFactors=c(.5,1,1,2),
                               dispMeanRel=function(x) .01)

# add a few rows with very high count
counts(dds)[4:10,] <- 2e5L

# in this robust version, the counts are comparable across samples
round(head(fpm(dds), 3))
#>       sample1 sample2 sample3 sample4
#> gene1     432     470     348     403
#> gene2     390     445     406     372
#> gene3     411     432     371     380

# in this column sum version, the counts are still skewed:
# sample1 < sample2 & 3 < sample 4
round(head(fpm(dds, robust=FALSE), 3))
#>       sample1 sample2 sample3 sample4
#> gene1     282     484     359     586
#> gene2     255     458     418     540
#> gene3     269     444     383     552

# the column sums of the robust version
# are not equal to 1e6, but the
# column sums of the non-robust version
# are equal to 1e6 by definition

colSums(fpm(dds))/1e6
#>   sample1   sample2   sample3   sample4 
#> 1.5281941 0.9709075 0.9710999 0.6886089 
colSums(fpm(dds, robust=FALSE))/1e6
#> sample1 sample2 sample3 sample4 
#>       1       1       1       1 
```
