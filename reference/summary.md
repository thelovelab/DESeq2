# Summarize DESeq results

Print a summary of the results from a DESeq analysis.

## Usage

``` r
# S4 method for class 'DESeqResults'
summary(object, alpha, ...)
```

## Arguments

- object:

  a
  [`DESeqResults`](https://thelovelab.github.io/DESeq2/reference/DESeqResults.md)
  object

- alpha:

  the adjusted p-value cutoff. If not set, this defaults to the `alpha`
  argument which was used in
  [`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
  to set the target FDR for independent filtering, or if independent
  filtering was not performed, to 0.1.

- ...:

  additional arguments

## Author

Michael Love

## Examples

``` r

dds <- makeExampleDESeqDataSet(m=4)
dds <- DESeq(dds)
#> estimating size factors
#> estimating dispersions
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> final dispersion estimates
#> fitting model and testing
res <- results(dds)
summary(res)
#> 
#> out of 989 with nonzero total read count
#> adjusted p-value < 0.1
#> LFC > 0 (up)       : 0, 0%
#> LFC < 0 (down)     : 0, 0%
#> outliers [1]       : 0, 0%
#> low counts [2]     : 0, 0%
#> (mean count < 0)
#> [1] see 'cooksCutoff' argument of ?results
#> [2] see 'independentFiltering' argument of ?results
#> 
```
