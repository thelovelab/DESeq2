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
  sizeFactors = rep(1, m)
)
```

## Arguments

- n:

  number of rows

- m:

  number of columns

- betaSD:

  the standard deviation for non-intercept betas, i.e. beta ~
  N(0,betaSD)

- interceptMean:

  the mean of the intercept betas (log2 scale)

- interceptSD:

  the standard deviation of the intercept betas (log2 scale)

- dispMeanRel:

  a function specifying the relationship of the dispersions on
  `2^trueIntercept`

- sizeFactors:

  multiplicative factors for each sample

## Value

a
[`DESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
with true dispersion, intercept and beta values in the metadata columns.
Note that the true betas are provided on the log2 scale.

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
```
