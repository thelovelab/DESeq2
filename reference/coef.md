# Extract a matrix of model coefficients/standard errors

**Note:** results tables with log2 fold change, p-values, adjusted
p-values, etc. for each gene are best generated using the
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
function. The `coef` function is designed for advanced users who wish to
inspect all model coefficients at once.

## Usage

``` r
# S3 method for class 'DESeqDataSet'
coef(object, SE = FALSE, ...)
```

## Arguments

- object:

  a DESeqDataSet returned by
  [`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md),
  [`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md),
  or
  [`nbinomLRT`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md).

- SE:

  whether to give the standard errors instead of coefficients. defaults
  to FALSE so that the coefficients are given.

- ...:

  additional arguments

## Details

Estimated model coefficients or estimated standard errors are provided
in a matrix form, number of genes by number of parameters, on the log2
scale. The columns correspond to columns of the model matrix for final
GLM fitting, i.e., `attr(dds, "modelMatrix")`.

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
coef(dds)[1,]
#>        Intercept condition_B_vs_A 
#>        -1.059135         2.368713 
coef(dds, SE=TRUE)[1,]
#>        SE_Intercept SE_condition_B_vs_A 
#>            2.578103            3.411044 
```
