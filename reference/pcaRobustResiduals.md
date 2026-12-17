# PCA of robust Pearson residuals

Principal component analysis of the samples, using the robust Pearson
residuals calculated by
[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md).
As the fits include the effect of the design, the residuals do not
contain it, and what remains is variation not explained by the design.
Samples with many outlier counts, or which are different from what is
expected in many genes, are expected to separate from the rest.
Residuals which are `NA` (those for counts with a small fitted value)
are set to zero, and the residuals are clipped at \\\pm\sqrt{m}\\ for
\\m\\ samples, so that a few extreme counts do not dominate the PCA,
which is done on the samples (as for Pearson residuals of single-cell
counts, Lause et al 2021).

## Usage

``` r
pcaRobustResiduals(object, n = 4)
```

## Arguments

- object:

  a `DESeqDataSet` which has been processed by
  [`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)

- n:

  the number of principal components to return

## Value

a matrix of the first `n` principal components (samples by components,
as `x` from [`prcomp`](https://rdrr.io/r/stats/prcomp.html)), with the
attribute `"percentVar"`: the fraction of the variance explained by each
of these components

## See also

[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md),
[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)

## Examples

``` r

set.seed(1)
dds <- makeExampleDESeqDataSet(n=500, m=20, interceptMean=7,
                               outliers=list(geneFrac=.2))
dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
dds <- addRobustResiduals(dds)
pc <- pcaRobustResiduals(dds)
attr(pc, "percentVar")
#> [1] 0.13226278 0.08296614 0.07848755 0.06799062
plot(pc[,1], pc[,2], xlab="PC1", ylab="PC2")

```
