# Sample PCA plot for transformed data

This plot helps to check for batch effects and the like.

## Usage

``` r
# S4 method for class 'DESeqTransform'
plotPCA(
  object,
  intgroup = "condition",
  ntop = 500,
  returnData = FALSE,
  pcsToUse = 1:2
)
```

## Arguments

- object:

  a
  [`DESeqTransform`](https://thelovelab.github.io/DESeq2/reference/DESeqTransform.md)
  object, with data in `assay(x)`, produced for example by either
  [`rlog`](https://thelovelab.github.io/DESeq2/reference/rlog.md) or
  [`varianceStabilizingTransformation`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md).

- intgroup:

  interesting groups: a character vector of names in `colData(x)` to use
  for grouping

- ntop:

  number of top genes to use for principal components, selected by
  highest row variance

- returnData:

  should the function only return the data.frame of PC1 and PC2 with
  intgroup covariates for custom plotting (default is FALSE)

- pcsToUse:

  numeric of length 2, which PCs to plot

## Value

An object created by `ggplot`, which can be assigned and further
customized.

## Note

See the vignette for an example of variance stabilization and PCA plots.
Note that the source code of `plotPCA` is very simple. The source can be
found by typing `DESeq2:::plotPCA.DESeqTransform` or
`getMethod("plotPCA","DESeqTransform")`, or browsed on github at
<https://github.com/mikelove/DESeq2/blob/master/R/plots.R> Users should
find it easy to customize this function.

## Author

Wolfgang Huber

## Examples

``` r

# using rlog transformed data:
dds <- makeExampleDESeqDataSet(betaSD=1)
vsd <- vst(dds, nsub=500)
plotPCA(vsd)
#> using ntop=500 top features by variance


# also possible to perform custom transformation:
dds <- estimateSizeFactors(dds)
# shifted log of normalized counts
se <- SummarizedExperiment(log2(counts(dds, normalized=TRUE) + 1),
                           colData=colData(dds))
# the call to DESeqTransform() is needed to
# trigger our plotPCA method.
plotPCA( DESeqTransform( se ) )
#> using ntop=500 top features by variance

```
