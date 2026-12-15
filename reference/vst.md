# Quickly estimate dispersion trend and apply a variance stabilizing transformation

This is a wrapper for the
[`varianceStabilizingTransformation`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md)
(VST) that provides much faster estimation of the dispersion trend used
to determine the formula for the VST. The speed-up is accomplished by
subsetting to a smaller number of genes in order to estimate this
dispersion trend. The subset of genes is chosen deterministically, to
span the range of genes' mean normalized count.

## Usage

``` r
vst(object, blind = TRUE, nsub = 1000, fitType = "parametric")
```

## Arguments

- object:

  a DESeqDataSet or a matrix of counts

- blind:

  logical, whether to blind the transformation to the experimental
  design (see
  [`varianceStabilizingTransformation`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md))

- nsub:

  the number of genes to subset to (default 1000)

- fitType:

  for estimation of dispersions: this parameter is passed on to
  `estimateDispersions` (options described there)

## Value

a DESeqTranform object or a matrix of transformed, normalized counts

## Examples

``` r

dds <- makeExampleDESeqDataSet(n=2000, m=20)
vsd <- vst(dds)
```
