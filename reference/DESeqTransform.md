# DESeqTransform object and constructor

This constructor function would not typically be used by "end users".
This simple class extends the RangedSummarizedExperiment class of the
SummarizedExperiment package. It is used by
[`rlog`](https://thelovelab.github.io/DESeq2/reference/rlog.md) and
[`varianceStabilizingTransformation`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md)
to wrap up the results into a class for downstream methods, such as
[`plotPCA`](https://thelovelab.github.io/DESeq2/reference/plotPCA.md).

## Usage

``` r
DESeqTransform(SummarizedExperiment)
```

## Arguments

- SummarizedExperiment:

  a RangedSummarizedExperiment

## Value

a DESeqTransform object
