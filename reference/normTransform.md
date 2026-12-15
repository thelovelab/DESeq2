# Normalized counts transformation

A simple function for creating a
[`DESeqTransform`](https://thelovelab.github.io/DESeq2/reference/DESeqTransform.md)
object after applying: `f(count(dds,normalized=TRUE) + pc)`.

## Usage

``` r
normTransform(object, f = log2, pc = 1)
```

## Arguments

- object:

  a DESeqDataSet object

- f:

  a function to apply to normalized counts

- pc:

  a pseudocount to add to normalized counts

## See also

[`varianceStabilizingTransformation`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md),
[`rlog`](https://thelovelab.github.io/DESeq2/reference/rlog.md)
