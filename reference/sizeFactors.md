# Accessor functions for the 'sizeFactors' information in a DESeqDataSet object.

The sizeFactors vector assigns to each column of the count matrix a
value, the size factor, such that count values in the columns can be
brought to a common scale by dividing by the corresponding size factor
(as performed by `counts(dds, normalized=TRUE)`). See
[`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md) for a
description of the use of size factors. If gene-specific normalization
is desired for each sample, use
[`normalizationFactors`](https://thelovelab.github.io/DESeq2/reference/normalizationFactors.md).

## Usage

``` r
# S4 method for class 'DESeqDataSet'
sizeFactors(object)

# S4 method for class 'DESeqDataSet,numeric'
sizeFactors(object) <- value
```

## Arguments

- object:

  a `DESeqDataSet` object.

- value:

  a numeric vector, one size factor for each column in the count data.

## See also

`estimateSizeFactors`

## Author

Simon Anders
