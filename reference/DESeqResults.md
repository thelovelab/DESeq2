# DESeqResults object and constructor

This constructor function would not typically be used by "end users".
This simple class indirectly extends the DataFrame class defined in the
S4Vectors package to allow other packages to write methods for results
objects from the DESeq2 package. It is used by
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md) to
wrap up the results table.

## Usage

``` r
DESeqResults(DataFrame, priorInfo = list())
```

## Arguments

- DataFrame:

  a DataFrame of results, standard column names are: baseMean,
  log2FoldChange, lfcSE, stat, pvalue, padj.

- priorInfo:

  a list giving information on the log fold change prior

## Value

a DESeqResults object
