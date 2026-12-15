# Accessor functions for the dispersion estimates in a DESeqDataSet object.

The dispersions for each row of the DESeqDataSet. Generally, these are
set by `estimateDispersions`.

## Usage

``` r
dispersions(object, ...)

dispersions(object, ...) <- value

# S4 method for class 'DESeqDataSet'
dispersions(object)

# S4 method for class 'DESeqDataSet,numeric'
dispersions(object) <- value
```

## Arguments

- object:

  a `DESeqDataSet` object.

- ...:

  additional arguments

- value:

  the dispersions to use for the Negative Binomial modeling

## See also

`estimateDispersions`

## Author

Simon Anders
