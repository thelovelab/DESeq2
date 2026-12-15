# Accessors for the 'design' slot of a DESeqDataSet object.

The design holds the R `formula` which expresses how the counts depend
on the variables in `colData`. See
[`DESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
for details.

## Usage

``` r
# S4 method for class 'DESeqDataSet'
design(object)

# S4 method for class 'DESeqDataSet,formula'
design(object) <- value

# S4 method for class 'DESeqDataSet,matrix'
design(object) <- value
```

## Arguments

- object:

  a `DESeqDataSet` object

- value:

  a `formula` used for estimating dispersion and fitting Negative
  Binomial GLMs

## Examples

``` r

dds <- makeExampleDESeqDataSet(m=4)
design(dds) <- formula(~ 1)
```
