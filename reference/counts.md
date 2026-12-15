# Accessors for the 'counts' slot of a DESeqDataSet object.

The counts slot holds the count data as a matrix of non-negative integer
count values, one row for each observational unit (gene or the like),
and one column for each sample.

## Usage

``` r
# S4 method for class 'DESeqDataSet'
counts(object, normalized = FALSE, replaced = FALSE)

# S4 method for class 'DESeqDataSet,matrix'
counts(object) <- value
```

## Arguments

- object:

  a `DESeqDataSet` object.

- normalized:

  logical indicating whether or not to divide the counts by the size
  factors or normalization factors before returning (normalization
  factors always preempt size factors)

- replaced:

  after a `DESeq` call, this argument will return the counts with
  outliers replaced instead of the original counts, and optionally
  `normalized`. The replaced counts are stored by `DESeq` in
  `assays(object)[['replaceCounts']]`.

- value:

  an integer matrix

## See also

`sizeFactors`,
[`normalizationFactors`](https://thelovelab.github.io/DESeq2/reference/normalizationFactors.md)

## Author

Simon Anders

## Examples

``` r

dds <- makeExampleDESeqDataSet(m=4)
head(counts(dds))
#>       sample1 sample2 sample3 sample4
#> gene1       0       1       1       0
#> gene2     309     270     322     231
#> gene3      23      22       7      33
#> gene4       8      21       5      12
#> gene5       6      11       1       4
#> gene6       3       0       0       0

dds <- estimateSizeFactors(dds) # run this or DESeq() first
head(counts(dds, normalized=TRUE))
#>          sample1     sample2     sample3    sample4
#> gene1   0.000000   0.9856343   0.9423731   0.000000
#> gene2 305.812017 266.1212532 303.4441427 226.029352
#> gene3  22.762707  21.6839540   6.5966118  32.289907
#> gene4   7.917463  20.6983197   4.7118656  11.741785
#> gene5   5.938097  10.8419770   0.9423731   3.913928
#> gene6   2.969049   0.0000000   0.0000000   0.000000
```
