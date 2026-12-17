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

  retained for backward compatibility. Outlier replacement is no longer
  performed by `DESeq`, so there are no replaced counts and the original
  counts are returned (with a warning) when `TRUE`, unless an assay
  named `replaceCounts` exists, e.g. in an object created by an older
  version of DESeq2.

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
#> gene1       2       8       0       7
#> gene2       4       1       0       2
#> gene3       5       7       1      11
#> gene4      46       6      46      20
#> gene5     354     643     432     476
#> gene6       2       8       2       6

dds <- estimateSizeFactors(dds) # run this or DESeq() first
head(counts(dds, normalized=TRUE))
#>          sample1     sample2     sample3    sample4
#> gene1   1.934336   7.5815577   0.0000000   6.902728
#> gene2   3.868673   0.9476947   0.0000000   1.972208
#> gene3   4.835841   6.6338630   0.9622845  10.847145
#> gene4  44.489738   5.6861683  44.2650869  19.722081
#> gene5 342.377546 609.3677031 415.7069029 469.385535
#> gene6   1.934336   7.5815577   1.9245690   5.916624
```
