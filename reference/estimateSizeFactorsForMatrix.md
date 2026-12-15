# Low-level function to estimate size factors with robust regression.

Given a matrix or data frame of count data, this function estimates the
size factors as follows: Each column is divided by the geometric means
of the rows. The median (or, if requested, another location estimator)
of these ratios (skipping the genes with a geometric mean of zero) is
used as the size factor for this column. Typically, one will not call
this function directly, but use `estimateSizeFactors`.

## Usage

``` r
estimateSizeFactorsForMatrix(
  counts,
  locfunc = stats::median,
  geoMeans,
  controlGenes,
  type = c("ratio", "poscounts")
)
```

## Arguments

- counts:

  a matrix or data frame of counts, i.e., non-negative integer values

- locfunc:

  a function to compute a location for a sample. By default, the median
  is used. However, especially for low counts, the `shorth` function
  from genefilter may give better results.

- geoMeans:

  by default this is not provided, and the geometric means of the counts
  are calculated within the function. A vector of geometric means from
  another count matrix can be provided for a "frozen" size factor
  calculation

- controlGenes:

  optional, numeric or logical index vector specifying those genes to
  use for size factor estimation (e.g. housekeeping or spike-in genes)

- type:

  standard median ratio (`"ratio"`) or where the geometric mean is only
  calculated over positive counts per row (`"poscounts"`)

## Value

a vector with the estimates size factors, one element per column

## See also

`estimateSizeFactors`

## Author

Simon Anders

## Examples

``` r

dds <- makeExampleDESeqDataSet()
estimateSizeFactorsForMatrix(counts(dds))
#>   sample1   sample2   sample3   sample4   sample5   sample6   sample7   sample8 
#> 1.0661696 1.0620014 1.0191166 1.0218910 1.0483554 1.0537344 0.9868394 1.0712739 
#>   sample9  sample10  sample11  sample12 
#> 0.9971917 1.0209944 1.0412567 1.0820559 
geoMeans <- exp(rowMeans(log(counts(dds))))
estimateSizeFactorsForMatrix(counts(dds),geoMeans=geoMeans)
#>   sample1   sample2   sample3   sample4   sample5   sample6   sample7   sample8 
#> 1.0263094 1.0222970 0.9810155 0.9836861 1.0091611 1.0143390 0.9499450 1.0312228 
#>   sample9  sample10  sample11  sample12 
#> 0.9599103 0.9828231 1.0023279 1.0416018 
```
