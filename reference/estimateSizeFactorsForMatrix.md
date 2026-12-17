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
#>  sample1  sample2  sample3  sample4  sample5  sample6  sample7  sample8 
#> 1.040663 1.065417 1.045971 1.069239 1.081952 1.063184 1.026516 1.069719 
#>  sample9 sample10 sample11 sample12 
#> 1.026289 1.066488 1.047190 1.064224 
geoMeans <- exp(rowMeans(log(counts(dds))))
estimateSizeFactorsForMatrix(counts(dds),geoMeans=geoMeans)
#>   sample1   sample2   sample3   sample4   sample5   sample6   sample7   sample8 
#> 0.9860073 1.0094615 0.9910361 1.0130827 1.0251280 1.0073452 0.9726031 1.0135373 
#>   sample9  sample10  sample11  sample12 
#> 0.9723882 1.0104760 0.9921909 1.0083309 
```
