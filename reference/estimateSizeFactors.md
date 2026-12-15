# Estimate the size factors for a [`DESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)

This function estimates the size factors using the "median ratio method"
described by Equation 5 in Anders and Huber (2010). The estimated size
factors can be accessed using the accessor function `sizeFactors`.
Alternative library size estimators can also be supplied using the
assignment function `sizeFactors<-`.

## Usage

``` r
# S4 method for class 'DESeqDataSet'
estimateSizeFactors(
  object,
  type = c("ratio", "poscounts", "iterate"),
  locfunc = stats::median,
  geoMeans,
  controlGenes,
  normMatrix,
  quiet = FALSE
)
```

## Arguments

- object:

  a DESeqDataSet

- type:

  Method for estimation: either "ratio", "poscounts", or "iterate".
  "ratio" uses the standard median ratio method introduced in DESeq. The
  size factor is the median ratio of the sample over a "pseudosample":
  for each gene, the geometric mean of all samples. "poscounts" and
  "iterate" offer alternative estimators, which can be used even when
  all genes contain a sample with a zero (a problem for the default
  method, as the geometric mean becomes zero, and the ratio undefined).
  The "poscounts" estimator deals with a gene with some zeros, by
  calculating a modified geometric mean by taking the n-th root of the
  product of the non-zero counts. This evolved out of use cases with
  Paul McMurdie's phyloseq package for metagenomic samples. The
  "iterate" estimator iterates between estimating the dispersion with a
  design of ~1, and finding a size factor vector by numerically
  optimizing the likelihood of the ~1 model.

- locfunc:

  a function to compute a location for a sample. By default, the median
  is used. However, especially for low counts, the `shorth` function
  from the genefilter package may give better results.

- geoMeans:

  by default this is not provided and the geometric means of the counts
  are calculated within the function. A vector of geometric means from
  another count matrix can be provided for a "frozen" size factor
  calculation. The size factors will be scaled to have a geometric mean
  of 1 when supplying `geoMeans`.

- controlGenes:

  optional, numeric or logical index vector specifying those genes to
  use for size factor estimation (e.g. housekeeping or spike-in genes)

- normMatrix:

  optional, a matrix of normalization factors which do not yet control
  for library size. Note that this argument should not be used (and will
  be ignored) if the `dds` object was created using `tximport`. In this
  case, the information in `assays(dds)[["avgTxLength"]]` is
  automatically used to create appropriate normalization factors.
  Providing `normMatrix` will estimate size factors on the count matrix
  divided by `normMatrix` and store the product of the size factors and
  `normMatrix` as
  [`normalizationFactors`](https://thelovelab.github.io/DESeq2/reference/normalizationFactors.md).
  It is recommended to divide out the row-wise geometric mean of
  `normMatrix` so the rows roughly are centered on 1.

- quiet:

  whether to print messages

## Value

The DESeqDataSet passed as parameters, with the size factors filled in.

## Details

Typically, the function is called with the idiom:

`dds <- estimateSizeFactors(dds)`

See [`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md)
for a description of the use of size factors in the GLM. One should call
this function after
[`DESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
unless size factors are manually specified with `sizeFactors`.
Alternatively, gene-specific normalization factors for each sample can
be provided using
[`normalizationFactors`](https://thelovelab.github.io/DESeq2/reference/normalizationFactors.md)
which will always preempt `sizeFactors` in calculations.

Internally, the function calls
[`estimateSizeFactorsForMatrix`](https://thelovelab.github.io/DESeq2/reference/estimateSizeFactorsForMatrix.md),
which provides more details on the calculation.

## References

Reference for the median ratio method:

Simon Anders, Wolfgang Huber: Differential expression analysis for
sequence count data. Genome Biology 2010, 11:106.
<http://dx.doi.org/10.1186/gb-2010-11-10-r106>

## See also

[`estimateSizeFactorsForMatrix`](https://thelovelab.github.io/DESeq2/reference/estimateSizeFactorsForMatrix.md)

## Author

Simon Anders

## Examples

``` r

dds <- makeExampleDESeqDataSet(n=1000, m=4)
dds <- estimateSizeFactors(dds)
sizeFactors(dds)
#>  sample1  sample2  sample3  sample4 
#> 1.036843 1.053631 1.005168 1.009215 

dds <- estimateSizeFactors(dds, controlGenes=1:200)

m <- matrix(runif(1000 * 4, .5, 1.5), ncol=4)
dds <- estimateSizeFactors(dds, normMatrix=m)
#> using 'normMatrix', adding normalization factors which correct for library size
normalizationFactors(dds)[1:3,]
#>         sample1   sample2   sample3   sample4
#> gene1 1.4209472 0.9786190 0.7952110 0.9043281
#> gene2 1.2408481 1.2945227 1.0690579 0.5823317
#> gene3 0.9636625 0.9300288 0.7403497 1.5070989

geoMeans <- exp(rowMeans(log(counts(dds))))
dds <- estimateSizeFactors(dds,geoMeans=geoMeans)
sizeFactors(dds)
#>   sample1   sample2   sample3   sample4 
#> 1.0105483 1.0269104 0.9796765 0.9836208 
```
