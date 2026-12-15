# Accessors for the 'dispersionFunction' slot of a DESeqDataSet object.

The dispersion function is calculated by `estimateDispersions` and used
by
[`varianceStabilizingTransformation`](https://thelovelab.github.io/DESeq2/reference/varianceStabilizingTransformation.md).
Parametric dispersion fits store the coefficients of the fit as
attributes in this slot.

## Usage

``` r
dispersionFunction(object, ...)

dispersionFunction(object, ...) <- value

# S4 method for class 'DESeqDataSet'
dispersionFunction(object)

# S4 method for class 'DESeqDataSet,function'
dispersionFunction(object) <- value
```

## Arguments

- object:

  a `DESeqDataSet` object.

- ...:

  additional arguments

- value:

  a `function`

## Details

Using this setter function will also overwrite `mcols(object)$dispFit`
and the estimate of the variance of dispersion residuals.

## See also

`estimateDispersions`

## Examples

``` r

dds <- makeExampleDESeqDataSet(m=4)
dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds)
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> final dispersion estimates
dispersionFunction(dds)
#> function (q) 
#> coefs[1] + coefs[2]/q
#> <bytecode: 0x58cd0d872ac8>
#> <environment: 0x58cd22415208>
#> attr(,"coefficients")
#> asymptDisp  extraPois 
#> 0.06420874 8.32083275 
#> attr(,"fitType")
#> [1] "parametric"
#> attr(,"varLogDispEsts")
#> [1] 0.8931672
#> attr(,"dispPriorVar")
#> [1] 0.25
```
