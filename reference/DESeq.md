# Differential expression analysis based on the Negative Binomial (a.k.a. Gamma-Poisson) distribution

This function performs a default analysis through the steps:

1.  estimation of size factors: `estimateSizeFactors`

2.  estimation of dispersion: `estimateDispersions`

3.  Negative Binomial GLM fitting and Wald statistics:
    [`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)

For complete details on each step, see the manual pages of the
respective functions. After the `DESeq` function returns a DESeqDataSet
object, results tables (log2 fold changes and p-values) can be generated
using the
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
function. Shrunken LFC can then be generated using the
[`lfcShrink`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md)
function. All support questions should be posted to the Bioconductor
support site: <http://support.bioconductor.org>.

## Usage

``` r
DESeq(
  object,
  test = c("Wald", "LRT"),
  fitType = c("parametric", "local", "mean", "glmGamPoi"),
  sfType = c("ratio", "poscounts", "iterate"),
  betaPrior,
  full = design(object),
  reduced,
  quiet = FALSE,
  minReplicatesForReplace = 7,
  modelMatrixType,
  useT = FALSE,
  warnOutliers = 20,
  minmu = if (fitType == "glmGamPoi") 1e-06 else 0.5,
  parallel = FALSE,
  BPPARAM = bpparam()
)
```

## Arguments

- object:

  a DESeqDataSet object, see the constructor functions
  [`DESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md),
  [`DESeqDataSetFromMatrix`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md),
  [`DESeqDataSetFromHTSeqCount`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md).

- test:

  either "Wald" or "LRT", which will then use either Wald significance
  tests (defined by
  [`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)),
  or the likelihood ratio test on the difference in deviance between a
  full and reduced model formula (defined by
  [`nbinomLRT`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md))

- fitType:

  either "parametric", "local", "mean", or "glmGamPoi" for the type of
  fitting of dispersions to the mean intensity. See
  `estimateDispersions` for description.

- sfType:

  either "ratio", "poscounts", or "iterate" for the type of size factor
  estimation. See `estimateSizeFactors` for description.

- betaPrior:

  whether or not to put a zero-mean normal prior on the non-intercept
  coefficients See
  [`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
  for description of the calculation of the beta prior. In versions
  `>=1.16`, the default is set to `FALSE`, and shrunken LFCs are
  obtained afterwards using
  [`lfcShrink`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md).

- full:

  for `test="LRT"`, the full model formula, which is restricted to the
  formula in `design(object)`. alternatively, it can be a model matrix
  constructed by the user

- reduced:

  for `test="LRT"`, a reduced formula to compare the full against, i.e.,
  the full formula with the term(s) of interest removed. alternatively,
  it can be a model matrix constructed by the user

- quiet:

  whether to print messages at each step

- minReplicatesForReplace:

  the minimum number of replicates required in order to use
  [`replaceOutliers`](https://thelovelab.github.io/DESeq2/reference/replaceOutliers.md)
  on a sample. If there are samples with so many replicates, the model
  will be refit after these replacing outliers, flagged by Cook's
  distance. Set to `Inf` in order to never replace outliers. It set to
  `Inf` for `fitType="glmGamPoi"`.

- modelMatrixType:

  either "standard" or "expanded", which describe how the model matrix,
  X of the GLM formula is formed. "standard" is as created by
  `model.matrix` using the design formula. "expanded" includes an
  indicator variable for each level of factors in addition to an
  intercept. for more information see the Description of
  [`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md).
  betaPrior must be set to TRUE in order for expanded model matrices to
  be fit.

- useT:

  logical, passed to
  [`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md),
  default is FALSE, where Wald statistics are assumed to follow a
  standard Normal

- warnOutliers:

  numeric, if more than this number of rows have an outlier count (large
  Cook's distance), whether or not the outliers were replaced, `DESeq`
  will give a warning suggesting to look for problematic samples or to
  use a model more robust to outliers. Set to `Inf` to never give this
  warning (default is 20)

- minmu:

  lower bound on the estimated count for fitting gene-wise dispersion
  and for use with `nbinomWaldTest` and `nbinomLRT`. If
  `fitType="glmGamPoi"`, then 1e-6 will be used (as this fitType is
  optimized for single cell data, where a lower minmu is recommended),
  otherwise the default value as evaluated on bulk datasets is 0.5

- parallel:

  if FALSE, no parallelization. if TRUE, parallel execution using
  `BiocParallel`, see next argument `BPPARAM`. Two notes on running in
  parallel using `BiocParallel`: 1) it is recommended to filter out
  genes where all samples have low counts before running DESeq2 in
  parellel: this improves efficiency as otherwise you will be sending
  data to child processes, though those have little power for detection
  of differences, and will likely be removed by independent filtering
  anyway; 2) it may be advantageous to remove large, unneeded objects
  from your current R environment before calling `DESeq`, as it is
  possible that R's internal garbage collection will copy these files
  while running on worker nodes.

- BPPARAM:

  an optional parameter object passed internally to `bplapply` when
  `parallel=TRUE`. If not specified, the parameters last registered with
  `register` will be used.

## Value

a
[`DESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
object with results stored as metadata columns. These results should
accessed by calling the
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
function. By default this will return the log2 fold changes and p-values
for the last variable in the design formula. See
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
for how to access results for other variables.

## Details

The differential expression analysis uses a generalized linear model of
the form:

\$\$ K\_{ij} \sim \textrm{NB}( \mu\_{ij}, \alpha_i) \$\$ \$\$ \mu\_{ij}
= s_j q\_{ij} \$\$ \$\$ \log_2(q\_{ij}) = x\_{j.} \beta_i \$\$

where counts \\K\_{ij}\\ for gene i, sample j are modeled using a
Negative Binomial distribution with fitted mean \\\mu\_{ij}\\ and a
gene-specific dispersion parameter \\\alpha_i\\. The fitted mean is
composed of a sample-specific size factor \\s_j\\ and a parameter
\\q\_{ij}\\ proportional to the expected true concentration of fragments
for sample j. The coefficients \\\beta_i\\ give the log2 fold changes
for gene i for each column of the model matrix \\X\\. The
sample-specific size factors can be replaced by gene-specific
normalization factors for each sample using
[`normalizationFactors`](https://thelovelab.github.io/DESeq2/reference/normalizationFactors.md).

For details on the fitting of the log2 fold changes and calculation of
p-values, see
[`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
if using `test="Wald"`, or
[`nbinomLRT`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md)
if using `test="LRT"`.

Experiments without replicates do not allow for estimation of the
dispersion of counts around the expected value for each group, which is
critical for differential expression analysis. Analysis without
replicates was deprecated in v1.20 and is no longer supported since
v1.22.

The argument `minReplicatesForReplace` is used to decide which samples
are eligible for automatic replacement in the case of extreme Cook's
distance. By default, `DESeq` will replace outliers if the Cook's
distance is large for a sample which has 7 or more replicates (including
itself). Outlier replacement is turned off entirely for
`fitType="glmGamPoi"`. This replacement is performed by the
[`replaceOutliers`](https://thelovelab.github.io/DESeq2/reference/replaceOutliers.md)
function. This default behavior helps to prevent filtering genes based
on Cook's distance when there are many degrees of freedom. See
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
for more information about filtering using Cook's distance, and the
'Dealing with outliers' section of the vignette. Unlike the behavior of
[`replaceOutliers`](https://thelovelab.github.io/DESeq2/reference/replaceOutliers.md),
here original counts are kept in the matrix returned by `counts`,
original Cook's distances are kept in `assays(dds)[["cooks"]]`, and the
replacement counts used for fitting are kept in
`assays(dds)[["replaceCounts"]]`.

Note that if a log2 fold change prior is used (betaPrior=TRUE) then
expanded model matrices will be used in fitting. These are described in
[`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)
and in the vignette. The `contrast` argument of
[`results`](https://thelovelab.github.io/DESeq2/reference/results.md)
should be used for generating results tables.

## References

Love, M.I., Huber, W., Anders, S. (2014) Moderated estimation of fold
change and dispersion for RNA-seq data with DESeq2. Genome Biology,
15:550. <https://doi.org/10.1186/s13059-014-0550-8>

For `fitType="glmGamPoi"`:

Ahlmann-Eltze, C., Huber, W. (2020) glmGamPoi: Fitting Gamma-Poisson
Generalized Linear Models on Single Cell Count Data. Bioinformatics.
<https://doi.org/10.1093/bioinformatics/btaa1009>

## See also

`link{results}`,
[`lfcShrink`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md),
[`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md),
[`nbinomLRT`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md)

## Author

Michael Love

## Examples

``` r

# see vignette for suggestions on generating
# count tables from RNA-Seq data
cnts <- matrix(rnbinom(n=1000, mu=100, size=1/0.5), ncol=10)
cond <- factor(rep(1:2, each=5))

# object construction
dds <- DESeqDataSetFromMatrix(cnts, DataFrame(cond), ~ cond)
#> converting counts to integer mode

# standard analysis
dds <- DESeq(dds)
#> estimating size factors
#> estimating dispersions
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> -- note: fitType='parametric', but the dispersion trend was not well captured by the
#>    function: y = a/x + b, and a local regression fit was automatically substituted.
#>    specify fitType='local' or 'mean' to avoid this message next time.
#> final dispersion estimates
#> fitting model and testing
res <- results(dds)

# moderated log2 fold changes
resultsNames(dds)
#> [1] "Intercept"   "cond_2_vs_1"
resLFC <- lfcShrink(dds, coef=2, type="apeglm")
#> using 'apeglm' for LFC shrinkage. If used in published research, please cite:
#>     Zhu, A., Ibrahim, J.G., Love, M.I. (2018) Heavy-tailed prior distributions for
#>     sequence count data: removing the noise and preserving large differences.
#>     Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895

# an alternate analysis: likelihood ratio test
ddsLRT <- DESeq(dds, test="LRT", reduced= ~ 1)
#> using pre-existing size factors
#> estimating dispersions
#> found already estimated dispersions, replacing these
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> -- note: fitType='parametric', but the dispersion trend was not well captured by the
#>    function: y = a/x + b, and a local regression fit was automatically substituted.
#>    specify fitType='local' or 'mean' to avoid this message next time.
#> final dispersion estimates
#> fitting model and testing
resLRT <- results(ddsLRT)
```
