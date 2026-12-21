# Extract results from a DESeq analysis

`results` extracts a result table from a DESeq analysis giving base
means across samples, log2 fold changes, standard errors, test
statistics, p-values and adjusted p-values; `resultsNames` returns the
names of the estimated effects (coefficents) of the model;
`removeResults` returns a `DESeqDataSet` object with results columns
removed.

## Usage

``` r
results(
  object,
  contrast,
  name,
  lfcThreshold = 0,
  altHypothesis = c("greaterAbs", "greaterAbsUPSHOT", "lessAbs", "greater", "less",
    "greaterAbs2014"),
  listValues = c(1, -1),
  cooksCutoff,
  independentFiltering = TRUE,
  alpha = 0.1,
  filter,
  theta,
  pAdjustMethod = "BH",
  filterFun,
  format = c("DataFrame", "GRanges", "GRangesList"),
  saveCols = NULL,
  test = c("Wald", "LRT"),
  addMLE = FALSE,
  tidy = FALSE,
  parallel = FALSE,
  BPPARAM = bpparam(),
  minmu = 0.5
)

resultsNames(object)

removeResults(object)
```

## Arguments

- object:

  a DESeqDataSet, on which one of the following functions has already
  been called:
  [`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md),
  [`nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md),
  or
  [`nbinomLRT`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md)

- contrast:

  this argument specifies what comparison to extract from the `object`
  to build a results table. one of either:

  - a character vector with exactly three elements: the name of a factor
    in the design formula, the name of the numerator level for the fold
    change, and the name of the denominator level for the fold change
    (simplest case)

  - a list of 2 character vectors: the names of the fold changes for the
    numerator, and the names of the fold changes for the denominator.
    these names should be elements of `resultsNames(object)`. if the
    list is length 1, a second element is added which is the empty
    character vector,
    [`character()`](https://rdrr.io/r/base/character.html). (more
    general case, can be to combine interaction terms and main effects)

  - a numeric contrast vector with one element for each element in
    `resultsNames(object)` (most general case)

  If specified, the `name` argument is ignored.

- name:

  the name of the individual effect (coefficient) for building a results
  table. Use this argument rather than `contrast` for continuous
  variables, individual effects or for individual interaction terms. The
  value provided to `name` must be an element of `resultsNames(object)`.

- lfcThreshold:

  a non-negative value which specifies a log2 fold change threshold. The
  default value is 0, corresponding to a test that the log2 fold changes
  are equal to zero. The user can specify the alternative hypothesis
  using the `altHypothesis` argument, which defaults to testing for log2
  fold changes greater in absolute value than a given threshold. If
  `lfcThreshold` is specified, the results are for Wald tests, and LRT
  p-values will be overwritten.

- altHypothesis:

  character which specifies the alternative hypothesis, i.e. those
  values of log2 fold change which the user is interested in finding.
  The complement of this set of values is the null hypothesis which will
  be tested. If the log2 fold change specified by `name` or by
  `contrast` is written as \\ \beta \\, then the possible values for
  `altHypothesis` represent the following alternate hypotheses:

  - greaterAbs: \\\|\beta\| \> \textrm{lfcThreshold} \\, and p-values
    are two-tailed

  - greaterAbsUPSHOT: same as `greaterAbs`. Provides more power than
    `"greaterAbs"` and is valid when the distribution for \\\beta\\ is
    unimodal about zero in the interval
    \\\[-\mathrm{lfcThreshold},\mathrm{lfcThreshold}\]\\

  - lessAbs: \\ \|\beta\| \< \textrm{lfcThreshold} \\, p-values are the
    maximum of the upper and lower tests. The Wald statistic given is
    positive, an SE-scaled distance from the closest boundary

  - greater: \\ \beta \> \textrm{lfcThreshold} \\

  - less: \\ \beta \< -\textrm{lfcThreshold} \\

  - greaterAbs2014: older implementation of greaterAbs from 2014, less
    power

- listValues:

  only used if a list is provided to `contrast`: a numeric of length
  two: the log2 fold changes in the list are multiplied by these values.
  the first number should be positive and the second negative. by
  default this is `c(1,-1)`

- cooksCutoff:

  theshold on Cook's distance, such that if one or more samples for a
  row have a distance higher, the p-value for the row is set to NA. The
  default cutoff is the .99 quantile of the F(p, m-p) distribution,
  where p is the number of coefficients being fitted and m is the number
  of samples. Set to `Inf` or `FALSE` to disable the resetting of
  p-values to NA. Note: only the Cook's distances of samples with
  leverage of at most 1/3 in the design are used, which for a design
  with groups only are the samples in groups with 3 or more samples. If
  no sample qualifies (e.g. one sample for each combination of two
  factors), p-values are not set to NA for outliers; see
  [`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)
  and
  [`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md).

- independentFiltering:

  logical, whether independent filtering should be applied automatically

- alpha:

  the significance cutoff used for optimizing the independent filtering
  (by default 0.1). If the adjusted p-value cutoff (FDR) will be a value
  other than 0.1, `alpha` should be set to that value.

- filter:

  the vector of filter statistics over which the independent filtering
  will be optimized. By default the mean of normalized counts is used.

- theta:

  the quantiles at which to assess the number of rejections from
  independent filtering

- pAdjustMethod:

  the method to use for adjusting p-values, see
  [`?p.adjust`](https://rdrr.io/r/stats/p.adjust.html)

- filterFun:

  an optional custom function for performing independent filtering and
  p-value adjustment, with arguments `res` (a DESeqResults object),
  `filter` (the quantitity for filtering tests), `alpha` (the target
  FDR), `pAdjustMethod`. This function should return a DESeqResults
  object with a `padj` column.

- format:

  character, either `"DataFrame"`, `"GRanges"`, or `"GRangesList"`,
  whether the results should be printed as a
  [`DESeqResults`](https://thelovelab.github.io/DESeq2/reference/DESeqResults.md)
  DataFrame, or if the results DataFrame should be attached as metadata
  columns to the `GRanges` or `GRangesList` `rowRanges` of the
  `DESeqDataSet`. If the `rowRanges` is a `GRangesList`, and `GRanges`
  is requested, the range of each gene will be returned

- saveCols:

  character or numeric vector, the columns of `mcols(object)` to pass
  into the `results` output

- test:

  this is automatically detected internally if not provided. the one
  exception is after `nbinomLRT` has been run, `test="Wald"` will
  generate Wald statistics and Wald test p-values.

- addMLE:

  if `betaPrior=TRUE` was used (non-default), this logical argument
  specifies if the "unshrunken" maximum likelihood estimates (MLE) of
  log2 fold change should be added as a column to the results table
  (default is FALSE). This argument is preserved for backward
  compatability, as now `betaPrior=FALSE` by default and the recommended
  pipeline is to generate shrunken MAP estimates using
  [`lfcShrink`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md).
  This argument functionality is only implemented for `contrast`
  specified as three element character vectors.

- tidy:

  whether to output the results table with rownames as a first column
  'row'. the table will also be coerced to `data.frame`

- parallel:

  if FALSE, no parallelization. if TRUE, parallel execution using
  `BiocParallel`, see next argument `BPPARAM`

- BPPARAM:

  an optional parameter object passed internally to `bplapply` when
  `parallel=TRUE`. If not specified, the parameters last registered with
  `register` will be used.

- minmu:

  lower bound on the estimated count (used when calculating contrasts)

## Value

For `results`: a
[`DESeqResults`](https://thelovelab.github.io/DESeq2/reference/DESeqResults.md)
object, which is a simple subclass of DataFrame. This object contains
the results columns: `baseMean`, `log2FoldChange`, `lfcSE`, `stat`,
`pvalue` and `padj`, and also includes metadata columns of variable
information. The `lfcSE` gives the standard error of the
`log2FoldChange`. For the Wald test, `stat` is the Wald statistic: the
`log2FoldChange` divided by `lfcSE`, which is compared to a standard
Normal distribution to generate a two-tailed `pvalue`. For the
likelihood ratio test (LRT), `stat` is the difference in deviance
between the reduced model and the full model, which is compared to a
chi-squared distribution to generate a `pvalue`.

For `resultsNames`: the names of the columns available as results,
usually a combination of the variable name and a level

For `removeResults`: the original `DESeqDataSet` with results metadata
columns removed

## Details

The results table when printed will provide the information about the
comparison, e.g. "log2 fold change (MAP): condition treated vs
untreated", meaning that the estimates are of log2(treated / untreated),
as would be returned by `contrast=c("condition","treated","untreated")`.
Multiple results can be returned for analyses beyond a simple two group
comparison, so `results` takes arguments `contrast` and `name` to help
the user pick out the comparisons of interest for printing a results
table. The use of the `contrast` argument is recommended for exact
specification of the levels which should be compared and their order.

If `results` is run without specifying `contrast` or `name`, it will
return the comparison of the last level of the last variable in the
design formula over the first level of this variable. For example, for a
simple two-group comparison, this would return the log2 fold changes of
the second group over the first group (the reference level). Please see
examples below and in the vignette.

The argument `contrast` can be used to generate results tables for any
comparison of interest, for example, the log2 fold change between two
levels of a factor, and its usage is described below. It can also
accomodate more complicated numeric comparisons. Note that `contrast`
will set to 0 the estimated LFC in a comparison of two groups, where all
of the counts in the two groups are equal to 0 (while other groups have
positive counts), while `name` will not automatically set these LFC to
0. The test statistic used for a contrast is:

\$\$ c^t \beta / \sqrt{c^t \Sigma c } \$\$

The argument `name` can be used to generate results tables for
individual effects, which must be individual elements of
`resultsNames(object)`. These individual effects could represent
continuous covariates, effects for individual levels, or individual
interaction effects.

Information on the comparison which was used to build the results table,
and the statistical test which was used for p-values (Wald test or
likelihood ratio test) is stored within the object returned by
`results`. This information is in the metadata columns of the results
table, which is accessible by calling `mcols` on the
[`DESeqResults`](https://thelovelab.github.io/DESeq2/reference/DESeqResults.md)
object returned by `results`.

On p-values:

By default, independent filtering is performed to select a set of genes
for multiple test correction which maximizes the number of adjusted
p-values less than a given critical value `alpha` (by default 0.1). See
the reference in this man page for details on independent filtering. The
filter used for maximizing the number of rejections is the mean of
normalized counts for all samples in the dataset. Several arguments from
the `filtered_p` function of the genefilter package (used within the
`results` function) are provided here to control the independent
filtering behavior. (Note `filtered_p` R code is now copied into DESeq2
package to avoid gfortran requirements.) In DESeq2 version \>= 1.10, the
threshold that is chosen is the lowest quantile of the filter for which
the number of rejections is close to the peak of a curve fit to the
number of rejections over the filter quantiles. 'Close to' is defined as
within 1 residual standard deviation. The adjusted p-values for the
genes which do not pass the filter threshold are set to `NA`.

By default, `results` assigns a p-value of `NA` to genes containing
count outliers, as identified using Cook's distance. See the
`cooksCutoff` argument for control of this behavior, and
[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)
for the dispersion used for Cook's distance and the samples which are
considered. Cook's distances for each sample are accessible as a matrix
"cooks" stored in the `assays()` list. This measure is useful for
identifying rows where the observed counts might not fit to a Negative
Binomial distribution.

For analyses using the likelihood ratio test (using
[`nbinomLRT`](https://thelovelab.github.io/DESeq2/reference/nbinomLRT.md)),
the p-values are determined solely by the difference in deviance between
the full and reduced model formula. A single log2 fold change is printed
in the results table for consistency with other results table outputs,
however the test statistic and p-values may nevertheless involve the
testing of one or more log2 fold changes. Which log2 fold change is
printed in the results table can be controlled using the `name`
argument, or by default this will be the estimated coefficient for the
last element of `resultsNames(object)`.

If `useT=TRUE` was specified when running `DESeq` or `nbinomWaldTest`,
then the p-value generated by `results` will also make use of the t
distribution for the Wald statistic, using the degrees of freedom in
`mcols(object)$tDegreesFreedom`.

## References

Richard Bourgon, Robert Gentleman, Wolfgang Huber: Independent filtering
increases detection power for high-throughput experiments. PNAS (2010),
<http://dx.doi.org/10.1073/pnas.0914005107>

## See also

[`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md),
[`lfcShrink`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md)

## Examples

``` r

## Example 1: two-group comparison

dds <- makeExampleDESeqDataSet(m=4)

dds <- DESeq(dds)
#> estimating size factors
#> estimating dispersions
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> final dispersion estimates
#> fitting model and testing
res <- results(dds, contrast=c("condition","B","A"))

# with more than two groups, the call would look similar, e.g.:
# results(dds, contrast=c("condition","C","A"))
# etc.

## Example 2: two conditions, two genotypes, with an interaction term

dds <- makeExampleDESeqDataSet(n=100,m=12)
dds$genotype <- factor(rep(rep(c("I","II"),each=3),2))

design(dds) <- ~ genotype + condition + genotype:condition
dds <- DESeq(dds) 
#> estimating size factors
#> estimating dispersions
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> final dispersion estimates
#> fitting model and testing
resultsNames(dds)
#> [1] "Intercept"             "genotype_II_vs_I"      "condition_B_vs_A"     
#> [4] "genotypeII.conditionB"

# the condition effect for genotype I (the main effect)
results(dds, contrast=c("condition","B","A"))
#> log2 fold change (MLE): condition B vs A 
#> Wald test p-value: condition B vs A 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1    60.66457     0.00961429  0.546944  0.0175782  0.985975  0.985975
#> gene2    46.42846    -0.56710164  0.655260 -0.8654609  0.386786  0.926396
#> gene3     2.83093     1.78089712  1.706449  1.0436276  0.296658  0.926396
#> gene4     1.70580    -1.59529711  2.460718 -0.6483057  0.516787  0.926396
#> gene5     1.03672     0.64909021  2.195860  0.2955972  0.767538  0.962102
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772       0.363151  0.529909   0.685308 0.4931498  0.926396
#> gene97  54.493652       0.930125  0.549866   1.691549 0.0907321  0.768370
#> gene98   0.728395       3.640233  3.759881   0.968178 0.3329556  0.926396
#> gene99  31.115426      -0.425909  0.567690  -0.750249 0.4531045  0.926396
#> gene100  3.494589       1.084223  1.585472   0.683849 0.4940708  0.926396

# the condition effect for genotype II
# this is, by definition, the main effect *plus* the interaction term
# (the extra condition effect in genotype II compared to genotype I).
results(dds, list( c("condition_B_vs_A","genotypeII.conditionB") ))
#> log2 fold change (MLE): condition_B_vs_A+genotypeII.conditionB effect 
#> Wald test p-value: condition_B_vs_A+genotypeII.conditionB effect 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1    60.66457      0.0628412  0.549248   0.114413  0.908910  0.956286
#> gene2    46.42846     -0.0679023  0.659823  -0.102910  0.918034  0.956286
#> gene3     2.83093      1.0174724  1.672410   0.608387  0.542931  0.956286
#> gene4     1.70580     -1.4344382  2.157965  -0.664718  0.506231  0.956286
#> gene5     1.03672     -1.7213729  2.371239  -0.725938  0.467877  0.956286
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772      0.0331539  0.527478  0.0628535  0.949883  0.958592
#> gene97  54.493652      0.0891293  0.549185  0.1622938  0.871074  0.956286
#> gene98   0.728395      1.8992912  3.870739  0.4906792  0.623653  0.956286
#> gene99  31.115426     -0.7306280  0.583109 -1.2529874  0.210210  0.956286
#> gene100  3.494589      0.4185300  1.547619  0.2704348  0.786826  0.956286

# the interaction term, answering: is the condition effect *different* across genotypes?
results(dds, name="genotypeII.conditionB")
#> log2 fold change (MLE): genotypeII.conditionB 
#> Wald test p-value: genotypeII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1    60.66457      0.0532269  0.775126  0.0686687  0.945253  0.986863
#> gene2    46.42846      0.4991993  0.929909  0.5368261  0.591388  0.986863
#> gene3     2.83093     -0.7634247  2.389326 -0.3195146  0.749336  0.986863
#> gene4     1.70580      0.1608590  3.272890  0.0491489  0.960801  0.986863
#> gene5     1.03672     -2.3704631  3.231787 -0.7334838  0.463263  0.985667
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772      -0.329997  0.747687  -0.441357  0.658955  0.986863
#> gene97  54.493652      -0.840996  0.777146  -1.082159  0.279182  0.832684
#> gene98   0.728395      -1.740942  5.396132  -0.322628  0.746977  0.986863
#> gene99  31.115426      -0.304719  0.813810  -0.374435  0.708081  0.986863
#> gene100  3.494589      -0.665693  2.215584  -0.300459  0.763827  0.986863
 
## Example 3: two conditions, three genotypes

# ~~~ Using interaction terms ~~~

dds <- makeExampleDESeqDataSet(n=100,m=18)
dds$genotype <- factor(rep(rep(c("I","II","III"),each=3),2))
design(dds) <- ~ genotype + condition + genotype:condition
dds <- DESeq(dds)
#> estimating size factors
#> estimating dispersions
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> final dispersion estimates
#> fitting model and testing
resultsNames(dds)
#> [1] "Intercept"              "genotype_II_vs_I"       "genotype_III_vs_I"     
#> [4] "condition_B_vs_A"       "genotypeII.conditionB"  "genotypeIII.conditionB"

# the condition effect for genotype I (the main effect)
results(dds, contrast=c("condition","B","A"))
#> log2 fold change (MLE): condition B vs A 
#> Wald test p-value: condition B vs A 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1     33.7676      0.0900593  0.518994  0.1735268  0.862237  0.997260
#> gene2      7.0751     -0.6556175  1.173389 -0.5587383  0.576340  0.993690
#> gene3     42.3946      0.6366172  0.568976  1.1188830  0.263190  0.944915
#> gene4     10.5910     -1.3733713  0.836863 -1.6410940  0.100778  0.916163
#> gene5     33.9236      0.0424646  0.646499  0.0656839  0.947629  0.997260
#> ...           ...            ...       ...        ...       ...       ...
#> gene96    30.2104      0.1519781  0.563720  0.2695984  0.787469  0.997260
#> gene97    12.2665     -0.6234721  1.026632 -0.6072984  0.543653  0.953777
#> gene98    13.9592      0.1618409  0.855722  0.1891279  0.849993  0.997260
#> gene99   194.1464      0.6032072  0.490180  1.2305833  0.218479  0.944915
#> gene100   11.4140     -0.0557046  1.043425 -0.0533863  0.957424  0.997260

# the condition effect for genotype III.
# this is the main effect *plus* the interaction term
# (the extra condition effect in genotype III compared to genotype I).
results(dds, contrast=list( c("condition_B_vs_A","genotypeIII.conditionB") ))
#> log2 fold change (MLE): condition_B_vs_A+genotypeIII.conditionB effect 
#> Wald test p-value: condition_B_vs_A+genotypeIII.conditionB effect 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>         <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1     33.7676      -0.114469  0.522010 -0.219285  0.826428  0.935001
#> gene2      7.0751       0.430541  1.117359  0.385320  0.700000  0.933334
#> gene3     42.3946      -0.440160  0.574266 -0.766474  0.443394  0.835593
#> gene4     10.5910       0.441305  0.848488  0.520107  0.602989  0.886748
#> gene5     33.9236       0.128741  0.637635  0.201904  0.839992  0.935001
#> ...           ...            ...       ...       ...       ...       ...
#> gene96    30.2104      -0.397912  0.548675 -0.725224  0.468315  0.835593
#> gene97    12.2665      -1.507366  1.042482 -1.445939  0.148194  0.760906
#> gene98    13.9592      -0.616815  0.836600 -0.737288  0.460947  0.835593
#> gene99   194.1464       0.132415  0.490979  0.269695  0.787395  0.935001
#> gene100   11.4140       0.827560  1.031352  0.802402  0.422320  0.835593
 
# the interaction term for condition effect in genotype III vs genotype I.
# this tests if the condition effect is different in III compared to I
results(dds, name="genotypeIII.conditionB")
#> log2 fold change (MLE): genotypeIII.conditionB 
#> Wald test p-value: genotypeIII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>         <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1     33.7676     -0.2045284  0.736104 -0.277853  0.781125  0.962392
#> gene2      7.0751      1.0861584  1.620285  0.670350  0.502635  0.907486
#> gene3     42.3946     -1.0767772  0.808402 -1.331982  0.182866  0.758537
#> gene4     10.5910      1.8146760  1.191751  1.522698  0.127834  0.758537
#> gene5     33.9236      0.0862767  0.908042  0.095014  0.924304  0.970849
#> ...           ...            ...       ...       ...       ...       ...
#> gene96    30.2104      -0.549890  0.786654 -0.699024  0.484537  0.907486
#> gene97    12.2665      -0.883893  1.463126 -0.604113  0.545768  0.907486
#> gene98    13.9592      -0.778656  1.196727 -0.650654  0.515270  0.907486
#> gene99   194.1464      -0.470793  0.693784 -0.678587  0.497400  0.907486
#> gene100   11.4140       0.883264  1.467112  0.602043  0.547146  0.907486

# the interaction term for condition effect in genotype III vs genotype II.
# this tests if the condition effect is different in III compared to II
results(dds, contrast=list("genotypeIII.conditionB", "genotypeII.conditionB"))
#> log2 fold change (MLE): genotypeIII.conditionB vs genotypeII.conditionB 
#> Wald test p-value: genotypeIII.conditionB vs genotypeII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1     33.7676      -0.910612  0.738053  -1.233802  0.217277  0.843065
#> gene2      7.0751       1.223773  1.578718   0.775169  0.438240  0.854614
#> gene3     42.3946       0.422158  0.822592   0.513205  0.607808  0.893835
#> gene4     10.5910       0.783946  1.222394   0.641320  0.521315  0.854614
#> gene5     33.9236       0.727584  0.900762   0.807742  0.419239  0.854614
#> ...           ...            ...       ...        ...       ...       ...
#> gene96    30.2104     -0.7289839   0.79016 -0.9225776  0.356227  0.854614
#> gene97    12.2665     -1.3163783   1.45236 -0.9063696  0.364740  0.854614
#> gene98    13.9592     -1.7248790   1.20496 -1.4314802  0.152293  0.843065
#> gene99   194.1464     -0.0382232   0.69269 -0.0551808  0.955994  1.000000
#> gene100   11.4140      1.1766972   1.49278  0.7882611  0.430544  0.854614

# Note that a likelihood ratio could be used to test if there are any
# differences in the condition effect between the three genotypes.

# ~~~ Using a grouping variable ~~~

# This is a useful construction when users just want to compare
# specific groups which are combinations of variables.

dds$group <- factor(paste0(dds$genotype, dds$condition))
design(dds) <- ~ group
dds <- DESeq(dds)
#> using pre-existing size factors
#> estimating dispersions
#> found already estimated dispersions, replacing these
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> final dispersion estimates
#> fitting model and testing
resultsNames(dds)
#> [1] "Intercept"        "group_IB_vs_IA"   "group_IIA_vs_IA"  "group_IIB_vs_IA" 
#> [5] "group_IIIA_vs_IA" "group_IIIB_vs_IA"

# the condition effect for genotypeIII
results(dds, contrast=c("group", "IIIB", "IIIA"))
#> log2 fold change (MLE): group IIIB vs IIIA 
#> Wald test p-value: group IIIB vs IIIA 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>         <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1     33.7676      -0.114469  0.522011 -0.219285  0.826428  0.935001
#> gene2      7.0751       0.430542  1.117360  0.385321  0.700000  0.933333
#> gene3     42.3946      -0.440160  0.574266 -0.766474  0.443394  0.835594
#> gene4     10.5910       0.441306  0.848489  0.520109  0.602988  0.886747
#> gene5     33.9236       0.128741  0.637636  0.201904  0.839992  0.935001
#> ...           ...            ...       ...       ...       ...       ...
#> gene96    30.2104      -0.397912  0.548675 -0.725224  0.468315  0.835594
#> gene97    12.2665      -1.507366  1.042483 -1.445938  0.148195  0.760909
#> gene98    13.9592      -0.616815  0.836600 -0.737288  0.460947  0.835594
#> gene99   194.1464       0.132415  0.490979  0.269695  0.787395  0.935001
#> gene100   11.4140       0.827560  1.031353  0.802402  0.422320  0.835594
```
