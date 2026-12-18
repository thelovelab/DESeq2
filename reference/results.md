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
#> gene1    60.66457     0.00961604  0.546599  0.0175925  0.985964  0.985964
#> gene2    46.42846    -0.56710495  0.655740 -0.8648321  0.387131  0.931528
#> gene3     2.83093     1.78079011  1.729791  1.0294829  0.303253  0.931528
#> gene4     1.70580    -1.59560782  2.490044 -0.6407950  0.521656  0.931528
#> gene5     1.03672     0.64903738  2.229040  0.2911735  0.770919  0.964483
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772       0.363150  0.529629   0.685667 0.4929228  0.931528
#> gene97  54.493652       0.930125  0.549838   1.691636 0.0907155  0.787746
#> gene98   0.728395       3.640338  3.837086   0.948724 0.3427608  0.931528
#> gene99  31.115426      -0.425945  0.569653  -0.747726 0.4546256  0.931528
#> gene100  3.494589       1.083892  1.604195   0.675661 0.4992559  0.931528

# the condition effect for genotype II
# this is, by definition, the main effect *plus* the interaction term
# (the extra condition effect in genotype II compared to genotype I).
results(dds, list( c("condition_B_vs_A","genotypeII.conditionB") ))
#> log2 fold change (MLE): condition_B_vs_A+genotypeII.conditionB effect 
#> Wald test p-value: condition_B_vs_A+genotypeII.conditionB effect 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1    60.66457      0.0628363  0.548904   0.114476  0.908861  0.956344
#> gene2    46.42846     -0.0679049  0.660300  -0.102840  0.918090  0.956344
#> gene3     2.83093      1.0175207  1.696238   0.599869  0.548594  0.956344
#> gene4     1.70580     -1.4342065  2.191346  -0.654487  0.512798  0.956344
#> gene5     1.03672     -1.7212485  2.402006  -0.716588  0.473628  0.956344
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772      0.0331537  0.527197  0.0628868  0.949857  0.958883
#> gene97  54.493652      0.0891293  0.549157  0.1623020  0.871068  0.956344
#> gene98   0.728395      1.8984995  3.945867  0.4811362  0.630420  0.956344
#> gene99  31.115426     -0.7306571  0.585021 -1.2489407  0.211687  0.956344
#> gene100  3.494589      0.4184757  1.566796  0.2670901  0.789400  0.956344

# the interaction term, answering: is the condition effect *different* across genotypes?
results(dds, name="genotypeII.conditionB")
#> log2 fold change (MLE): genotypeII.conditionB 
#> Wald test p-value: genotypeII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1    60.66457      0.0532202  0.774639  0.0687033  0.945226  0.987527
#> gene2    46.42846      0.4992001  0.930586  0.5364364  0.591657  0.987527
#> gene3     2.83093     -0.7632694  2.422675 -0.3150523  0.752722  0.987527
#> gene4     1.70580      0.1614013  3.316952  0.0486595  0.961191  0.987527
#> gene5     1.03672     -2.3702859  3.276906 -0.7233305  0.469477  0.986346
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772      -0.329996  0.747291  -0.441590  0.658786  0.987527
#> gene97  54.493652      -0.840996  0.777106  -1.082214  0.279157  0.844585
#> gene98   0.728395      -1.741838  5.503810  -0.316479  0.751639  0.987527
#> gene99  31.115426      -0.304713  0.816550  -0.373171  0.709022  0.987527
#> gene100  3.494589      -0.665416  2.242378  -0.296746  0.766661  0.987527
 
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
#> gene1     33.7676      0.0900804  0.520372  0.1731076  0.862567  0.996541
#> gene2      7.0751     -0.6559456  1.184787 -0.5536402  0.579825  0.996541
#> gene3     42.3946      0.6366207  0.569481  1.1178957  0.263612  0.952589
#> gene4     10.5910     -1.3734363  0.845147 -1.6250865  0.104144  0.946765
#> gene5     33.9236      0.0424687  0.647913  0.0655469  0.947739  0.996541
#> ...           ...            ...       ...        ...       ...       ...
#> gene96    30.2104      0.1519742  0.565537  0.2687254  0.788141  0.996541
#> gene97    12.2665     -0.6235538  1.033374 -0.6034152  0.546233  0.958303
#> gene98    13.9592      0.1618188  0.861299  0.1878776  0.850973  0.996541
#> gene99   194.1464      0.6032205  0.486980  1.2386973  0.215458  0.952589
#> gene100   11.4140     -0.0556299  1.051568 -0.0529018  0.957810  0.996541

# the condition effect for genotype III.
# this is the main effect *plus* the interaction term
# (the extra condition effect in genotype III compared to genotype I).
results(dds, contrast=list( c("condition_B_vs_A","genotypeIII.conditionB") ))
#> log2 fold change (MLE): condition_B_vs_A+genotypeIII.conditionB effect 
#> Wald test p-value: condition_B_vs_A+genotypeIII.conditionB effect 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>         <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1     33.7676      -0.114464  0.523381 -0.218702  0.826882  0.935389
#> gene2      7.0751       0.430156  1.129295  0.380907  0.703273  0.935389
#> gene3     42.3946      -0.440165  0.574767 -0.765815  0.443787  0.838916
#> gene4     10.5910       0.441109  0.856656  0.514920  0.606609  0.892072
#> gene5     33.9236       0.128756  0.639069  0.201474  0.840328  0.935389
#> ...           ...            ...       ...       ...       ...       ...
#> gene96    30.2104      -0.397940  0.550541 -0.722816  0.469793  0.838916
#> gene97    12.2665      -1.507424  1.049123 -1.436842  0.150763  0.746597
#> gene98    13.9592      -0.616778  0.842303 -0.732253  0.464014  0.838916
#> gene99   194.1464       0.132426  0.487784  0.271485  0.786018  0.935389
#> gene100   11.4140       0.827566  1.039592  0.796048  0.426004  0.838916
 
# the interaction term for condition effect in genotype III vs genotype I.
# this tests if the condition effect is different in III compared to I
results(dds, name="genotypeIII.conditionB")
#> log2 fold change (MLE): genotypeIII.conditionB 
#> Wald test p-value: genotypeIII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1     33.7676     -0.2045448  0.738048 -0.2771430  0.781670  0.962849
#> gene2      7.0751      1.0861013  1.636770  0.6635637  0.506970  0.907447
#> gene3     42.3946     -1.0767857  0.809114 -1.3308207  0.183248  0.770467
#> gene4     10.5910      1.8145457  1.203382  1.5078712  0.131587  0.770467
#> gene5     33.9236      0.0862874  0.910055  0.0948156  0.924461  0.970988
#> ...           ...            ...       ...        ...       ...       ...
#> gene96    30.2104      -0.549914  0.789257  -0.696749  0.485960  0.907447
#> gene97    12.2665      -0.883870  1.472588  -0.600216  0.548363  0.907447
#> gene98    13.9592      -0.778597  1.204702  -0.646298  0.518086  0.907447
#> gene99   194.1464      -0.470794  0.689262  -0.683041  0.494581  0.907447
#> gene100   11.4140       0.883196  1.478696   0.597280  0.550320  0.907447

# the interaction term for condition effect in genotype III vs genotype II.
# this tests if the condition effect is different in III compared to II
results(dds, contrast=list("genotypeIII.conditionB", "genotypeII.conditionB"))
#> log2 fold change (MLE): genotypeIII.conditionB vs genotypeII.conditionB 
#> Wald test p-value: genotypeIII.conditionB vs genotypeII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1     33.7676      -0.910582  0.739992  -1.230530  0.218499  0.858510
#> gene2      7.0751       1.223363  1.595620   0.766700  0.443260  0.861078
#> gene3     42.3946       0.422153  0.823291   0.512762  0.608118  0.894291
#> gene4     10.5910       0.783746  1.233736   0.635262  0.525258  0.861078
#> gene5     33.9236       0.727593  0.902791   0.805937  0.420279  0.861078
#> ...           ...            ...       ...        ...       ...       ...
#> gene96    30.2104     -0.7290178  0.792752 -0.9196044  0.357780  0.861078
#> gene97    12.2665     -1.3163450  1.461894 -0.9004381  0.367887  0.861078
#> gene98    13.9592     -1.7248640  1.212883 -1.4221189  0.154992  0.858510
#> gene99   194.1464     -0.0382146  0.688160 -0.0555316  0.955715  1.000000
#> gene100   11.4140      1.1766784  1.504160  0.7822828  0.434048  0.861078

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
#> gene1     33.7676      -0.114464  0.523381 -0.218702  0.826882  0.935389
#> gene2      7.0751       0.430157  1.129296  0.380907  0.703272  0.935389
#> gene3     42.3946      -0.440165  0.574767 -0.765815  0.443786  0.838915
#> gene4     10.5910       0.441111  0.856656  0.514922  0.606608  0.892070
#> gene5     33.9236       0.128756  0.639069  0.201474  0.840328  0.935389
#> ...           ...            ...       ...       ...       ...       ...
#> gene96    30.2104      -0.397940  0.550541 -0.722817  0.469793  0.838915
#> gene97    12.2665      -1.507424  1.049124 -1.436841  0.150763  0.746597
#> gene98    13.9592      -0.616779  0.842303 -0.732253  0.464014  0.838915
#> gene99   194.1464       0.132426  0.487784  0.271485  0.786018  0.935389
#> gene100   11.4140       0.827566  1.039593  0.796048  0.426004  0.838915
```
