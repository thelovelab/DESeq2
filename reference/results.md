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
  p-values to NA. Note: this test excludes the Cook's distance of
  samples belonging to experimental groups with only 2 samples. If no
  samples belong to groups with 3 or more samples (e.g. with numeric
  covariates in the design), p-values are not set to NA for outliers;
  see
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
`cooksCutoff` argument for control of this behavior. Cook's distances
for each sample are accessible as a matrix "cooks" stored in the
`assays()` list. This measure is useful for identifying rows where the
observed counts might not fit to a Negative Binomial distribution.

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
#> gene1    60.66457     0.00961558  0.546691  0.0175887  0.985967  0.985967
#> gene2    46.42846    -0.56710787  0.656165 -0.8642767  0.387436  0.935104
#> gene3     2.83093     1.78074970  1.738992  1.0240128  0.305829  0.935104
#> gene4     1.70580    -1.59573342  2.502261 -0.6377165  0.523658  0.935104
#> gene5     1.03672     0.64901627  2.242736  0.2893859  0.772286  0.965456
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772       0.363150  0.529747   0.685516 0.4930187  0.935104
#> gene97  54.493652       0.930125  0.550049   1.690984 0.0908399  0.795863
#> gene98   0.728395       3.640379  3.868973   0.940916 0.3467479  0.935104
#> gene99  31.115426      -0.425963  0.570675  -0.746419 0.4554141  0.935104
#> gene100  3.494589       1.083758  1.611985   0.672313 0.5013847  0.935104

# the condition effect for genotype II
# this is, by definition, the main effect *plus* the interaction term
# (the extra condition effect in genotype II compared to genotype I).
results(dds, list( c("condition_B_vs_A","genotypeII.conditionB") ))
#> log2 fold change (MLE): condition_B_vs_A+genotypeII.conditionB effect 
#> Wald test p-value: condition_B_vs_A+genotypeII.conditionB effect 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1    60.66457      0.0628376  0.548996   0.114459  0.908874  0.956396
#> gene2    46.42846     -0.0679072  0.660722  -0.102777  0.918140  0.956396
#> gene3     2.83093      1.0175397  1.705627   0.596578  0.550789  0.956396
#> gene4     1.70580     -1.4341128  2.205218  -0.650327  0.515481  0.956396
#> gene5     1.03672     -1.7211987  2.414724  -0.712793  0.475974  0.956396
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772      0.0331538  0.527316  0.0628728  0.949868  0.959012
#> gene97  54.493652      0.0891298  0.549369  0.1622403  0.871117  0.956396
#> gene98   0.728395      1.8981854  3.976918  0.4773006  0.633148  0.956396
#> gene99  31.115426     -0.7306721  0.586017 -1.2468452  0.212454  0.956396
#> gene100  3.494589      0.4184536  1.574771  0.2657234  0.790452  0.956396

# the interaction term, answering: is the condition effect *different* across genotypes?
results(dds, name="genotypeII.conditionB")
#> log2 fold change (MLE): genotypeII.conditionB 
#> Wald test p-value: genotypeII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1    60.66457       0.053222  0.774769  0.0686941  0.945233  0.987801
#> gene2    46.42846       0.499201  0.931184  0.5360923  0.591895  0.987801
#> gene3     2.83093      -0.763210  2.435818 -0.3133280  0.754031  0.987801
#> gene4     1.70580       0.161621  3.335289  0.0484578  0.961351  0.987801
#> gene5     1.03672      -2.370215  3.295544 -0.7192181  0.472007  0.984642
#> ...           ...            ...       ...        ...       ...       ...
#> gene96  59.306772      -0.329996  0.747458  -0.441491  0.658857  0.987801
#> gene97  54.493652      -0.840995  0.777406  -1.081796  0.279343  0.849662
#> gene98   0.728395      -1.742194  5.548299  -0.314005  0.753517  0.987801
#> gene99  31.115426      -0.304709  0.817976  -0.372516  0.709509  0.987801
#> gene100  3.494589      -0.665304  2.253523  -0.295228  0.767819  0.987801
 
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
#> gene1     33.7676      0.0900864  0.520765  0.1729885  0.862660  0.996572
#> gene2      7.0751     -0.6560680  1.189119 -0.5517261  0.581136  0.996572
#> gene3     42.3946      0.6366210  0.569515  1.1178296  0.263640  0.953397
#> gene4     10.5910     -1.3734604  0.848271 -1.6191291  0.105419  0.953397
#> gene5     33.9236      0.0424699  0.648314  0.0655082  0.947769  0.996572
#> ...           ...            ...       ...        ...       ...       ...
#> gene96    30.2104      0.1519730  0.566110  0.2684513  0.788352  0.996572
#> gene97    12.2665     -0.6235840  1.035895 -0.6019760  0.547190  0.961010
#> gene98    13.9592      0.1618105  0.863444  0.1874012  0.851346  0.996572
#> gene99   194.1464      0.6032269  0.485468  1.2425685  0.214027  0.953397
#> gene100   11.4140     -0.0556023  1.054621 -0.0527225  0.957953  0.996572

# the condition effect for genotype III.
# this is the main effect *plus* the interaction term
# (the extra condition effect in genotype III compared to genotype I).
results(dds, contrast=list( c("condition_B_vs_A","genotypeIII.conditionB") ))
#> log2 fold change (MLE): condition_B_vs_A+genotypeIII.conditionB effect 
#> Wald test p-value: condition_B_vs_A+genotypeIII.conditionB effect 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>         <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1     33.7676      -0.114463  0.523772 -0.218536  0.827011  0.935496
#> gene2      7.0751       0.430013  1.133829  0.379257  0.704497  0.935496
#> gene3     42.3946      -0.440165  0.574801 -0.765771  0.443813  0.839745
#> gene4     10.5910       0.441037  0.859737  0.512991  0.607958  0.894056
#> gene5     33.9236       0.128760  0.639475  0.201353  0.840423  0.935496
#> ...           ...            ...       ...       ...       ...       ...
#> gene96    30.2104      -0.397949  0.551130 -0.722060  0.470257  0.839745
#> gene97    12.2665      -1.507446  1.051606 -1.433470  0.151724  0.746940
#> gene98    13.9592      -0.616765  0.844495 -0.730335  0.465185  0.839745
#> gene99   194.1464       0.132432  0.486274  0.272340  0.785361  0.935496
#> gene100   11.4140       0.827568  1.042681  0.793692  0.427375  0.839745
 
# the interaction term for condition effect in genotype III vs genotype I.
# this tests if the condition effect is different in III compared to I
results(dds, name="genotypeIII.conditionB")
#> log2 fold change (MLE): genotypeIII.conditionB 
#> Wald test p-value: genotypeIII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1     33.7676     -0.2045495  0.738602 -0.2769413  0.781825  0.963001
#> gene2      7.0751      1.0860805  1.643035  0.6610211  0.508599  0.910280
#> gene3     42.3946     -1.0767863  0.809162 -1.3307429  0.183274  0.774706
#> gene4     10.5910      1.8144976  1.207770  1.5023531  0.133006  0.774706
#> gene5     33.9236      0.0862904  0.910626  0.0947595  0.924506  0.971023
#> ...           ...            ...       ...        ...       ...       ...
#> gene96    30.2104      -0.549922  0.790079  -0.696034  0.486407   0.91028
#> gene97    12.2665      -0.883862  1.476126  -0.598771  0.549326   0.91028
#> gene98    13.9592      -0.778575  1.207769  -0.644639  0.519161   0.91028
#> gene99   194.1464      -0.470795  0.687126  -0.685166  0.493239   0.91028
#> gene100   11.4140       0.883171  1.483039   0.595514  0.551500   0.91028

# the interaction term for condition effect in genotype III vs genotype II.
# this tests if the condition effect is different in III compared to II
results(dds, contrast=list("genotypeIII.conditionB", "genotypeII.conditionB"))
#> log2 fold change (MLE): genotypeIII.conditionB vs genotypeII.conditionB 
#> Wald test p-value: genotypeIII.conditionB vs genotypeII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>         <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1     33.7676      -0.910574  0.740545  -1.229600  0.218847  0.859576
#> gene2      7.0751       1.223210  1.602041   0.763532  0.445146  0.863492
#> gene3     42.3946       0.422152  0.823338   0.512733  0.608138  0.894321
#> gene4     10.5910       0.783671  1.238017   0.633006  0.526730  0.863492
#> gene5     33.9236       0.727595  0.903366   0.805427  0.420574  0.863492
#> ...           ...            ...       ...        ...       ...       ...
#> gene96    30.2104     -0.7290284  0.793569 -0.9186705  0.358268  0.863492
#> gene97    12.2665     -1.3163327  1.465457 -0.8982404  0.369057  0.863492
#> gene98    13.9592     -1.7248584  1.215929 -1.4185520  0.156030  0.859576
#> gene99   194.1464     -0.0382106  0.686020 -0.0556989  0.955582  1.000000
#> gene100   11.4140      1.1766714  1.508428  0.7800645  0.435353  0.863492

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
#> gene1     33.7676      -0.114463  0.523772 -0.218536  0.827011  0.935496
#> gene2      7.0751       0.430014  1.133830  0.379258  0.704497  0.935496
#> gene3     42.3946      -0.440166  0.574801 -0.765771  0.443813  0.839745
#> gene4     10.5910       0.441039  0.859738  0.512992  0.607957  0.894054
#> gene5     33.9236       0.128760  0.639476  0.201353  0.840423  0.935496
#> ...           ...            ...       ...       ...       ...       ...
#> gene96    30.2104      -0.397949  0.551130 -0.722061  0.470257  0.839745
#> gene97    12.2665      -1.507446  1.051607 -1.433469  0.151724  0.746940
#> gene98    13.9592      -0.616765  0.844496 -0.730336  0.465185  0.839745
#> gene99   194.1464       0.132432  0.486275  0.272339  0.785361  0.935496
#> gene100   11.4140       0.827569  1.042682  0.793692  0.427375  0.839745
```
