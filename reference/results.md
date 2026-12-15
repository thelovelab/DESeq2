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
  samples belonging to experimental groups with only 2 samples.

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
#>          baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>         <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1    15.67827      -0.206912  0.806127 -0.256674  0.797431  0.994245
#> gene2    18.01236       0.970123  0.690351  1.405259  0.159944  0.994245
#> gene3    51.34399       0.219630  0.518965  0.423209  0.672143  0.994245
#> gene4     3.36442       1.244949  1.749825  0.711471  0.476793  0.994245
#> gene5     7.38279       0.172904  1.223715  0.141294  0.887638  0.994245
#> ...           ...            ...       ...       ...       ...       ...
#> gene96  142.81327       0.225844  0.365285  0.618269 0.5363980  0.994245
#> gene97  124.29457      -0.964733  0.484199 -1.992430 0.0463239  0.994245
#> gene98    6.89232       0.130006  1.125552  0.115504 0.9080456  0.994245
#> gene99   15.63189      -1.539001  0.816619 -1.884602 0.0594836  0.994245
#> gene100  18.34095      -0.342580  0.677865 -0.505381 0.6132910  0.994245

# the condition effect for genotype II
# this is, by definition, the main effect *plus* the interaction term
# (the extra condition effect in genotype II compared to genotype I).
results(dds, list( c("condition_B_vs_A","genotypeII.conditionB") ))
#> log2 fold change (MLE): condition_B_vs_A+genotypeII.conditionB effect 
#> Wald test p-value: condition_B_vs_A+genotypeII.conditionB effect 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>         <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1    15.67827      -1.000128  0.808829 -1.236514  0.216267  0.849326
#> gene2    18.01236       1.168560  0.704291  1.659202  0.097075  0.849326
#> gene3    51.34399      -0.652374  0.519604 -1.255522  0.209289  0.849326
#> gene4     3.36442       4.601440  1.976594  2.327965  0.019914  0.497849
#> gene5     7.38279      -1.094739  1.184915 -0.923897  0.355540  0.985940
#> ...           ...            ...       ...       ...       ...       ...
#> gene96  142.81327       0.165392  0.365443  0.452580  0.650851   0.98594
#> gene97  124.29457       0.161624  0.485365  0.332995  0.739138   0.98594
#> gene98    6.89232      -0.450210  1.157227 -0.389042  0.697245   0.98594
#> gene99   15.63189      -0.535801  0.822846 -0.651156  0.514946   0.98594
#> gene100  18.34095       0.155472  0.704165  0.220790  0.825256   0.98594

# the interaction term, answering: is the condition effect *different* across genotypes?
results(dds, name="genotypeII.conditionB")
#> log2 fold change (MLE): genotypeII.conditionB 
#> Wald test p-value: genotypeII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>          baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>         <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1    15.67827      -0.793217  1.141947 -0.694618  0.487295  0.943505
#> gene2    18.01236       0.198438  0.986210  0.201212  0.840533  0.973066
#> gene3    51.34399      -0.872004  0.734379 -1.187404  0.235068  0.943505
#> gene4     3.36442       3.356491  2.639838  1.271476  0.203559  0.943505
#> gene5     7.38279      -1.267643  1.703376 -0.744195  0.456759  0.943505
#> ...           ...            ...       ...       ...       ...       ...
#> gene96  142.81327     -0.0604521  0.516702 -0.116996  0.906863  0.973066
#> gene97  124.29457      1.1263577  0.685586  1.642912  0.100401  0.888587
#> gene98    6.89232     -0.5802161  1.614321 -0.359418  0.719282  0.973066
#> gene99   15.63189      1.0032002  1.159284  0.865362  0.386840  0.943505
#> gene100  18.34095      0.4980525  0.977419  0.509559  0.610361  0.973066
 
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
#>            baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>           <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1       7.05315      -0.600876  1.103792 -0.544375 0.5861836  0.880894
#> gene2      91.27850      -0.545025  0.491031 -1.109961 0.2670157  0.872762
#> gene3      12.90580      -1.738390  0.713207 -2.437428 0.0147921  0.556783
#> gene4       4.22158       1.208355  1.534747  0.787332 0.4310878  0.872762
#> gene5       3.99093       1.224273  1.389889  0.880842 0.3784033  0.872762
#> ...             ...            ...       ...       ...       ...       ...
#> gene96     5.488508      -0.385089   1.35935 -0.283288 0.7769560  0.971882
#> gene97     0.849433       3.706067   2.92123  1.268668 0.2045593  0.872762
#> gene98  1581.569782      -0.235548   0.41578 -0.566521 0.5710394  0.880894
#> gene99     1.341875      -1.904745   2.10636 -0.904283 0.3658456  0.872762
#> gene100   11.659920      -1.444832   0.80075 -1.804349 0.0711766  0.844212

# the condition effect for genotype III.
# this is the main effect *plus* the interaction term
# (the extra condition effect in genotype III compared to genotype I).
results(dds, contrast=list( c("condition_B_vs_A","genotypeIII.conditionB") ))
#> log2 fold change (MLE): condition_B_vs_A+genotypeIII.conditionB effect 
#> Wald test p-value: condition_B_vs_A+genotypeIII.conditionB effect 
#> DataFrame with 100 rows and 6 columns
#>            baseMean log2FoldChange     lfcSE        stat    pvalue      padj
#>           <numeric>      <numeric> <numeric>   <numeric> <numeric> <numeric>
#> gene1       7.05315     -0.8932961  1.072899   -0.832600  0.405070  0.968351
#> gene2      91.27850     -0.0911589  0.488875   -0.186467  0.852079  0.968351
#> gene3      12.90580      0.6524169  0.707561    0.922065  0.356495  0.968351
#> gene4       4.22158      0.7495823  1.297328    0.577790  0.563406  0.968351
#> gene5       3.99093     -2.6769634  1.698240   -1.576317  0.114953  0.968351
#> ...             ...            ...       ...         ...       ...       ...
#> gene96     5.488508     -1.6119906  1.386148 -1.16292822  0.244859  0.968351
#> gene97     0.849433      0.0264122  3.104165  0.00850864  0.993211  0.993211
#> gene98  1581.569782      0.1109594  0.415774  0.26687410  0.789566  0.968351
#> gene99     1.341875      0.3923922  1.748924  0.22436213  0.822476  0.968351
#> gene100   11.659920     -0.0824335  0.798094 -0.10328792  0.917734  0.988647
 
# the interaction term for condition effect in genotype III vs genotype I.
# this tests if the condition effect is different in III compared to I
results(dds, name="genotypeIII.conditionB")
#> log2 fold change (MLE): genotypeIII.conditionB 
#> Wald test p-value: genotypeIII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>            baseMean log2FoldChange     lfcSE      stat    pvalue      padj
#>           <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
#> gene1       7.05315      -0.292420   1.53931 -0.189969 0.8493336  0.961581
#> gene2      91.27850       0.453866   0.69290  0.655024 0.5124522  0.895245
#> gene3      12.90580       2.390807   1.00464  2.379761 0.0173239  0.453029
#> gene4       4.22158      -0.458772   2.00960 -0.228291 0.8194203  0.954384
#> gene5       3.99093      -3.901236   2.19449 -1.777742 0.0754462  0.777934
#> ...             ...            ...       ...       ...       ...       ...
#> gene96     5.488508      -1.226902  1.941451 -0.631951  0.527419  0.895245
#> gene97     0.849433      -3.679655  4.262509 -0.863260  0.387994  0.873716
#> gene98  1581.569782       0.346508  0.587998  0.589301  0.555659  0.895245
#> gene99     1.341875       2.297137  2.737777  0.839052  0.401440  0.873716
#> gene100   11.659920       1.362398  1.130554  1.205071  0.228176  0.778945

# the interaction term for condition effect in genotype III vs genotype II.
# this tests if the condition effect is different in III compared to II
results(dds, contrast=list("genotypeIII.conditionB", "genotypeII.conditionB"))
#> log2 fold change (MLE): genotypeIII.conditionB vs genotypeII.conditionB 
#> Wald test p-value: genotypeIII.conditionB vs genotypeII.conditionB 
#> DataFrame with 100 rows and 6 columns
#>            baseMean log2FoldChange     lfcSE       stat    pvalue      padj
#>           <numeric>      <numeric> <numeric>  <numeric> <numeric> <numeric>
#> gene1       7.05315      1.7913044  1.565377  1.1443278  0.252488  0.868200
#> gene2      91.27850      0.3501515  0.692582  0.5055745  0.613155  0.868200
#> gene3      12.90580      1.1362578  0.991553  1.1459371  0.251821  0.868200
#> gene4       4.22158      0.0413141  1.811401  0.0228078  0.981804  0.998985
#> gene5       3.99093     -2.1818166  2.239609 -0.9741954  0.329960  0.868200
#> ...             ...            ...       ...        ...       ...       ...
#> gene96     5.488508      -1.561315  1.883181  -0.829084  0.407057  0.868200
#> gene97     0.849433      -3.462113  4.264993  -0.811751  0.416935  0.868200
#> gene98  1581.569782       0.363416  0.587885   0.618175  0.536460  0.868200
#> gene99     1.341875       2.436446  2.736458   0.890365  0.373270  0.868200
#> gene100   11.659920      -0.520708  1.124178  -0.463191  0.643228  0.872323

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
#>            baseMean log2FoldChange     lfcSE        stat    pvalue      padj
#>           <numeric>      <numeric> <numeric>   <numeric> <numeric> <numeric>
#> gene1       7.05315     -0.8932962  1.072900   -0.832600  0.405071  0.968351
#> gene2      91.27850     -0.0911588  0.488875   -0.186466  0.852079  0.968351
#> gene3      12.90580      0.6524183  0.707561    0.922067  0.356494  0.968351
#> gene4       4.22158      0.7495795  1.297329    0.577787  0.563408  0.968351
#> gene5       3.99093     -2.6769696  1.698243   -1.576317  0.114953  0.968351
#> ...             ...            ...       ...         ...       ...       ...
#> gene96     5.488508     -1.6119917  1.386150 -1.16292750  0.244859  0.968351
#> gene97     0.849433      0.0263728  3.104188  0.00849586  0.993221  0.993221
#> gene98  1581.569782      0.1109594  0.415774  0.26687425  0.789566  0.968351
#> gene99     1.341875      0.3923977  1.748928  0.22436471  0.822474  0.968351
#> gene100   11.659920     -0.0824323  0.798095 -0.10328637  0.917736  0.988647
```
