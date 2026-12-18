# Plot counts for a gene with a robust estimate of the expected value

Plots the normalized counts of one gene for every sample, together with
a robust estimate of the expected value within each group of samples, in
order to see which counts deviate from the others and by how much. This
is useful to inspect genes with a large Cook's distance, see
[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md).
The fitted values of the model are not used for this purpose as an
outlier pulls the fit towards itself. Instead, the center of each group
is a Huber M-estimator of location, computed on the log2 of the
normalized counts plus one, as in
[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md).
The scale is the approximate standard deviation of a negative binomial
count on the log2 scale, \\\sqrt{1/\mu + \alpha_0} / \log(2)\\, where
\\\mu\\ is the fitted normalized count of the group and \\\alpha_0\\ is
a single dispersion for all genes: the median of the gene-wise
dispersion estimates over the genes with `baseMean` above the median
(not the fitted dispersion trend, which is inflated by genes with
outliers; see
[`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)).
The dispersion estimate of the gene itself is not used, as it is
inflated by its outliers. If dispersions have not been estimated,
\\\alpha_0\\ is taken to be zero. A count is flagged as an outlier if it
is more than `k` scale units from the center of its group. The plot
shows the center, a band of `k` scale units around it, and labels each
outlier with its sample and its normalized count. The y-axis is labeled
in normalized counts on a log scale (the points are at
\\\log_2(\textrm{normalized count} + 1)\\, so that zeros can be shown).
Samples are not named on the x-axis, as they are ordered by group.

## Usage

``` r
plotOutlierGene(
  object,
  gene,
  intgroup = "condition",
  k = 3,
  returnData = FALSE,
  facetBy = NULL,
  nbins = 4
)
```

## Arguments

- object:

  a `DESeqDataSet`, with size factors (or normalization factors);
  `DESeq` should have been run in order to use the dispersion trend and
  to report Cook's distance

- gene:

  a gene name or a numeric index

- intgroup:

  a character vector of names in `colData(object)` used to define the
  groups of samples, over which the center is estimated. If more than
  one, the interaction of the variables is used.

- k:

  the number of scale units from the center to flag a count as an
  outlier, and to draw the band

- returnData:

  logical, whether to return a data frame instead of a plot

- facetBy:

  `NULL` (the default) or the name of a numeric variable in
  `colData(object)`, such as a continuous batch variable in the design.
  If given, the center and scale of each sample come from the robust fit
  of the full design matrix of the model (as in
  [`addRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md)),
  instead of from a fit to each group, and the plot is split into panels
  over `nbins` quantile bins of this variable. The panels only organize
  the display; the fit uses all samples. Within each panel, the line and
  band for each group are the means over the samples of the group in the
  bin of their centers and scales, so they are approximate: the center
  and scale differ by sample as the numeric variable changes. Outliers
  are flagged using the center and scale of each sample, not the drawn
  band.

- nbins:

  the number of quantile bins for `facetBy`

## Value

a `ggplot` object, or if `returnData=TRUE`, a data frame with one row
per sample, in the order of the plot, with the columns `sample`,
`group`, (`bin`, if `facetBy` is used), `normalizedCount`, `y` (log2 of
the normalized count plus one), `center`, `scale`, `deviation`
(`y - center`), and `outlier` (logical). `y`, `center` and `deviation`
are on the \\\log_2(\textrm{normalized count} + 1)\\ scale, and `scale`
is a standard deviation on that scale; a message says so.

## See also

[`detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md),
[`plotCounts`](https://thelovelab.github.io/DESeq2/reference/plotCounts.md)

## Examples

``` r

set.seed(1)
dds <- makeExampleDESeqDataSet(n=200, m=20, interceptMean=7, outliers=list(geneFrac=.2))
dds <- DESeq(dds, quiet=TRUE, warnOutliersFraction=1)
#> -- note: fitType='parametric', but the dispersion trend was not well captured by the
#>    function: y = a/x + b, and a local regression fit was automatically substituted.
#>    specify fitType='local' or 'mean' to avoid this message next time.
truth <- assays(dds)[["trueOutlierLog2FC"]]
gene <- rownames(dds)[which(rowSums(truth != 0) > 0)[1]]
plotOutlierGene(dds, gene)

head(plotOutlierGene(dds, gene, returnData=TRUE))
#> y, center and deviation are on the log2(normalized count + 1) scale, and scale is a standard deviation on that scale
#>    sample group normalizedCount         y   center     scale  deviation outlier
#> 1 sample1     A       1347.4816 10.397120 10.20869 0.5044985  0.1884316   FALSE
#> 2 sample2     A        753.2252  9.558852 10.20869 0.5044985 -0.6498370   FALSE
#> 3 sample3     A        984.9265  9.945336 10.20869 0.5044985 -0.2633523   FALSE
#> 4 sample4     A       4183.0985 12.030701 10.20869 0.5044985  1.8220125    TRUE
#> 5 sample5     A        981.3132  9.940039 10.20869 0.5044985 -0.2686493   FALSE
#> 6 sample6     A       1125.9452 10.138202 10.20869 0.5044985 -0.0704869   FALSE
```
