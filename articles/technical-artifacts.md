# Diagnostics for unmeasured confounding and count outliers

Abstract

Technical artifacts can affect the results of a differential expression
analysis. Here we describe diagnostics for two kinds of artifacts using
simulated RNA-seq data. First, unmeasured confounding: a variable such
as a technical batch, which is associated with both the condition of
interest and the counts, and which leads to spurious differences between
conditions. We show exploratory plots which reveal such a variable, and
use RUVSeq to estimate it and add it to the design. Second, count
outliers: isolated, very large (or very small) counts can affect
inference on individual genes, and a sample with many such counts can
indicate a problem with that sample. DESeq2 flags these using Cook’s
distance, and the function *detectOutliers* summarizes them. We
visualize the output with ECDF plots of Cook’s distance and of the
robust residuals, plots of individual genes using a robust estimate of
the expected count, and PCA of robust residuals. DESeq2 package version:
1.55.19

## Introduction

Count data can be affected by technical artifacts. In this vignette we
describe diagnostics for two of them, using simulated data for which we
know the truth: unmeasured confounding by a continuous batch variable,
which is shared by many genes, and count outliers, which are individual
counts that are far from what is expected given the other samples in the
same group.

Outliers indicate a problem with the model as specified. If *DESeq*
warns about many outliers, do not proceed to interpret the results: use
the diagnostics below to find the cause.

A condensed version of these diagnostics and suggestions is available as
a section of the DESeq2 skill file for AI coding assistants such as
Claude Code, which covers a standard differential expression analysis.
It is installed with the package, at
`system.file("skills/differential-expression", "SKILL.md", package="DESeq2")`,
and is also on
[GitHub](https://github.com/thelovelab/DESeq2/blob/devel/inst/skills/differential-expression/SKILL.md).

``` r

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(RUVSeq)
})
```

## Unmeasured confounding

A variable which affects the counts of many genes, and which is
associated with the condition of interest, is a confounder: it can make
genes appear differentially expressed between the conditions when they
are not. If the variable was not recorded, or its importance was not
anticipated, we call this *unmeasured* confounding. Examples include the
date or technician of library preparation, RNA quality, or the
proportion of cell types in a tissue sample.

### Simulated data

We simulate 50 samples in two conditions, with 5% of the genes
differentially expressed (moderately small log2 fold changes). The
argument `batchEffect` adds a continuous batch variable which is higher
on average in condition B, and which changes the expected counts of most
genes (80%, chosen independently of which genes are differentially
expressed). See
[`?makeExampleDESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/makeExampleDESeqDataSet.md)
for the parameters. The batch variable is stored in `colData(dds)$batch`
but is not in the design, which is `~condition`. The simulation also
records the truth, which is not available for real data:
`mcols(dds)$trueBeta` is the condition effect for each gene, and
`mcols(dds)$trueBatchBeta` is the batch effect.

``` r

set.seed(4)
dds <- makeExampleDESeqDataSet(n=2000, m=50, interceptMean=7, interceptSD=1.5,
                               betaSD=0.75, deFrac=0.05, batchEffect=TRUE)
colnames(dds) <- sprintf("s%02d", seq_len(ncol(dds)))
trueDE <- mcols(dds)$trueBeta != 0
```

For the rest of this section, we pretend that we have not recorded
`dds$batch`, and use it only to check how we are doing.

### Analysis which ignores the batch variable

We run the standard analysis, comparing B to A.

``` r

dds <- DESeq(dds)
```

    ## estimating size factors

    ## estimating dispersions

    ## gene-wise dispersion estimates

    ## mean-dispersion relationship

    ## final dispersion estimates

    ## fitting model and testing

``` r

res <- results(dds)
summary(res)
```

    ## 
    ## out of 2000 with nonzero total read count
    ## adjusted p-value < 0.1
    ## LFC > 0 (up)       : 254, 13%
    ## LFC < 0 (down)     : 282, 14%
    ## outliers [1]       : 0, 0%
    ## low counts [2]     : 0, 0%
    ## (mean count < 4)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

How would we find a problem with this analysis without knowing the
truth? We look at the data for structure that is not explained by the
condition.

First, a PCA plot of the variance stabilized counts. The samples are
spread widely within each condition along PC1, which explains more than
half of the variance:

``` r

vsd <- vst(dds, blind=FALSE)
plotPCA(vsd, intgroup="condition")
```

    ## using ntop=500 top features by variance

![](technical-artifacts_files/figure-html/pca-condition-1.png)

To look at variation not explained by the condition, we subtract the
mean of each condition from the variance stabilized counts of each gene,
and perform PCA on what remains. If the samples within a condition were
exchangeable, the leading PCs would not stand out. Here the first PC
explains much more variation than the others:

``` r

mat <- assay(vsd)
for (lvl in levels(dds$condition)) {
  i <- dds$condition == lvl
  mat[,i] <- mat[,i] - rowMeans(mat[,i])
}
pc <- prcomp(t(mat))
pve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
ggplot(data.frame(PC=1:10, pve=pve[1:10]), aes(PC, pve)) +
  geom_col(fill="grey60") + scale_x_continuous(breaks=1:10) +
  ylab("% of variance after removing condition means")
```

![](technical-artifacts_files/figure-html/pca-residual-1.png)

In a real dataset we would look for what this PC is associated with,
using any recorded sample information (processing date, RNA integrity,
sequencing lane, …). The *variancePartition* package (Hoffman and Schadt
2016) can also be used to quantify how much of the variation of each
gene is explained by each of the recorded variables. Here we can color
the samples by the batch variable:

``` r

pcdf <- data.frame(PC1=pc$x[,1], PC2=pc$x[,2], batch=dds$batch,
                   condition=dds$condition)
ggplot(pcdf, aes(PC1, PC2, color=batch, shape=condition)) +
  geom_point(size=3) + scale_color_viridis_c(option="mako", end=.8) +
  usingSimulation("PCA after removing condition means, colored by true batch")
```

![](technical-artifacts_files/figure-html/pca-batch-1.png)

Finally, the counts of a single gene: here is a gene with a large batch
effect which is not differentially expressed. The normalized counts
increase with the batch variable, and so are higher in condition B on
average:

``` r

notDE <- which(!trueDE)
gene <- notDE[which.max(abs(mcols(dds)$trueBatchBeta[notDE]))]
gdf <- data.frame(count=counts(dds, normalized=TRUE)[gene,],
                  batch=dds$batch, condition=dds$condition)
ggplot(gdf, aes(batch, count, color=condition)) + geom_point() +
  scale_y_log10() + ylab("normalized count") +
  usingSimulation(paste0(rownames(dds)[gene], ": not differentially expressed, counts vs true batch"))
```

![](technical-artifacts_files/figure-html/gene-batch-1.png)

### Comparing to the truth

Because we know which genes are truly differentially expressed, we can
count the false positives at an adjusted *p* value of 0.1:

``` r

summarizeResults <- function(res, label) {
  sig <- which(res$padj < .1)
  data.frame(analysis=label, significant=length(sig),
             trueDE=sum(trueDE[sig]), falsePositives=sum(!trueDE[sig]),
             row.names=NULL)
}
summarizeResults(res, "~condition")
```

    ##     analysis significant trueDE falsePositives
    ## 1 ~condition         536     67            469

Many of the genes called significant are not differentially expressed:
they are affected by the batch variable, which is associated with the
condition. The histogram of *p* values below marks, with color, the
genes which are truly not differentially expressed (this is only known
thanks to the design of the simulated data). The histogram by itself is
not a reliable diagnostic, as many different problems can produce a
similar shape.

``` r

pvalueHist <- function(res, title) {
  df <- data.frame(pvalue=res$pvalue,
                   truth=factor(ifelse(trueDE, "yes", "no"), levels=c("no", "yes")))
  ggplot(df[!is.na(df$pvalue),], aes(pvalue, fill=truth)) +
    geom_histogram(breaks=seq(0, 1, by=.05), color="white") +
    scale_fill_manual(values=c("grey60", "dodgerblue3"), name="true status: DE") +
    xlab("p value") +
    usingSimulation(paste0(title, ", colored by true DE status")) +
    theme(legend.position="bottom")
}
pvalueHist(res, "~condition")
```

![](technical-artifacts_files/figure-html/pvalue-hist-naive-1.png)

### Estimating the unwanted variation with RUVSeq

The Bioconductor package RUVSeq (Risso et al. 2014), which builds on the
RUV approach of Gagnon-Bartsch and Speed (2012), estimates factors of
unwanted variation, W, which can be added to the design formula. The
method *RUVg* uses a set of negative control genes, which are not
affected by the condition of interest, so that all of their variation
across samples is considered unwanted. Controls can be spike-ins, or
genes known not to change between the conditions. When there are none, a
common strategy is to use *empirical* controls: the genes with the least
evidence for differential expression in a first-pass analysis. Here we
use the 80% of genes with the largest *p* values:

``` r

pv <- res$pvalue
controls <- !is.na(pv) & rank(pv, na.last="keep") > .2 * sum(!is.na(pv))
sum(controls)
```

    ## [1] 1600

``` r

ruv <- RUVg(counts(dds), cIdx=controls, k=1)
dds$W_1 <- ruv$W[,1]
```

We first look at the estimated factor. Coloring the samples in the PCA
plot of the variance stabilized counts by W_1 shows that it is
associated with the leading PC, and a plot of W_1 by condition shows
that it is associated with the condition of interest, which is why it
matters:

``` r

pcd <- plotPCA(vsd, intgroup="condition", returnData=TRUE)
```

    ## using ntop=500 top features by variance

``` r

pcd$W_1 <- dds$W_1
pv <- attr(pcd, "percentVar")
p1 <- ggplot(pcd, aes(PC1, PC2, color=W_1, shape=condition)) +
  geom_point(size=3) + scale_color_viridis_c(option="mako", end=.8) +
  xlab(paste0("PC1: ", round(100 * pv[1]), "% variance")) +
  ylab(paste0("PC2: ", round(100 * pv[2]), "% variance")) +
  ggtitle("PCA colored by W_1")
p2 <- ggplot(data.frame(condition=dds$condition, W_1=dds$W_1),
             aes(condition, W_1)) +
  geom_boxplot(outlier.shape=NA) + geom_jitter(width=.1) +
  ggtitle("W_1 by condition")
p1
```

![](technical-artifacts_files/figure-html/ruv-w-1.png)

``` r

p2
```

![](technical-artifacts_files/figure-html/ruv-w-2.png)

Here, as the batch variable is known, we can check that the estimated
factor is very similar to it (it was not given to *RUVg*, and the sign
of a factor is arbitrary):

``` r

cor(dds$W_1, dds$batch)
```

    ## [1] 0.9870847

``` r

ggplot(data.frame(batch=dds$batch, W_1=dds$W_1, condition=dds$condition),
       aes(batch, W_1, color=condition)) + geom_point() +
  usingSimulation("Estimated factor vs true batch")
```

![](technical-artifacts_files/figure-html/ruv-batch-1.png)

We add the factor to the design, with the condition of interest last so
that `results` reports it, and compare to the analysis with the true
batch variable in the design (not available in real data):

``` r

ddsRUV <- dds
design(ddsRUV) <- ~W_1 + condition
ddsRUV <- DESeq(ddsRUV)
```

    ## using pre-existing size factors

    ## estimating dispersions

    ## found already estimated dispersions, replacing these

    ## gene-wise dispersion estimates

    ## mean-dispersion relationship

    ## final dispersion estimates

    ## fitting model and testing

``` r

resRUV <- results(ddsRUV)

ddsTruth <- dds
design(ddsTruth) <- ~batch + condition
resTruth <- results(DESeq(ddsTruth, quiet=TRUE))

rbind(summarizeResults(res, "~condition"),
      summarizeResults(resRUV, "~W_1 + condition"),
      summarizeResults(resTruth, "~batch + condition"))
```

    ##             analysis significant trueDE falsePositives
    ## 1         ~condition         536     67            469
    ## 2   ~W_1 + condition          80     52             28
    ## 3 ~batch + condition          56     49              7

``` r

pvalueHist(resRUV, "~W_1 + condition")
```

![](technical-artifacts_files/figure-html/ruv-deseq-1.png)

The number of false positives has dropped from 469 to 28, approaching
the analysis with the true batch variable (7). We find fewer of the
truly differentially expressed genes than before, because some of those
were also made more significant by the confounding.

To plot the samples, the estimated factor can be removed from the
variance stabilized counts using *limma::removeBatchEffect*, keeping the
effect of the condition (this code is not evaluated here):

``` r

assay(vsd) <- limma::removeBatchEffect(assay(vsd), covariates=dds$W_1,
                                       design=model.matrix(~ condition, colData(dds)))
plotPCA(vsd, intgroup="condition")
```

Equivalently, we subtract the fitted effect of W_1, and the samples now
separate by condition in the PCA plot:

``` r

mat <- assay(vsd)
fit <- lm(t(mat) ~ dds$condition + dds$W_1)
mat <- mat - outer(coef(fit)["dds$W_1",], dds$W_1)
pcAfter <- prcomp(t(mat))
ggplot(data.frame(pcAfter$x[,1:2], condition=dds$condition),
       aes(PC1, PC2, color=condition, shape=condition)) +
  geom_point(size=3) + ggtitle("PCA after removing the effect of W_1")
```

![](technical-artifacts_files/figure-html/pca-after-ruv-1.png)

Some cautions. RUVg with empirical controls works here because the batch
affects many genes, both differentially expressed and not, so the genes
with the largest *p* values still carry the batch variation. If the
controls were not affected by the unwanted variable (for example, only
genes with no batch effect were used), the estimated factor would not
capture it. The number of factors `k` should be chosen with care so as
not to remove the signal of interest, and the diagnostics above should
be repeated after adding factors to the design. Other approaches in
RUVSeq, such as *RUVs* (replicate samples) and *RUVr* (residuals), or
the *sva* package (Leek and Storey 2007; Leek 2014), can be tried as
well.

## Count outliers

### Cook’s distance and detectOutliers

DESeq2 calculates, for every gene and every sample, *Cook’s distance*
(Cook 1977), a measure of how much a single sample influences the fitted
coefficients for a gene. The *results* function sets the *p* value of a
gene to `NA` if an eligible sample has a Cook’s distance above a cutoff
(see the argument `cooksCutoff` and the section *Approach to count
outliers* of the main DESeq2 vignette; the steps of the calculation are
given in
[`?detectOutliers`](https://thelovelab.github.io/DESeq2/reference/detectOutliers.md)).
A sample is eligible if it has leverage of at most 1/3 in the design,
that is, its fitted value does not depend too heavily on the sample
itself: for a design with groups only, these are the samples in a group
with 3 or more replicates. The dispersion used for Cook’s distance is
estimated around a robust (Huber) fit of the log counts, leaving out
counts far from that fit (relative to the spread expected for genes with
similar mean expression, from the fitted dispersion trend), and shrunk
toward the fitted dispersion trend, so that it is not inflated by the
outliers themselves. The trend is evaluated at a robust mean of the
gene, as `baseMean` can be inflated by a single large count. It is
stored in `mcols(dds)$dispCooks`. For the counts left out in this way,
Cook’s distance is also computed against a fit to the other samples,
allowing for the uncertainty of that fit, and the larger of the two is
used: otherwise a very large count raises the fitted value of its own
sample, and could not be flagged in a gene with high dispersion and few
replicates. With 3 to 5 replicates per group, few counts are flagged:
with so few samples, a single extreme count is hard to tell apart from a
gene with high dispersion. The robust residuals and plots below can
still be used to look at such data. DESeq2 does not replace or modify
count outliers. A method designed for detecting aberrant expression of
genes in individual samples, while controlling for confounders estimated
from the data, is OUTRIDER (Brechtmann et al. 2018).

The function *detectOutliers* summarizes the outliers in a
*DESeqDataSet* after running *DESeq*. It is also called by *DESeq* to
decide if a warning should be given when many rows have outliers. Here
we use simulated data with outliers, run *detectOutliers*, and make a
few plots which help to understand where the outliers come from, and if
they are concentrated in a few samples.

### The simulated data

The outliers in this section are simulated, so that we know which counts
are outliers. The dataset has 50 samples in two conditions, 2000 genes,
and 5% of genes differentially expressed. Count outliers were added to
15% of the genes, and some samples have many more outliers than others,
as would be the case for a dataset with several low quality samples. The
Appendix describes the simulation and what is recorded about the truth.
Plots which use this simulation truth, which would not be available for
real data, have the title **Using simulation status** in red. The
samples are named s01 to s50.

### Running DESeq and detectOutliers

We run *DESeq*. We set `fitType="local"` for the simulated data in this
section: the outliers inflate the gene-wise dispersion estimates of many
genes, so the parametric trend of dispersion on the mean is not well
captured, and *DESeq* would otherwise try the parametric fit first and
then switch to the local fit, with a message. (For data without many
outliers, the default `fitType="parametric"` is usually fine.) As more
than 1% of the rows have outliers (the default
`warnOutliersFraction=0.01`), we receive a warning, which is based on
the output of *detectOutliers*.

``` r

dds <- DESeq(dds, fitType="local")
```

    ## estimating size factors

    ## estimating dispersions

    ## gene-wise dispersion estimates

    ## mean-dispersion relationship

    ## final dispersion estimates

    ## fitting model and testing

    ## Warning: the software is identifying the data as having many outliers.
    ##   This dataset has 183 of 2000 non-zero rows (9.2%) with an outlier count
    ##   (large Cook's distance), more than 'warnOutliersFraction' = 0.01.
    ##   You need to either identify issues with particular samples
    ##   (see the 'note on many outliers' in the vignette), or switch
    ##   to a different statistical model that is more robust to outliers.
    ##   See ?detectOutliers for details.

We can call *detectOutliers* directly. Printing the result gives a
summary: the number of rows with outliers, and the samples with the most
outliers, one per line, with the variables in the design for each sample
and the number of rows in which the sample has an outlier. The number is
split into counts which are too large and counts which are too small
(drop-outs), judging by the fitted value.

``` r

out <- detectOutliers(dds)
out
```

    ## DESeq outlier summary
    ## 
    ## Cook's distance cutoff 5.08: 183 of 2000 rows (9.2%) have an outlier count
    ## 
    ## Top 5 of 50 samples by Cook's distance (all samples: topOutlierSamples())
    ## Number of rows with outliers: total (large counts / drop-outs)
    ##   sample  condition  Cook's distance
    ##   s08             A      54 (53 / 1)
    ##   s03             A      21 (21 / 0)
    ##   s30             B      21 (21 / 0)
    ##   s43             B      20 (20 / 0)
    ##   s11             A      17 (17 / 0)

The result is a list (of class `DESeqOutliers`) with more information.
The elements are:

- `cooksCutoff`: the threshold on Cook’s distance (by default the .99
  quantile of the F(p, m-p) distribution)
- `nOutlierRows`: the number of rows with a Cook’s distance above the
  cutoff, i.e. rows for which *results* gives a *p* value of `NA`
- `nTestedRows`, `fracOutlierRows`: the number of rows with non-zero
  counts, and the fraction of those with outliers
- `samplesEligible`: the samples which can be flagged, those with
  leverage of at most 1/3 in the design (here, all samples, as each
  group has 25)
- `outlierPerSample`: for each eligible sample, the number of rows in
  which it has a Cook’s distance above the cutoff (with the split into
  `outlierLargePerSample` and `outlierDropoutPerSample`)
- `perSample`: a data frame with one row per sample, which has the
  variables in the design and the counts of outlier rows, used for the
  printed summary (this table is returned by *topOutlierSamples*, shown
  below)

Because we know the truth, we can see how well Cook’s distance finds the
outliers, at the level of genes:

``` r

hasOutlier <- rowSums(truth != 0) > 0
detected <- mcols(dds)$maxCooks > out$cooksCutoff
table(truth=hasOutlier, detected=detected, useNA="ifany")
```

    ##        detected
    ## truth   FALSE TRUE
    ##   FALSE  1700    0
    ##   TRUE    117  183

### Robust Pearson residuals

Cook’s distance has little power for counts that are too small. The
function *addRobustResiduals* adds a second measure, which is also
sensitive to such counts. *DESeq* must be run first. It adds three
assays: `log2Counts` (the log2 of normalized counts plus one),
`log2FittedMestimator` (a Huber M-estimator (Huber 1964) regression of
the log counts on the design matrix, which an outlier does not pull
towards itself; for a design with factors this is the center within each
group of samples, as in *plotOutlierGene* below, and continuous
covariates are also allowed, see the section on continuous covariates),
and `robustPearson`, the difference of the two divided by an approximate
standard deviation \sqrt{1/\mu + \alpha_0}/\log(2). Here \mu is the
fitted normalized count and \alpha_0 is the median of the gene-wise
dispersion estimates for genes with `baseMean` above the median. We do
not use the fitted dispersion trend for \alpha_0, as it is a mean over
genes and is inflated by genes with outliers. Residuals are `NA` where
the fitted normalized count is below `minCount=5`, where the log of the
counts is discrete and noisy. The residuals do not depend on groups of
replicates, so they also work when the design has continuous covariates.

When the assays are present, *detectOutliers* adds the number of rows in
which each sample has a robust residual beyond `robustCutoff` (default
3), split into large counts and drop-outs, and the printed summary has a
second column:

``` r

dds <- addRobustResiduals(dds)
out <- detectOutliers(dds)
out
```

    ## DESeq outlier summary
    ## 
    ## Cook's distance cutoff 5.08: 183 of 2000 rows (9.2%) have an outlier count
    ## Robust residuals beyond +/-3: 441 large counts and 1275 drop-outs, in 945 of 1994 rows
    ## 
    ## Top 5 of 50 samples by each of Cook's distance and robust residuals (all samples: topOutlierSamples())
    ## Number of rows with outliers: total (large counts / drop-outs)
    ##   sample  condition  Cook's distance  robust residual
    ##   s08             A      54 (53 / 1)    117 (82 / 35)
    ##   s30             B      21 (21 / 0)     65 (40 / 25)
    ##   s03             A      21 (21 / 0)     52 (34 / 18)
    ##   s43             B      20 (20 / 0)     54 (33 / 21)
    ##   s11             A      17 (17 / 0)     42 (22 / 20)
    ##   s33             B      15 (15 / 0)     55 (30 / 25)
    ##   s16             A       0 ( 0 / 0)     85 ( 1 / 84)

The table in the printed summary is returned by *topOutlierSamples*,
here for the top 10 samples by each measure. Without `n`, the table has
all samples, with the variables in the design for each sample, which is
useful for finding which samples to look at, and for plotting:

``` r

topOutlierSamples(out, n=10)
```

    ##    sample condition cooksTotal cooksLarge cooksDropout robustTotal robustLarge
    ## 1     s08         A         54         53            1         117          82
    ## 2     s30         B         21         21            0          65          40
    ## 3     s03         A         21         21            0          52          34
    ## 4     s43         B         20         20            0          54          33
    ## 5     s11         A         17         17            0          42          22
    ## 6     s20         A         16         16            0          53          37
    ## 7     s33         B         15         15            0          55          30
    ## 8     s45         B         14         14            0          44          24
    ## 9     s48         B          9          9            0          34          17
    ## 10    s27         B          8          8            0          38          17
    ## 11    s16         A          0          0            0          85           1
    ## 12    s38         B          0          0            0          50           2
    ## 13    s50         B          0          0            0          47           1
    ##    robustDropout
    ## 1             35
    ## 2             25
    ## 3             18
    ## 4             21
    ## 5             20
    ## 6             16
    ## 7             25
    ## 8             20
    ## 9             17
    ## 10            21
    ## 11            84
    ## 12            48
    ## 13            46

Because we know which counts were simulated as outliers, we can check
the residuals: the fraction of counts that are not outliers with \|r\|
\> 3, and the fraction of simulated outliers detected, by direction.
Unlike Cook’s distance, the robust residuals detect counts that are too
small about as well as counts that are too large:

``` r

assayNames(dds)
```

    ## [1] "counts"               "originalCounts"       "trueOutlierLog2FC"   
    ## [4] "mu"                   "H"                    "cooks"               
    ## [7] "log2Counts"           "log2FittedMestimator" "robustPearson"

``` r

r <- assays(dds)[["robustPearson"]]
# false positive rate
mean(abs(r[truth == 0]) > 3, na.rm=TRUE)
```

    ## [1] 0.01129658

``` r

# detection rate by direction of the outlier
sapply(c(down=-1, up=1), function(d) {
  i <- which(sign(truth) == d & !is.na(r))
  mean(sign(r[i]) == d & abs(r[i]) > 3)
})
```

    ##      down        up 
    ## 0.9469388 0.9457364

### Outliers per sample

The per-sample counts from `topOutlierSamples` show if outliers are
concentrated in a few samples. This is a good first check: a sample with
many more outliers than the others may be of low quality, and might be
removed or investigated further. We use the robust residuals, which
detect counts that are too large or too small, and call a sample “bad”
if the fraction of rows in which it has a robust residual beyond 3 is at
least 2%. A baseline of about 1% is expected by chance, as discussed
below.

``` r

tab <- topOutlierSamples(out)
tab$robustFraction <- tab$robustTotal / out$nTestedRows
bad <- tab$sample[tab$robustFraction >= 0.02]
summary(tab$robustFraction)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ## 0.00700 0.01213 0.01475 0.01716 0.01900 0.05850

``` r

bad
```

    ##  [1] "s08" "s30" "s03" "s43" "s11" "s20" "s33" "s45" "s16" "s38" "s50"

``` r

idx <- match(tab$sample, colnames(dds))
df <- data.frame(sample=tab$sample, nOutlierRows=tab$cooksTotal,
                 robustRows=tab$robustTotal,
                 trueRate=dds$outlierRate[idx], type=dds$outlierType[idx])
ggplot(tab, aes(reorder(sample, -robustFraction), robustFraction, fill=sample %in% bad)) +
  geom_col(show.legend=FALSE) +
  scale_fill_manual(values=c("grey60", "firebrick")) +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=7)) +
  xlab("samples") + ylab("fraction of rows with |robust residual| > 3")
```

![](technical-artifacts_files/figure-html/per-sample-1.png)

As the simulation includes the per-sample outlier rate and type, we can
compare them to the number of rows detected, by Cook’s distance (left)
and by the robust residuals (right). With Cook’s distance, samples with
a high simulated rate of positive outliers are detected, while the
number of rows detected for samples with negative outliers (drop-outs)
is close to zero, even for those samples with a high simulated rate.
This is due to the limited power of Cook’s distance for counts that are
too small, noted above. The robust residuals follow the simulated rate
for both types of outlier. Their counts start from a baseline of roughly
1% of rows for every sample, as a residual beyond 3 occurs by chance for
about 1% of counts, and so is not a sign of an outlier by itself.

``` r

dfl <- rbind(
  data.frame(df[,c("sample", "trueRate", "type")], nRows=df$nOutlierRows,
             measure="Cook's distance"),
  data.frame(df[,c("sample", "trueRate", "type")], nRows=df$robustRows,
             measure="robust residual"))
ggplot(dfl, aes(trueRate, nRows, color=type)) + geom_point() +
  facet_wrap(~ measure) +
  usingSimulation("per-sample outlier rate and type") +
  xlab("simulated per-sample outlier rate") +
  ylab("rows with an outlier count")
```

![](technical-artifacts_files/figure-html/per-sample-truth-1.png)

### ECDF plots of Cook’s distance and of robust residuals

Another view is to plot the empirical cumulative distribution function
(ECDF) of Cook’s distance across genes, with one line per sample, using
the function *plotOutlierECDF*. When all samples are similar, the lines
are close together. A sample with more outliers has a heavier upper
tail, so its line is shifted to the right at the top of the plot. Here
we zoom in on the upper tail, and label the samples which stand out:
those for which the 99th percentile of Cook’s distance across genes is
far above that of the other samples. If no sample stands out, none is
labeled. See
[`?plotOutlierECDF`](https://thelovelab.github.io/DESeq2/reference/plotOutlierECDF.md)
for the details of how samples are chosen for labeling, and for setting
the number of samples to label.

``` r

plotOutlierECDF(dds)
```

![](technical-artifacts_files/figure-html/ecdf-1.png)

The labeled samples largely overlap with the bad samples defined in the
previous section, although the two criteria are not identical. The table
from `returnData=TRUE` gives, for each sample, the `tailQuantile` (the
99th percentile of Cook’s distance across genes), the `logZScore` (how
far the log of this quantile is above the median over samples, in units
of the median absolute deviation), and whether the sample is `labeled`:

``` r

info <- plotOutlierECDF(dds, returnData=TRUE)
head(info[order(-info$tailQuantile),], 6)
```

    ##    sample tailQuantile logZScore labeled
    ## 8     s08   33.8021988  74.92017    TRUE
    ## 30    s30    6.7747162  52.27577    TRUE
    ## 3     s03    5.5908250  49.56984    TRUE
    ## 43    s43    4.5339850  46.61799    TRUE
    ## 20    s20    3.6097085  43.40624    TRUE
    ## 33    s33    0.9075047  23.95487    TRUE

The dashed line is the Cook’s distance cutoff. The fraction of genes to
the right of the line is the fraction of genes in which that sample has
an outlier.

Note the shape of the grey lines: they rise steeply and then bend
sharply at a Cook’s distance of about 0.1 to 0.2 (the “elbow”), where
the lines continue as staircases to the right. The steep part comes from
the large majority of counts which are not outliers, which have a small
Cook’s distance. The staircases to the right of the elbow come from the
outlier counts: each step is a gene in which that sample has a larger
Cook’s distance. The grey samples which bend earlier have few outliers,
too few to stand out and be labeled.

The same plot can be made for the absolute value of the robust
residuals, with `type="robust"`. The dashed line is at 3, the
`robustCutoff` of *detectOutliers*. The lines of samples with many
drop-outs are also shifted to the right here, including the sample with
the highest simulated rate of negative outliers which was not visible in
the plot of Cook’s distance. More samples stand out by this measure, and
the number labeled is capped at 10 (with a message):

``` r

plotOutlierECDF(dds, type="robust")
```

    ## plotOutlierECDF: labeling capped at 10 samples (11 samples have a z-score above 3)

![](technical-artifacts_files/figure-html/ecdf-robust-1.png)

### PCA of robust residuals

Another sample-level view looks for samples that are consistently
different from what is expected, across many genes. The function
*pcaRobustResiduals* performs PCA on the robust Pearson residuals added
above (the assay `robustPearson`, see the section *Robust Pearson
residuals* above). As the fits include the effect of the design (here,
`condition`), the residuals remove the condition effect, and what
remains is variation that is not explained by the design. We perform PCA
on the samples, as is done for Pearson residuals of single-cell counts
(Lause et al. 2021); deviance residuals (Townes et al. 2019) or
randomized quantile residuals (Dunn and Smyth 1996) are other options
for count data. (See
[`?pcaRobustResiduals`](https://thelovelab.github.io/DESeq2/reference/pcaRobustResiduals.md)
for how residuals of counts with a small fitted value and extreme
residuals are handled.) Samples with many outliers are expected to
separate from the rest. We show the first four PCs, and color the
samples which were labeled in the ECDF plot of the robust residuals
above.

``` r

pc <- pcaRobustResiduals(dds)
labeled <- plotOutlierECDF(dds, type="robust", returnData=TRUE)$labeled
```

    ## plotOutlierECDF: labeling capped at 10 samples (11 samples have a z-score above 3)

``` r

pairs(pc, col=ifelse(labeled, "firebrick", "grey50"),
      pch=ifelse(dds$condition == levels(dds$condition)[1], 16, 17),
      labels=sprintf("PC%d (%.0f%%)", 1:4, 100 * attr(pc, "percentVar")))
```

![](technical-artifacts_files/figure-html/pearson-pca-1.png)

The labeled samples are separated from the bulk of the samples in the
leading principal components, while a sample with a moderate number of
outliers can stay within the main cloud. Because the robust residuals
are sensitive to counts that are too small, a sample which has many
drop-outs and almost no large Cook’s distances is also separated from
the rest. (PCA of the non-robust Pearson residuals of the model would
not show this sample: the residual of a count that is too small is
bounded, and an outlier pulls the fitted value towards itself.) In real
data, other patterns in this plot, e.g. a group of samples that separate
along a PC without having many outlier rows, can point to unmodeled
structure such as batch.

### Looking at individual genes with a robust expected value

To look at one gene, the function *plotOutlierGene* plots the normalized
counts for each sample, and compares them to what we would expect if
there were no outliers. The fitted values from DESeq2 are not ideal for
this purpose, as an outlier pulls the fit towards itself. Instead the
function uses a robust estimate of the center of the log counts within
each condition: a Huber M-estimator of location, computed on
\log_2(\text{normalized count} + 1). Points are down-weighted in
proportion to their distance from the center beyond a threshold, so a
few outliers have little influence. For the scale, it uses the standard
deviation expected for a negative binomial count, which on the log2
scale is approximately \sqrt{1/\mu + \alpha_0} / \log(2). Here \mu is
the fitted normalized count of the group and \alpha_0 is a single
dispersion for all genes, the median of the gene-wise dispersion
estimates over genes with high `baseMean` (the dispersion estimate for
the gene itself is inflated by its outliers). The same fit and scale are
used for all genes by *addRobustResiduals*, described above. Counts more
than `k=3` scale units from the center are flagged and labeled with
their normalized count, so both positive and negative outliers are
shown, unlike Cook’s distance. The y-axis is labeled in normalized
counts on a log scale (the points are at log2 of the normalized count
plus one, so that zeros can be shown). See
[`?plotOutlierGene`](https://thelovelab.github.io/DESeq2/reference/plotOutlierGene.md).

We show four genes from the simulation, using the truth to choose them:
genes without a condition effect and genes which are differentially
expressed (DE), each with a single outlier or with outliers in several
(3 to 5) samples. For each type we choose the gene with the largest
outlier. Note that the choice of genes uses the simulation status, while
the plots themselves only use the counts and so can be made for any gene
in real data.

``` r

nOutPerGene <- rowSums(truth != 0)
maxDev <- rowMax(abs(truth))
trueBeta <- mcols(dds)$trueBeta
pick <- function(idx) rownames(dds)[idx[which.max(maxDev[idx])]]
genes <- c(null_one=pick(which(trueBeta == 0 & nOutPerGene == 1)),
           null_several=pick(which(trueBeta == 0 & nOutPerGene %in% 3:5)),
           de_one=pick(which(trueBeta != 0 & nOutPerGene == 1)),
           de_several=pick(which(trueBeta != 0 & nOutPerGene %in% 3:5)))
genes
```

    ##     null_one null_several       de_one   de_several 
    ##   "gene1032"    "gene470"    "gene680"    "gene472"

**A gene without a condition effect, with a single outlier:**

``` r

plotOutlierGene(dds, genes["null_one"])
```

![](technical-artifacts_files/figure-html/gene-null-one-1.png)

**A gene without a condition effect, with outliers in several samples.**
The robust center is still estimated well, as long as the outliers are a
minority of the samples in a group:

``` r

plotOutlierGene(dds, genes["null_several"])
```

![](technical-artifacts_files/figure-html/gene-null-several-1.png)

**A DE gene, with a single outlier.** Here the centers of the two groups
differ:

``` r

plotOutlierGene(dds, genes["de_one"])
```

![](technical-artifacts_files/figure-html/gene-de-one-1.png)

**A DE gene, with outliers in several samples:**

``` r

plotOutlierGene(dds, genes["de_several"])
```

![](technical-artifacts_files/figure-html/gene-de-several-1.png)

A point that falls outside the band without being labeled in the
simulation’s truth can also occur by chance, as negative binomial counts
are variable, but the deviation of such a count is much smaller than
that of the outliers.

### Outliers when the design has a continuous covariate

So far the design was `~condition`, and every sample belongs to a group
of replicates. If the design contains a continuous covariate, for
example a recorded batch variable, every sample has a different row of
the design matrix. A sample can still be flagged by Cook’s distance if
it has leverage of at most 1/3 in the design, which holds for most
samples when there are many samples relative to the number of
coefficients. To demonstrate, we use a second simulated dataset with the
same outlier settings, which also has a continuous batch variable that
changes the expected counts of most genes (see the Appendix). This time
we have recorded the batch variable, so we include it in the design.

We run *DESeq*, again with `fitType="local"` as for the first simulated
dataset. With 50 samples and three coefficients, every sample is
eligible, and as for the first dataset, *DESeq* gives a warning about
the many rows with outliers:

``` r

design(ddsB) <- ~batch + condition
ddsB <- DESeq(ddsB, fitType="local")
```

    ## estimating size factors

    ## estimating dispersions

    ## gene-wise dispersion estimates

    ## mean-dispersion relationship

    ## final dispersion estimates

    ## fitting model and testing

    ## Warning: the software is identifying the data as having many outliers.
    ##   This dataset has 170 of 2000 non-zero rows (8.5%) with an outlier count
    ##   (large Cook's distance), more than 'warnOutliersFraction' = 0.01.
    ##   You need to either identify issues with particular samples
    ##   (see the 'note on many outliers' in the vignette), or switch
    ##   to a different statistical model that is more robust to outliers.
    ##   See ?detectOutliers for details.

``` r

outB <- detectOutliers(ddsB)
c(eligibleSamples=sum(outB$samplesEligible),
  nOutlierRows=outB$nOutlierRows)
```

    ## eligibleSamples    nOutlierRows 
    ##              50             170

If instead no sample had low enough leverage, for example with one
sample for each combination of donor and condition, no count would be
flagged, and *detectOutliers* would report zero rows with outliers, with
`nLargeCooksRows` giving the number of rows with a large Cook’s distance
in any sample. The robust residuals do not depend on leverage, and can
be used to look at outliers in any design. We run *addRobustResiduals*,
which fits the robust regression with the batch variable in the design,
and look at the summary:

``` r

ddsB <- addRobustResiduals(ddsB)
outB <- detectOutliers(ddsB)
outB
```

    ## DESeq outlier summary
    ## 
    ## Cook's distance cutoff 4.23: 170 of 2000 rows (8.5%) have an outlier count
    ## Robust residuals beyond +/-3: 417 large counts and 1249 drop-outs, in 948 of 1997 rows
    ## 
    ## Top 5 of 50 samples by each of Cook's distance and robust residuals (all samples: topOutlierSamples())
    ## Number of rows with outliers: total (large counts / drop-outs)
    ##   sample   batch  condition  Cook's distance  robust residual
    ##   s08     -0.718          A      54 (54 / 0)   127 (104 / 23)
    ##   s02     -1.890          A      42 (42 / 0)    90 ( 66 / 24)
    ##   s19     -0.813          A      26 (26 / 0)    64 ( 40 / 24)
    ##   s30     -0.571          B      19 (19 / 0)    63 ( 39 / 24)
    ##   s12     -0.148          A       8 ( 8 / 0)    36 (  9 / 27)
    ##   s20     -0.957          A       0 ( 0 / 0)    61 (  2 / 59)

#### Looking at a gene when the design has a continuous covariate

With a continuous covariate in the design, the expected count of a gene
changes from sample to sample, so the plot of a gene by group of
replicates, as above, is not appropriate. The argument `facetBy` of
*plotOutlierGene* uses the robust fit of the full design matrix, so each
sample has its own expected value and scale, and splits the plot into
panels over quantile bins of a numeric variable, here the batch
variable. The panels only organize the display, the fit uses all of the
samples. Within a panel, the line and the band of each condition are the
mean over its samples of the expected values and of the band widths, so
they are approximate, and a sample can be flagged (labeled) while it is
close to the drawn band, as the flag uses the expected value and scale
of that sample alone. For this demonstration we choose genes with a
large batch effect, among the top quarter of genes by the simulated size
of the batch effect, with the largest outlier of the given type.

``` r

# this chunk picks example genes using the simulation status (the truth), so it
# is not relevant for workflows with real data
truthB <- assays(ddsB)[["trueOutlierLog2FC"]]
nOutB <- rowSums(truthB != 0)
maxDevB <- rowMax(abs(truthB))
batchBeta <- abs(mcols(ddsB)$trueBatchBeta)
trueBetaB <- mcols(ddsB)$trueBeta
bigBatch <- batchBeta >= quantile(batchBeta, .75)
pickB <- function(idx) rownames(ddsB)[idx[which.max(maxDevB[idx])]]
genesB <- c(null_several=pickB(which(bigBatch & trueBetaB == 0 & nOutB %in% 3:5)),
            de_one=pickB(which(bigBatch & trueBetaB != 0 & nOutB == 1)))
genesB
```

    ## null_several       de_one 
    ##   "gene1954"    "gene680"

**A gene without a condition effect, with outliers in several samples:**

``` r

plotOutlierGene(ddsB, genesB["null_several"], facetBy="batch")
```

![](technical-artifacts_files/figure-html/gene-batch-null-several-1.png)

**A differentially expressed gene, with a single outlier:**

``` r

plotOutlierGene(ddsB, genesB["de_one"], facetBy="batch")
```

![](technical-artifacts_files/figure-html/gene-batch-de-one-1.png)

### What to do about outliers

If outliers are limited to a few genes, the default behavior of
*results* is usually sufficient. The *p* values for those genes are set
to `NA`, which can be turned off with `results(dds, cooksCutoff=FALSE)`.
This only applies to samples with leverage of at most 1/3 in the design.
When no sample qualifies, for example with one sample for each
combination of donor and condition, *p* values are not set to `NA`, and
the robust residuals above can be used to look at the outliers, as
*addRobustResiduals* works with any design. The threshold for giving the
warning in *DESeq* can be changed with the `warnOutliersFraction`
argument.

If *detectOutliers* and the plots above show that outliers are
widespread, so that setting the *p* values of many genes to `NA` is not
satisfactory, there are several options. The skill file described in the
Introduction also summarizes these options.

1.  Use a different model. A linear model on log-transformed counts, as
    in *limma* with *voom* (Law et al. 2014; Ritchie et al. 2015), is
    less affected by single large counts than a negative binomial GLM,
    and has a workflow for RNA-seq (Law et al. 2016). The *limma* option
    `robust=TRUE` protects against genes with hypervariable counts
    (Phipson et al. 2016). For genes which are bimodal across samples,
    or which have very large counts in many samples, a count model which
    accommodates such distributions may be needed. For designs with
    repeated measures, the *dream* method in the *variancePartition*
    package fits linear mixed models to log counts with precision
    weights (Hoffman and Roussos 2021).
2.  Down-weight the outlier counts or samples. The approach of Zhou et
    al. (2014), implemented in the *edgeR* function
    *estimateGLMRobustDisp*, assigns weights to individual observations
    based on their residuals, so that outliers have little influence.
    *limma* can use weights for whole samples, estimated with
    *voomWithQualityWeights* (Liu et al. 2015), which down-weights the
    samples that are generally more variable. *DESeq* also accepts
    observation weights, in an assay named `"weights"` (see
    [`?nbinomWaldTest`](https://thelovelab.github.io/DESeq2/reference/nbinomWaldTest.md)),
    for example weights from methods developed for zero inflation (Van
    den Berge et al. 2018).
3.  Remove samples that can be justified as having failed critical
    quality control, and run *DESeq* again. This should be done with
    care, to avoid cherry-picking samples. Use evidence which is
    independent of the results for the genes of interest and of the
    outlier counts, for example RNA integrity, the fraction of reads
    that map, library complexity, contamination, or a documented
    technical problem with the sample. Having many outlier counts is a
    reason to look at a sample, but not by itself a reason to remove it.
    The criteria should be decided before looking at which genes change,
    and the removal should be reported. A sample which has a few
    outliers in genes of interest should not be removed for that reason.

Adding a measured or estimated covariate to the design (for example a
recorded batch variable, or factors estimated with *RUVSeq*) can help
with count outliers, to the degree that the covariate explains the large
counts. Counts are judged against the fitted values of the model: a
count which is unusually large without the covariate in the model can be
unremarkable when the covariate is included. It then has less influence
on the estimate for the condition effect, which can reduce false
positives for the condition effect. Isolated count outliers, which do
not follow any covariate, are not removed by this, and the options above
are still needed. Estimated factors can also absorb real biological
signal, so it is worth checking that the results for the condition of
interest are not driven by the choice of factors, and that the fraction
of large residuals of the samples falls for the samples which are
extreme in the covariate.

The simulation in this vignette does not model all features of real
data. In particular, in real data outliers can be shared by related
samples (for example, samples from the same individual), and some genes
can have a bimodal distribution across samples, so that many samples
have large counts, which is not an isolated outlier.

## Appendix: simulation of the data

### Simulating count outliers

The function *makeExampleDESeqDataSet* can add count outliers with the
argument `outliers`. The default parameters were chosen to resemble
outliers seen in a large bulk RNA-seq dataset. They can be changed by
providing a list, e.g. `outliers=list(geneFrac=0.1)`. Here we use 50
samples in two conditions, with 5% of genes differentially expressed
with moderately small log2 fold changes (`deFrac=0.05`, with the
non-zero log2 fold changes drawn from a Normal distribution with
standard deviation 0.75). To mimic a dataset with several low quality
samples, we increase the fraction of genes with outliers to 15% and use
a smaller spread of per-sample outlier rates than the default
(`sampleSD`), so that more samples have many outliers.

| parameter | default | meaning |
|:---|:---|:---|
| `geneFrac` | 0.05 (0.15 here) | fraction of genes which have outliers |
| `meanSamplesGeometric` | 2 | number of outlier samples for a gene with outliers is 1 plus a Geometric variable with this mean |
| `sizeLog2` | 4 | median absolute log2 fold change of the expected count at an outlier (4 is a 16-fold change) |
| `sizeSD` | 0.5 | standard deviation of the log of the absolute log2 fold change (outlier sizes are log-normal) |
| `sampleSD` | 2 (1.5 here) | standard deviation of the log of the per-sample outlier propensity (0 is equal for all samples) |
| `positiveFrac` | 0.5 | probability that a sample has positive outliers (large counts) instead of negative outliers (drop-outs, counts that are too small) |

The outlier samples for a gene are drawn using per-sample outlier rates,
which are drawn once for the dataset and stored in
`colData(dds)$outlierRate`. Samples with a high rate have outliers in
many genes, while others have few. Each sample also has a type of
outlier, positive or negative, which is drawn once for the dataset and
stored in `colData(dds)$outlierType`: all of the outliers in a sample
are either too large or too small (a drop-out), and this does not vary
by gene.

``` r

set.seed(36)
dds <- makeExampleDESeqDataSet(n=2000, m=50, interceptMean=7, interceptSD=1.5,
                               betaSD=0.75, deFrac=0.05,
                               outliers=list(geneFrac=0.15, sampleSD=1.5))
colnames(dds) <- sprintf("s%02d", seq_len(ncol(dds)))
truth <- assays(dds)[["trueOutlierLog2FC"]]
```

The first rows of the sample information, ordered by the simulated
outlier rate:

``` r

table(dds$condition)
```

    ## 
    ##  A  B 
    ## 25 25

``` r

table(dds$outlierType)
```

    ## 
    ## positive negative 
    ##       21       29

``` r

head(colData(dds)[order(-dds$outlierRate),], 10)
```

    ## DataFrame with 10 rows and 4 columns
    ##     condition outlierRate outlierType sizeFactor
    ##      <factor>   <numeric>    <factor>  <numeric>
    ## s16         A   0.0386980    negative    1.00318
    ## s08         A   0.0375561    positive    1.03017
    ## s03         A   0.0228242    positive    1.04816
    ## s30         B   0.0201624    positive    1.03004
    ## s20         A   0.0178074    positive    1.03957
    ## s43         B   0.0149148    positive    1.03314
    ## s38         B   0.0143531    negative    1.03897
    ## s45         B   0.0130190    positive    1.04021
    ## s33         B   0.0108913    positive    1.03234
    ## s50         B   0.0107847    negative    1.00779

The seed was chosen so that this simulated dataset has several clearly
bad samples with positive outliers, as we will see below.

The simulation stores the truth in the object: the assay
`originalCounts` contains the counts before outliers were added, and the
assay `trueOutlierLog2FC` contains the log2 fold change which was
applied to the expected count at each outlier (zero for all other
counts).

``` r

truth <- assays(dds)[["trueOutlierLog2FC"]]
sum(rowSums(truth != 0) > 0)  # number of genes with outliers
```

    ## [1] 300

``` r

sum(truth != 0)               # number of outlier counts
```

    ## [1] 636

``` r

table(rowSums(truth != 0))    # outlier samples per gene
```

    ## 
    ##    0    1    2    3    4    5    6    7   10   14 
    ## 1700  138   77   41   23   11    6    2    1    1

``` r

# the differentially expressed genes
de <- mcols(dds)$trueBeta != 0
sum(de)
```

    ## [1] 100

``` r

summary(abs(mcols(dds)$trueBeta[de]))
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ## 0.007867 0.300741 0.540167 0.644982 0.899733 2.165577

Note that most genes with outliers have a single outlier sample, while a
few genes have outliers in a handful of samples.

### Continuous batch variable and outliers

The second dataset, used in the section on designs with a continuous
covariate, has the same settings for the outliers and in addition a
continuous batch variable, using the argument `batchEffect` (see
[`?makeExampleDESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/makeExampleDESeqDataSet.md)).
The batch variable is stored in `colData(ddsB)$batch`, and changes the
expected counts of most genes. The `outlierRate` and `outlierType` of
the samples, and the assay `trueOutlierLog2FC`, are as described above.

``` r

set.seed(36)
ddsB <- makeExampleDESeqDataSet(n=2000, m=50, interceptMean=7, interceptSD=1.5,
                                betaSD=0.75, deFrac=0.05,
                                outliers=list(geneFrac=0.15, sampleSD=1.5),
                                batchEffect=list(effectSD=0.5))
colnames(ddsB) <- sprintf("s%02d", seq_len(ncol(ddsB)))
```

## Generation of this vignette

Claude Code (Sonnet and Opus) was used in the development of the code
and text of this vignette.

## References

Brechtmann, Felix, Christian Mertes, Agnė Matusevičiūtė, et al. 2018.
“OUTRIDER: A Statistical Method for Detecting Aberrantly Expressed Genes
in RNA Sequencing Data.” *The American Journal of Human Genetics* 103
(6): 907–17. <https://doi.org/10.1016/j.ajhg.2018.10.025>.

Cook, R Dennis. 1977. “Detection of Influential Observation in Linear
Regression.” *Technometrics* 19 (1): 15–18.
<https://doi.org/10.1080/00401706.1977.10489493>.

Dunn, Peter K, and Gordon K Smyth. 1996. “Randomized Quantile
Residuals.” *Journal of Computational and Graphical Statistics* 5 (3):
236–44. <https://doi.org/10.1080/10618600.1996.10474708>.

Gagnon-Bartsch, Johann A, and Terence P Speed. 2012. “Using Control
Genes to Correct for Unwanted Variation in Microarray Data.”
*Biostatistics* 13 (3): 539–52.
<https://doi.org/10.1093/biostatistics/kxr034>.

Hoffman, Gabriel E, and Panos Roussos. 2021. “Dream: Powerful
Differential Expression Analysis for Repeated Measures Designs.”
*Bioinformatics* 37 (2): 192–201.
<https://doi.org/10.1093/bioinformatics/btaa687>.

Hoffman, Gabriel E, and Eric E Schadt. 2016. “variancePartition:
Interpreting Drivers of Variation in Complex Gene Expression Studies.”
*BMC Bioinformatics* 17: 483.
<https://doi.org/10.1186/s12859-016-1323-z>.

Huber, Peter J. 1964. “Robust Estimation of a Location Parameter.” *The
Annals of Mathematical Statistics* 35 (1): 73–101.
<https://doi.org/10.1214/aoms/1177703732>.

Lause, Jan, Philipp Berens, and Dmitry Kobak. 2021. “Analytic Pearson
Residuals for Normalization of Single-Cell RNA-seq UMI Data.” *Genome
Biology* 22: 258. <https://doi.org/10.1186/s13059-021-02451-7>.

Law, Charity W, Monther Alhamdoosh, Shian Su, et al. 2016. “RNA-seq
Analysis Is Easy as 1-2-3 with Limma, Glimma and edgeR.” *F1000Research*
5: 1408. <https://doi.org/10.12688/f1000research.9005.3>.

Law, Charity W, Yunshun Chen, Wei Shi, and Gordon K Smyth. 2014. “Voom:
Precision Weights Unlock Linear Model Analysis Tools for RNA-seq Read
Counts.” *Genome Biology* 15: R29.
<https://doi.org/10.1186/gb-2014-15-2-r29>.

Leek, Jeffrey T. 2014. “Svaseq: Removing Batch Effects and Other
Unwanted Noise from Sequencing Data.” *Nucleic Acids Research* 42 (21):
e161. <https://doi.org/10.1093/nar/gku864>.

Leek, Jeffrey T, and John D Storey. 2007. “Capturing Heterogeneity in
Gene Expression Studies by Surrogate Variable Analysis.” *PLoS Genetics*
3 (9): e161. <https://doi.org/10.1371/journal.pgen.0030161>.

Liu, Ruijie, Aliaksei Z Holik, Shian Su, et al. 2015. “Why Weight?
Modelling Sample and Observational Level Variability Improves Power in
RNA-seq Analyses.” *Nucleic Acids Research* 43 (15): e97.
<https://doi.org/10.1093/nar/gkv412>.

Phipson, Belinda, Stanley Lee, Ian J Majewski, Warren S Alexander, and
Gordon K Smyth. 2016. “Robust Hyperparameter Estimation Protects Against
Hypervariable Genes and Improves Power to Detect Differential
Expression.” *The Annals of Applied Statistics* 10 (2): 946–63.
<https://doi.org/10.1214/16-AOAS920>.

Risso, Davide, John Ngai, Terence P Speed, and Sandrine Dudoit. 2014.
“Normalization of RNA-seq data using factor analysis of control genes or
samples.” *Nature Biotechnology* 32.
<http://dx.doi.org/10.1038/nbt.2931>.

Ritchie, Matthew E, Belinda Phipson, Di Wu, et al. 2015. “Limma Powers
Differential Expression Analyses for RNA-sequencing and Microarray
Studies.” *Nucleic Acids Research* 43 (7): e47.
<https://doi.org/10.1093/nar/gkv007>.

Townes, F William, Stephanie C Hicks, Martin J Aryee, and Rafael A
Irizarry. 2019. “Feature Selection and Dimension Reduction for
Single-Cell RNA-Seq Based on a Multinomial Model.” *Genome Biology* 20:
295. <https://doi.org/10.1186/s13059-019-1861-6>.

Van den Berge, Koen, Fanny Perraudeau, Charlotte Soneson, et al. 2018.
“Observation Weights Unlock Bulk RNA-seq Tools for Zero Inflation and
Single-Cell Applications.” *Genome Biology* 19: 24.
<https://doi.org/10.1186/s13059-018-1406-4>.

Zhou, Xiaobei, Helen Lindsay, and Mark D Robinson. 2014. “Robustly
Detecting Differential Expression in RNA Sequencing Data Using
Observation Weights.” *Nucleic Acids Research* 42 (11): e91.
<https://doi.org/10.1093/nar/gku310>.

## Session info

``` r

sessionInfo()
```

    ## R version 4.6.1 (2026-06-24)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 24.04.4 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
    ##  [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
    ##  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
    ##  [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
    ##  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    ## [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] RUVSeq_1.46.0               edgeR_4.10.7               
    ##  [3] limma_3.68.5                EDASeq_2.46.0              
    ##  [5] ShortRead_1.70.0            GenomicAlignments_1.48.0   
    ##  [7] Rsamtools_2.28.0            Biostrings_2.80.2          
    ##  [9] XVector_0.52.0              BiocParallel_1.46.0        
    ## [11] ggplot2_4.0.5               DESeq2_1.55.19             
    ## [13] SummarizedExperiment_1.42.0 Biobase_2.72.0             
    ## [15] MatrixGenerics_1.24.0       matrixStats_1.6.0          
    ## [17] GenomicRanges_1.64.0        Seqinfo_1.2.0              
    ## [19] IRanges_2.46.0              S4Vectors_0.50.3           
    ## [21] BiocGenerics_0.58.1         generics_0.1.4             
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] DBI_1.4.0              bitops_1.1-0           deldir_2.0-4          
    ##  [4] httr2_1.3.0            biomaRt_2.68.6         rlang_1.3.0           
    ##  [7] magrittr_2.0.5         otel_0.3.0             compiler_4.6.1        
    ## [10] RSQLite_3.54.1         GenomicFeatures_1.64.0 png_0.1-9             
    ## [13] systemfonts_1.3.6      vctrs_0.7.4            stringr_1.6.0         
    ## [16] pwalign_1.8.0          pkgconfig_2.0.3        crayon_1.5.3          
    ## [19] fastmap_1.2.0          dbplyr_2.6.1           labeling_0.4.3        
    ## [22] rmarkdown_2.32         ragg_1.6.0             bit_4.6.0             
    ## [25] xfun_0.64              cachem_1.1.0           cigarillo_1.2.1       
    ## [28] jsonlite_2.0.0         progress_1.2.3         blob_1.3.0            
    ## [31] DelayedArray_0.38.2    jpeg_0.1-12            parallel_4.6.1        
    ## [34] prettyunits_1.2.0      R6_2.6.1               bslib_0.12.0          
    ## [37] stringi_1.8.9          RColorBrewer_1.1-3     rtracklayer_1.72.0    
    ## [40] jquerylib_0.1.4        Rcpp_1.1.2             knitr_1.52            
    ## [43] R.utils_2.13.0         Matrix_1.7-8           tidyselect_1.2.1      
    ## [46] abind_1.4-8            yaml_2.3.12            codetools_0.2-20      
    ## [49] hwriter_1.3.2.1        curl_8.3.0             lattice_0.23-1        
    ## [52] tibble_3.3.1           withr_3.0.3            KEGGREST_1.52.2       
    ## [55] S7_1.0.1               evaluate_1.0.5         desc_1.4.3            
    ## [58] BiocFileCache_3.2.0    pillar_1.11.1          filelock_1.0.3        
    ## [61] RCurl_1.98-1.20        hms_1.1.4              scales_1.4.0          
    ## [64] glue_1.8.1             tools_4.6.1            interp_1.1-6          
    ## [67] BiocIO_1.22.0          locfit_1.5-9.12        XML_3.99-0.25         
    ## [70] fs_2.1.0               grid_4.6.1             latticeExtra_0.6-31   
    ## [73] AnnotationDbi_1.74.0   restfulr_0.0.17        cli_3.6.6             
    ## [76] textshaping_1.1.0      viridisLite_0.4.3      S4Arrays_1.12.1       
    ## [79] dplyr_1.2.1            gtable_0.3.6           R.methodsS3_1.8.2     
    ## [82] sass_0.5.0             digest_0.6.39          aroma.light_3.42.0    
    ## [85] SparseArray_1.12.3     rjson_0.2.23           htmlwidgets_1.6.4     
    ## [88] farver_2.1.2           memoise_2.0.1          htmltools_0.5.9       
    ## [91] pkgdown_2.2.1          R.oo_1.27.1            lifecycle_1.0.5       
    ## [94] httr_1.4.9             statmod_1.5.3          MASS_7.3-66           
    ## [97] bit64_4.8.6
