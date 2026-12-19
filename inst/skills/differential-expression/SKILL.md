---
name: deseq2-differential-expression
description: Run a standard DESeq2 differential expression analysis of bulk RNA-seq counts: import (tximeta, tximport, count matrix), design and contrasts, results, shrinkage, plots, export to AnnData or PyDESeq2, and diagnosing unmeasured confounding and count outliers. Use when the user wants to run DESeq2 or bulk RNA-seq differential expression, set up a design or contrast, interpret results, or move a DESeqDataSet between R and Python; when DESeq() warns about outliers, p-values look inflated or the p-value histogram is odd, or the user asks about outlier samples, Cook's distance, batch effects or RUVSeq; for transcript-level analysis (inferential uncertainty, long-read quantifiers), many donors or nested designs (random effects, dream); or for what to do after DESeq2 results (gene set enrichment, genomic enrichment, splicing).
---

# DESeq2: differential expression

Full details are in `vignette("DESeq2", package="DESeq2")`. This is the short
version. If `DESeq()` warns about many outliers, or the p-value histogram looks
odd, go to "Technical artifacts: confounding and count outliers" before interpreting results.

## Input

DESeq2 needs **raw, un-normalized counts**. Estimated counts from a
quantifier such as Salmon are fine: they are rounded to integers on import, and
the tximeta and tximport routes below handle this. Never give it TPM, FPKM, CPM, or counts that were already
normalized or batch-corrected: the model uses the scale of the counts.

### tximeta (preferred for Salmon, alevin, and other quantifiers)

```r
library(tximeta)
coldata$files <- file.path(dir, coldata$sample, "quant.sf")
coldata$names <- coldata$sample
se  <- tximeta(coldata)          # transcript-level SummarizedExperiment
gse <- summarizeToGene(se)       # gene-level
dds <- DESeqDataSet(gse, design = ~ condition)
```

- `coldata` needs a `files` and a `names` column, other columns become `colData`.
- tximeta identifies the reference transcriptome from the hashed checksum of
  the index and attaches its **provenance**: source (GENCODE, Ensembl, RefSeq),
  organism, release/version, and genome, in `metadata(se)$txomeInfo`. Keep this
  with the results, it records exactly which annotation the analysis used.
- For recognized transcriptomes it downloads (and caches) the annotation and
  attaches **genomic coordinates** as `rowRanges`, with the correct `seqinfo`.
  This makes overlaps with other genomic data straightforward.
- `addIds(gse, "SYMBOL", gene=TRUE)` adds gene symbols.
- For a custom or unrecognized transcriptome, `makeLinkedTxome()` links the
  index to its FASTA and GTF so the same provenance is attached.
- `DESeqDataSet()` rounds the estimated counts, and the average transcript
  length offset is used automatically.

### tximport

`txi <- tximport(files, type="salmon", tx2gene=tx2gene)`, then
`DESeqDataSetFromTximport(txi, coldata, design = ~ condition)`. Same counts and
offset as tximeta, without the automatic metadata.

### Count matrix

`DESeqDataSetFromMatrix(countData=cts, colData=coldata, design = ~ condition)`.
Check that `colnames(cts)` and `rownames(coldata)` are in the **same order**:
`stopifnot(all(colnames(cts) == rownames(coldata)))`.

### Transcript-level analysis and inferential uncertainty

For gene-level analysis, `tximeta` + `summarizeToGene()` is enough. For
**transcript-level** analysis of **short reads**, reads often map ambiguously to
several isoforms, so estimated counts carry quantification uncertainty that a
plain DESeq2 fit does not see. Run Salmon with inferential replicates
(`--numBootstraps` or `--numGibbsSamples`) and use a method that takes them into
account: `fishpond::swish` (Zhu et al. 2019, doi:10.1093/nar/gkz622; nonparametric,
`scaleInfReps()`, `labelKeep()`, then `swish()`, see `?swish`), or edgeR with
counts scaled by the per-transcript overdispersion estimated from the replicates
(`catchSalmon()`, Baldoni et al. 2024, doi:10.1093/nar/gkad1167). Without
inferential replicates, treat transcript-level DESeq2 results as exploratory.

**Long reads** (Nanopore, PacBio) have far less read-to-isoform ambiguity, and
DESeq2 can be used directly on long-read quantification, for example from
[oarfish](https://github.com/COMBINE-lab/oarfish) (Jousheghani et al. 2025,
doi:10.1093/bioinformatics/btaf240; `tximport(type="oarfish")` and `tximeta`
import it) or [bambu](https://github.com/GoekeLab/bambu) (Chen et al. 2023,
doi:10.1038/s41592-023-01908-w; use its transcript count matrix as a count matrix).
For splicing events after differential transcript results, see
[splicelogic](https://bioconductor.org/packages/splicelogic).

## Design

- Put the variable of interest **last** in the design, e.g. `~ batch + condition`.
  Variables before it are controlled for.
- Set the reference level explicitly:
  `dds$condition <- relevel(dds$condition, ref="control")`. Otherwise it is
  the first level alphabetically. Variables should be factors, not characters.
- Paired or blocked samples: add the block, e.g. `~ patient + condition`.
- Interactions: `~ genotype + condition + genotype:condition`. The interaction
  term tests whether the condition effect differs by genotype.

### Complex correlation structure (many donors, nested or repeated measures)

DESeq2 fits fixed effects only. `~ donor + condition` is fine with a few
donors, but switch to a random-effects method when:

- there are many donors with few samples each (donor terms use up the
  residual degrees of freedom),
- donors are nested in groups or sites, or there are several crossed/nested
  sources of correlation (donor, site, batch),
- the design matrix is not full rank with donor as a fixed effect.

Use **limma-voom with `duplicateCorrelation`** (one donor correlation, simple
blocking) or **dream** (variancePartition; lme4 formula, multiple random
effects). Both start from the same counts and `colData`. Do not hand-wave
this: tell the user the results will not be DESeq2 output (no DESeq2
dispersion or LFC shrinkage).

```r
library(limma); library(edgeR)
y <- DGEList(counts(dds)); y <- y[filterByExpr(y, group=dds$condition),]
y <- calcNormFactors(y)
design <- model.matrix(~ condition, colData(dds))   # fixed effects of interest only
v <- voom(y, design)
dupcor <- duplicateCorrelation(v, design, block=dds$donor)
v <- voom(y, design, block=dds$donor, correlation=dupcor$consensus)
dupcor <- duplicateCorrelation(v, design, block=dds$donor)
fit <- eBayes(lmFit(v, design, block=dds$donor, correlation=dupcor$consensus))
topTable(fit, coef=2, number=Inf)

# dream: random effects in the formula
library(variancePartition)
form <- ~ condition + (1|donor)
vobj <- voomWithDreamWeights(y, form, as.data.frame(colData(dds)))
fit <- eBayes(dream(vobj, form, as.data.frame(colData(dds))))
topTable(fit, coef="conditionB", number=Inf)
```

For nested designs, `~ grp*cnd + (1|ind)` replaces the `grp:ind.n` re-arrangement.
Single-cell data compared across donors: pseudo-bulk first (see the vignette).

### Contrasts and "model matrix not full rank"

- Beyond a pair of levels, `contrast=` takes a list (names from `resultsNames(dds)`
  to add and to subtract) or a numeric vector over `resultsNames(dds)`. See the
  Contrasts section of the vignette and the examples in `?results`.
- "The model matrix is not full rank" means a design column is a combination of
  others (e.g. batch completely confounded with condition, so the effect cannot
  be separated) or a level, or combination of levels, has no samples. Call
  `droplevels()` on factors with empty levels; for confounded variables, change
  the design. See the vignette section "Model matrix not full rank".

### Interactions and time series

- Test whether the condition effect differs over a factor (e.g. time) with an
  LRT comparing the model with and without the interaction:
  `design = ~ condition + time + condition:time`, then
  `DESeq(dds, test="LRT", reduced = ~ condition + time)`.
- For a LRT, the p-value is for all terms removed in `reduced`, but the log2
  fold change in `results()` is for the last coefficient only: use `name=`
  to see others, and do not read it as the effect that was tested.
- Effects within an interaction model: use `results(dds, name=...)` or
  `contrast=` (see `resultsNames(dds)`). Make `time` a factor unless a linear
  trend is intended.

## Pre-filtering

Removing genes with very few reads before `DESeq()` is not required, as
independent filtering in `results()` already removes low-count genes from the
multiple testing correction, but it speeds up fitting, shrinks the object, and
gives cleaner dispersion and MA plots. Genes with a handful of reads have no
power to be called differentially expressed.

Filter on **raw counts**, using the **size of the smallest group**, not on
which group the counts are in:

```r
smallestGroupSize <- min(table(dds$condition))
keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
dds <- dds[keep,]
```

A gene expressed in only one condition (e.g. 3 treated samples, 0 in controls)
is kept. Never filter on counts within a specific group (e.g. "at least 10 in
all treated samples"): that uses the condition labels and biases the test.
With continuous covariates there are no groups: choose the number of samples as
the smallest number in which expression would be of interest. `edgeR::filterByExpr()`
is a CPM-based alternative that adapts to library size.

## Fit and results

```r
dds <- DESeq(dds)
resultsNames(dds)
res <- results(dds, contrast=c("condition", "treated", "control"), alpha=0.05)
summary(res)
```

- `contrast=c(factor, numerator, denominator)` for any pair of levels,
  `name=` for a single coefficient from `resultsNames()`.
- Set `alpha` to the FDR you will report: independent filtering is optimized
  for it.
- To test for fold changes larger than a threshold, use
  `results(dds, lfcThreshold=1)`. Do not filter significant genes by fold change
  afterwards: that does not control the error rate for the threshold.
- `padj` is `NA` for three reasons: all counts zero, an extreme count outlier
  (Cook's distance), or the gene was removed by independent filtering (low mean
  count). `pvalue` is `NA` only for the first two.
- Likelihood ratio test for several coefficients at once (multi-level factors,
  time course): `DESeq(dds, test="LRT", reduced = ~ batch)`.
- Many samples: `DESeq(dds, fitType="glmGamPoi")` is much faster.

### Reading the results table

- `log2FoldChange` is numerator over denominator, as in `contrast=c(factor, numerator, denominator)`, `lfcSE` its standard error, and `stat` the Wald
  statistic (the log2 fold change divided by `lfcSE`, a z-score) for the Wald test.
- `results(dds, lfcThreshold=1, altHypothesis=...)` chooses the alternative
  (see `?results`); `independentFiltering=FALSE` turns off filtering, and
  `filterFun=ihw` (after `library(IHW)`) uses independent hypothesis weighting (vignette section
  "Independent hypothesis weighting").
- `lfcShrink()` is for effect sizes (ranking, plots), not for testing: the
  p-values and `padj` come from `results()`.

### Size factors and normalization

- `counts(dds, normalized=TRUE)` gives counts divided by the size factors.
- Sparse data (e.g. single-cell, where every gene has a zero): `DESeq(dds, sfType="poscounts")`
  or `estimateSizeFactors(dds, type="poscounts")`.
- If many genes change with the condition, `estimateSizeFactors(dds, controlGenes=)`
  uses genes believed not to change.
- Gene-by-sample biases (GC content, transcript length): set `normalizationFactors(dds)`
  to a matrix on the count scale with row-wise geometric means of 1, and `DESeq()`
  uses it in place of the size factors. tximeta and tximport lengths are set up
  automatically. See the vignette section "Sample-/gene-dependent normalization factors".
- `collapseReplicates(dds, groupby=, run=)` sums **technical** replicates (several
  sequencing runs of one library), never biological replicates.

### Few replicates and many samples

- With 2 or 3 replicates per group, per-gene dispersions are noisy and results lean
  on the fitted dispersion trend. Check `plotDispEsts(dds)`, report effect sizes with
  `lfcShrink()`, and be careful about conclusions for individual genes.
- If the parametric dispersion trend fit fails, DESeq2 switches to `fitType="local"`
  with a message; `fitType="mean"` is another option.
- Rows that did not converge are flagged in `mcols(dds)$betaConv`.
- Single-cell data compared across donors: aggregate to pseudo-bulk first.

## Shrunken fold changes

`resLFC <- lfcShrink(dds, coef="condition_treated_vs_control", type="apeglm")`

- Use shrunken LFCs for ranking, plots (MA, volcano), and reporting effect
  sizes. P-values are the same as from `results()`.
- `apeglm` needs `coef`. For a `contrast` use `type="ashr"`, or relevel and
  refit so the comparison is a coefficient.
- With `svalue=TRUE` (`apeglm` or `ashr`) the `svalue` column replaces `pvalue`
  and `padj`: the probability of a wrong sign, not a p-value from `results()`.

## Visualization and checks

- `vsd <- vst(dds, blind=FALSE)`, then
  `plotPCA(vsd, intgroup="condition")` and heatmaps. `plotPCA()` uses only the
  `ntop=500` genes with the highest variance, so try other values (e.g. 500, 1000,
  2000, or all genes) and check that the structure you see does not depend on the
  choice. Look at more than PC1 and PC2 (`pcsToUse=c(1,3)`, `c(2,3)`, ...) and at
  the histogram of each PC's sample scores: a second mode or a few extreme samples
  can point to a group of samples or a sample that the design does not account
  for. `plotPCA(vsd, returnData=TRUE)` returns the scores of the two plotted PCs
  as a data frame (with `attr(, "percentVar")`; the plot object keeps the same
  in `$data`), so they can be used for histograms or for coloring by other
  `colData` columns. The full PCA is not stored: for all PCs, run
  `prcomp(t(assay(vsd)[top,]))` on the top genes by `matrixStats::rowVars(assay(vsd))`.
  `blind=TRUE` is for
  unsupervised quality assessment. `vst()` fits its trend on a subset of
  `nsub=1000` genes and stops with fewer rows (or fewer than 1000 with mean
  normalized count above 5): then use `varianceStabilizingTransformation()`
  directly. `normTransform(dds)` is simply `log2` of the size-factor-scaled
  counts plus a pseudocount of 1 (`pc=1`), without variance stabilization.
  Transformed values are for visualization and clustering only, never for testing.
- To explore a `SummarizedExperiment` or `DESeqDataSet` with dplyr-like verbs, see
  [plyxp](https://bioconductor.org/packages/plyxp), or
  [tidySummarizedExperiment](https://bioconductor.org/packages/tidySummarizedExperiment)
  to view it as a tidy table and pipe it into ggplot2.
- `plotDispEsts(dds)`, `plotMA(resLFC)`, `plotCounts(dds, gene, intgroup="condition")`.
- `hist(res$pvalue[res$baseMean > 1])`: expect a flat distribution with a peak
  near 0. For other shapes, see "Technical artifacts: confounding and count outliers".
- To remove a known batch for a **plot** only:
  `assay(vsd) <- limma::removeBatchEffect(assay(vsd), batch=vsd$batch, design=model.matrix(~condition, colData(vsd)))`.
  For testing, keep the batch in the design.

## Downstream analysis

### Gene set enrichment

- **Rank-based (GSEA)**: rank all tested genes by the Wald statistic, `res$stat`
  (it combines effect size and uncertainty, unlike the shrunken LFC or the p-value
  alone), and use e.g. `fgsea::fgsea(pathways, stats)` or `clusterProfiler::GSEA()`.
  `stats` is a named vector (names are gene IDs) without `NA`:

  ```r
  st <- res$stat; names(st) <- rownames(res); st <- sort(st[!is.na(st)], decreasing=TRUE)
  fgsea::fgsea(pathways=pathways, stats=st, minSize=10, maxSize=500)
  ```

- **Over-representation** of a list of significant genes (`padj < alpha`): set the
  **universe** to the genes that were tested, i.e. those with non-`NA` `padj`, not the
  whole genome (`universe=` in `clusterProfiler::enrichGO()`/`enricher()`). Genes that
  are not expressed cannot be significant, so the whole genome as a background
  gives inflated enrichment. For RNA-seq, longer genes are more likely to be detected
  as significant, which `goseq` corrects for.
- Gene IDs must match those of the gene sets (Ensembl, Entrez, or symbols): map with
  `addIds()` (tximeta) or an organism annotation package (e.g. *org.Hs.eg.db* via *AnnotationDbi*) before testing, and drop
  duplicated IDs. Gene sets can be obtained with `msigdbr` or from Bioconductor
  annotation packages.
- Report the database and version, the ranking statistic or the universe, and
  the multiple testing correction.

### Genomic enrichment of significant genes

To ask if significant genes lie near other genomic features more than expected
(e.g. promoters near chromatin accessibility peaks), get gene ranges with
`rowRanges(dds)` (from tximeta), compute overlaps with
[plyranges](https://bioconductor.org/packages/plyranges), and generate a null with
[nullranges](https://bioconductor.org/packages/nullranges): `bootRanges()`
block-bootstraps the features to preserve their clustering (a test that assumes
independent positions is anti-conservative), and `matchRanges()` matches
non-significant genes to the significant ones on covariates such as `baseMean` or
gene length, when expression level or gene size could explain the overlap.

## Technical artifacts: confounding and count outliers

Full details are in `vignette("technical-artifacts", package="DESeq2")`. All
functions below are in DESeq2.

Headline: outliers indicate a problem with the model as specified. If
`DESeq()` warns about many outliers, do not proceed to interpret or report
results. Run the diagnostics below and find the cause first.

### Unmeasured confounding

Look for structure in the data that the design does not explain.

- `vsd <- vst(dds, blind=FALSE)`, then `plotPCA(vsd, intgroup="condition")`:
  large spread within a condition along a leading PC is a warning sign.
- Subtract the per-condition mean of `assay(vsd)` and run PCA on what is left.
  If samples within a condition were exchangeable, no PC should stand out.
- The p-value histogram alone is not diagnostic: many problems give the same shape.
- To estimate the variation: `RUVSeq::RUVg(counts(dds), cIdx=controls, k=1)`, with
  controls from spike-ins, known non-changing genes, or empirical controls
  (e.g. the 80% of genes with the largest p-values in a first pass).
  Add the factors `W_1`... to the design, with the condition of interest **last**.
- Check that the estimated factor is associated with a leading PC and with the
  condition (that is why it matters), and that results for the condition are
  not driven by the choice of the number of factors. Estimated factors can
  absorb real signal.

### Count outliers

**Note:** DESeq2 versions up to 1.54 replaced outlier counts and refit the
model (`minReplicatesForReplace`, `replaceCounts`). This was removed in version
1.55 and higher: `DESeq()` now only warns about outliers, and the options below
are how to diagnose and handle them. For analyses run with an older version,
results for rows with replaced counts can differ from a current run.

Workflow:

1. `dds <- DESeq(dds)`. It warns if more than `warnOutliersFraction`
   (default 0.01) of the non-zero rows have an outlier by Cook's distance. There
   is no message or warning below that fraction.
2. `out <- detectOutliers(dds)`: prints the number of rows with outliers and the
   samples with the most. `topOutlierSamples(out, n=10)` returns the table
   (all samples if `n` is omitted).
3. `dds <- addRobustResiduals(dds)`: adds the assays `log2Counts`,
   `log2FittedMestimator` and `robustPearson`. It is a Huber M-estimator
   regression on log2 counts with the design matrix, so an outlier does not
   pull the fit towards itself. Unlike Cook's distance it detects counts that are
   too small (drop-outs), and it works with continuous covariates.
   Run `detectOutliers(dds)` again to get the robust per-sample counts
   (rows with |robust residual| > 3, split into large counts and drop-outs).
   About 1% of rows exceed 3 by chance, so this is a baseline for every sample.
4. Plots:
   - `plotOutlierECDF(dds)` and `plotOutlierECDF(dds, type="robust")`: one
     ECDF per sample, zoomed on the upper tail. A sample with more outliers is
     shifted to the right. Samples that stand out are labeled automatically
     (see `?plotOutlierECDF`; `returnData=TRUE` gives the table).
   - `pcaRobustResiduals(dds)` returns the first PCs of the robust residuals
     (samples by PCs, with `attr(, "percentVar")`). Use `pairs()` and color the
     samples labeled in the ECDF plot.
   - `plotOutlierGene(dds, gene)`: normalized counts of one gene with a robust
     center and a +/- `k` (default 3) robust SD band, outliers labeled by sample.
     With a numeric covariate in the design use `facetBy="batch"` (and
     `nbins`): the fit uses the whole design, the panels are quantile bins of the
     variable for display only, and the lines and bands per group are
     approximate (means over samples in the bin).

Notes:

- Cook's distance outliers only set p-values to `NA` in `results()` for samples
  with leverage of at most 1/3 in the design, i.e. whose fitted value does not
  depend too heavily on the sample itself (`results(dds, cooksCutoff=FALSE)` turns
  this off). For a design with groups only, these are samples in a group of 3 or
  more replicates. `detectOutliers(dds)$samplesEligible` shows which samples qualify.
- The dispersion used for Cook's distance is estimated around a robust (Huber)
  fit of the log counts, leaving out counts far from that fit (relative to the
  spread expected for genes with similar mean expression, from the fitted
  dispersion trend), and shrunk toward the fitted dispersion trend, so that it is
  not inflated by the outliers themselves. It is in `mcols(dds)$dispCooks`.
- With 3 to 5 replicates per group few counts are flagged: with so few samples a
  single extreme count is hard to tell apart from a gene with high dispersion.
  Use the robust residuals and plots to look at such data.
- Cook's distance is large only for counts that are too large.
- Many outlier rows concentrated in a few samples suggest sample quality problems.
  Many outliers spread over all samples suggest the model does not fit the data.
- In real data, outliers can be shared by related samples, and some genes are
  bimodal across samples, which is not an isolated outlier.

### Designs with continuous covariates

**Center and scale continuous covariates** if their mean is far from 0 or their
standard deviation far from 1 (e.g. age, RIN, a date or run number, library
size): `dds$age <- as.numeric(scale(dds$age))`. A covariate with a large mean
and small spread is nearly collinear with the intercept, which can cause
numerical problems when fitting. Scaling does not change the test of the
covariate's coefficient; the coefficient is then per standard deviation.

A numeric variable in the design (e.g. a recorded batch variable) means every
sample has a different design row. Samples are still eligible for Cook's distance
flagging if their leverage is at most 1/3, which holds for most samples when there
are many samples relative to the number of coefficients (e.g. 50 vs 50 with one
covariate). Then flagging and the warning work as for groups.

When no sample has leverage of at most 1/3 (few samples relative to coefficients,
or one sample for each combination of two factors, e.g. donor and condition):

- `results()` does **not** set p-values to `NA` for outliers, `detectOutliers()`
  reports `nOutlierRows` as zero, and `DESeq()` gives no warning or message.
  `nLargeCooksRows` counts the rows with a large Cook's distance in any sample,
  and the printed `detectOutliers()` summary says to run `addRobustResiduals()`.
- Run `addRobustResiduals(dds)`: the robust fit uses the full design matrix, so it
  works with any design, then `detectOutliers(dds)`, `plotOutlierECDF(dds, type="robust")`
  and `pcaRobustResiduals(dds)` as above.
- For single genes, `plotOutlierGene()` by group does not apply, as the expected
  count changes from sample to sample. Use `plotOutlierGene(dds, gene, facetBy="batch")`.
  Flags use each sample's own fit, so a flagged sample can sit close to the drawn band.
- Leaving the covariate out of the design makes samples at its extremes look like
  they have many outliers, so include it when it is measured.

### What to do about outliers

If few genes are affected, the default `results()` behavior is enough. If outliers are
widespread:

1. **Add a covariate to the design** (a measured variable or estimated factors) if it
   explains the large counts: a count that is large without the covariate can be
   unremarkable with it, which reduces its influence on the condition effect and can
   reduce false positives. It does not remove isolated outliers.
2. **Use a different model**: limma-voom (`robust=TRUE` in `eBayes`), or dream for
   repeated measures, which are less affected by single large counts.
3. **Down-weight** outlier counts or samples (observation weights in an assay named
   `"weights"`, see `?nbinomWaldTest`; edgeR `estimateGLMRobustDisp`; limma
   `voomWithQualityWeights`).
4. **Remove samples only for documented, independent quality failures** (RNA integrity,
   mapping rate, library complexity, contamination), decided before looking at which
   genes change, and report it. Many outlier counts is a reason to look at a sample,
   not by itself a reason to remove it. Do not remove samples because of outliers in
   genes of interest.

## Export

For saving and sharing Bioconductor objects such as a `DESeqDataSet`, see the
[savingBiocObjects](https://www.bioconductor.org/packages/release/workflows/html/savingBiocObjects.html)
workflow, which describes up-to-date methods
([source](https://github.com/mikelove/savingBiocObjects/blob/devel/vignettes/savingBiocObjects.qmd)).
The sections below are brief notes specific to DESeq2 results.

### Results table

`write.csv(as.data.frame(res[order(res$padj),]), file="results.csv")`.
Add the results to the object with `mcols(dds) <- cbind(mcols(dds), res)` or
store them as columns of `rowData` before exporting, so they travel with it.

### Reporting checklist

Record in the methods or a sidecar file:

- DESeq2 version (`packageVersion("DESeq2")`) and R/Bioconductor versions.
- The reference annotation (from tximeta provenance) and quantifier version.
- The design formula, the reference level of each factor, and the test (Wald or
  LRT with `reduced`).
- Filtering applied before the fit, `alpha`, and whether independent filtering was
  on; the `lfcThreshold` if one was used.
- Which fold changes are reported (shrunken: type and coefficient, or not).
- Any samples removed, with the independent quality-control reason, and how
  count outliers were handled.

### To AnnData (Python, scanpy and scverse)

A `DESeqDataSet` is a `SummarizedExperiment`. AnnData stores samples as rows
(`obs`) and genes as columns (`var`), so conversion transposes the matrix:
`colData` becomes `obs`, `rowData` becomes `var`, assays become `X` and `layers`.

```r
library(zellkonverter)
sce <- as(as(dds, "RangedSummarizedExperiment"), "SingleCellExperiment")
assay(sce, "vst") <- assay(vsd)
writeH5AD(sce, "dds.h5ad", X_name="counts")
```

- Genomic coordinates in `rowRanges` and the tximeta provenance in `metadata()`
  are not carried into the `.h5ad`. Write them next to it, as below.
- Fitted model state (dispersion function, model matrix) does not transfer.
  Export results as `rowData` columns.

### Genomic ranges and provenance (sidecar files)

Coordinates and annotation provenance are not carried into the `.h5ad`. Write
`rowRanges(dds)` as a BED file with `plyranges::write_bed()` (it handles 0-based
coordinates; `read_bed()` reads it back), and `metadata(dds)$txomeInfo` from
tximeta to a CSV with the same base name. Keep the genome build in that CSV, as
a BED file has no field for it.

## PyDESeq2

[PyDESeq2](https://github.com/scverse/pydeseq2) is a Python implementation of
the DESeq2 method in scverse: median-of-ratios size factors, gene-wise
dispersions shrunk towards a trend, Wald tests, Cook's distance, independent
filtering, and LFC shrinkage. Results are nearly identical to DESeq2 on the same
data, so the guidance above on input, design, contrasts and interpretation applies.

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
dds = DeseqDataSet(counts=counts_df, metadata=metadata, design="~condition")
dds.deseq2()
ds = DeseqStats(dds, contrast=["condition", "treated", "control"])
ds.summary()
```

- `counts_df` is samples by genes (AnnData orientation), the transpose of DESeq2.
- An `.h5ad` written as above can be read with `anndata.read_h5ad()` and its
  counts and `obs` used as input.
- Small differences from DESeq2 come from numerical details and defaults. Check
  the PyDESeq2 documentation for features that are only in one of the two.
- Outlier replacement: DESeq2 no longer replaces outlier counts and refits, and
  PyDESeq2 is following. In PyDESeq2 0.7.0, `DeseqDataSet(..., refit_cooks=True)`
  is the default and replaces outliers; set `refit_cooks=False` to match DESeq2.
  Check the version in use if results are compared with DESeq2.
- The outlier diagnostics under "Technical artifacts" (`detectOutliers()`,
  `addRobustResiduals()`, and the plots) are DESeq2 only.
