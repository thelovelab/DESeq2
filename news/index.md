# Changelog

## DESeq2 1.55.19

- The Huber regression used for the Cook’s distance dispersion
  (mcols(dds)\$dispCooks) and for robust residuals now runs its
  iterations in C++ for designs other than groups only, e.g. paired
  designs or numeric covariates. Results are unchanged; this step is
  about twice as fast with 8 to 14 donors in a paired design.

## DESeq2 1.55.18

- Gene-wise dispersion estimation: the grid search refit from 1.55.11
  only reached genes starting at minDisp whose line search reported a
  single iteration. Rejected steps also count as iterations, so about
  half of these genes were still left at dispGeneEst = 1e-8. All genes
  starting at minDisp are now refit with the grid search.
- Parametric dispersion trend: the Gamma GLM (identity link) inside the
  fit is now fit by minimizing the deviance directly (L-BFGS-B followed
  by Newton steps), instead of with glm(). Fisher scoring in glm() could
  oscillate without converging, e.g. with a small asymptotic dispersion
  and many high-count genes, and the fit then fell back to
  fitType=“local”. The fit converges when the Newton step is small
  relative to the coefficients, which also holds with few genes and an
  ill-conditioned Hessian. Where glm() converged, the coefficients agree
  to about 1e-4 (relative).

## DESeq2 1.55.17

- Cook’s distance: the dispersion trend used for mcols(dds)\$dispCooks
  is evaluated at a robust mean of the gene instead of baseMean.
- Cook’s distance: counts far from the robust fit are also compared with
  a fit to the other samples, so that very large counts are flagged in
  genes with high dispersion and few replicates.

## DESeq2 1.55.15

- Vignette and skill file: new section on complex correlation structure
  (many donors, nested or repeated measures), recommending limma-voom
  with duplicateCorrelation or dream for random effects. The skill file
  is now mentioned in the README and at the top of the vignette.

## DESeq2 1.55.12

- Cook’s distance uses a new dispersion estimate. The trimmed method of
  moments estimate was biased low for genes with high dispersion and low
  counts, which flagged many rows of data without outliers (e.g. 30 to
  90 per 10,000 genes in simulations with 4 to 6 replicates per group).
  Now the dispersion is estimated around a robust (Huber) fit of the log
  counts, leaving out counts far from that fit relative to the spread
  expected from the fitted dispersion trend, and shrunk toward the trend
  (empirical Bayes, with the prior variance of the MAP dispersion
  estimates). The lower bound of 0.04 is kept. The dispersion is stored
  in mcols(dds)\$dispCooks. In simulations without outliers, fewer than
  5 rows per 10,000 are flagged. With 3 to 5 replicates per group, fewer
  outlier counts are flagged than before.
- Samples are eligible for outlier flagging if their leverage in the
  design (diagonal of the hat matrix of the model matrix) is at most
  1/3. For designs with groups only, this is the same as before (groups
  of 3 or more replicates). Designs with numeric covariates and many
  samples relative to the number of coefficients now have outliers
  flagged, and the warning.

## DESeq2 1.55.11

- Gene-wise dispersion estimation: genes whose rough/moments starting
  value was \<= 0 started the line search at minDisp, where the gradient
  on the log scale is ~0, and were left at dispGeneEst = 1e-8 even when
  the Cox-Reid adjusted likelihood has its maximum above it. These genes
  are now refit with the grid search. This mostly affects low dispersion
  data with few samples, where the stuck genes were left out of the
  trend fit, biasing the trend upward. Thanks to Jaret Arnold
  ([@musharna](https://github.com/musharna)) for the report.

## DESeq2 1.55.9

- DESeq() has a new argument ‘warnOutliersFraction’ (default 0.01):
  DESeq() warns when more than this fraction of non-zero rows have an
  outlier count. Set to 1 to turn off the warning.

## DESeq2 1.55.6

- the wrapper function DESeq() no longer replaces outlier counts, and
  outlier replacement is removed, in lieu of new diagnostic functions, a
  vignette, and a skills file, providing guidance on both unmeasured
  batch effects and what to do when data have an abundance of count
  outliers. DESeq() continues to warn when many rows have large Cook’s
  distance, using warnOutliers.
- `vignettes/technical-artifacts.Rmd`: diagnostics for confounding and
  outliers
- `inst/skills/technical-artifacts/SKILL.md`: condensed vignette as an
  AI assistant skill
- [`addRobustResiduals()`](https://thelovelab.github.io/DESeq2/reference/addRobustResiduals.md):
  robust residuals, including drop-outs and covariates
- [`pcaRobustResiduals()`](https://thelovelab.github.io/DESeq2/reference/pcaRobustResiduals.md):
  PCA of the robust residuals
- [`topOutlierSamples()`](https://thelovelab.github.io/DESeq2/reference/topOutlierSamples.md):
  per-sample outlier count table
- [`plotOutlierECDF()`](https://thelovelab.github.io/DESeq2/reference/plotOutlierECDF.md):
  per-sample ECDFs with automatic labels

## DESeq2 1.55.5

- Adding GitHub Actions and pkgdown
- Updated vignette section on single cell recommendations thanks to
  Matthew Galbraith.

## DESeq2 1.55.2

- lfcShrink() with type=“apeglm” or “normal” warns if any row with padj
  \< alpha had counts replaced by DESeq() and has a shrunken LFC of
  opposite sign to the MLE, since the retained p-value then comes from a
  fit on different counts. The warning suggests useReplaced=TRUE,
  minReplicatesForReplace=Inf, or svalue=TRUE (apeglm).

## DESeq2 1.55.1

- lfcShrink() gains ‘useReplaced’ (default FALSE). When TRUE,
  type=“apeglm” and type=“normal” fit on the outlier-replaced counts,
  assays(dds)\[\[“replaceCounts”\]\], so the shrunken LFCs are
  consistent with the parameter estimates and p-values. With the
  default, a message is printed if DESeq() replaced any counts
  (suppressed with quiet=TRUE). Default output is unchanged. Thanks to
  Jaret Arnold ([@musharna](https://github.com/musharna)) and
  [@bennybuoy](https://github.com/bennybuoy) on GitHub for reporting
  this (GitHub issue
  [\#136](https://github.com/thelovelab/DESeq2/issues/136)).
- New vignette paragraph on outlier replacement and lfcShrink.

## DESeq2 1.54.0

- Fix scale of the fallback starting values for optim in
  fitNbinomGLMsOptim(), see 1.53.3 below (GitHub issue
  [\#134](https://github.com/thelovelab/DESeq2/issues/134)).
- Documentation in ?lfcShrink that type=“apeglm” and type=“normal” fit
  on the original counts, not the outlier-replaced counts, with
  instructions for using the replaced counts if desired.
- New vignette FAQ on random effects: DESeq2 fits fixed effects only;
  pointers to limma-voom with duplicateCorrelation and
  variancePartition’s dream for mixed models.
- Added CONTRIBUTING.md.

## DESeq2 1.53.3

- Fix scale of the fallback starting values for optim in
  fitNbinomGLMsOptim() (R/fitNbinomGLMs.R, line 356): the initial
  beta_mat is on the natural log scale and is now converted to log2 to
  match the optim objective. Only affects rows where IRLS gave NA or
  \|beta\| \>= 30, with minimal impact on estimates. Thanks to Hien
  Nguyen Minh
  1.  for reporting, addresses GitHub issue
      [\#134](https://github.com/thelovelab/DESeq2/issues/134).

## DESeq2 1.51.3

- Numerous partial matching fixes from Hugo Gruson.

## DESeq2 1.50.0

- New method UPSHOT for lfcThreshold/altHypothesis.
- Fixes for lesser-used functionality, e.g. useT, weights with numeric
  contrast and the SE computation, summary printing.

## DESeq2 1.49.6

- Fixes for combined use of useT and greaterAbs in results(), thanks to
  a PR from Raphael ([@rrross](https://github.com/rrross))

## DESeq2 1.49.4

- The wrong weights matrix was being used when recomputing the SE within
  results() for the numeric-style contrast. Fixed.
- glmGamPoi and parallel error instead of warning.

## DESeq2 1.49.1

- Resolving an issue where lfcThreshold was changed to 0 in the
  summary() print-out after lfcShrink() even if s-values were not
  computed.

## DESeq2 1.47.4

- Adding `pasilla` extdata to DESeq2 package for build stability.

## DESeq2 1.45.1

- Dropping the requirement for DESeqDataSet to contain integers. This
  allows fitType=“glmGamPoi” to be used. If non-integer counts are
  present and other fitType values are provided, the various functions
  will give an error, e.g. DESeq, estimateDispersions, nbinomWald, and
  nbinomLRT. To avoid integer conversion, use DESeqDataSet() with
  skipIntegerMode=TRUE. For more detail see:
  <https://github.com/thelovelab/DESeq2/issues/66>

## DESeq2 1.44.0

- New method for ‘greaterAbs’ in results() which has more power than the
  original 2014-2023 method. The old method is available as
  ‘greaterAbs2014’. Suggested by Nikos Ignatiadis

- Fix from I-Hsuan Lin for the glmGamPoi dispersion estimation where the
  wrong indexing of the fitted mean matrix was used, which caused a
  slowdown.

- Fix from Rasmus Henningsson where the Cook’s distances for the LRT
  were computed using a rough estimate of the mean, rather than the one
  from the GLM estimates of the full model. Now Cook’s distances for
  Wald and LRT should be consistent.

## DESeq2 1.42.0

- collapseReplicates() now noisier (warning) about other assays.
- plotPCA() prints out the `ngenes` setting.
- Added pcsToUse for plotPCA (idea from Vince Carey)
- Added test that SE exist for lfcShrink (in case of glmGamPoi fitType).

## DESeq2 1.41.13

- collapseReplicates() now noisier (warning) about other assays.
- plotPCA() prints out the `ngenes` setting.

## DESeq2 1.41.8

- Use of MatrixGenerics

## DESeq2 1.41.4

- Fixed dispersionFunction argument issue.

## DESeq2 1.41.2

- Added pcsToUse for plotPCA (idea from Vince Carey)

## DESeq2 1.41.1

- Added test that SE exist for lfcShrink (in case of glmGamPoi fitType).

## DESeq2 1.39.8

- Changed `lower=0` to `lower=1e-6` in unmix(), as the lower bound of 0
  was producing sqrt(negative) errors on Linux ARM64.

  <https://support.bioconductor.org/p/9150056/>

## DESeq2 1.39.7

- Fix bug in independent filtering: with very little variation in the
  curve of number of rejections over threshold, and when the maximum was
  only reached near the end, the default filtering wouldn’t attain
  sufficient filtering. This has been addressed by also checking for a
  threshold at which 90%, or 80% of the fitted number of rejections is
  found.

  Note: IHW is the preferred method for filtering, and can easily by
  used by calling `filterFun=ihw`.

## DESeq2 1.39.6

- Fix bug on estimateDispersionsGeneEst when niter is larger than 1
  ([\#64](https://github.com/thelovelab/DESeq2/issues/64) on GitHub).

## DESeq2 1.39.5

- PR from Hendrik Weisser for lfcShrink when the results table has
  additional columns than those produced by results().

## DESeq2 1.39.4

- Removing geneplotter dependency.

## DESeq2 1.39.1

- Removing genefilter as dependency, switching to matrixStats. This
  should resolve gfortran issues.

## DESeq2 1.31.16

- Turning off outlier replacement with glmGamPoi fitting.

## DESeq2 1.31.15

- Added ‘saveCols’ in results() and lfcShrink() to pass metadata columns
  to output.

## DESeq2 1.31.13

- Allow additional arguments to be passed to data-accessing functions in
  integrateWithSingleCell().

## DESeq2 1.31.2

- Fixed interface with glmGamPoi so that normalizationFactors can be
  used. Thanks to Michael Schubert for spotting this and to Constantin
  Ahlmann-Eltze for pointing out the fix.

## DESeq2 1.30.0

- Major overhaul of dispersion estimation and GLM estimation functions
  from Constantin Ahlmann-Eltze, which will allow use of the glmGamPoi
  package from within DESeq2, in particular relevan for single-cell
  datasets. DESeq() can be directed to use glmGamPoi for dispersion and
  GLM fitting by specifying fitType=“glmGamPoi”. The glmGamPoi
  estimation is much faster than original DESeq2 estimation for
  single-cell datasets, e.g. for 30,000 cells, calling glmGamPoi was 13x
  faster than original DESeq2. In addition, the dispersion estimation is
  more accurate for genes with many small counts, as found in
  single-cell datasets. See glmGamPoi manuscript for details on methods,
  doi: 10.1101/2020.08.13.249623.
- Added integrateWithSingleCell(), written by Kwame Forbes, which
  directs user to a menu of single-cell datasets available on
  Bioconductor and downloads/loads the one chosen by the user for
  further analysis visualization. (Interactive only)

## DESeq2 1.28.0

- For lfcShrink(), changed order of `type` options: “normal” will no
  longer be first, as it under-performed “apeglm” and “ashr” in Zhu et
  al (2018). The new order is type=c(“apeglm”, “ashr”, “normal”).
- Added arguments to estimateDispersions: useCR (logical), and
  weightThreshold (numeric, default of 1e-2). The firs argument
  optionally avoid the calculation of Cox-Reid adjustment term. The
  second argument sets the threshold for subsetting the design matrix
  and GLM weights when calculating the adjustment term. In addition,
  baseMean uses weights when calculating the mean of normalized counts,
  if weights matrix is provided.

## DESeq2 1.27.12

- For lfcShrink(), changed order of `type` options: “normal” will no
  longer be first, as it under-performed “apeglm” and “ashr” in Zhu et
  al (2018). The new order is type=c(“apeglm”, “ashr”, “normal”).

## DESeq2 1.27.9

- Added arguments to estimateDispersions: useCR (logical), and
  weightThreshold (numeric, default of 1e-2). The firs argument
  optionally avoid the calculation of Cox-Reid adjustment term. The
  second argument sets the threshold for subsetting the design matrix
  and GLM weights when calculating the adjustment term. In addition,
  baseMean uses weights when calculating the mean of normalized counts,
  if weights matrix is provided.

## DESeq2 1.26.0

- Incorporation of fast code from Constantin Ahlmann-Eltze which speeds
  up DESeq2 for large sample sizes (n \> 100) by at least an order of
  magnitude. In fact the speed is now linear with number of samples
  whereas previously DESeq2 would scale quadratically. The critical
  merge commits were: c96c1c0ad43280c82403d3e6bc3501332a62e7b8
  (2019-07-16) 0a47a0c750aa5c31df759a171c737d6ed782d6c2 (2019-07-30)
- Fixed a bug where rbind() in parallel=TRUE would proliferate metadata
  items.
- Updated vignette to discuss tximeta (workflow also updated to show use
  of tximeta instead of read counting).

## DESeq2 1.22.0

- No replicate designs no longer supported (previous version began
  deprecation with a warning).
- unmix() now optionally will return the correlation (in the variance
  stabilized space) of the fitted data to the original data, and the
  matrix of fitted data (format=“list”). Argumen ‘loss’ was changed to
  ‘power’. Will give warning if the columns of ‘pure’ have high
  correlation (in the variance stabilized space).

## DESeq2 1.21.21

- Improved code for ‘linearModelMu’ (an internal fitting function used
  in dispersion estimation for some models) contributed by Wolfgang
  Huber speeds up an internal step by 2 orders of magnitude.

## DESeq2 1.21.15

- Rows of the weights matrix which would produce a degenerate design
  matrix, instead of giving an error, will produce a warning, and these
  rows will be treated as if they contained all zeros (mcols(dds)allZero
  and mcols(dds)weightsFail will be set to TRUE).

## DESeq2 1.21.14

- The nbinom{WaldTest,LRT} functions will not stop if the design
  produces a model matrix that is not full rank and betaPrior=FALSE
  (default). This was assumed by the DESeq2 code, because errors are
  produced at objec construction and at dispersion estimation, but it
  was possible to call nbinomLRT() from DEXSeq after dispersion
  estimation and end up with a full model matrix that was not full rank.
  Instead testForDEU() should be called from DEXSeq.

## DESeq2 1.21.13

- Adding back a feature from version 1.15, where contrasts of two groups
  where both had all zero counts would have the LFC zero-ed out, rather
  than output a small bu non-zero value. It’s preferable for the Wald
  test tha the LFC be set to zero for such contrasts.

## DESeq2 1.21.9

- DESeq() now only says one time ‘using supplied model matrix’,
  previously this was repeated three times from sub-functions.
  Sub-functions therefore no longer print this message.
- Fixed bug when lfcShrink run directly after LRT with supplied model
  matrices.
- Added heuristic to prevent Cook’s outlier based filtering when the max
  Cook’s sample has lower counts than 3 other samples. Restricted to two
  group comparison datasets.

## DESeq2 1.20.0

- Added ‘lfcThreshold’ argument to lfcShrink() for use with
  type=“normal” and type=“apeglm”. For the latter, lfcShrink() will
  compute FSOS s-values, for bounding when the LFC will be “false sign
  or small”, where small is defined by lfcThreshold.
- Switching to a ~10x faster apeglm implementation for use in the
  lfcShrink() function.
- Beginning the deprecation of exploratory analysis of designs without
  replicates. Analysis of designs withou replicates will be removed in
  the Oct 2018 release: DESeq2 v1.22.0, after which DESeq2 will give an
  error.
- Elevate ‘minmu’ to DESeq() as this proves useful for single cell
  applications and certain zero-inflated data.
- Elevate ‘useT’ to DESeq(), which will use (n - p) for the degrees of
  freedom of the t distribution, and if weights are provided, it will
  use the sum of weights as ‘n’.

## DESeq2 1.18.0

- lfcShrink() offers alternative estimators type=“apeglm” and
  type=“ashr”, making use of shrinkage estimators in the ‘apeglm’ and
  ‘ashr’ packages, respectively. See ?lfcShrink for more details and
  appropriate references. The integration of these alternative shrinkage
  estimators is still in development. Additionally, the DESeqResults
  object gains priorInfo(res), which passes along details of the fitted
  prior on LFC.
- Factor levels using characters other than letters, numbers, ’\_’ and
  ‘.’ will print a message (not a warning or error) that it is
  recommended to restrict to these “safe characters”. This follows a
  suggestion from the Bioconductor support site to avoid user errors.

## DESeq2 1.16.0

- DESeq() and nbinomWaldTest() the default setting will be
  betaPrior=FALSE, and the recommended pipeline will be to use
  lfcShrink() for producing shrunken LFC.
- Added a new function unmix(), for unmixing samples according to linear
  combination of pure components, e.g. “tissue deconvolution”.
- Added a new size factor estimator, “poscounts”, which evolved out of
  use cases in Paul McMurdie’s phyloseq package.
- Ability to specify observation-specific weights, using
  assays(dds)\[\[“weights”\]\]. These weights are picked up by
  dispersion and NB GLM fitting functions.

## DESeq2 1.15.40

- Adding a new function unmix(), for unmixing samples according to pure
  components, e.g. “tissue deconvolution”. The pure components are added
  on the gene expression scale (either normalized counts or TPMs), and
  the loss is calculated in a variance stabilized space.

## DESeq2 1.15.39

- Added a new size factor estimator, “poscounts”, which evolved out of
  use cases in Paul McMurdie’s phyloseq package.

## DESeq2 1.15.36

- Ability to specify observation-specific weights, using
  assays(dds)\[\[“weights”\]\]. These weights are picked up by
  dispersion and NB GLM fitting functions.

## DESeq2 1.15.28

- Remove some code that would “zero out” LFCs when both groups involved
  in a contrast had zero counts. This lead to inconsistency when
  similarly contrasts were performed by refactoring.

## DESeq2 1.15.12

- DESeq() and nbinomWaldTest() the default setting will be
  betaPrior=FALSE, and the recommended pipeline will be to use
  lfcShrink() for producing shrunken log2 fold changes for visualization
  and ranking. Explanation for the change is presented in the vignette
  section: “Methods changes since the 2014 DESeq2 paper”

## DESeq2 1.15.9

- Adding prototype function lfcShrink().

- Vignette conversion to Rmarkdown / HTML.

## DESeq2 1.15.3

- Removing betaPrior option for nbinomLRT, in an effor to clean up and
  reduce old un-used functionality.

## DESeq2 1.13.8

- Use a linear model to estimate the expected counts for dispersion
  estimation in estDispGeneEst() if the number of groups in the model
  matrix is equal to the number of columns of the model matrix. Should
  provide a speed-up for dispersion estimation for model matrices with
  many samples.

## DESeq2 1.13.3

- Fixed bug: fpm() and fpkm() for tximport.
- Fixed bug: normalization factors and VST.
- Added an error if tximport lengths have 0.
- Added an error if user matrices are not full rank.
- More helpful error for constant factor in design.

## DESeq2 1.12.0

- Added DESeqDataSetFromTximport() to impor counts using tximport.
- Added vst() a fast wrapper for the VST.
- Added support for IHW p-value adjustment.

## DESeq2 1.11.42

- Update summary() to be IHW-results-aware.

- Small change to fitted mu values to improve fit stability when counts
  are very low. Inference for high count genes is not affected.

- Galaxy script inst/script/deseq2.R moves to Galaxy repo.

## DESeq2 1.11.33

- Changed ‘filterFun’ API to accommodate IHW: independent hypothesis
  weighting in results(), see vignette for example code. Thanks to
  Nikolaos Ignatiadis, maintainer of IHW package.

## DESeq2 1.11.18

- Added a function vst(), which is a fast wrapper for
  varianceStabilizingTransformation(). The speed-up is accomplished by
  subsetting to a smaller number of genes for the estimation of the
  dispersion trend.

## DESeq2 1.11.5

- Adding in functionality to import estimated counts and average
  transcript length offsets from tximport, using
  DESeqDataSetFromTximport().

## DESeq2 1.10.0

- Added MLE argument to plotMA().

- Added normTransform() for simple log2(K/s + 1) transformation, where K
  is a count and s is a size factor.

- When the design contains an interaction, DESeq() will use
  betaPrior=FALSE. This makes coefficients easier to interpret.

- Independent filtering will be less greedy, using as a threshold the
  lowest quantile of the filter such that the number of rejections is
  within 1 SD from the maximum. See ?results.

- summary() and plotMA() will use ‘alpha’ from results().

## DESeq2 1.9.42

- New function ‘normTranform’, for making DESeqTransform objects from
  normalized counts plus a pseudocount (default 1) then applying a
  transformation (default log2).

- Added MLE argument to plotMA(), if results() was run with addMLE=TRUE,
  this allows for comparison of shrunken and unshrunken estimates of
  fold change.

- summary() and plotMA() use the ‘alpha’ which was specified in
  results() rather than defaulting to 0.1.

- Removed rlog’s fast option, and instead recommending VST for very
  large matrices of counts (100s of samples).

## DESeq2 1.9.17

- Independent filtering: results() no longer uses the maximum of the
  number of rejections as calculated by the filter_p() function from the
  genefilter package. Small numbers of rejections at a high quantile of
  the filter threshold could result in a high filter threshold. Instead,
  now the results() function will use the lowest quantile of the filter
  for which the number of rejections is close to the peak of a lowess
  curve fi through the number of rejections over the filter quantiles.
  ‘Close to’ is defined as within 1 residual standard deviations.

## DESeq2 1.9.16

- When the design formula contains interaction terms, the DESeq()
  function will by default not use a beta prior (betaPrior=FALSE). The
  previous implementation of a log fold change prior for interaction
  terms returned accurate inference, but was confusing for users to
  interpret. New instructions on building results tables for designs
  with interactions will be included in the software vignette.

## DESeq2 1.8.0

- Added support for user-supplied model matrices to DESeq(),
  estimateDispersions() and nbinomWaldTest(). This helps when the model
  matrix needs to be edited by the user.

## DESeq2 1.7.45

- Added a test in rlog for sparse data, mostly zero and some very large
  counts, which will give a warning and suggestion for alternate
  transformations.

- Added plotSparsity() which will help diagnose issues for using rlog:
  data which do not resemble negative binomial due to many genes with
  mostly zeros and a few very large counts.

## DESeq2 1.7.43

- Added ‘replaced’ argument to counts() and plotCounts() such that the
  assay in “replaceCounts” will be used if it exists. Raised a minimum
  dispersion value used in Cook’s calculation, so that other counts in a
  group with an outlier won’t get extreme Cook’s distances themselves.

## DESeq2 1.7.32

- Added logic to results() which will zero out the LFC, Wald statistic
  and set p-value to 1, for ‘contrast’ argumen results tables where the
  contrasted groups all have zero count. Non-zero LFCs were otherwise
  occuring due to large differences in the size factors.

## DESeq2 1.7.11

- Added support for user-supplied model matrices to DESeq(),
  estimateDispersions() and nbinomWaldTest().

## DESeq2 1.7.9

- Added Genome Biology citation for the DESeq2 methods.

- Introduced type=“iterate” for estimateSizeFactors, an alternative
  estimator for the size factors, which can be used even when all genes
  have a sample with a count of zero. See man page for details.

## DESeq2 1.7.3

- Fixed two minor bugs: DESeq() with parallel=TRUE was dropping rows
  with all zero counts, instead of propogating NAs. nbinomLRT() with
  matrices provided to ‘full’ and ‘reduced’ and a design of ~ 1, the
  matrices were being ignored.

## DESeq2 1.6.0

- DESeq() and results() gets a ‘parallel’ argument.

- results() gets an ‘addMLE’ argument.

- results() gets a ‘test’ argument, for constructing Wald tests after
  DESeq() was run using the likelihood ratio test.

- results() argument ‘format’ for GRanges or GRangesList results.

- new plotCounts() function.

- Less outlier calling from Cook’s distance for analyses with many
  samples and many conditions.

- More robust beta prior variance and log fold change shrinkage.

## DESeq2 1.5.70

- Added ‘parallel’ also for results(), which can be slow if run with
  100s of samples.

## DESeq2 1.5.54

- Added ‘parallel’ argument to DESeq() which splits up the analysis over
  genes for those steps which are easily done in parallel, leveraging
  BiocParallel’s bplapply.

## DESeq2 1.5.50

- A matrix can be provided to rlog or to the VST and will return a
  matrix. Also ‘fitType’ argument is included, in case dispersions are
  not estimated which is passed on to estimateDispersions.

## DESeq2 1.5.49

- The fast=TRUE implementation of rlog is even faster, subsetting genes
  along the range of base mean to estimate the dispersion trend and for
  fitting the optimal amount of shrinkage.

## DESeq2 1.5.40

- Further improved code behind the robust estimation of variance for
  Cook’s cutoff, resulting in less outlier calls due to an individual
  condition with few samples and high variance.

## DESeq2 1.5.28

- New results() argument ‘addMLE’ adds the unshrunken fold changes for
  simple contrasts or interaction terms to the results tables.

## DESeq2 1.5.27

- Applied the beta prior variance calculation from v1.5.22 to the
  regularized logarithm.

- Added MLE coefficients as MLE_condition_B_vs_A columns to mcols(dds).

- Fixed the statistic which is returned when lfcThreshold is used.
  Previously, only the p-value and adjusted p-value was changed.

- plotPCA() with argument ‘returnData’ will return a data.frame which
  can be used for custom plotting.

## DESeq2 1.5.25

- Improved the robust variance estimate used for calculating Cook’s
  distances. The previous estimate could lead to outlier calls in
  datasets with many conditions, and when a single condition had large,
  highly variable counts for all its samples.

## DESeq2 1.5.22

- Adding an alternate method for beta prior variance calculation in
  nbinomWaldTest. This helps to produce more robust prior variance
  estimates when many genes have small counts and highly variable MLE
  log fold changes.

## DESeq2 1.5.15

- For likelihood ratio test, expanded model matrices not default. Some
  improvements in fit time from handling of genes with dispersions that
  do not converge using line search.

## DESeq2 1.5.13

- Adding test argument to results(), which allows users to perform a
  Wald test after DESeq(dds, test=“LRT”) / nbinomLRT has been run.

## DESeq2 1.5.11

- Swapping in ggplot2 for lattice for the plotPCA function.

## DESeq2 1.5.9

- Added a VST for fitType = mean. Allowed designs with ~ 0 and betaPrior
  = FALSE. Fixed some potential metadata column insertion bugs.

## DESeq2 1.5.8

- Suppress the glm.fit convergence warning from parametric dispersion
  curve fitting procedure, instead use this for the iterative
  convergence test.

## DESeq2 1.5.3

- Speeding up and reducing copying for DESeqDataSet construction.

## DESeq2 1.5.2

- Added ‘format’ argument to results, which will attach results to
  GRangesList or GRanges if requested (default is DataFrame).

## DESeq2 1.4.4

- Fixed a hang which could occur in the GLM fitting procedure.

## DESeq2 1.4.3

- Fixed simple bug when using normalizationFactors and running
  nbinomWaldTest, error was “no method for coercing this S4 class to a
  vector”.

## DESeq2 1.4.2

- Fixed bugs: estimating beta prior for interaction between factor and
  numeric; not returning row names for counts(); construction of
  DESeqDataSet gives wrong error when there are empty levels: instead
  now drops the levels for the user.

## DESeq2 1.4.1

- Fixed bug where DESeqDataSetFromHTSeqCount() imported the special
  rows, “\_ambiguous”, etc.

## DESeq2 1.4.0

- \*\*\* USAGE NOTE \*\*\* Expanded model matrices are now used when
  betaPrior = TRUE (the default). Therefore, level comparison results
  should be extracted using the ‘contrast’ argument to the results()
  function. Expanded model matrices produce shrinkage of log fold
  changes that is independent of the choice of base level. Expanded
  model matrices are not used in the case of designs with an interaction
  term between factors with only 2 levels.

- The order of the arguments ‘name’ and ‘contrast’ to the results()
  function are swapped, to indicate that ‘contrast’ should be used for
  the standard comparisons of levels against each other. Calling
  results() with no arguments will still produce the same comparison:
  the fold change of the last level of the las design variable over the
  first level of the last design variable. See ?results for more
  details.

- The DESeq() function will automatically replace count outliers flagged
  by Cook’s distance when there are 7 or more replicates. The DESeq()
  argument ‘minReplicatesForReplace’ (default 7) is used to decide which
  samples are eligible for automatic replacement. This default behavior
  helps to prevent filtering genes based on Cook’s distance when there
  are many degrees of freedom.

## DESeq2 1.3.58

- Added a list() option to the ‘contrast’ argument of results(). See
  examples in ?results.

## DESeq2 1.3.24

- rlogTransformation() gains an argument ‘fast’, which switches to an
  approximation of the rlog transformation. Speed-up is ~ 2x.

- A more robust estimator for the beta prior variance is used: instead
  of taking the mean of squared MLE betas, the prior variance is found
  by matching an upper quantile of the absolute value of MLE betas with
  an upper quantile of a zero-centered Normal distribution.

## DESeq2 1.3.17

- It is possible to use a log2 fold change prior (beta prior) and obtain
  likelihood ratio test p-values, although the defaul for test=“LRT” is
  still betaPrior=FALSE.

## DESeq2 1.3.15

- The DESeq() function will automatically replace count outliers flagged
  by Cook’s distance when there are 7 or more replicates. The DESeq()
  argument ‘minReplicatesForReplace’ (default 7) is used to decide which
  samples are eligible for automatic replacement. This default behavior
  helps to prevent filtering genes based on Cook’s distance when there
  are many degrees of freedom.

- The results() function produces an object of class ‘DESeqResults’
  which is a simple subclass of ‘DataFrame’. This class allows for
  methods to be written specifically for DESeq2 results. For example,
  plotMA() can be called on a ‘DESeqResults’ object.

## DESeq2 1.3.12

- Added a check in nbinomWaldTest which ensures that priors on
  logarithmic fold changes are only estimated for interactions terms, in
  the case that interaction terms are present in the design formula.

## DESeq2 1.3.6

- Reduced the amount of filtering from Cook’s cutoff: maximum no longer
  includes samples from experimental groups with only 2 samples, the
  default F quantile is raised to 0.99, and a robust estimate of
  dispersion is used to calculate Cook’s distance instead of the fitted
  dispersion.

## DESeq2 1.3.5

- New arguments to results(), ‘lfcThreshold’ and
  ‘alternativeHypothesis’, allow for tests of log fold changes which are
  above or below a given threshold.

- plotMA() function now passes ellipses arguments to the results()
  function.

## DESeq2 1.1.32

- By default, use QR decomposition on the design matrix X. This
  stabilizes the GLM fitting. Can be turned off with the useQR argument
  of nbinomWaldTest() and nbinomLRT().

- Allow for “frozen” normalization of new samples using previous
  estimated parameters for the functions: estimateSizeFactors(),
  varianceStabilizingTransformation(), and rlogTransformation(). See
  manual pages for details and examples.

## DESeq2 1.1.31

- The adjustment of p-values and use of Cook’s distance for outlier
  detection is moved to results() function instead of nbinomWaldTest(),
  nbinomLRT(), or DESeq(). This allows the user to change parameter
  settings without having to refit the model.

## DESeq2 1.1.24

- The results() function allows the user to specify a contrast of
  coefficients, either using the names of the factor and levels, or
  using a numeric contras vector. Contrasts are only available for the
  Wald tes differential analysis.

## DESeq2 1.1.23

- The results() function automatically performs independen filtering
  using the genefilter package and optimizing over the mean of
  normalized counts.

## DESeq2 1.1.21

- The regularized log transformation uses the fitted dispersions instead
  of the MAP dispersions. This prevents large, true log fold changes
  from being moderated due to a large dispersion estimate blind to the
  design formula. This behavior is also more consistent with the
  variance stabilizing transformation.

## DESeq2 1.0.10

- Outlier detection: Cook’s distances are calculated for each sample per
  gene and the matrix is stored in the assays list. These values are
  used to determine genes in which a single sample disproportionately
  influences the fitted coefficients. These genes are flagged and the
  p-values set to NA. The argument ‘cooksCutoff’ of nbinomWaldTest() and
  nbinomLRT() can be used to control this functionality.

## DESeq2 1.0.0

- Base class: SummarizedExperiment is used as the superclass for storing
  the data.

- Workflow: The wrapper function DESeq() performs all steps for a
  differential expression analysis. Individual steps are still
  accessible.

- Statistics: Incorporation of prior distributions into the estimation
  of dispersions and fold changes (empirical-Bayes shrinkage). A Wald
  test for significance is provided as the default inference method,
  with the likelihood ratio test of the previous version also available.

- Normalization: it is possible to provide a matrix of sample- *and*
  gene-specific normalization factors
