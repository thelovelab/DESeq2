# DESeq2 ![DESeq2 package sticker by Roberto Bonelli](https://github.com/Bioconductor/BiocStickers/blob/devel/DESeq2/DESeq2.png?raw=true)

DESeq2 estimates variance-mean dependence in count data from
high-throughput sequencing assays and tests for differential expression
based on a model using the negative binomial distribution.

## Skill for AI coding assistants

DESeq2 ships a skill file with guidance for AI coding assistants on
running a standard differential expression analysis: data input,
experimental design, extracting results, technical artifacts such as
batch effects or count outliers, complex correlation structure, and data
export including for python. You can inspect it on GitHub:
[inst/skills/differential-expression/SKILL.md](https://github.com/thelovelab/DESeq2/blob/devel/inst/skills/differential-expression/SKILL.md).
It can also be found within the installed package directory:

``` r

system.file("skills/differential-expression", "SKILL.md", package="DESeq2")
```

To use it, tell your AI coding assistant to read that file, e.g. “Read
the DESeq2 skill file in the `skills` directory of the installed
package, and use it to help me with differential expression.”

## Installation

From Bioconductor servers:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("DESeq2")
```

To install the development version from GitHub:

``` r

BiocManager::install("thelovelab/DESeq2")
```

Note that the GitHub version is under development and may depend on
development versions of other Bioconductor packages. If you install from
GitHub, you are responsible for making sure that your Bioconductor
version, R version, and the versions of related packages (e.g.
`SummarizedExperiment`, `S4Vectors`, `GenomicRanges`) are compatible.
See the [Bioconductor installation
guide](https://bioconductor.org/install/) for details.

## Related work

### Implementations and infrastructure

- **Python:** [pydeseq2](https://github.com/scverse/PyDESeq2) is a
  Python implementation of the DESeq2 method for bulk RNA-seq
  differential expression analysis
  ([paper](https://doi.org/10.1093/bioinformatics/btad547)).
- **Faster model fitting:**
  [glmGamPoi](https://bioconductor.org/packages/glmGamPoi) provides a
  faster negative binomial GLM engine by Constantin Ahlmann-Eltze
  ([paper](https://doi.org/10.1093/bioinformatics/btaa1009)), which can
  be used from DESeq2 with
  `DESeq(dds, fitType="glmGamPoi", test="LRT", reduced=...)`. It is
  useful for experiments with complex designs and many samples.
- **Data import and export:** DESeq2 stores data in a `DESeqDataSet`,
  which is built on the
  [SummarizedExperiment](https://bioconductor.org/packages/SummarizedExperiment)
  (SE) class (it extends `RangedSummarizedExperiment`). SE is a type of
  annotated data matrix format, like
  [AnnData](https://anndata.readthedocs.io): in the case of SE, count
  matrices plus annotations for the rows (genes) and columns (samples).
  A `DESeqDataSet` can be created from a count matrix, from an SE, or by
  importing quantification data with
  [tximport](https://bioconductor.org/packages/tximport) and
  [tximeta](https://bioconductor.org/packages/tximeta) (e.g. from
  salmon), for use with
  [`DESeqDataSetFromTximport()`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md)
  and
  [`DESeqDataSet()`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md).
  tximeta also adds transcript and gene metadata automatically.
  [savingBiocObjects](https://www.bioconductor.org/packages/release/workflows/html/savingBiocObjects.html)
  is a workflow with guidance on strategies for saving and sharing
  Bioconductor objects.

### Modeling and estimation

- **Random effects and complex correlation:** DESeq2 fits fixed effects
  only. For many donors, nested designs, or repeated measures, use
  [limma](https://bioconductor.org/packages/limma) *voom* with
  `duplicateCorrelation` ([paper](https://doi.org/10.1093/nar/gkv007)),
  or [dream](https://bioconductor.org/packages/variancePartition) in the
  variancePartition package, which fits linear mixed models
  ([paper](https://doi.org/10.1093/bioinformatics/btaa687)). See the
  vignette section on complex correlation structure.
- **Effect size shrinkage:**
  [apeglm](https://bioconductor.org/packages/apeglm) and
  [ashr](https://cran.r-project.org/package=ashr) provide shrinkage
  estimators for log2 fold changes, used through
  `lfcShrink(dds, type="apeglm")` or `type="ashr"`.
- **Effect size thresholding:** DESeq2 can test whether log2 fold
  changes exceed a threshold, rather than testing against zero, with
  `results(dds, lfcThreshold=1, altHypothesis="greaterAbs")`. The
  `altHypothesis="greaterAbsUPSHOT"` option (developed with Nikolaos
  Ignatiadis) tests the same hypothesis with more power, and is valid
  when the distribution of log2 fold changes is unimodal about zero
  within the threshold interval.
  [`lfcShrink()`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md)
  with `type="apeglm"` or `type="ashr"` also accepts `lfcThreshold`.
- **P-value filtering:** [IHW](https://bioconductor.org/packages/IHW)
  (independent hypothesis weighting) can be used in place of the default
  independent filtering with `results(dds, filterFun=ihw)`.

### Alternatives

- **Packages with similar aims:**
  [edgeR](https://bioconductor.org/packages/edgeR),
  [limma](https://bioconductor.org/packages/limma) (in particular
  limma-voom:
  [workflow](https://bioconductor.org/packages/release/workflows/vignettes/RNAseq123/inst/doc/limmaWorkflow.html),
  [paper](https://doi.org/10.1186/gb-2014-15-2-r29)),
  [DSS](https://bioconductor.org/packages/DSS), and
  [EBSeq](https://bioconductor.org/packages/EBSeq).
- **Quantification uncertainty:** for transcript-level analysis, methods
  that make use of the inferential uncertainty from quantification
  tools. The [edgeR](https://bioconductor.org/packages/edgeR) pipeline
  divides out quantification uncertainty estimated from bootstrap or
  Gibbs samples ([paper](https://doi.org/10.1093/nar/gkad1167)), and
  `swish()` in [fishpond](https://bioconductor.org/packages/fishpond) is
  a nonparametric method that uses inferential replicates
  ([paper](https://doi.org/10.1093/nar/gkz622)).

## Questions and contributing

If you have a question about usage of the software, please post to the
[Bioconductor support site](https://support.bioconductor.org). See
[CONTRIBUTING.md](https://thelovelab.github.io/DESeq2/CONTRIBUTING.md)
for how to contribute.
