# DESeq2 package for differential analysis of count data

The DESeq2 package is designed for normalization, visualization, and
differential analysis of high-dimensional count data. It makes use of
empirical Bayes techniques to estimate priors for log fold change and
dispersion, and to calculate posterior estimates for these quantities.

## Details

The main functions are:

- [`DESeqDataSet`](https://thelovelab.github.io/DESeq2/reference/DESeqDataSet.md) -
  build the dataset, see tximeta & tximport packages for preparing input

- [`DESeq`](https://thelovelab.github.io/DESeq2/reference/DESeq.md) -
  perform differential analysis

- [`results`](https://thelovelab.github.io/DESeq2/reference/results.md) -
  build a results table

- [`lfcShrink`](https://thelovelab.github.io/DESeq2/reference/lfcShrink.md) -
  estimate shrunken LFC (posterior estimates) using apeglm & ashr pakges

- [`vst`](https://thelovelab.github.io/DESeq2/reference/vst.md) - apply
  variance stabilizing transformation, e.g. for PCA or sample clustering

- Plots, e.g.:
  [`plotPCA`](https://thelovelab.github.io/DESeq2/reference/plotPCA.md),
  [`plotMA`](https://thelovelab.github.io/DESeq2/reference/plotMA.md),
  [`plotCounts`](https://thelovelab.github.io/DESeq2/reference/plotCounts.md)

For detailed information on usage, see the package vignette, by typing
[`vignette("DESeq2")`](https://thelovelab.github.io/DESeq2/articles/DESeq2.md),
or the workflow linked to on the first page of the vignette.

All software-related questions should be posted to the Bioconductor
Support Site:

<https://support.bioconductor.org>

The code can be viewed at the GitHub repository, which also lists the
contributor code of conduct:

<https://github.com/mikelove/tximport>

## References

Love, M.I., Huber, W., Anders, S. (2014) Moderated estimation of fold
change and dispersion for RNA-seq data with DESeq2. Genome Biology,
15:550. <https://doi.org/10.1186/s13059-014-0550-8>

## See also

Useful links:

- <https://github.com/thelovelab/DESeq2>

## Author

Michael Love, Wolfgang Huber, Simon Anders
