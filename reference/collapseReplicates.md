# Collapse technical replicates in a RangedSummarizedExperiment or DESeqDataSet

Collapses the columns in `object` by summing within levels of a grouping
factor `groupby`. The purpose of this function is to sum up read counts
from technical replicates to create an object with a single column of
read counts for each sample. This function will issue a warning if there
are other assays other than `"counts"`, see details below in 'Value'.

## Usage

``` r
collapseReplicates(object, groupby, run, renameCols = TRUE)
```

## Arguments

- object:

  A `RangedSummarizedExperiment` or `DESeqDataSet`

- groupby:

  a grouping factor, as long as the columns of object

- run:

  optional, the names of each unique column in object. if provided, a
  new column `runsCollapsed` will be added to the `colData` which pastes
  together the names of `run`

- renameCols:

  whether to rename the columns of the returned object using the levels
  of the grouping factor

## Value

the `object` with as many columns as levels in `groupby`. This object
has `"counts"` data which is summed from the various columns which are
grouped together, and the `colData` is subset using the first column for
each group in `groupby`. Other assays are dropped, as it is not
unambiguous the correct form of combination, and a warning is printed if
they are present, so the user is aware they should take care of such
assays manually.

## Details

Note: by "technical replicates", we mean multiple sequencing runs of the
same library, in constrast to "biological replicates" in which multiple
libraries are prepared from separate biological units. Optionally
renames the columns of returned object with the levels of the grouping
factor. Note: this function is written very simply and can be easily
altered to produce other behavior by examining the source code.

## Examples

``` r

dds <- makeExampleDESeqDataSet(m=12)

# make data with two technical replicates for three samples
dds$sample <- factor(sample(paste0("sample",rep(1:9, c(2,1,1,2,1,1,2,1,1)))))
dds$run <- paste0("run",1:12)

ddsColl <- collapseReplicates(dds, dds$sample, dds$run)

# examine the colData and column names of the collapsed data
colData(ddsColl)
#> DataFrame with 9 rows and 4 columns
#>         condition   sample         run runsCollapsed
#>          <factor> <factor> <character>   <character>
#> sample1         A  sample1        run4     run4,run5
#> sample2         A  sample2        run3          run3
#> sample3         B  sample3       run11         run11
#> sample4         A  sample4        run1    run1,run10
#> sample5         A  sample5        run6          run6
#> sample6         A  sample6        run2          run2
#> sample7         B  sample7        run8     run8,run9
#> sample8         B  sample8       run12         run12
#> sample9         B  sample9        run7          run7
colnames(ddsColl)
#> [1] "sample1" "sample2" "sample3" "sample4" "sample5" "sample6" "sample7"
#> [8] "sample8" "sample9"

# check that the sum of the counts for "sample1" is the same
# as the counts in the "sample1" column in ddsColl
matchFirstLevel <- dds$sample == levels(dds$sample)[1]
stopifnot(all(rowSums(counts(dds[,matchFirstLevel])) == counts(ddsColl[,1])))
```
