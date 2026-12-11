# Rebuild the SummarizedExperiment stored in an exploreDE `.h5ad`

Files written by
[`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
with `mirror = se` hold the whole SummarizedExperiment in `uns["se"]`
(spec section 11). This rebuilds it: Every value at its original path,
with its class and attributes, including S4 objects such as
`DESeqDataSet`, `DGEGLM`, `enrichResult`, and `gseaResult` (their
packages must be installed), functions, and the environments they refer
to.

## Usage

``` r
se_from_h5ad(x)
```

## Arguments

- x:

  Path to an `.h5ad` file, or an anndataR `AnnData` read from one.

## Value

The SummarizedExperiment.

## Examples

``` r
library(SummarizedExperiment)
se <- readRDS(system.file("examples/proteomics/SummarizedExperiment.rds", package = "exploreDE"))
de <- as.data.frame(rowData(se)$constrast_B_vs_A)
path <- build_explore_h5ad(
  se,
  out = tempfile(fileext = ".h5ad"),
  omics = "proteomics",
  rowdata = de,
  factors = "G_",
  de = list(B_vs_A = de),
  mirror = se
)
identical(se_from_h5ad(path), se)
#> [1] TRUE
```
