# Bring your own data: building an exploreDE file

exploreDE reads one file format: an `.h5ad` (AnnData) file in the
`exploreDE/1.0` layout. In R,
[`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
writes it for you, whatever pipeline produced your data. This vignette
covers:

1.  installing exploreDE and running it on your own machine;
2.  building a file, from counts only up to counts + DE + pathways;
3.  checking the file before you open it;
4.  what to do when your column names aren’t recognised;
5.  organisms without an annotation package (your own GO terms and
    enrichment);
6.  writing the file from outside R, and saving your settings in the
    app.

Every example below runs as written against the two datasets that ship
with the package (`inst/examples/`).

## Install and run

``` r
install.packages("BiocManager")
BiocManager::install("exploreDE")
```

Start the app with:

``` r
library(exploreDE)
exploreDE("my_data.h5ad")   # open straight into your file
exploreDE()                 # or start on the landing page
```

On the landing page, use **Choose exploreDE .h5ad file(s)** to upload
your file (up to 1 GB per upload), or load the demo dataset. The file is
read into memory for your session only. The menu then shows only the
tabs your data supports: DE tabs need a DE table, and pathway tabs need
pathway results. To compare contrasts across files, upload several at
once: the first opens in the tabs, and the contrasts of all of them are
loaded into the Multi DE tabs, where **Data Selection** can add more
files later.

## What goes into a file

Only three things are required:

| Argument | What it is |
|----|----|
| `x` | the counts: a matrix (features × samples), a named list of matrices (e.g. `list(counts = , normalised = )`), or a `DESeqDataSet` |
| `coldata` | sample metadata, one row per sample, rownames = the counts’ column names |
| `omics` | `"rnaseq"`, `"proteomics"`, `"metabolomics"`, or `"crispr"` |

Everything else is optional: `rowdata` (feature annotation), `de` (one
DE table per contrast), `pathways` (ORA/GSEA results per contrast), plus
labels such as `organism`, `ref_build`, and `factors`.

``` r
library(exploreDE)
library(SummarizedExperiment)
#> Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
#> 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'
out_dir <- tempdir()
```

### Counts only

The shipped RNA-seq example is a SUSHI/DESeq2 result. Using only its
counts and sample table gives the smallest valid file:

``` r
se <- readRDS(system.file("examples/genomics/deResult.rds", package = "exploreDE"))

build_explore_h5ad(
  assay(se, "counts"),
  out     = file.path(out_dir, "counts_only.h5ad"),
  omics   = "rnaseq",
  coldata = colData(se)
)
```

### Proteomics with one contrast

The shipped proteomics example is a prolfqua result. Its DE table sits
in `rowData` as a nested table, with prolfqua’s own column names
(`diff`, `p.value`, `FDR`). You pass it as it is; the column dictionary
(below) recognises those names.

``` r
se_prot <- readRDS(system.file("examples/proteomics/SummarizedExperiment.rds",
                               package = "exploreDE"))
de_prot <- as.data.frame(rowData(se_prot)$constrast_B_vs_A)

build_explore_h5ad(
  x       = list(raw = assay(se_prot, "rawData"),
                 transformed = assay(se_prot, "transformedData")),
  out     = file.path(out_dir, "proteomics.h5ad"),
  omics   = "proteomics",
  coldata = colData(se_prot),
  rowdata = de_prot,
  factors = "G_",
  de      = list(B_vs_A = de_prot)
)
```

### Several methods for the same groups

A contrast’s name normally says what it compares,
`<test>_vs_<reference>`. To keep several analyses of the same two groups
in one file, such as prolfqua’s linear model, limma, and SAINTexpress on
an AP-MS experiment, name them as you like and say in `contrasts` what
each compares and how. `model` is shown with the contrast wherever one
is chosen (“WT vs KO (limma)”), and `thresholds` sets the FDR and log2
fold change at which that contrast’s features count as up or down.
SAINTexpress scores a bait against pooled controls, so its `reference`
may name several groups.

``` r
build_explore_h5ad(
  x       = list(intensities = intensities),
  out     = file.path(out_dir, "apms.h5ad"),
  omics   = "proteomics",
  coldata = coldata,                        # column G_ with levels WT, KO, Ctrl
  de      = list(WT_vs_KO_lm    = lm_table, # prolfqua: diff, p.value, FDR
                 WT_vs_KO_limma = limma_table,
                 WT_SAINT       = saint_table), # log2_EFCs, BFDR, SaintScore
  contrasts = list(
    WT_vs_KO_lm    = list(factor = "G_", test = "WT", reference = "KO",
                          model = "lm",
                          thresholds = list(fdr = 0.05, log2fc = 1)),
    WT_vs_KO_limma = list(factor = "G_", test = "WT", reference = "KO",
                          model = "limma",
                          thresholds = list(fdr = 0.05, log2fc = 1)),
    WT_SAINT       = list(factor = "G_", test = "WT",
                          reference = c("KO", "Ctrl"),   # pooled controls
                          model = "SAINTexpress",
                          thresholds = list(fdr = 0.05)) # BFDR
  )
)
```

The SAINTexpress table needs no `de_columns`: The dictionary maps
`log2_EFCs` to the log2 fold change, `BFDR` to the FDR, and keeps
`SaintScore` as an extra score; there is no p-value. Contrasts left out
of `contrasts` must still be named `<test>_vs_<reference>`.

### RNA-seq with DE and pathways

The same SUSHI result, this time with everything: two count layers,
feature annotation, the DE statistics (SUSHI keeps them in `rowData`)
and the clusterProfiler ORA and GSEA results from its metadata.

``` r
build_explore_h5ad(
  x         = list(counts = assay(se, "counts"), normalised = assay(se, "xNorm")),
  out       = file.path(out_dir, "rnaseq_full.h5ad"),
  omics     = "rnaseq",
  organism  = "Homo sapiens",
  ref_build = metadata(se)$param$refBuild,
  coldata   = colData(se),
  rowdata   = rowData(se),
  factors   = "Condition [Factor]",
  de        = list(diff_vs_undiff = rowData(se)),
  pathways  = list(diff_vs_undiff = list(ora  = metadata(se)$enrichResult,
                                          gsea = metadata(se)$enrichResultGSEA))
)
```

`de` and `pathways` are named by contrast; add one entry per contrast.
Name a contrast `<test>_vs_<reference>`, where both groups are levels of
one `coldata` factor (`diff_vs_undiff` above); other names are an error.

Pathway results can be clusterProfiler objects (`enrichResult`,
`gseaResult`), plain data.frames, or nested lists of either (as above:
BP/MF/CC × up/down/both). A plain data.frame must use clusterProfiler’s
column names: `ID`, `Description`, `p.adjust`, `GeneRatio`, `Count`,
`geneID` for ORA, plus `enrichmentScore`, `NES`, `setSize`,
`core_enrichment` for GSEA. clusterProfiler objects are filtered to
`p.adjust <= enrichment_padj_max` (default 0.1); data.frames are stored
as given. With clusterProfiler objects, the network, ridge and
running-score plots are available too; with data.frames, the table-based
pathway plots are.

## Check the file before you open it

``` r
eds <- new_explore_dataset(file.path(out_dir, "rnaseq_full.h5ad"))
eds
#> <ExploreDatasetH5AD  (h5ad)>
#>   data_type:        RNASeq
#>   feature_id_kind:  gene
#>   organism:         Homo sapiens
#>   ref_build:        Homo_sapiens/GENCODE/GRCh38.p13/Annotation/Release_42-2023-01-30
#>   samples x features: 9 x 21057
#>   factors (1):
#>     Condition  (primary): diff, undiff
#>   contrasts (1): diff_vs_undiff
#>   primary_contrast: diff_vs_undiff
#>   assays:           counts, normalised, normalised_log2, vst, tpm, fpkm
#>   enrichment:       ora, gsea

eds$has_de()                                   # TRUE: a DE table was supplied
#> [1] TRUE
eds$has_pvalue()                               # TRUE only if a raw p-value was found
#> [1] TRUE
d <- eds$de(eds$primary_contrast())
c(log2fc_missing = all(is.na(d$effect_log2fc)),
  fdr_missing    = all(is.na(d$score_fdr)))   # both should be FALSE
#> log2fc_missing    fdr_missing 
#>          FALSE          FALSE
```

If a DE column wasn’t recognised it comes through as `NA` rather than as
an error, so do this check before trusting the file.

## How columns are recognised

You don’t tell
[`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
which column is the log2 fold change, the p-value or the FDR. A
dictionary shipped with the package
(`inst/dictionaries/column_patterns.json`) holds an ordered list of
case-insensitive patterns per concept. The first pattern that matches
any column wins, so exact names beat loose substrings:

``` json
"effect_log2fc": ["^diff$", "^log2[._ ]?(fold)?[._ ]?(change|ratio|fc)?$",
                  "^logfc$", "^estimate$", "log2"],
"score_pvalue":  ["^p[._ ]?value$"],
"score_fdr":     ["^fdr$", "^adj[._ ]?p[._ ]?val(ue)?$", "^padj$",
                  "^q[._ ]?val(ue)?$", "^p[._ ]?adjusted$", "fdr"],
"score":         ["score"],
"used_in_test":  ["^used[._ ]?in[._ ]?test$"]
```

This covers DESeq2, edgeR, limma, and prolfqua out of the box. It also
covers SAINTexpress, whose tables have `log2_EFCs`, `BFDR`, and
`SaintScore` and no p-value at all: `log2_EFCs` matches `log2`, `BFDR`
matches `fdr`, and `SaintScore` becomes an extra score. That score is
shown in the DE table and offered as a volcano y-axis; significance
thresholds still use the FDR. With no p-value, the app works from the
FDR alone.

The `rowdata` side works the same way for gene IDs, symbols,
descriptions, protein and peptide IDs, phospho sites, and GO columns.

Only the recognised statistics are stored for each contrast, plus a
`usedInTest` flag when the table has one (SUSHI’s expression filter; the
DE views then show only the tested features). Without it, a feature
counts as tested when its p-value isn’t `NA`. Other DE-table columns
(e.g. a per-contrast `avgAbd`) are not kept; put per-feature annotation
in `rowdata`, where every column is kept.

### When a column isn’t recognised

[`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
warns, naming the contrast, the field it couldn’t fill, and the columns
it saw. Two fixes:

- **For one file:** name the columns yourself. Five keys exist; anything
  you don’t name is still found by the dictionary.

  ``` r
  build_explore_h5ad(...,
    de_columns      = list(effect_log2fc = "<your column>",
                           score_pvalue  = "<your column>",
                           score_fdr     = "<your column>"),
    rowdata_columns = list(id_col = "<your column>", symbol_col = "<your column>"))
  ```

  `de_columns` applies to every contrast, or pass a list of such lists
  named by contrast. The mapping is saved in the file.

- **For a naming convention you’ll see again:** add a pattern to
  `inst/dictionaries/column_patterns.json`. It’s a JSON edit, not a code
  change; put anchored patterns (`^...$`) before loose ones.

### Feature level

`feature_level` is detected from `rowdata`: a `site` column means
phospho, a `peptide_Id` column means peptide, and a `transcript_id`
column with one transcript per row means isoform. Otherwise it’s gene
(RNA-seq) or protein (proteomics). Pass `feature_level =` to override.
Metabolomics data has one level, `feature`: one row per feature from the
processing software, with the metabolite name, if any, as its symbol (a
`rowdata` column `Name`, as Compound Discoverer writes it, is
recognised); it is read like proteomics intensities.

## Organisms without an annotation package

Nothing in the file needs an organism database. Leave `organism` and
`ref_build` out, and use your own gene ids as the rownames of the
counts. What changes is what the app can offer:

- **KEGG** tabs appear only for human, mouse, and rat.
- **GO** tile plots and the GO heatmap appear when `rowdata` has GO
  annotation columns: Any of `GO BP`, `GO MF`, and `GO CC`, each holding
  `"; "`-separated GO ids (`NA` for none). One ontology is enough.
- **ORA / GSEA** show the results you pass in `pathways`; the app never
  runs enrichment itself.

If your annotation is one list of GO ids per gene (e.g. eggNOG-mapper’s
comma-separated `GOs` column), split it by ontology with GO.db:

``` r
# annot: one row per gene, with gene_id and GOs ("GO:0008150,GO:0003674", or "-")
ids  <- strsplit(annot$GOs, ",", fixed = TRUE)
long <- data.frame(gene_id = rep(annot$gene_id, lengths(ids)), go = unlist(ids))
long <- long[grepl("^GO:", long$go), ]
long$ontology <- AnnotationDbi::Ontology(long$go)   # "BP", "MF" or "CC"
for (ont in c("BP", "MF", "CC")) {
  hits     <- long[long$ontology %in% ont, ]
  per_gene <- split(hits$go, factor(hits$gene_id, levels = annot$gene_id))
  annot[[paste("GO", ont)]] <- vapply(per_gene, function(x)
    if (length(x)) paste(x, collapse = "; ") else NA_character_, "")
}
```

For pathway results, run clusterProfiler’s `enricher()` (or `GSEA()`)
with a `TERM2GENE` built from the same annotation. The example below
does this on the shipped dataset as if it had no annotation package: It
keeps only the `GO BP` column, builds `TERM2GENE` from it, and runs ORA
on the up-regulated genes against the tested ones. Gene ids in
`TERM2GENE` must be the rownames of your counts.

``` r
rd  <- rowData(se)
bp  <- strsplit(as.character(rd[["GO BP"]]), "; ", fixed = TRUE)
t2g <- data.frame(term = unlist(bp), gene = rep(rownames(rd), lengths(bp)))
t2g <- t2g[!is.na(t2g$term), ]

tested <- rownames(rd)[rd$usedInTest]
up     <- rownames(rd)[rd$usedInTest & !is.na(rd$fdr) & rd$fdr < 0.05 & rd$log2Ratio > 0]
ora_up <- clusterProfiler::enricher(up, TERM2GENE = t2g, universe = tested)

build_explore_h5ad(
  x        = list(counts = assay(se, "counts"), normalised = assay(se, "xNorm")),
  out      = file.path(out_dir, "own_annotation.h5ad"),
  omics    = "rnaseq",
  coldata  = colData(se),
  rowdata  = rd[, c("gene_id", "gene_name", "description", "GO BP")],
  factors  = "Condition [Factor]",
  de       = list(diff_vs_undiff = rd),
  pathways = list(diff_vs_undiff = list(ora = list(BP = list(upGenes = ora_up))))
)
```

Name the nested results as the app shows them: The ontology (`BP`, `MF`,
`CC`, or your own label), then the direction (`upGenes`, `downGenes`,
`bothGenes`).

## Writing the file outside R

If your pipeline isn’t in R (a Python script, an exporter app), write
the `.h5ad` yourself following the format spec that ships with the
package:

``` r
system.file("spec/exploreDE-h5ad-1.0.md", package = "exploreDE")
```

It lists every required key, the proteomics profile (protein, peptide,
phospho, and precursor levels), and a minimal Python writer that has
been checked against the reader. Check the result with
[`new_explore_dataset()`](https://fgcz.github.io/exploreDE/reference/new_explore_dataset.md)
as above. APB Export’s exploreDE output and the prolfquapp DEA’s
`AnnData.h5ad` (prolfquapp 2.10.x) open as they are.

## Opening a file from a link

On a server, `?data=` takes a percent-encoded `https://` link to an
`.h5ad` from an allowed source, for example
`https://shiny-public.fgcz.uzh.ch/app/exploreDE/?data=https%3A%2F%2F...%2Fmy_data.h5ad`.
The default sources are APB Export jobs and public pStore; set the
environment variable `EXPLOREDE_URL_SOURCES` (comma-separated `https://`
prefixes) to change them. The file is downloaded without redirects, up
to 1 GB, and then checked like an upload.

At FGCZ, `?data=` also takes the path of an `.h5ad` on gStore, such as
`?data=p28247/o43844_exploreDE/run1.h5ad`, which is opened after the
same project check as a SUSHI result. To compare several files, name
them all, as repeated parameters (`?data=a.h5ad&data=b.h5ad`) or
separated by commas (`?data=a.h5ad,b.h5ad`): The first opens in the
tabs, and the contrasts of all of them are loaded into the Multi DE
tabs, as when several files are uploaded at once. In Multi DE’s **Data
Selection**, more files on gStore can be added by path or by their
fgcz-sushi or fgcz-gstore link, next to the upload. A saved session
records such files by their gStore path and opens them again when it is
loaded.

## Saving your settings

The **Save / Load Session** tab downloads your settings across every tab
(widgets, the feature bucket, pathway selections, and Multi DE datasets)
as one `.json` file. Upload it later on the same dataset to pick up
where you left off; a session from a different dataset is refused. The
file holds no data, and its format is described in
`system.file("spec/exploreDE-session-2.md", package = "exploreDE")`.

## Session info

``` r
sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] SummarizedExperiment_1.44.0 Biobase_2.74.1             
#>  [3] GenomicRanges_1.66.0        Seqinfo_1.4.0              
#>  [5] IRanges_2.48.0              S4Vectors_0.52.1           
#>  [7] BiocGenerics_0.60.1         generics_0.1.4             
#>  [9] MatrixGenerics_1.26.0       matrixStats_1.5.0          
#> [11] exploreDE_0.99.0            BiocStyle_2.42.0           
#> 
#> loaded via a namespace (and not attached):
#>   [1] splines_4.6.2               later_1.4.8                
#>   [3] ggplotify_0.1.4             tibble_3.3.1               
#>   [5] polyclip_1.10-7             enrichit_0.2.7             
#>   [7] lifecycle_1.0.5             httr2_1.3.0                
#>   [9] rstatix_1.1.0               rprojroot_2.1.1            
#>  [11] processx_3.10.0             lattice_0.23-1             
#>  [13] MASS_7.3-66                 backports_1.5.1            
#>  [15] magrittr_2.0.5              plotly_4.12.1              
#>  [17] sass_0.5.0                  rmarkdown_2.32             
#>  [19] jquerylib_0.1.4             yaml_2.3.12                
#>  [21] httpuv_1.6.17               otel_0.3.0                 
#>  [23] ggtangle_0.1.6              zip_3.0.2                  
#>  [25] askpass_1.2.1               reticulate_1.47.0          
#>  [27] ggvenn_0.1.19               cowplot_1.2.0              
#>  [29] DBI_1.4.0                   RColorBrewer_1.1-3         
#>  [31] abind_1.4-8                 purrr_1.2.2                
#>  [33] yulab.utils_0.2.7           tweenr_2.0.3               
#>  [35] aisdk_1.4.12                gdtools_0.6.0              
#>  [37] enrichplot_2.0.0            ggrepel_0.9.8              
#>  [39] tidytree_0.5.0              pkgdown_2.2.1              
#>  [41] svglite_2.2.2               codetools_0.2-20           
#>  [43] DelayedArray_0.40.0         scuttle_1.24.0             
#>  [45] DOSE_4.8.0                  DT_0.34.0                  
#>  [47] xml2_1.6.0                  ggforce_0.6.0              
#>  [49] tidyselect_1.2.1            aplot_0.3.2                
#>  [51] farver_2.1.2                jsonlite_2.0.0             
#>  [53] waiter_0.2.5.1              Formula_1.2-6              
#>  [55] systemfonts_1.3.5           tools_4.6.2                
#>  [57] ggnewscale_0.5.2            treeio_1.38.0              
#>  [59] ragg_1.5.2                  Rcpp_1.1.2                 
#>  [61] glue_1.8.1                  SparseArray_1.13.5         
#>  [63] BiocBaseUtils_1.16.0        xfun_0.63                  
#>  [65] qvalue_2.46.0               dplyr_1.2.1                
#>  [67] shinydashboard_0.7.3        withr_3.0.3                
#>  [69] BiocManager_1.30.27         fastmap_1.2.0              
#>  [71] GGally_2.5.0                rhdf5filters_1.26.0        
#>  [73] shinyjs_2.1.1               openssl_2.6.0              
#>  [75] callr_3.8.0                 digest_0.6.39              
#>  [77] R6_2.6.1                    mime_0.13                  
#>  [79] gridGraphics_0.5-1          textshaping_1.1.0          
#>  [81] colorspace_2.1-4            GO.db_3.24.0               
#>  [83] gtools_3.9.5                RSQLite_3.54.1             
#>  [85] tidyr_1.3.2                 fontLiberation_0.1.0       
#>  [87] data.table_1.18.6.1         treelayout_0.1.1           
#>  [89] S4Arrays_1.14.0             httr_1.4.9                 
#>  [91] htmlwidgets_1.6.4           scatterpie_0.2.6           
#>  [93] ggstats_0.14.0              pkgconfig_2.0.3            
#>  [95] gtable_0.3.6                blob_1.3.0                 
#>  [97] S7_1.0.1                    SingleCellExperiment_1.36.0
#>  [99] XVector_0.54.0              clusterProfiler_4.22.1     
#> [101] htmltools_0.5.9             fontBitstreamVera_0.1.1    
#> [103] carData_3.0-6               bookdown_0.48              
#> [105] scales_1.4.0                kableExtra_1.4.1           
#> [107] fresh_0.2.2                 png_0.1-9                  
#> [109] ggfun_0.2.2                 knitr_1.52                 
#> [111] rstudioapi_0.19.0           reshape2_1.4.5             
#> [113] uuid_1.2-2                  nlme_3.1-171               
#> [115] anndataR_1.4.0              cachem_1.1.0               
#> [117] rhdf5_2.58.0                stringr_1.6.0              
#> [119] shinycssloaders_1.1.0       parallel_4.6.2             
#> [121] miniUI_0.1.2                vipor_0.4.7                
#> [123] AnnotationDbi_1.76.1        desc_1.4.3                 
#> [125] pillar_1.11.1               grid_4.6.2                 
#> [127] vctrs_0.7.3                 promises_1.5.0             
#> [129] ggpubr_1.0.0                car_3.1-5                  
#> [131] tidydr_0.0.7                beachmat_2.30.0            
#> [133] xtable_1.8-8                cluster_2.1.8.3            
#> [135] beeswarm_0.4.0              evaluate_1.0.5             
#> [137] cli_3.6.6                   compiler_4.6.2             
#> [139] rlang_1.3.0                 crayon_1.5.3               
#> [141] sortable_0.6.0              ggsignif_0.6.4             
#> [143] ps_1.9.3                    plyr_1.8.9                 
#> [145] fs_2.1.0                    ggbeeswarm_0.7.3           
#> [147] ggiraph_0.9.8               stringi_1.8.9              
#> [149] BiocParallel_1.48.0         viridisLite_0.4.3          
#> [151] assertthat_0.2.1            Biostrings_2.82.0          
#> [153] lazyeval_0.2.3              colourpicker_1.3.0         
#> [155] GOSemSim_2.40.0             fontquiver_0.2.1           
#> [157] Matrix_1.7-6                patchwork_1.3.2            
#> [159] bit64_4.8.6                 learnr_0.11.6              
#> [161] Rhdf5lib_2.2.0              ggplot2_4.0.5              
#> [163] KEGGREST_1.54.0             shiny_1.15.0               
#> [165] igraph_2.3.4                broom_1.0.13               
#> [167] memoise_2.0.1               bslib_0.12.0               
#> [169] ggtree_4.4.0                bit_4.6.0                  
#> [171] officer_0.7.9               ape_5.8-1                  
#> [173] gson_0.2.2
```
