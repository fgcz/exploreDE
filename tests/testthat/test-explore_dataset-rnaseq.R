# -----------------------------------------------------------------------------
# ExploreDatasetSE_RNASeq tests
# -----------------------------------------------------------------------------

test_that("RNA-seq gene-level: accessors return populated values", {
  fx <- fx_rnaseq_gene()
  eds <- new_explore_dataset(fx$se)

  expect_identical(eds$omics_class(), "genomics")
  expect_identical(eds$data_type(), "RNASeq")
  expect_identical(eds$feature_id_kind(), "gene")
  expect_identical(eds$backend_kind(), "se")

  expect_gt(eds$n_samples(), 0L)
  expect_gt(eds$n_features(), 0L)
  expect_gt(length(eds$factor_names()), 0L)

  s <- eds$samples()
  expect_s3_class(s, "data.frame")
  expect_identical(nrow(s), eds$n_samples())

  f <- eds$features()
  expect_s3_class(f, "data.frame")
  expect_true("feature_id" %in% colnames(f))
  expect_true("display_name" %in% colnames(f))
})

test_that("RNA-seq gene-level: DE accessor", {
  fx <- fx_rnaseq_gene()
  eds <- new_explore_dataset(fx$se)

  expect_gt(length(eds$contrasts()), 0L)
  expect_true(eds$has_de())

  c1 <- eds$primary_contrast()
  expect_true(c1 %in% eds$contrasts())

  de <- eds$de(c1)
  expect_s3_class(de, "data.frame")
  expect_gt(nrow(de), 0L)
  expect_true("effect_log2fc" %in% colnames(de))
  expect_true("score_pvalue" %in% colnames(de))
  expect_true("score_fdr" %in% colnames(de))

  cm <- eds$contrast_meta(c1)
  expect_identical(cm$method, "DESeq2")
  expect_false(is.null(cm$test_group))
  expect_false(is.null(cm$reference_group))
})

test_that("RNA-seq gene-level: usedInTest is derived when the result has none", {
  se <- fx_rnaseq_gene()$se
  SummarizedExperiment::rowData(se)$usedInTest <- NULL
  eds <- new_explore_dataset(se)
  de <- eds$de(eds$primary_contrast())
  expect_identical(de$usedInTest, !is.na(de$pValue))
})

test_that("RNA-seq gene-level: features are sorted by a p-value column named like limma's or with a space", {
  se <- fx_rnaseq_gene()$se
  set.seed(1)
  se <- se[sample(nrow(se)), ]
  rd <- SummarizedExperiment::rowData(se)
  colnames(rd)[colnames(rd) == "pValue"] <- "P Value"
  SummarizedExperiment::rowData(se) <- rd
  eds <- new_explore_dataset(se)
  p <- eds$features()[["P Value"]]
  expect_false(is.unsorted(p, na.rm = TRUE))
})

test_that("RNA-seq gene-level: assay accessor", {
  fx <- fx_rnaseq_gene()
  eds <- new_explore_dataset(fx$se)

  an <- eds$assay_names()
  expect_true("counts" %in% an)

  counts <- eds$assay("counts")
  expect_true(is.matrix(counts) || methods::is(counts, "Matrix"))
  expect_identical(ncol(counts), eds$n_samples())
  expect_identical(nrow(counts), eds$n_features())
})

test_that("RNA-seq gene-level: validator passes", {
  fx <- fx_rnaseq_gene()
  eds <- new_explore_dataset(fx$se)
  expect_silent(validate_explore_dataset(eds))
})

test_that("RNA-seq isoform-level: feature_id_kind = isoform", {
  fx <- fx_rnaseq_isoform()
  eds <- new_explore_dataset(fx$se)
  expect_identical(eds$omics_class(), "genomics")
  expect_identical(eds$data_type(), "RNASeq")
  expect_identical(eds$feature_id_kind(), "isoform")
  expect_silent(validate_explore_dataset(eds))
})

test_that("RNA-seq isoform-level: searching by gene symbol covers every transcript", {
  eds <- new_explore_dataset(fx_rnaseq_isoform()$se)
  f <- eds$features()
  tab <- eds$feature_labels()
  named <- !is.na(f$gene_name) & nzchar(f$gene_name)
  expect_identical(feature_search_default(tab), "gene_name")
  genes <- feature_search_names(tab, "gene_name")
  expect_setequal(genes, unique(f$gene_name[named]))
  expect_setequal(resolve_features(genes, tab), f$feature_id[named])
  g <- names(which.max(table(f$gene_name[named])))
  expect_setequal(resolve_features(g, tab), f$feature_id[f$gene_name %in% g])
})

test_that("RNA-seq gene-level: searched by feature only", {
  tab <- new_explore_dataset(fx_rnaseq_gene()$se)$feature_labels()
  expect_identical(feature_search_modes(tab), c(Feature = "feature_id"))
  expect_identical(feature_search_default(tab), "feature_id")
})

test_that("RNA-seq: FPKM and TPM are offered only with feature lengths", {
  fx <- fx_rnaseq_gene()
  se <- fx$se
  expect_true(all(c("fpkm", "tpm") %in% new_explore_dataset(se)$assay_names()))
  SummarizedExperiment::rowData(se)$featWidth <- NULL
  expect_false(any(c("fpkm", "tpm") %in% new_explore_dataset(se)$assay_names()))
})

test_that("RNA-seq isoform level without gene_name falls back to the row names", {
  fx <- fx_rnaseq_gene()
  se <- fx$se
  md <- S4Vectors::metadata(se)
  md$param$featureLevel <- "isoform"
  S4Vectors::metadata(se) <- md
  SummarizedExperiment::rowData(se)$gene_name <- NULL
  eds <- new_explore_dataset(se)
  expect_identical(eds$feature_id_kind(), "isoform")
  expect_setequal(eds$features()$feature_id, rownames(se))
})
