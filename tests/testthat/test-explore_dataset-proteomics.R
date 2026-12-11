# -----------------------------------------------------------------------------
# ExploreDatasetSE_Proteomics tests (protein / peptide / phospho flavours)
# -----------------------------------------------------------------------------

test_that("Proteomics protein-level: subclass + populated accessors", {
  fx <- fx_proteomics_protein()
  eds <- new_explore_dataset(fx$se)

  expect_s3_class(eds, "ExploreDatasetSE_Proteomics")
  expect_identical(eds$omics_class(), "proteomics")
  expect_identical(eds$data_type(), "proteomics")
  expect_identical(eds$feature_id_kind(), "protein")
  expect_gt(length(eds$contrasts()), 0L)
  expect_true(eds$has_de())

  f <- eds$features()
  expect_true("feature_id" %in% colnames(f))
  expect_true("display_name" %in% colnames(f))
  # At protein-level, feature_id == protein_Id, so the column is dropped
  # (matches legacy convert_proteomics_se behaviour).
  expect_false("protein_Id" %in% colnames(f))
})

test_that("Proteomics protein-level: de() returns populated rows", {
  fx <- fx_proteomics_protein()
  eds <- new_explore_dataset(fx$se)

  c1 <- eds$primary_contrast()
  de <- eds$de(c1)
  expect_s3_class(de, "data.frame")
  expect_gt(nrow(de), 0L)
  expect_true("effect_log2fc" %in% colnames(de))
  expect_true("score_pvalue" %in% colnames(de))
  expect_true("score_fdr" %in% colnames(de))
  expect_true(any(!is.na(de$effect_log2fc)))
})

test_that("Proteomics protein-level: assay rownames remap via fid_lookup", {
  fx <- fx_proteomics_protein()
  eds <- new_explore_dataset(fx$se)

  m <- eds$assay("intensities")
  expect_true(all(rownames(m) %in% eds$feature_ids()))
})

test_that("Proteomics protein-level: searched by gene symbol (the default) or feature", {
  fx <- fx_proteomics_protein()
  eds <- new_explore_dataset(fx$se)
  tab <- eds$feature_labels()

  # At protein-level the protein ids are the feature ids: no Protein ID search
  expect_identical(feature_search_modes(tab), c(Feature = "feature_id", "Gene Symbol" = "gene_name"))
  expect_identical(feature_search_default(tab), "gene_name")
  expect_null(feature_search_names(tab, "protein_Id"))
  genes <- feature_search_names(tab, "gene_name")
  expect_gt(length(genes), 0L)
  expect_true(all(resolve_features(genes, tab) %in% eds$feature_ids()))
})

test_that("Proteomics protein-level: validator passes", {
  fx <- fx_proteomics_protein()
  eds <- new_explore_dataset(fx$se)
  expect_silent(validate_explore_dataset(eds))
})

test_that("Proteomics phospho: feature_id_kind + data_type", {
  fx <- fx_proteomics_phospho()
  eds <- new_explore_dataset(fx$se)
  expect_identical(eds$omics_class(), "proteomics")
  expect_identical(eds$data_type(), "phosphoproteomics")
  expect_identical(eds$feature_id_kind(), "phospho")

  c1 <- eds$primary_contrast()
  de <- eds$de(c1)
  expect_gt(nrow(de), 0L)
  expect_silent(validate_explore_dataset(eds))
})

test_that("Proteomics peptide: feature_id_kind + data_type", {
  fx <- fx_proteomics_peptide()
  eds <- new_explore_dataset(fx$se)
  expect_identical(eds$omics_class(), "proteomics")
  expect_identical(eds$data_type(), "peptidomics")
  expect_identical(eds$feature_id_kind(), "peptide")
  expect_silent(validate_explore_dataset(eds))
})

# --- SAINTexpress transitional SE-backend support ----------------------------
# The p42111 / wu_349205 AP-MS file reaches the app via the legacy ?data=<.rds>
# URL path. metadata$param is NULL; DE cols are log2_EFCs / SaintScore / BFDR
# with no raw p-value. These lock in the localised SE-backend hack that makes
# such files work until producers emit canonical h5ad.

test_that("SAINT SE: constructs as proteomics despite NULL metadata$param", {
  fx <- fx_proteomics_saint()
  expect_true(is.null(S4Vectors::metadata(fx$se)$param))
  eds <- new_explore_dataset(fx$se)
  expect_s3_class(eds, "ExploreDatasetSE_Proteomics")
  expect_identical(eds$omics_class(), "proteomics")
  expect_identical(eds$data_type(), "proteomics")
  expect_gt(length(eds$contrasts()), 0L)
})

test_that("SAINT SE: log2_EFCs/BFDR map to log2Ratio/fdr, pValue all-NA", {
  eds <- new_explore_dataset(fx_proteomics_saint()$se)
  d <- eds$de(eds$primary_contrast())
  expect_true(all(c("log2Ratio", "fdr", "pValue") %in% colnames(d)))
  expect_true(any(!is.na(d$log2Ratio)))
  expect_true(any(!is.na(d$fdr)))
  expect_true(all(is.na(d$pValue)))
  expect_false(eds$has_pvalue())
})

test_that("SAINT SE: usedInTest falls back to fdr, not emptied to all-FALSE", {
  eds <- new_explore_dataset(fx_proteomics_saint()$se)
  d <- eds$de(eds$primary_contrast())
  expect_true("usedInTest" %in% colnames(d))
  expect_true(any(d$usedInTest))
  expect_equal(d$usedInTest, !is.na(d$fdr))
})

test_that("SAINT SE: SaintScore surfaces as a display-only extra", {
  eds <- new_explore_dataset(fx_proteomics_saint()$se)
  expect_identical(eds$de_display_extras(), "SaintScore")
  d <- eds$de(eds$primary_contrast())
  expect_true("SaintScore" %in% colnames(d))
  expect_false(isTRUE(all.equal(d$SaintScore, d$fdr)))
})

test_that("SAINT SE: reference group resolves to the CONTROL level", {
  eds <- new_explore_dataset(fx_proteomics_saint()$se)
  cm <- eds$contrast_meta(eds$primary_contrast())
  expect_identical(cm$method, "SAINTexpress")
  expect_identical(cm$reference_group, "eGFP")
  expect_identical(cm$reference_groups, "eGFP")
  expect_identical(cm$score_label, "SaintScore")
})

test_that("SAINT SE: controls pooled from several levels give no single reference_group", {
  eds <- new_explore_dataset(fx_proteomics_saint_pooled()$se)
  controls <- c("CONTROL_deltaMSMEG", "CONTROL_G13v1", "CONTROL_G13v2", "CONTROL_PE5_PPE4", "CONTROL_wt")
  cm <- eds$contrast_meta("PPE4_wt")
  expect_identical(cm$method, "SAINTexpress")
  expect_identical(cm$test_group, "PPE4_wt")
  expect_identical(cm$reference_group, NA_character_)
  expect_setequal(cm$reference_groups, controls)
})

test_that("SAINT SE: the Summary contrast table lists the SAINT contrasts, not metadata$contrasts", {
  fx <- fx_proteomics_saint_pooled()
  expect_identical(nrow(S4Vectors::metadata(fx$se)$contrasts), 45L)
  eds <- new_explore_dataset(fx$se)
  tab <- proteomics_contrast_table(eds, S4Vectors::metadata(fx$se)$contrasts)
  expect_identical(tab$contrast_name, eds$contrasts())
  expect_identical(nrow(tab), 5L)
  expect_true(all(startsWith(tab$contrast, paste(tab$contrast_name, "vs pooled controls ("))))

  # One control level: "<bait> vs <control>"
  eds1 <- new_explore_dataset(fx_proteomics_saint()$se)
  tab1 <- proteomics_contrast_table(eds1, S4Vectors::metadata(fx_proteomics_saint()$se)$contrasts)
  expect_identical(tab1$contrast, paste(eds1$contrasts(), "vs eGFP"))
})

test_that("prolfqua SE: the Summary contrast table keeps the formula from metadata$contrasts", {
  se <- readRDS(system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE"))
  eds <- new_explore_dataset(se)
  tab <- proteomics_contrast_table(eds, S4Vectors::metadata(se)$contrasts)
  expect_identical(tab, data.frame(contrast_name = "B_vs_A", contrast = "G_B - G_A"))
  # Without metadata$contrasts the formula is built from test and reference
  expect_identical(proteomics_contrast_table(eds)$contrast, "B - A")
})

test_that("SAINT SE: standard prolfqua proteomics is unaffected (no SAINT tagging)", {
  eds <- new_explore_dataset(fx_proteomics_protein()$se)
  expect_identical(eds$de_display_extras(), character())
  expect_true(eds$has_pvalue())
  cm <- eds$contrast_meta(eds$primary_contrast())
  expect_identical(cm$method, "prolfqua")
  expect_null(cm$score_label)
})

test_that("a prolfqua SummarizedExperiment without contrasts opens as proteomics with all its features", {
  se <- readRDS(system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE"))
  SummarizedExperiment::rowData(se)$constrast_B_vs_A <- NULL
  expect_identical(detect_se_shape(se), "proteomics")
  eds <- new_explore_dataset(se)
  expect_identical(eds$omics_class(), "proteomics")
  expect_length(eds$contrasts(), 0)
  expect_identical(eds$features()$feature_id, rownames(se))
  expect_true(validate_explore_dataset(eds, strict = FALSE)$ok)
})

test_that("the raw assay of proteomics data is the raw intensities when there are any", {
  se <- readRDS(system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE"))
  # rawData is not offered: the transformed intensities are the only assay
  expect_identical(new_explore_dataset(se)$raw_assay_name(), "intensities")
  SummarizedExperiment::assayNames(se)[SummarizedExperiment::assayNames(se) == "rawData"] <- "raw"
  eds <- new_explore_dataset(se)
  expect_identical(eds$raw_assay_name(), "intensities_raw")
  expect_identical(eds$primary_assay_name(), "intensities")

  skip_if_not_installed("anndataR")
  pr <- make_toy_prot("protein")
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    list(raw = 2^pr$intensities, transformed = pr$intensities),
    out = out,
    omics = "proteomics",
    coldata = pr$coldata,
    rowdata = pr$rowdata
  )
  eds <- new_explore_dataset(out)
  expect_identical(eds$raw_assay_name(), "intensities_raw")
  expect_identical(eds$primary_assay_name(), "intensities")
  expect_identical(eds$raw_assay(), eds$assay("intensities_raw"))
})

test_that("gene symbols and protein ids each stand for all their features", {
  tab <- feature_label_table(
    c("P1~a", "P1~b", "P2~c"),
    "peptide",
    symbol = c("G1", "G1", NA),
    protein = c("P1", "P1", "P2"),
    peptide = c("a", "b", "c")
  )
  expect_identical(feature_search_names(tab, "gene_name"), "G1")
  expect_identical(feature_search_names(tab, "protein_Id"), c("P1", "P2"))
  expect_identical(resolve_features("G1", tab), c("P1~a", "P1~b"))
  expect_identical(resolve_features(c("P1", "P2"), tab), c("P1~a", "P1~b", "P2~c"))
  # Protein-level data: the protein ids are the feature ids
  prot <- feature_label_table(c("P1", "P2"), "protein", protein = c("P1", "P2"))
  expect_null(feature_search_names(prot, "protein_Id"))
  expect_null(feature_search_names(prot, "gene_name"))
})
