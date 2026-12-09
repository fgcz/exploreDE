# -----------------------------------------------------------------------------
# Imputed estimates and the detection limit (prolfqua lm_impute):
# R/detection_limit.R, ExploreDataset$has_imputed() / $detection_limit(), and
# the estimate_type / detection_limit the .h5ad writer stores.
# -----------------------------------------------------------------------------

# The package's example prolfqua SE (older prolfqua: modelName per row), and
# the same as prolfquapp >= 2.11 writes it: modelName "lm_impute" on every
# row, estimate_type saying which rows are imputed.
example_prot_se <- function() {
  readRDS(system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE"))
}
lm_impute_se <- function() {
  se <- example_prot_se()
  rd <- SummarizedExperiment::rowData(se)
  for (name in grep("^constrast_", names(rd), value = TRUE)) {
    frame <- rd[[name]]
    frame$estimate_type <- ifelse(grepl("^Imputed", frame$modelName), "lod_imputed", "observed")
    frame$modelName <- "lm_impute"
    SummarizedExperiment::rowData(se)[[name]] <- frame
  }
  se
}

test_that("de_is_imputed() reads estimate_type, else the older modelName rule", {
  new <- data.frame(estimate_type = c("observed", "lod_imputed", NA), modelName = "lm_impute")
  expect_identical(de_is_imputed(new), c(FALSE, TRUE, FALSE))
  old <- data.frame(modelName = c("Linear_Model_moderated", "Imputed_Mean_moderated"))
  expect_identical(de_is_imputed(old), c(FALSE, TRUE))
  expect_identical(de_is_imputed(data.frame(log2Ratio = 1:2)), c(FALSE, FALSE))
  expect_true(de_has_imputation_flag(new))
  expect_true(de_has_imputation_flag(old))
  expect_false(de_has_imputation_flag(data.frame(log2Ratio = 1)))
})

test_that("an older prolfqua file and its lm_impute form mark the same features", {
  old <- new_explore_dataset(example_prot_se())
  new <- new_explore_dataset(lm_impute_se())
  cn <- old$primary_contrast()
  expect_true(any(de_is_imputed(old$de(cn))))
  expect_identical(de_is_imputed(new$de(cn)), de_is_imputed(old$de(cn)))
  expect_true(old$has_imputed())
  expect_true(new$has_imputed(cn))
})

test_that("de_estimate_label() reads 'Measured' / 'Imputed at detection limit'", {
  expect_identical(
    de_estimate_label(c("observed", "lod_imputed", NA, "other")),
    c("Measured", "Imputed at detection limit", NA, "other")
  )
})

test_that("detection_limit_lod() follows prolfqua's rule", {
  groups <- rep(c("A", "B"), each = 3)
  values <- rbind(
    p1 = c(10, 10, 10, 2, NA, NA), # B measured in one run: mean 2
    p2 = c(3, NA, NA, NA, NA, NA), # A measured in one run: mean 3; B not at all
    p3 = c(5, 6, NA, 7, 7, 7) # A in two of three runs: not among the fewest
  )
  # The cells measured in the fewest runs (one): means 2 and 3, median 2.5
  expect_equal(detection_limit_lod(values, groups), 2.5)
  expect_equal(detection_limit_lod(values, groups, prob = 0), 2)

  # A group of one run measured counts as partly measured (prolfqua's
  # nrMeasured == 1), so its mean is the LOD, not the smallest mean (5).
  expect_equal(detection_limit_lod(rbind(c(4, 6, 8)), c("A", "A", "C")), 8)
  # Every cell fully measured: the smallest mean
  expect_equal(detection_limit_lod(rbind(c(4, 6, 8, 8)), c("A", "A", "C", "C")), 5)
  expect_true(is.na(detection_limit_lod(rbind(c(NA_real_, NA)), c("A", "B"))))
  # Samples without a group are left out
  expect_equal(detection_limit_lod(rbind(c(4, 6, 1)), c("A", "A", NA)), 5)
})

test_that("detection_limit_model_values() fills missing runs and raises those below", {
  # Alox5 in WU356036, WT_naive and Ccnj_KO_naive runs (prompt 4)
  lod <- 2.247
  expect_equal(detection_limit_model_values(c(1.817, 2.550, 2.453, 2.207), lod), c(2.247, 2.550, 2.453, 2.247))
  expect_equal(detection_limit_model_values(c(2.387, NA), lod), c(2.387, 2.247))
})

test_that("an ExploreDataset computes the LOD on its intensities over the contrast's factor, once", {
  eds <- new_explore_dataset(lm_impute_se())
  cn <- eds$primary_contrast()
  values <- eds$assay("intensities")
  expected <- detection_limit_lod(values, eds$samples()[colnames(values), "G_"])
  expect_equal(eds$detection_limit(cn), expected)
  expect_equal(eds_detection_limit(eds), expected)
  expect_equal(eds_detection_limit(eds, cn), expected)
  # A dataset without imputed estimates has none
  se <- lm_impute_se()
  rd <- SummarizedExperiment::rowData(se)
  name <- grep("^constrast_", names(rd), value = TRUE)
  frame <- rd[[name]]
  frame$estimate_type <- "observed"
  SummarizedExperiment::rowData(se)[[name]] <- frame
  plain <- new_explore_dataset(se)
  expect_false(plain$has_imputed())
  expect_true(is.na(plain$detection_limit(cn)))
  expect_true(is.na(eds_detection_limit(plain)))
})

test_that("RNA-seq data has no imputed estimates and no detection limit", {
  skip_if_not_installed("anndataR")
  dds <- make_toy_dds(n_genes = 60, seed = 3)
  f <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    dds,
    out = f,
    omics = "rnaseq",
    de = list(treated_vs_control = DESeq2::results(dds, contrast = c("condition", "treated", "control")))
  )
  eds <- new_explore_dataset(f)
  expect_false(eds$has_imputed())
  expect_true(is.na(eds_detection_limit(eds)))
})

test_that("build_explore_h5ad() keeps estimate_type and stores the detection limit", {
  skip_if_not_installed("anndataR")
  se <- lm_impute_se()
  rd <- SummarizedExperiment::rowData(se)
  name <- grep("^constrast_", names(rd), value = TRUE)
  de_table <- as.data.frame(rd[[name]])
  ref <- new_explore_dataset(se)
  f <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    list(
      intensities = SummarizedExperiment::assay(se, "transformedData"),
      intensities_raw = SummarizedExperiment::assay(se, "rawData")
    ),
    out = f,
    omics = "proteomics",
    coldata = as.data.frame(SummarizedExperiment::colData(se))[, c("Name", "G_")],
    rowdata = de_table[, c("protein_Id", "description")],
    de = stats::setNames(list(de_table), sub("^constrast_", "", name)),
    factors = "G_"
  )
  adata <- anndataR::read_h5ad(f, as = "InMemoryAnnData")
  slot <- names(adata$uns$de)[1]
  expect_equal(as.numeric(adata$uns$de[[slot]]$detection_limit), ref$detection_limit(ref$primary_contrast()))

  eds <- new_explore_dataset(f)
  cn <- eds$primary_contrast()
  expect_identical(sum(de_is_imputed(eds$de(cn))), sum(de_is_imputed(ref$de(ref$primary_contrast()))))
  # The stored value is the one read, not recomputed
  expect_equal(eds$contrast_meta(cn)$detection_limit, eds$detection_limit(cn))
  expect_equal(eds$detection_limit(cn), ref$detection_limit(ref$primary_contrast()))
})

test_that("a Multi DE record carries its dataset's detection limit", {
  eds <- new_explore_dataset(lm_impute_se())
  rec <- legacy_multi_contrast_from_eds(eds, eds$primary_contrast())
  expect_equal(rec$detectionLimit, eds_detection_limit(eds))
  expect_true("estimate_type" %in% colnames(rec$seqAnno))
})

# ---- boxplot layers ------------------------------------------------------------

lod_melt <- function() {
  data.frame(
    Name = paste0("s", 1:10),
    G_ = factor(rep(c("WT_naive", "WT_infected", "KO"), c(4, 4, 2)), c("WT_naive", "WT_infected", "KO")),
    Feature = factor("Alox5"),
    Counts = c(1.817, 2.550, 2.453, 2.207, NA, NA, NA, NA, 2.387, NA)
  )
}

test_that("lod_plot_data() places runs not quantified at the LOD and marks those below it", {
  pts <- lod_plot_data(lod_melt(), 2.247)
  expect_identical(
    pts$.lod_state,
    c("below", "measured", "measured", "below", rep("missing", 4), "measured", "missing")
  )
  expect_equal(pts$Counts[pts$.lod_state == "missing"], rep(2.247, 5))
  expect_identical(pts$.lod_missing, as.numeric(pts$.lod_state == "missing"))
  expect_identical(pts$.lod_below, as.numeric(pts$.lod_state == "below"))
})

test_that("lod_quantified_labels() counts runs quantified per group, below every value", {
  pts <- lod_plot_data(lod_melt(), 2.247)
  lab <- lod_quantified_labels(pts, "G_", 2.247)
  expect_identical(lab$.lod_label[match(c("WT_naive", "WT_infected", "KO"), lab$G_)], c("4/4", "0/4", "1/2"))
  expect_true(all(lab$.lod_y < min(pts$Counts)))
})

test_that("the LOD point layers take the same positions as the plot's points", {
  pts <- lod_plot_data(lod_melt(), 2.247)
  p <- ggplot2::ggplot(lod_melt(), ggplot2::aes(x = G_, y = Counts)) +
    ggbeeswarm::geom_beeswarm(
      data = pts,
      ggplot2::aes(fill = G_),
      size = 4,
      shape = 21,
      cex = 3,
      method = "swarm",
      corral = "none",
      corral.width = 0.9
    ) +
    lod_layers(pts, 2.247, "G_", size = 4, cex = 3)
  built <- ggplot2::ggplot_build(p)$data
  is_points <- vapply(built, function(d) "alpha" %in% colnames(d) && nrow(d) == nrow(pts), logical(1))
  pts_layers <- built[is_points]
  expect_length(pts_layers, 3L) # the plot's points, the hollow ones, the crosses
  for (d in pts_layers[-1]) {
    expect_equal(d$x, pts_layers[[1]]$x)
    expect_equal(d$y, pts_layers[[1]]$y)
  }
  # Only runs not quantified are drawn hollow, only those below the LOD crossed
  expect_identical(pts_layers[[2]]$alpha, pts$.lod_missing)
  expect_identical(pts_layers[[3]]$alpha, pts$.lod_below)
})

test_that("the LOD is drawn only on its own scale", {
  expect_true(lod_applicable("intensities", "intensities"))
  expect_false(lod_applicable("intensities_raw", "intensities"))
  expect_false(lod_applicable("intensities", "intensities", z_score = TRUE))
  expect_false(lod_applicable("intensities", "intensities", batch = "G_"))
})
